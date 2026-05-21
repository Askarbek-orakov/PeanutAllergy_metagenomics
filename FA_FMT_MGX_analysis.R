# FA_FMT Metagenomics Analysis
# Author: Askarbek Orakov
# Description: Human metagenomics (MGX) analyses accompanying the FA-FMT manuscript.
#   Produces:
#     1. results_MAL2/  — Maaslin2 Responder-vs-Non-Responder results for human
#                         subjects at Baseline and 4-Month time points
#     2. Bacteroides_Human_BASE.pdf / Bacteroides_Human_4M.pdf — species-level
#        dot-plots for Bacteroides at each time point, annotated with Maaslin2
#        p-values (Responder vs Non-Responder; from results_MAL2/)
#
# Input files (expected in the working directory):
#   FA_FMT_biobakery_merged_tables/FA_FMT_metaphlan_taxonomic_profiles.tsv
#   FA_FMT_biobakery_merged_tables/FA_FMT_kneaddata_read_count_table.tsv
#   FMT samples ID 120224.xlsx

set.seed(1)

# ── Packages ──────────────────────────────────────────────────────────────────
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(tibble)
library(purrr)
library(readxl)
library(Maaslin2)

# ── 1. Load and prepare tables ────────────────────────────────────────────────
mpa <- read.csv(
  "FA_FMT_biobakery_merged_tables/FA_FMT_metaphlan_taxonomic_profiles.tsv",
  sep = "\t", row.names = 1, skip = 1
)

md_raw <- read_excel("FMT samples ID 120224.xlsx", sheet = 1)

reads <- read.csv(
  "FA_FMT_biobakery_merged_tables/FA_FMT_kneaddata_read_count_table.tsv",
  sep = "\t"
) %>%
  mutate(
    reads    = rowSums(across(where(is.numeric)), na.rm = TRUE),
    sampleid = Sample
  ) %>%
  select(sampleid, reads)

colnames(md_raw) <- c("sample_number", "host", "patient", "timepoint", "status", "weight(mg)")

md <- md_raw %>%
  select(sample_number, patient, timepoint, status) %>%
  mutate(
    timepoint = recode(timepoint,
                       "Baseline"                = "BASE",
                       "4 months post treatment" = "4M"),
    sampleid  = paste0("MG_P", patient, "_", timepoint, "_", sample_number),
    timepoint = factor(timepoint, levels = c("BASE", "4M")),
    status    = factor(status,    levels = c("Non Responder", "Responder")),
    patient   = factor(patient)
  )

colnames(mpa) <- gsub("_taxonomic$", "", colnames(mpa))

md <- inner_join(md, reads, by = "sampleid")
rownames(md) <- md$sampleid

# Restrict mpa to the human samples present in md
mpa <- mpa[, md$sampleid]

# Taxonomic level subsets
mpa_species  <- mpa[grepl("s__",  rownames(mpa)) & !grepl("t__", rownames(mpa)), ]
mpa_genus_up <- mpa[!grepl("s__", rownames(mpa)), ]

# Metadata subsets by timepoint
md_b  <- md %>% filter(timepoint == "BASE")
md_4m <- md %>% filter(timepoint == "4M")

# Abundance tables corresponding to each metadata subset
mpa_species_b   <- mpa_species[,  md_b$sampleid]
mpa_genus_up_b  <- mpa_genus_up[, md_b$sampleid]
mpa_species_4m  <- mpa_species[,  md_4m$sampleid]
mpa_genus_up_4m <- mpa_genus_up[, md_4m$sampleid]

# ── 2. Maaslin2: Responder vs Non-Responder at each time point ────────────────

run_maaslin2_RvsNR <- function(mat, meta_sub, out_dir,
                               norm      = "TSS",
                               transform = "LOG") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  meta_sub_t <- as.data.frame(t(meta_sub), check.names = FALSE)
  Maaslin2(
    input_data     = mat,
    input_metadata = meta_sub_t,
    output         = out_dir,
    fixed_effects  = c("status"),
    normalization  = norm,
    transform      = transform,
    reference      = c("status,Non Responder"),
    max_pngs       = 250,
    cores          = 1
  )
}

# ── 3. Run Maaslin2 ───────────────────────────────────────────────────────────

run_maaslin2_RvsNR(mpa_species_b,   md_b,  "results_MAL2/mgx_h_b_taxa")
run_maaslin2_RvsNR(mpa_genus_up_b,  md_b,  "results_MAL2/mgx_h_b_taxa_g_up")
run_maaslin2_RvsNR(mpa_species_4m,  md_4m, "results_MAL2/mgx_h_4m_taxa")
run_maaslin2_RvsNR(mpa_genus_up_4m, md_4m, "results_MAL2/mgx_h_4m_taxa_g_up")

# ── 4. Load Maaslin2 results for Bacteroides dot-plot annotation ──────────────

safe_read <- function(path) {
  read.csv(path,
           sep              = "\t",
           quote            = "\"",
           stringsAsFactors = FALSE,
           colClasses       = "character")
}

sigtab_MAL2_RvsNR <- list.files(
  path       = "results_MAL2",
  pattern    = "all_results\\.tsv$",
  recursive  = TRUE,
  full.names = TRUE
) %>%
  set_names() %>%
  map_dfr(safe_read, .id = "filepath") %>%
  filter(metadata != "reads") %>%
  mutate(subdir = basename(dirname(filepath)))

# ── 5. Bacteroides dot-plots ──────────────────────────────────────────────────

target_genus   <- "Bacteroides"
g_target_genus <- paste0("g__", target_genus)

# Filter Bacteroides species
bact_rows <- mpa[grepl(g_target_genus, rownames(mpa)) & !grepl("t__", rownames(mpa)), ]

# Transpose and pivot longer
abund_long <- bact_rows %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("sampleid") %>%
  pivot_longer(-sampleid, names_to = "taxon", values_to = "abundance") %>%
  mutate(log_abundance = log10(abundance + 1e-6))

# Add metadata
abund_long <- abund_long %>%
  left_join(md %>% select(sampleid, timepoint, status), by = "sampleid") %>%
  mutate(species = str_extract(taxon, "s__[^|]*") %>% replace_na(g_target_genus))

# Custom color palette
status_colors <- c("Responder" = "#4A90E2", "Non Responder" = "#D0021B")

# Function to make one panel
make_dotplot <- function(data, mal2_sub, time_type) {
  subdir_taxa     <- paste0("mgx_h_", ifelse(time_type == "4M", "4m", "b"), "_taxa")
  subdir_taxa_gup <- paste0(subdir_taxa, "_g_up")

  mal2_filtered <- mal2_sub %>%
    filter(subdir %in% c(subdir_taxa, subdir_taxa_gup),
           str_detect(feature, g_target_genus))

  pvals <- mal2_filtered %>%
    mutate(species = sub(".*\\.", "", feature)) %>%
    select(species, pval)

  data_sub <- data %>%
    filter(timepoint == time_type)

  ggplot(data_sub, aes(x = species, y = log_abundance, color = status, fill = status)) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.8, dodge.width = 0.8),
                shape = 1, size = 1.5, stroke = 0.7, alpha = 1) +
    scale_color_manual(values = status_colors) +
    scale_fill_manual(values  = status_colors) +
    theme_bw(base_size = 12) +
    labs(title = paste(target_genus, " - Human -", time_type),
         x = "Species", y = "log10 Abundance") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    geom_text(
      data = pvals %>% filter(!is.na(pval)) %>% mutate(pval = as.numeric(pval)),
      aes(x = species, y = max(data_sub$log_abundance, na.rm = TRUE) + 0.3,
          label = paste0("p=", signif(pval, 2))),
      inherit.aes = FALSE, size = 3.5, vjust = 0
    )
}

# Generate plots
p1 <- make_dotplot(abund_long, sigtab_MAL2_RvsNR, "BASE")
p2 <- make_dotplot(abund_long, sigtab_MAL2_RvsNR, "4M")

ggsave(paste0(target_genus, "_Human_BASE.pdf"), p1, width = 12, height = 6)
ggsave(paste0(target_genus, "_Human_4M.pdf"),   p2, width = 12, height = 6)
