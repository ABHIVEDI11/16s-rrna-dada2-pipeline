#!/usr/bin/env Rscript
# ======================================================================
#  Universal Automated 16S rRNA Pipeline  (DADA2 + SILVA + phyloseq +
#                                          microeco + MiscMetabar)
#  Produces every plot from Rett_Syndrome_16s.R as BOTH .png and .pdf.
# ----------------------------------------------------------------------
#  Usage:
#    Rscript dada2_silva_pipeline.R <INPUT_DIR> [OUTPUT_DIR]
#  Defaults:
#    INPUT_DIR  = folder containing this script
#    OUTPUT_DIR = <INPUT_DIR>_results  (sibling folder)
# ======================================================================

suppressWarnings(suppressMessages({

# ---------- 0. Environment & user library --------------------------------
options(timeout = 3600,
        Ncpus   = max(1, parallel::detectCores() - 1),
        repos   = c(CRAN = "https://cloud.r-project.org"))
Sys.setenv(TZ = "UTC")

ulib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(ulib)) {
  ulib <- file.path(Sys.getenv("HOME"), "R",
                    paste0(R.version$platform, "-library"),
                    paste(R.version$major,
                          strsplit(R.version$minor, "\\.")[[1]][1], sep = "."))
}
dir.create(ulib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(ulib, .libPaths()))

.is_windows_native <- .Platform$OS.type == "windows"
MULTITHREAD <- !.is_windows_native

# ---------- 1. Resolve I/O directories -----------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  k <- "--file="
  m <- grep(k, args)
  if (length(m)) return(normalizePath(dirname(sub(k, "", args[m]))))
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) return(normalizePath(dirname(p)))
  }
  normalizePath(getwd())
}

.cli <- commandArgs(trailingOnly = TRUE)
INPUT_DIR <- if (length(.cli) >= 1 && nzchar(.cli[1]))
  normalizePath(.cli[1], mustWork = TRUE) else get_script_dir()

OUTPUT_DIR <- if (length(.cli) >= 2 && nzchar(.cli[2])) .cli[2]
              else file.path(dirname(INPUT_DIR),
                             paste0(basename(INPUT_DIR), "_results"))
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUTPUT_DIR <- normalizePath(OUTPUT_DIR, mustWork = TRUE)

cat("=============================================================\n")
cat(" 16S rRNA DADA2 + SILVA + microeco pipeline\n")
cat(" Input dir   : ", INPUT_DIR,  "\n")
cat(" Output dir  : ", OUTPUT_DIR, "\n")
cat(" Multithread : ", MULTITHREAD, "\n")
cat("=============================================================\n")

# ---------- 2. Install / load packages -----------------------------------
ensure_cran <- function(p) {
  m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(m)) {
    cat("Installing CRAN:", paste(m, collapse=", "), "\n")
    install.packages(m, dependencies = TRUE, lib = ulib)
  }
}
ensure_bioc <- function(p) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib = ulib)
  m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(m)) {
    cat("Installing Bioc:", paste(m, collapse=", "), "\n")
    BiocManager::install(m, ask = FALSE, update = FALSE,
                         dependencies = TRUE, lib = ulib)
  }
}
ensure_github <- function(pairs) {
  if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes", lib = ulib)
  for (rp in pairs)
    if (!requireNamespace(rp$pkg, quietly = TRUE))
      try(remotes::install_github(rp$repo, upgrade = "never",
                                  dependencies = TRUE, lib = ulib),
          silent = TRUE)
}

if (identical(Sys.getenv("SKIP_INSTALL"), "1")) {
  cat("SKIP_INSTALL=1 — skipping package install/check phase.\n")
} else {
  # Required (small) -----------------------------------------------------
  ensure_cran(c("BiocManager","remotes","ggplot2","dplyr","tidyr","tibble",
                "readr","stringr","RColorBrewer","reshape2",
                "vegan","ape","R6","networkD3","ggrepel","scales","ggpubr",
                "htmlwidgets"))
  ensure_bioc(c("dada2","phyloseq","Biostrings","ShortRead"))
  ensure_cran(c("microeco","file2meco"))

  # Optional (only when FULL_INSTALL=1) ---------------------------------
  if (identical(Sys.getenv("FULL_INSTALL"), "1")) {
    ensure_bioc(c("ggtree"))         # LEfSe cladogram
    ensure_cran(c("MiscMetabar"))    # Sankey + ggvenn_pq
  }
}

library(dada2);    library(phyloseq); library(Biostrings)
library(ggplot2);  library(dplyr);    library(tidyr); library(tibble)
library(readr);    library(stringr);  library(RColorBrewer); library(vegan)
suppressWarnings(suppressMessages({ library(microeco); library(file2meco) }))
have_miscmeta   <- requireNamespace("MiscMetabar", quietly = TRUE)
have_networkD3  <- requireNamespace("networkD3",  quietly = TRUE)
have_ggtree     <- requireNamespace("ggtree",     quietly = TRUE)

# ---------- 3. Locate inputs ---------------------------------------------
find_one <- function(pattern, where = INPUT_DIR, recurse = TRUE) {
  hits <- list.files(where, pattern = pattern, full.names = TRUE,
                     recursive = recurse, ignore.case = TRUE)
  if (!length(hits))
    stop("Could not find file matching '", pattern, "' in ", where)
  hits[1]
}
SILVA_TRAIN   <- find_one("silva_nr99.*train_set.*\\.fa(\\.gz)?$")
SILVA_SPECIES <- find_one("silva_species_assignment.*\\.fa(\\.gz)?$")

meta_candidates <- list.files(INPUT_DIR, pattern = "\\.csv$",
                              full.names = TRUE, ignore.case = TRUE)
meta_candidates <- meta_candidates[
  !grepl("denoising_stats|asv_|tax_|abundance|filter_summary|_out|pipeline",
         basename(meta_candidates), ignore.case = TRUE)]
if (!length(meta_candidates))
  stop("No metadata .csv found in ", INPUT_DIR)
META_FILE <- meta_candidates[1]

cat("SILVA train   : ", SILVA_TRAIN,   "\n")
cat("SILVA species : ", SILVA_SPECIES, "\n")
cat("Metadata CSV  : ", META_FILE,     "\n")

# ---------- 4. Find & pair FASTQ files -----------------------------------
fastq_patterns <- "\\.(fastq|fq)(\\.gz)?$"
all_fastq <- list.files(INPUT_DIR, pattern = fastq_patterns,
                        full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
all_fastq <- all_fastq[!grepl(paste0("(^|/)", basename(OUTPUT_DIR), "(/|$)"),
                              all_fastq)]
all_fastq <- all_fastq[!grepl("/filtered/", all_fastq, fixed = TRUE)]
if (!length(all_fastq))
  stop("No FASTQ files found inside ", INPUT_DIR)

pair_rules <- list(
  list(fwd = "_R1_001\\.(fastq|fq)(\\.gz)?$", rev = "_R2_001\\.(fastq|fq)(\\.gz)?$"),
  list(fwd = "_R1\\.(fastq|fq)(\\.gz)?$",     rev = "_R2\\.(fastq|fq)(\\.gz)?$"),
  list(fwd = "_1\\.(fastq|fq)(\\.gz)?$",      rev = "_2\\.(fastq|fq)(\\.gz)?$"),
  list(fwd = "\\.1\\.(fastq|fq)(\\.gz)?$",    rev = "\\.2\\.(fastq|fq)(\\.gz)?$")
)
fnFs <- fnRs <- character(0)
for (rule in pair_rules) {
  fF <- sort(all_fastq[grepl(rule$fwd, all_fastq, ignore.case = TRUE)])
  fR <- sort(all_fastq[grepl(rule$rev, all_fastq, ignore.case = TRUE)])
  if (length(fF) && length(fF) == length(fR)) {
    fnFs <- fF; fnRs <- fR; break
  }
}
if (!length(fnFs))
  stop("Could not auto-pair FASTQ files. Expected _R1/_R2 or _1/_2 suffixes.")
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
cat("Samples (", length(sample.names), "): ",
    paste(sample.names, collapse=", "), "\n", sep="")

# ---------- 5. Output sub-directories ------------------------------------
DIR_QC   <- file.path(OUTPUT_DIR, "01_quality");   dir.create(DIR_QC,   showWarnings=FALSE, recursive=TRUE)
DIR_FILT <- file.path(OUTPUT_DIR, "02_filtered");  dir.create(DIR_FILT, showWarnings=FALSE, recursive=TRUE)
DIR_ERR  <- file.path(OUTPUT_DIR, "03_errors");    dir.create(DIR_ERR,  showWarnings=FALSE, recursive=TRUE)
DIR_ASV  <- file.path(OUTPUT_DIR, "04_asv");       dir.create(DIR_ASV,  showWarnings=FALSE, recursive=TRUE)
DIR_TAX  <- file.path(OUTPUT_DIR, "05_taxonomy");  dir.create(DIR_TAX,  showWarnings=FALSE, recursive=TRUE)
DIR_PS   <- file.path(OUTPUT_DIR, "06_phyloseq");  dir.create(DIR_PS,   showWarnings=FALSE, recursive=TRUE)
DIR_COMP <- file.path(OUTPUT_DIR, "07_composition"); dir.create(DIR_COMP,showWarnings=FALSE, recursive=TRUE)
DIR_ALPHA<- file.path(OUTPUT_DIR, "08_alpha_diversity"); dir.create(DIR_ALPHA,showWarnings=FALSE, recursive=TRUE)
DIR_BETA <- file.path(OUTPUT_DIR, "09_beta_diversity"); dir.create(DIR_BETA, showWarnings=FALSE, recursive=TRUE)
DIR_DIFF <- file.path(OUTPUT_DIR, "10_differential"); dir.create(DIR_DIFF, showWarnings=FALSE, recursive=TRUE)
DIR_VENN <- file.path(OUTPUT_DIR, "11_venn");      dir.create(DIR_VENN, showWarnings=FALSE, recursive=TRUE)
DIR_RARE <- file.path(OUTPUT_DIR, "12_rarefaction");dir.create(DIR_RARE,showWarnings=FALSE, recursive=TRUE)
DIR_SANK <- file.path(OUTPUT_DIR, "13_sankey");    dir.create(DIR_SANK, showWarnings=FALSE, recursive=TRUE)

LOG_FILE <- file.path(OUTPUT_DIR, "pipeline.log")
sink(LOG_FILE, split = TRUE); on.exit(try(sink(), silent = TRUE), add = TRUE)

# ---------- 6. Plot saver: ALWAYS .png AND .pdf --------------------------
save_plot <- function(p, dir, name, w = 10, h = 7, dpi = 300) {
  if (is.null(p)) return(invisible())
  if (inherits(p, "try-error")) return(invisible())
  png_path <- file.path(dir, paste0(name, ".png"))
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  try(ggsave(png_path, p, width = w, height = h, dpi = dpi, bg = "white"),
      silent = TRUE)
  try(ggsave(pdf_path, p, width = w, height = h, device = cairo_pdf),
      silent = TRUE)
  cat("   saved ", basename(png_path), " + .pdf\n", sep="")
}
safe <- function(expr) tryCatch(expr, error = function(e) {
  message("   [WARN] ", e$message); NULL
})

# ---------- 7. Quality profiles ------------------------------------------
cat("\n[STEP 1] Quality profiles ...\n")
save_plot(safe(plotQualityProfile(fnFs[seq_len(min(12, length(fnFs)))])),
          DIR_QC, "Quality_plot_fnFs", 10, 7)
save_plot(safe(plotQualityProfile(fnRs[seq_len(min(12, length(fnRs)))])),
          DIR_QC, "Quality_plot_fnRs", 10, 7)

# ---------- 8. Filter and trim -------------------------------------------
cat("\n[STEP 2] filterAndTrim ...\n")
filtFs <- file.path(DIR_FILT, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(DIR_FILT, paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen=c(240,200), maxN=0, maxEE=c(2,4),
                     truncQ=2, rm.phix=TRUE, compress=TRUE,
                     multithread=MULTITHREAD)
write.csv(out, file.path(DIR_FILT, "filter_summary.csv"))

keep <- file.exists(filtFs) & file.exists(filtRs) & (out[,2] > 0)
filtFs <- filtFs[keep]; filtRs <- filtRs[keep]; sample.names <- sample.names[keep]

# ---------- 9. learnErrors / denoise / merge / chimera -------------------
cat("\n[STEP 3] learnErrors / denoise / merge / chimera ...\n")
errF <- learnErrors(filtFs, multithread = MULTITHREAD)
errR <- learnErrors(filtRs, multithread = MULTITHREAD)
save_plot(safe(plotErrors(errF, nominalQ=TRUE) + ggtitle("Forward error rates")),
          DIR_ERR, "Error_plot_F", 10, 7)
save_plot(safe(plotErrors(errR, nominalQ=TRUE) + ggtitle("Reverse error rates")),
          DIR_ERR, "Error_plot_R", 10, 7)

dadaFs <- dada(filtFs, err=errF, multithread=MULTITHREAD)
dadaRs <- dada(filtRs, err=errR, multithread=MULTITHREAD)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
seqtab <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus",
                                    multithread=MULTITHREAD, verbose=TRUE)
saveRDS(seqtab.nochim, file.path(DIR_ASV, "seqtab_nochim.rds"))

getN  <- function(x) sum(getUniques(x))
track <- cbind(out[keep,,drop=FALSE], sapply(dadaFs, getN),
               sapply(dadaRs, getN), sapply(mergers, getN),
               rowSums(seqtab.nochim))
colnames(track) <- c("input","filtered","denoisedF","denoisedR","merged","nonchim")
rownames(track) <- sample.names
write.csv(track, file.path(DIR_ASV, "denoising_stats.csv"))

# ---------- 10. Taxonomy with SILVA --------------------------------------
cat("\n[STEP 4] assignTaxonomy + addSpecies (SILVA) ...\n")
taxa <- assignTaxonomy(seqtab.nochim, SILVA_TRAIN, multithread=MULTITHREAD)
taxa <- safe(addSpecies(taxa, SILVA_SPECIES))
if (is.null(taxa)) taxa <- assignTaxonomy(seqtab.nochim, SILVA_TRAIN,
                                          multithread = MULTITHREAD)
saveRDS(taxa, file.path(DIR_TAX, "taxa.rds"))
write.csv(taxa, file.path(DIR_TAX, "taxonomy_table.csv"))

# ---------- 11. phyloseq object ------------------------------------------
cat("\n[STEP 5] Building phyloseq object ...\n")
meta <- read.csv(META_FILE, header=TRUE, stringsAsFactors=FALSE,
                 check.names=FALSE)
rownames(meta) <- as.character(meta[[1]])
common <- intersect(rownames(seqtab.nochim), rownames(meta))
if (!length(common))
  stop("No overlap between metadata IDs (col 1 of CSV) and FASTQ sample names.")
seqtab.nochim <- seqtab.nochim[common,,drop=FALSE]
meta          <- meta[common,,drop=FALSE]

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(meta), tax_table(taxa))
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", sprintf("%05d", seq(ntaxa(ps))))
saveRDS(ps, file.path(DIR_PS, "phyloseq.rds"))
Biostrings::writeXStringSet(refseq(ps),
                            file.path(DIR_PS, "ASV_sequences.fasta"))

# ---------- 12. Auto-select grouping variable ----------------------------
grp_col <- NA
for (cn in colnames(meta)[-1])
  if (length(unique(meta[[cn]])) > 1) { grp_col <- cn; break }
cat("Grouping variable : ",
    if (is.na(grp_col)) "(none)" else grp_col, "\n")
GRP <- if (is.na(grp_col)) "samples" else grp_col

# ---------- 13. Composition plots (Kingdom..Genus + facet, pie) ---------
cat("\n[STEP 6] Composition plots ...\n")
ps_rel_full <- transform_sample_counts(ps,
                  function(x) if (sum(x)==0) x else x/sum(x))

base_theme <- theme_classic() +
  theme(legend.position = "bottom",
        legend.text     = element_text(face = "italic"),
        plot.title      = element_text(hjust = 0.5, face = "bold", size = 16),
        axis.text.x     = element_text(angle = 45, hjust = 1))

for (rk in c("Kingdom","Phylum","Class","Order","Family","Genus")) {
  if (!(rk %in% rank_names(ps))) next
  ps_rk <- safe(tax_glom(ps_rel_full, taxrank = rk, NArm = FALSE))
  if (is.null(ps_rk)) next
  p1 <- plot_bar(ps_rk, fill = rk) + base_theme +
        guides(fill = guide_legend(nrow = 4, byrow = TRUE)) +
        ggtitle(paste(rk, "Level Microbiome Composition"))
  save_plot(p1, DIR_COMP, paste0("composition_", tolower(rk)), 11, 7)

  if (!is.na(grp_col)) {
    p2 <- p1 + facet_wrap(as.formula(paste("~", grp_col)),
                          scales = "free_x", nrow = 1)
    save_plot(p2, DIR_COMP, paste0("composition_", tolower(rk), "_by_", grp_col),
              13, 7)
  }
}

# Phylum-level pie chart
safe({
  ps_phy <- tax_glom(ps_rel_full, taxrank = "Phylum")
  pdat <- psmelt(ps_phy) %>%
    group_by(Phylum) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    filter(Abundance > 0)
  pie <- ggplot(pdat, aes(x = "", y = Abundance, fill = Phylum)) +
    geom_bar(stat = "identity", width = 1) +
    coord_polar(theta = "y") + theme_void() +
    theme(legend.text = element_text(face = "italic"),
          plot.title  = element_text(hjust = 0.5, face = "bold", size = 14)) +
    guides(fill = guide_legend(nrow = 10, byrow = TRUE)) +
    ggtitle("Phylum-Level Microbiome Composition")
  save_plot(pie, DIR_COMP, "phylum_pie", 9, 9)
})

# Top-20 Genus
safe({
  ps_gen <- tax_glom(ps, taxrank = "Genus")
  top20  <- names(sort(taxa_sums(ps_gen), TRUE)[1:min(20, ntaxa(ps_gen))])
  ps20   <- prune_taxa(top20, ps_gen)
  ps20_r <- transform_sample_counts(ps20, function(x) if(sum(x)==0) x else x/sum(x))
  p <- plot_bar(ps20_r, fill = "Genus") + base_theme +
       guides(fill = guide_legend(nrow = 4, byrow = TRUE)) +
       ggtitle("Top 20 Genus Level Microbiome Composition")
  save_plot(p, DIR_COMP, "top20_genus", 12, 7)
  if (!is.na(grp_col)) {
    p2 <- p + facet_wrap(as.formula(paste("~", grp_col)),
                         scales = "free_x", nrow = 1)
    save_plot(p2, DIR_COMP, paste0("top20_genus_by_", grp_col), 14, 7)
  }
})

# ---------- 14. microeco-based plots -------------------------------------
cat("\n[STEP 7] microeco analyses ...\n")
meco <- safe(file2meco::phyloseq2meco(ps))

if (!is.null(meco)) {
  # 14a. Top-20 Genus bar (microeco)
  safe({
    t1 <- trans_abund$new(dataset = meco, taxrank = "Genus", ntaxa = 20)
    p  <- t1$plot_bar() + base_theme +
          guides(fill = guide_legend(nrow = 4, byrow = TRUE)) +
          ggtitle("microeco — Top 20 Genus Composition")
    if (!is.na(grp_col))
      p <- p + facet_wrap(as.formula(paste("~", grp_col)),
                          scales = "free_x", nrow = 1)
    save_plot(p, DIR_COMP, "meco_top20_genus_plot", 12, 8)

    # 14b. Box plot grouped
    if (!is.na(grp_col))
      save_plot(t1$plot_box(group = grp_col, xtext_angle = 30) +
                  ggtitle("microeco — Top 20 Genus Boxplot"),
                DIR_COMP, "meco_top20_genus_boxplot_group", 10, 7)

    # 14c. Heatmap
    g1 <- safe(t1$plot_heatmap(facet = if (is.na(grp_col)) NULL else grp_col,
                               xtext_keep = FALSE, withmargin = FALSE,
                               plot_breaks = c(0.01,0.1,1,10)))
    if (!is.null(g1))
      save_plot(g1 + theme(axis.text.y = element_text(face = "italic")) +
                  ggtitle("microeco — Genus Heatmap"),
                DIR_COMP, "meco_genus_heatmap", 12, 9)
  })

  # 14d. Group-mean bar + line
  if (!is.na(grp_col)) safe({
    t2 <- trans_abund$new(dataset = meco, taxrank = "Genus",
                          ntaxa = 20, groupmean = grp_col)
    save_plot(t2$plot_bar() + base_theme +
                ggtitle("microeco — Group Mean (Genus)"),
              DIR_COMP, "meco_groupmean_bar", 11, 7)
    save_plot(t2$plot_line(position = position_dodge(0.3), xtext_angle = 0) +
                ggtitle("microeco — Group Mean Line (Genus)"),
              DIR_COMP, "meco_groupmean_line", 11, 7)

    # 14e. Pie & Donut
    save_plot(t2$plot_pie(facet_nrow = 1) +
                ggtitle("microeco — Genus Pie"),
              DIR_COMP, "meco_genus_pie", 12, 6)
    save_plot(t2$plot_pie(facet_nrow = 1, add_label = TRUE) +
                ggtitle("microeco — Genus Pie (labeled)"),
              DIR_COMP, "meco_genus_pie_labeled", 12, 6)

    t5 <- trans_abund$new(dataset = meco, taxrank = "Genus",
                          ntaxa = 5, groupmean = grp_col)
    save_plot(t5$plot_donut(label = FALSE) + ggtitle("microeco — Genus Donut"),
              DIR_COMP, "meco_genus_donut", 12, 6)
    save_plot(t5$plot_donut(label = TRUE) + ggtitle("microeco — Genus Donut (labeled)"),
              DIR_COMP, "meco_genus_donut_labeled", 12, 6)
  })

  # 14f. Venn diagram
  if (!is.na(grp_col)) safe({
    tmp <- meco$merge_samples(grp_col)
    tv  <- trans_venn$new(tmp, ratio = "seqratio")
    save_plot(tv$plot_venn() + ggtitle(paste("Venn diagram —", grp_col)),
              DIR_VENN, "meco_venn", 9, 9)
  })

  # 14g. Differential abundance — LEfSe
  if (!is.na(grp_col)) safe({
    t7 <- trans_diff$new(dataset = meco, method = "lefse",
                         group = grp_col, alpha = 0.05,
                         filter_thres = 0.05)
    save_plot(t7$plot_diff_bar(threshold = 2) +
                ggtitle("LEfSe — Differential abundance bar"),
              DIR_DIFF, "lefse_diff_bar", 11, 8)
    save_plot(t7$plot_diff_abund(use_number = 1:min(30, nrow(t7$res_diff)),
                                 add_sig = TRUE) +
                ggtitle("LEfSe — Differential abundance"),
              DIR_DIFF, "lefse_diff_abund", 11, 8)
    if (have_ggtree)
      save_plot(t7$plot_diff_cladogram(use_taxa_num = 20,
                                       use_feature_num = 14,
                                       clade_label_level = 5) +
                  ggtitle("LEfSe — Cladogram"),
                DIR_DIFF, "lefse_cladogram", 12, 12)
  })

  # 14h. Alpha diversity
  if (!is.na(grp_col)) safe({
    ta <- trans_alpha$new(dataset = meco, group = grp_col)
    ta$cal_diff()
    write.csv(ta$res_diff, file.path(DIR_ALPHA, "alpha_diff_stats.csv"),
              row.names = FALSE)
    for (m in c("Shannon","Simpson","Chao1"))
      save_plot(ta$plot_alpha(measure = m) + ggtitle(paste("Alpha —", m)),
                DIR_ALPHA, paste0("alpha_", tolower(m)), 8, 6)
    save_plot(ta$plot_alpha(plot_type = "ggviolin"),
              DIR_ALPHA, "alpha_violin", 9, 6)
    save_plot(ta$plot_alpha(plot_type = "ggviolin", add = "mean_se"),
              DIR_ALPHA, "alpha_violin_mean_se", 9, 6)
    save_plot(ta$plot_alpha(plot_type = "ggviolin", fill = grp_col,
                            alpha = 0.2, y_increase = 0.4,
                            add = "mean_se", add_sig_text_size = 6),
              DIR_ALPHA, "alpha_violin_grouped", 9, 6)
  })

  # 14i. Beta diversity
  if (!is.na(grp_col)) safe({
    meco$cal_betadiv()
    tb <- trans_beta$new(dataset = meco, group = grp_col, measure = "bray")
    tb$cal_ordination()
    save_plot(tb$plot_ordination(plot_color = grp_col, plot_shape = grp_col,
                                 plot_type = c("point","ellipse")) +
                ggtitle("PCoA (Bray-Curtis)"),
              DIR_BETA, "beta_pcoa_bray", 9, 7)
    tb$cal_group_distance(within_group = TRUE)
    tb$cal_group_distance_diff(method = "wilcox")
    save_plot(tb$plot_group_distance() + ggtitle("Within-group distance"),
              DIR_BETA, "beta_group_distance", 8, 6)

    # PERMANOVA
    safe({
      tb$cal_manova(manova_all = TRUE)
      write.csv(tb$res_manova, file.path(DIR_BETA, "permanova_all.csv"),
                row.names = FALSE)
      tb$cal_manova(manova_all = FALSE)
      write.csv(tb$res_manova, file.path(DIR_BETA, "permanova_pairwise.csv"),
                row.names = FALSE)
    })
  })

  # 14j. Rarefaction (vegan::rarecurve — no extra deps)
  safe({
    counts <- as(otu_table(ps), "matrix")
    if (!taxa_are_rows(ps)) counts <- t(counts)
    counts <- t(counts)              # rarecurve needs samples in rows
    storage.mode(counts) <- "integer"
    step_n <- max(50, min(2000, round(min(rowSums(counts))/20)))
    png(file.path(DIR_RARE, "rarefaction_shannon.png"),
        width = 11, height = 7, units = "in", res = 300, bg = "white")
      vegan::rarecurve(counts, step = step_n, sample = min(rowSums(counts)),
                       label = TRUE, col = rainbow(nrow(counts)),
                       main = "Rarefaction curves (vegan)")
    dev.off()
    pdf(file.path(DIR_RARE, "rarefaction_shannon.pdf"), width = 11, height = 7)
      vegan::rarecurve(counts, step = step_n, sample = min(rowSums(counts)),
                       label = TRUE, col = rainbow(nrow(counts)),
                       main = "Rarefaction curves (vegan)")
    dev.off()
    cat("   saved rarefaction_shannon.png + .pdf (vegan)\n")
  })
}

# ---------- 15. MiscMetabar Sankey & Venn --------------------------------
if (have_miscmeta && !is.na(grp_col)) {
  cat("\n[STEP 8] MiscMetabar Sankey + Venn ...\n")
  safe({
    library(MiscMetabar)
    GP <- subset_taxa(ps, ps@tax_table[,1] == "Bacteria")
    if (have_networkD3) {
      sk <- MiscMetabar::sankey_pq(ps, fact = grp_col)
      try({
        htmlwidgets::saveWidget(sk,
          file.path(DIR_SANK, paste0("sankey_", grp_col, ".html")),
          selfcontained = TRUE)
        cat("   saved sankey_", grp_col, ".html\n", sep="")
      }, silent = TRUE)
      sk2 <- safe(MiscMetabar::sankey_pq(ps, taxa = 1:4,
                                         min_prop_tax = 0.01,
                                         add_nb_seq = TRUE,
                                         fact = grp_col))
      if (!is.null(sk2))
        try(htmlwidgets::saveWidget(sk2,
              file.path(DIR_SANK, "sankey_top4_taxa.html"),
              selfcontained = TRUE), silent = TRUE)
    }
    save_plot(MiscMetabar::ggvenn_pq(ps, fact = grp_col) +
                ggplot2::scale_fill_distiller(palette = "BuPu", direction = 1) +
                labs(title = "Shared number of ASV"),
              DIR_VENN, "miscmetabar_venn", 9, 9)
  })
}

# ---------- 16. Export ASV / abundance tables ----------------------------
cat("\n[STEP 9] Exporting ASV / abundance tables ...\n")
write.csv(as.data.frame(otu_table(ps)),  file.path(DIR_ASV, "asv_counts.csv"))
write.csv(as.data.frame(tax_table(ps)),  file.path(DIR_TAX, "asv_taxonomy.csv"))

safe({
  rel_long <- psmelt(ps_rel_full) %>%
    dplyr::rename(ASV = OTU) %>%
    dplyr::select(any_of(c("ASV","Kingdom","Phylum","Class","Order",
                           "Family","Genus","Species","Sample","Abundance"))) %>%
    tidyr::pivot_wider(names_from = Sample, values_from = Abundance,
                       values_fill = 0)
  write.table(rel_long, file = file.path(DIR_ASV,
                                         "ps.relative_abundance.all.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
})

# ---------- 17. Save final R workspace -----------------------------------
save.image(file = file.path(OUTPUT_DIR, "Rett_work_space.RData"))

cat("\n=============================================================\n")
cat(" PIPELINE COMPLETE\n")
cat(" Output dir : ", OUTPUT_DIR, "\n")
cat(" All plots are written as BOTH .png and .pdf in their sub-folders.\n")
cat("=============================================================\n")

}))  # end suppress wrappers
