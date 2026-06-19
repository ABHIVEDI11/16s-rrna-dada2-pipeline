# 16S rRNA DADA2 + SILVA + phyloseq Pipeline

An automated, end-to-end 16S rRNA amplicon sequencing workflow — from raw paired-end FASTQ reads to denoised ASVs, SILVA-based taxonomic assignment, and a full suite of community ecology analyses (composition, alpha/beta diversity, differential abundance).

The pipeline auto-detects all inputs (FASTQ pairs, SILVA reference files, sample metadata) in a single folder and requires no manual configuration to run.

---

## Pipeline Overview

```
Paired-end FASTQ (*_R1/_R2 or *_1/_2)
   │
   ▼
Quality profiling                    →  01_quality/
   │
   ▼
filterAndTrim (DADA2)                →  02_filtered/
   │
   ▼
learnErrors → denoise → merge → chimera removal (DADA2)
                                      →  03_errors/  04_asv/
   │
   ▼
assignTaxonomy + addSpecies (SILVA v138.1)
                                      →  05_taxonomy/
   │
   ▼
phyloseq object construction         →  06_phyloseq/
   │
   ▼
Composition plots (Kingdom→Genus, pie, top-20 genus)
                                      →  07_composition/
   │
   ▼
microeco: alpha diversity, beta diversity, differential abundance
                                      →  08_alpha_diversity/  09_beta_diversity/  10_differential/
   │
   ▼
Rarefaction curves                   →  11_rarefaction/
   │
   ▼
MiscMetabar Sankey + Venn diagrams (optional, FULL_INSTALL=1)
                                      →  12_sankey/
   │
   ▼
ASV / abundance table exports
```

Every plot is saved as **both `.png` and `.pdf`** automatically.

---

## Repository Structure

```
.
├── scripts/
│   ├── run_pipeline.sh               # Launcher: env setup, package install, runs the R pipeline
│   └── dada2_silva_pipeline.R        # Core DADA2 + SILVA + phyloseq + microeco analysis
├── results/
│   └── example_output/               # Example output structure from a demo run
│       ├── 01_quality/
│       ├── 02_filtered/
│       ├── 03_errors/
│       ├── 04_asv/
│       ├── 05_taxonomy/
│       ├── 06_phyloseq/
│       ├── 07_composition/
│       ├── 08_alpha_diversity/
│       ├── 09_beta_diversity/
│       ├── 10_differential/
│       ├── 11_rarefaction/
│       └── 12_sankey/
└── README.md
```

---

## Requirements

- Ubuntu (native) or Windows WSL (Ubuntu)
- R (auto-installed via `apt` if missing, along with required system libraries)
- R packages — installed automatically into a personal library on first run:
  - **Bioconductor:** `dada2`, `phyloseq`, `Biostrings`, `ShortRead`
  - **CRAN:** `ggplot2`, `dplyr`, `tidyr`, `tibble`, `readr`, `stringr`, `RColorBrewer`, `reshape2`, `vegan`, `ape`, `R6`, `ggrepel`, `scales`, `ggpubr`, `htmlwidgets`, `networkD3`, `microeco`, `file2meco`
  - **Optional** (`FULL_INSTALL=1`): `ggtree` (cladograms), `MiscMetabar` (Sankey/Venn diagrams)

No root access is required for R packages — they install into a per-user library (`R_LIBS_USER`). System libraries via `apt` do need `sudo` the first time.

---

## Input Files

Place the following in a single input folder:

| File type | Naming pattern | Notes |
|---|---|---|
| Paired-end FASTQ | `*_R1*.fastq[.gz]` / `*_R2*.fastq[.gz]`<br>or `*_1.fastq[.gz]` / `*_2.fastq[.gz]` | One pair per sample |
| SILVA taxonomy reference | `silva_nr99_v138.1_train_set.fa.gz` | [Download from SILVA](https://zenodo.org/records/4587955) |
| SILVA species reference | `silva_species_assignment_v138.1.fa.gz` | Same source |
| Sample metadata | one `*.csv` file | First column must be the Sample ID |

---

## Usage

```bash
# Uses the script's own folder as the input directory
bash scripts/run_pipeline.sh

# Specify an input directory — output goes to <INPUT_DIR>_results
bash scripts/run_pipeline.sh /path/to/input_dir

# Specify both input and output directories explicitly
bash scripts/run_pipeline.sh /path/to/input_dir /path/to/output_dir
```

### Environment flags

```bash
# Skip the R package install/check step on repeat runs (faster)
SKIP_INSTALL=1 bash scripts/run_pipeline.sh /path/to/input_dir

# Also install optional packages for cladograms + Sankey diagrams
FULL_INSTALL=1 bash scripts/run_pipeline.sh /path/to/input_dir
```

The launcher automatically:
- Detects native Linux vs. WSL
- Warns if WSL2 has less than 8 GB of RAM visible (common cause of `filterAndTrim` being silently killed) and explains how to raise the memory cap via `.wslconfig`
- Installs required system libraries via `apt` (skipped gracefully if not root/no `sudo`)
- Installs all required R packages into a personal library
- Runs `dada2_silva_pipeline.R` against the detected input/output directories

---

## Output

Each numbered folder corresponds to one pipeline stage (see [Pipeline Overview](#pipeline-overview) above). A `launcher.log` (from the bash launcher) and `pipeline.log` (from the R script) are written to the output directory for full traceability of a run.

[`results/example_output`](results/example_output) contains real output from a demo run, including plots (`.png`/`.pdf`), tables (`.csv`/`.tsv`), and serialized R objects (`.rds`) at each stage.

### Example Results

**Error model fit (DADA2)**

![DADA2 forward-read error model](results/example_output/03_errors/Error_plot_F.png)

**Phylum-level composition**

![Phylum-level taxonomic composition](results/example_output/07_composition/composition_phylum.png)

**Top 20 genus abundance heatmap**

![Top 20 genus heatmap](results/example_output/07_composition/top20_genus_heatmap.png)

**Alpha diversity (Chao1, Observed, Shannon, Simpson)**

![Alpha diversity violin panel](results/example_output/08_alpha_diversity/alpha_violin_panel.png)

**Beta diversity — PCoA (Bray-Curtis)**

![Beta diversity PCoA plot](results/example_output/09_beta_diversity/beta_pcoa_bray.png)

**Rarefaction curves**

![Rarefaction curves](results/example_output/11_rarefaction/rarefaction_curves.png)

> The repository includes the full output set for every stage (quality profiles, filtering stats, taxonomy tables, phyloseq objects, all composition/diversity plots, PERMANOVA and Kruskal-Wallis results, etc.) — the images above are a representative selection. Browse [`results/example_output`](results/example_output) for everything.

---

## Notes

- The pipeline is designed to run unattended end-to-end with auto-detected inputs, while still accepting explicit input/output directory overrides.
- `MULTITHREAD` is automatically disabled on native Windows and tuned for WSL to avoid memory-related crashes during `filterAndTrim`.
- Composition, alpha diversity, and beta diversity plots are automatically split by a grouping variable detected from the sample metadata, if present.
