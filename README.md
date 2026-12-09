# CNAppR

[![R-CMD-check](https://github.com/Albertotorrejon/CNAppR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Albertotorrejon/CNAppR/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R >= 4.1](https://img.shields.io/badge/R-%3E%3D4.1-276DC3.svg)](https://cran.r-project.org/)
[![Platform](https://img.shields.io/badge/platform-WES%20%7C%20WGS%20%7C%20Array-brightgreen)]()

CNAppR is an R package for the quantification and integrative analysis of somatic copy number alterations (CNAs) in cancer. It extends the original [CNApp](https://github.com/ait5/CNApp) framework (Franch-Expósito et al., *eLife* 2020) with a native BAM processing pipeline supporting both short-read (Illumina WES/WGS) and long-read (Nanopore) sequencing, and GSEA-based pathway enrichment.

CNAppR accepts two types of input:
- **Pre-segmented data** from any upstream tool (ASCAT, CNVkit, ichorCNA, SNP arrays)
- **Aligned BAM files** processed directly through the built-in read-counting and segmentation pipeline

---

## Installation

```r
devtools::install_github("Albertotorrejon/CNAppR")
```

Optional dependencies for BAM processing — install only what you need:

```r
# Read counting, CBS segmentation and the ichorCNA branch
BiocManager::install(c("Rsamtools", "GenomicRanges", "DNAcopy", "HMMcopy"))

# GC correction of WES data only (~800 MB each; WGS uses the bundled GC tables)
BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")
```

### Docker

A ready-to-use image with R 4.4, Bioconductor 3.20 and every optional dependency (hg38 reference included, ~9 GB):

```bash
docker build -t cnappr .
docker run --rm -it -v "$PWD":/data cnappr   # opens R with CNAppR installed; your files are in /data
```

---

## BAM pipeline

`run_bam_pipeline()` takes one aligned BAM file and runs the whole analysis: read counting per genomic bin, GC correction (plus mappability in the ichorCNA branch), segmentation (CBS or ichorCNA, chosen by coverage), re-segmentation and classification, and CNA scores. It returns a `CNAppR_segments` object; `as.data.frame(result)` gives the segment table used by every downstream function.

**Input requirements:** a coordinate-sorted BAM (hg19 or hg38) **with its index next to it** (`sample.bam.bai` or `sample.bai`). Without an index the tool stops and prints the command to create it (`samtools index sample.bam`), or use `create_index = TRUE`. `sample_id` is optional: by default it is the file name without `.bam`.

```r
# Minimal call: method and bin size chosen by coverage
result <- run_bam_pipeline("S01.bam", genome_build = "hg38")
result$segments        # re-segmented, classified segments
result$raw_segments    # CBS / ichorCNA segments before re-segmentation
result$scores          # FCS, BCS, GCS
result$tumor_fraction  # ichorCNA only

# WES — Illumina short-read
result <- run_bam_pipeline("tumor.bam", targets_bed = "capture_kit.bed",
                           genome_build = "hg19")

# Nanopore low-pass cfDNA, with plots and tables written to results/
result <- run_bam_pipeline("cfDNA.bam", sequencing_type = "nanopore",
                           plot = TRUE, out_dir = "results")
```

> **Coverage routing and bin size:** below 10× (`coverage_threshold`) the sample goes to CNAppR's implementation of [ichorCNA](https://github.com/broadinstitute/ichorCNA) (segmentation + tumour fraction and ploidy), above it to CBS. The bin size follows coverage, not platform: 500 kb at ≥ 10×, 1 Mb below (a user `bin_size` is always respected). Coverage is computed from the nucleotides actually read, so it is correct for long reads.

### Re-segmentation from the pipeline

Every argument `run_bam_pipeline()` does not know is passed to `resegment_sample()`:

```r
result <- run_bam_pipeline("S01.bam", min_length = 5e5, max_dist_segm = 2e6,
                           low_gain = 0.15, low_loss = -0.15, acrocentric = FALSE)
```

### ichorCNA parameters

All ichorCNA parameters can be set with `ichor_args`, using the names of `runIchorCNA.R` (`normal`, `ploidy`, `maxCN`, `scStates`, `includeHOMD`, `txnE`, `txnStrength`, `chrTrain`, `mapScoreThres`, `normalPanel`, ...). See `?run_bam_pipeline`.

```r
# Low tumour fraction cfDNA
result <- run_bam_pipeline("cfDNA.bam", method = "ichorCNA",
  ichor_args = list(normal = c(0.95, 0.99, 0.995, 0.999), ploidy = 2,
                    maxCN = 3, scStates = NULL, estimateScPrevalence = FALSE))
```

### Panel of Normals (PoN)

**By default the pipeline runs without a Panel of Normals** (and says so): bins are corrected for GC content only (and mappability in the ichorCNA branch), so recurrent protocol-specific biases remain as noise. With ≥ 5 normals processed with the same protocol:

```r
# CBS branch: CNAppR PoN
pon <- build_pon(c("N1.bam", "N2.bam", "N3.bam", "N4.bam", "N5.bam"),
                 genome_build = "hg19", experiment_type = "wes",
                 targets_bed = "capture_kit.bed")
result <- run_bam_pipeline("tumor.bam", targets_bed = "capture_kit.bed",
                           genome_build = "hg19", pon = pon)

# ichorCNA branch: ichorCNA panel of normals (pon is not used by ichorCNA)
result <- run_bam_pipeline("cfDNA.bam", method = "ichorCNA",
  ichor_args = list(normalPanel = "HD_ULP_PoN_hg38_1Mb_median_normAutosome_median.rds"))
```

### Many samples

```r
res <- run_bam_batch("bams/", out_dir = "results", sequencing_type = "nanopore",
                     workers = 4)
res$summary   # one row per BAM (status, method, coverage, TF, ploidy, ...)
res$scores    # scores of the whole batch (GCS is normalised across samples)
```

All BAMs and indexes are checked before starting; a failing sample is logged in `errors.log` and the rest continue. `out_dir` receives `segments.tsv`, `scores.tsv`, `summary.tsv`, one segmentation and one genome-wide PNG per sample and `genome_wide_all.pdf`.

### Results of an external ichorCNA run

If ichorCNA was run outside CNAppR, `read_ichorcna()` reads its files (`.seg.txt`, `.correctedDepth.txt` or `.cna.seg`, `.params.txt`) and returns the same object as the pipeline, with the columns renamed to CNAppR's (`chrom` → `chr`, `start` → `loc.start`, `seg.median.logR` → `seg.mean`, `log2_TNratio_corrected` → `log2_ratio`):

```r
result <- read_ichorcna("ichor_out/S01.seg.txt")
plot_genome_wide_cna(result$metadata$qc_data, as.data.frame(result),
                     sample_id = "S01", tumor_fraction = result$tumor_fraction,
                     ploidy = result$ploidy)
```

### Combining WES and WGS samples

`harmonize_segments()` normalises and merges segment tables produced by different platforms or sequencing types into a single cohort-level table, enabling joint scoring across heterogeneous datasets:

```r
seg_all <- harmonize_segments(
  segments_list = c(seg_wes_list, seg_wgs_list),
  source        = c(rep("wes", length(seg_wes_list)),
                    rep("wgs", length(seg_wgs_list)))
)
```

---

## Input format

Minimum required columns for pre-segmented data:

| Column | Type | Description |
|---|---|---|
| `ID` | character | Sample identifier |
| `chr` | integer | Chromosome (1–22) |
| `loc.start` | integer | Segment start position (bp) |
| `loc.end` | integer | Segment end position (bp) |
| `seg.mean` | numeric | Log2 copy number ratio |

Optional columns preserved throughout the pipeline: `BAF`, `purity`.

---

## Re-segmentation and scoring

`resegment_sample()` post-processes the raw CBS segments for a single sample: it merges short noisy fragments, applies gain/loss thresholds, and classifies each alteration as **focal** (sub-arm), **arm-level**, or **chromosomal**. Running it across a cohort produces a clean, classified segment list ready for scoring and visualisation.

`resegment_sample()` processes one sample at a time and requires the full data frame plus a `sample_id` argument. To run it across a full cohort, iterate over all unique sample identifiers using `lapply`.

`calculate_cna_scores()` then summarises the CNA burden of each sample into three scores:

```r
library(CNAppR)

# Load pre-segmented data (or use output from run_bam_pipeline)
data <- read_cna_file("path/to/segments.txt")

# Small demo installed with the package: 12 TCGA-COAD samples
data <- read_cna_file(system.file("extdata", "demo_coad_12.txt", package = "CNAppR"))

# Example with the TCGA-LIHC dataset (354 samples), available in the GitHub
# repository (inst/models/datos TFM/, not installed with the package). The file
# lists only altered segments: stretches without a segment are unaltered.
data <- read_cna_file("inst/models/datos TFM/LIHC_354_cnvsegments_input_scores_nopurity.txt")

# Re-segment the full cohort
sample_ids <- unique(data$ID)
seg <- lapply(sample_ids, function(id) {
  tryCatch(resegment_sample(data, sample_id = id),
           error = function(e) { warning(id, ": ", conditionMessage(e)); NULL })
})
names(seg) <- sample_ids
seg <- Filter(Negate(is.null), seg)  # 345 samples: 9 have no segment longer than 100 kb

# Compute CNA scores
scores <- calculate_cna_scores(seg)
round(head(scores, 2), 2)
#>              FCS BCS   GCS
#> TCGA-2Y-A9GS  32   9 -0.44
#> TCGA-2Y-A9GT  12   3 -1.87
```

| Score | Description |
|---|---|
| **FCS** | Focal CNA Score — sum over sub-arm alterations of an amplitude weight (1–3) times a size weight (1–4, by the fraction of the arm covered) |
| **BCS** | Broad CNA Score — sum of the amplitude weights (1–3; 2 for CN-LOH) of arm-level and chromosomal alterations |
| **GCS** | Global CNA Score — sum of the z-scores of FCS and BCS, so it is relative to the cohort scored together |

High GCS samples typically show chromosomal instability (CIN) patterns; high FCS with low BCS is characteristic of focal amplifications (e.g. oncogene amplicons).

---

## Visualisation

CNAppR provides three complementary plot functions:

- `plot_frequency_profile()` — cohort-level gain/loss frequency across the genome, using any reference granularity (arm-level, cytoband, or WES targets)
- `plot_genome_wide_cna()` — ASCAT-style single-sample profile with per-bin log2 ratio dots coloured by CNA call (NEUT, HETD, GAIN, AMP) and segment mean lines
- `plot_segmentation()` — side-by-side comparison of original and re-segmented profiles for QC

```r
# Cohort-level frequency profile by chromosome arm (hg19 autosomes)
arms <- get_cytobands_data("level3")
arms <- arms[arms$chr <= 22, c("chr", "start", "end", "label")]
# The bundled LIHC file lists only altered segments, so uncovered stretches must
# count as unaltered (gaps = "neutral"). For complete segmentations, such as the
# output of run_bam_pipeline(), keep the default gaps = "ignore".
freq <- compute_region_frequencies(seg, arms, gaps = "neutral")
plot_frequency_profile(freq, title = "Copy Number Frequency | TCGA-LIHC (n = 345)")

# Single-sample genome-wide profile (after run_bam_pipeline() or read_ichorcna())
plot_genome_wide_cna(result$metadata$qc_data, as.data.frame(result),
                     sample_id = "sample_01",
                     tumor_fraction = result$tumor_fraction, ploidy = result$ploidy)

# QC: before / after re-segmentation
plot_segmentation(result$raw_segments, result$segments, sample_id = "sample_01")
```

![Genome-wide CNA profiles — Nanopore WGS](docs/img/nanopore_profiles.png)

---

## Pathway enrichment

`run_gsea()` connects the CNA profile of a sample to biological pathway activity. It builds a gene-level rank vector from the annotated segment log2 ratios and runs pre-ranked GSEA against MSigDB collections (Hallmark, C2, or others) via `fgsea`. Amplified genes receive positive ranks; deleted genes receive negative ranks.

Requires `fgsea` and `msigdbr`:

```r
BiocManager::install("fgsea")
install.packages("msigdbr")

annotated <- annotate_cna_genes(seg[[sample_id]], genome_build = "hg19")
ranks     <- build_gene_ranks(annotated, score_col = "seg.mean")

gsea_res  <- run_gsea(ranks, collections = c("H", "C2"))
gsea_res$plot         # NES barplot, top pathways by |NES|
gsea_res$significant  # pathways with padj <= alpha (default 0.25)
gsea_res$results      # full results table
```

---

## Citation

If you use CNAppR, please cite the original CNApp paper:

> Franch-Exposito S, Bassaganyas L, Vila-Casadesus M, Hernandez-Illan E, Esteban-Fabro R, Diaz-Gay M, Lozano JJ, Castells A, Llovet JM, Castellvi-Bel S, Camps J.
> **CNApp, a tool for the quantification of copy number alterations and integrative analysis revealing clinical implications.**
> *eLife* 2020;9:e50267. https://doi.org/10.7554/eLife.50267

---

MIT © 2026 Alberto Torrejón Aquino · UOC
