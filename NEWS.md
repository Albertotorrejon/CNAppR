# CNAppR 1.6.0

Changes after the December 2026 review with the laboratory (running the
pipeline from outside: BAM -> ichorCNA -> re-segmentation -> documentation).

## New functions

* `read_ichorcna()` imports the results of an ichorCNA run made outside CNAppR
  (`.seg.txt`, `.correctedDepth.txt` / `.cna.seg`, `.params.txt`) and returns
  the same `CNAppR_segments` object as `run_bam_pipeline()`, with the columns
  renamed to CNAppR's.
* `run_bam_batch()` runs the pipeline on a folder of BAM files: checks every
  file and index before starting, keeps going when a sample fails
  (`errors.log`), can run in parallel (`workers`), and writes one table of
  segments, scores and summary for the whole batch plus one segmentation and
  one genome-wide plot per sample.

## run_bam_pipeline()

* `sample_id` is now optional: by default it is the BAM file name without
  `.bam` (unusual characters replaced by `_`).
* New `ichor_args`: every ichorCNA parameter can be set with the names of
  `runIchorCNA.R` (`normal`, `ploidy`, `maxCN`, `scStates`, `includeHOMD`,
  `txnE`, `txnStrength`, `chrTrain`, `mapScoreThres`, `lambdaScaleHyperParam`,
  `estimateScPrevalence`, `maxFracCNASubclone`, `maxFracGenomeSubclone`,
  `normalPanel`, ...). Several `ploidy` values now give several runs, as in
  ichorCNA (before, the starting ploidy was always 2). Misspelt names stop
  with the list of valid names. All runs are kept in
  `result$metadata$ichor_solutions`.
* ichorCNA panel of normals: `ichor_args = list(normalPanel = "PoN.rds")`.
* The pipeline now says when it runs without a Panel of Normals, and warns
  that a `pon` from `build_pon()` is not applied in the ichorCNA branch.
* Fixed: passing `purity` or `sample_type` in the ichorCNA branch failed with
  "formal argument matched by multiple actual arguments". They now override
  the defaults (`sample_type = "liquid_biopsy"`, `purity` = tumour fraction).
* The result keeps the segments before re-segmentation (`raw_segments`), so
  `plot_segmentation()` can be drawn after the pipeline.
* New `plot = TRUE` (segmentation and genome-wide plots in `result$plots`) and
  `out_dir` (PNG plots plus segment and score tables).
* **Bin size follows coverage, not platform** (when `bin_size` is not given):
  500 kb if the coverage estimated from the BAM index is >= 10x, 1 Mb below.
  Before: 500 kb for Illumina and 1 Mb for Nanopore whatever the coverage.
  This changes the default bin size of high-coverage Nanopore (now 500 kb) and
  low-pass Illumina (now 1 Mb) samples. With a `pon`, its bin size is used.
* **Coverage is computed from the real read length** (aligned nucleotides
  counted in the BAM) instead of assuming 150 bp. Long-read coverage was
  underestimated before (e.g. a Nanopore sample went from 0.06x to 0.17x), so
  `method = "auto"` could choose ichorCNA for high-coverage Nanopore data.
  `read_length` now defaults to `NULL` (measured); give a number to force it.
* ichorCNA GC/mappability WIG files at 500 kb are bundled (hg19, hg38), so
  ichorCNA runs with the same corrections at 500 kb as at 1 Mb.

## BAM input

* The BAM index may be named `sample.bam.bai` or `sample.bai` (Picard/GATK).
* New `create_index = TRUE` (in `read_bam_qc()`, `run_bam_pipeline()`,
  `run_bam_batch()`) creates a missing index with `Rsamtools::indexBam()`.
  The error for a missing index now prints the command to create it.
* `read_bam_qc()` stores the number of reads, aligned nucleotides and mean read
  length in `attr(qc, "read_stats")`.

## Bug fixes

* BAMs aligned to Ensembl/NCBI references (chromosomes named `1`, `2`, ...
  instead of `chr1`, `chr2`, ...) got no GC or mappability values, so GC
  correction and the mappability filter were silently skipped. Chromosome
  names are now matched with or without the `chr` prefix, and a warning is
  given if no bin matches the annotation table.

## Plots

* `plot_genome_wide_cna()` and `plot_segmentation()` accept the column names
  of other tools, including an external ichorCNA (`chrom`, `start`, `end`,
  `seg.median.logR`, `log2_TNratio_corrected`, `<id>.logR`, `event`, ...), and
  give a clear error listing the columns found when one is missing.
* `plot_segmentation()` no longer returns an empty plot when chromosomes are
  written as `chr1`.

## Documentation

* User guide rewritten for the BAM workflow: input requirements, bin size,
  Panel of Normals, ichorCNA parameters, re-segmentation from the pipeline,
  batch runs, recipes by sample type, common errors, external ichorCNA, and a
  "higher / lower value" column for every re-segmentation parameter.
* `?run_bam_pipeline` documents every parameter and has sections on input
  requirements, method choice, bin size, Panel of Normals, `ichor_args`,
  re-segmentation and output files.
* New vignette "Getting started with CNAppR".
* A small demo dataset is now installed with the package
  (`system.file("extdata", "demo_coad_12.txt", package = "CNAppR")`, 12
  TCGA-COAD samples): the examples of the guide that used `inst/models/demo.txt`
  did not work after installation because that folder is not installed.
* The examples of `read_cna_file()`, `validate_cna_data()`, `resegment_sample()`,
  `calculate_cna_scores()`, `test_clinical_association()`,
  `compute_region_frequencies()`, `annotate_cna_genes()`, `plot_segmentation()`,
  `plot_cn_frequency()` and `plot_frequency_profile()` now run on that demo
  (`example(resegment_sample)` works out of the box). Examples that need a BAM,
  fgsea/msigdbr or a trained classifier stay in `\dontrun{}`.

## Minor

* `ggplot2 (>= 3.4.0)` is now required (`linewidth` instead of the deprecated
  `size` in `plot_cn_frequency()`).
