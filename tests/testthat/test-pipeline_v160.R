# Tests for the v1.6.0 pipeline changes: BAM index handling, sample_id from
# the file name, real read length, ichor_args, PoN messages, raw segments,
# plots/out_dir and run_bam_batch().

# --- helpers ----------------------------------------------------------------

# Tiny synthetic BAM (no lab data): 2 Mb chr1, 100-bp reads every 1 kb.
make_tiny_bam <- function(index = TRUE) {
  d   <- tempfile("bam"); dir.create(d)
  sam <- file.path(d, "tiny.sam")
  pos <- sprintf("%d", as.integer(seq(1000, 1990000, by = 1000)))
  rd  <- paste0("r", seq_along(pos), "\t0\tchr1\t", pos,
                "\t60\t100M\t*\t0\t0\t", strrep("A", 100), "\t", strrep("I", 100))
  writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:2000000", rd), sam)
  bam <- Rsamtools::asBam(sam, file.path(d, "tiny"), overwrite = TRUE,
                          indexDestination = index)
  bam
}

fake_qc <- function(n = 50L) {
  data.frame(chr = rep("1", n), loc.start = seq(1, by = 1e6, length.out = n),
             loc.end = seq(1e6, by = 1e6, length.out = n), reads = 200L,
             log2_ratio = rnorm(n, 0, 0.05), bin_type = "wgs")
}
fake_cbs <- function(...) {
  data.frame(ID = list(...)$sample_id, chr = c(1L, 1L),
             loc.start = c(1L, 2.5e7L), loc.end = c(2.5e7L, 5e7L),
             seg.mean = c(0.4, 0))
}

# --- BAM index --------------------------------------------------------------

test_that(".find_bai accepts sample.bam.bai and sample.bai", {
  d <- tempfile(); dir.create(d)
  b <- file.path(d, "s.bam"); file.create(b)
  expect_null(CNAppR:::.find_bai(b))
  file.create(file.path(d, "s.bai"))
  expect_equal(basename(CNAppR:::.find_bai(b)), "s.bai")
  file.create(file.path(d, "s.bam.bai"))
  expect_equal(basename(CNAppR:::.find_bai(b)), "s.bam.bai")
})

test_that(".check_bam explains how to create a missing index", {
  d <- tempfile(); dir.create(d)
  b <- file.path(d, "s.bam"); file.create(b)
  expect_error(CNAppR:::.check_bam(b), "samtools index s.bam")
  expect_error(CNAppR:::.check_bam(b), "create_index = TRUE")
  expect_error(CNAppR:::.check_bam(file.path(d, "none.bam")), "BAM file not found")
})

test_that("a real BAM with a sample.bai index is read", {
  skip_if_not_installed("Rsamtools")
  skip_if_not_installed("GenomicRanges")
  bam <- make_tiny_bam()
  file.rename(paste0(bam, ".bai"), sub("\\.bam$", ".bai", bam))
  qc <- suppressMessages(read_bam_qc(bam, bin_size = 5e5, genome_build = "hg38",
                                     gc_correction = FALSE,
                                     experiment_type = "wgs"))
  expect_equal(sum(qc$reads), 1990, tolerance = 0.01)
  rs <- attr(qc, "read_stats")
  expect_equal(rs$mean_read_length, 100)
  # 1990 reads x 100 bp over 2 Mb = 0.0995x
  expect_equal(CNAppR:::.estimate_coverage(qc), 0.0995, tolerance = 0.01)
  # explicit read_length keeps the old formula
  expect_true(CNAppR:::.estimate_coverage(qc, read_length = 150L) > 0.0995)
})

test_that("create_index = TRUE builds a missing index", {
  skip_if_not_installed("Rsamtools")
  skip_if_not_installed("GenomicRanges")
  bam <- make_tiny_bam(index = FALSE)
  expect_null(CNAppR:::.find_bai(bam))
  expect_error(suppressMessages(read_bam_qc(bam, gc_correction = FALSE,
                                            experiment_type = "wgs")),
               "BAM index not found")
  qc <- suppressMessages(read_bam_qc(bam, gc_correction = FALSE,
                                     experiment_type = "wgs",
                                     create_index = TRUE))
  expect_false(is.null(CNAppR:::.find_bai(bam)))
  expect_equal(sum(qc$reads), 1990, tolerance = 0.01)
})

# --- bin size by coverage ---------------------------------------------------

test_that(".probe_coverage estimates coverage from the BAM index", {
  skip_if_not_installed("Rsamtools")
  bam <- make_tiny_bam()
  expect_equal(CNAppR:::.probe_coverage(bam), 0.0995, tolerance = 0.01)
  expect_equal(CNAppR:::.probe_coverage(bam, read_length = 200), 0.199,
               tolerance = 0.01)
  expect_true(is.na(CNAppR:::.probe_coverage("does_not_exist.bam")))
})

test_that("bin_size is chosen by coverage, not by platform", {
  skip_if_not_installed("mockery")
  got <- NULL
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(..., bin_size) {
    got <<- bin_size; fake_qc()
  })
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 30)
  mockery::stub(run_bam_pipeline, "run_cbs_segmentation", fake_cbs)

  mockery::stub(run_bam_pipeline, ".probe_coverage", function(...) 25)
  suppressMessages(run_bam_pipeline("S.bam", method = "CBS",
                                    sequencing_type = "nanopore"))
  expect_equal(got, 500000L)          # high-coverage Nanopore -> 500 kb

  mockery::stub(run_bam_pipeline, ".probe_coverage", function(...) 0.3)
  suppressMessages(run_bam_pipeline("S.bam", method = "CBS",
                                    sequencing_type = "illumina"))
  expect_equal(got, 1000000L)         # low-pass Illumina -> 1 Mb

  suppressMessages(run_bam_pipeline("S.bam", method = "CBS", bin_size = 2e6))
  expect_equal(got, 2e6)              # user value respected

  mockery::stub(run_bam_pipeline, ".probe_coverage", function(...) NA_real_)
  suppressMessages(run_bam_pipeline("S.bam", method = "CBS"))
  expect_null(got)                    # estimate impossible -> read_bam_qc default
})

# --- sample_id --------------------------------------------------------------

test_that(".sample_id_from_path derives clean IDs", {
  f <- CNAppR:::.sample_id_from_path
  expect_equal(f("/data/barcode68.bam"), "barcode68")
  expect_equal(f("C:/x/Tumour 01 (rep).BAM"), "Tumour_01_rep")
  expect_equal(f("P43.qual.rmdup.bam"), "P43.qual.rmdup")
})

test_that("run_bam_pipeline uses the file name when sample_id is missing", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) fake_qc())
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 30)
  mockery::stub(run_bam_pipeline, "run_cbs_segmentation", fake_cbs)
  res <- suppressMessages(run_bam_pipeline("/data/my sample.bam", method = "CBS"))
  expect_equal(res$metadata$sample_id, "my_sample")
  expect_equal(unique(res$segments$ID), "my_sample")
  expect_equal(rownames(res$scores), "my_sample")
})

# --- ichor_args ---------------------------------------------------------------

test_that(".resolve_ichor_args returns runIchorCNA defaults", {
  a <- CNAppR:::.resolve_ichor_args()
  expect_equal(a$ploidy, 2); expect_equal(a$maxCN, 7)
  expect_null(a$scStates); expect_equal(a$txnE, 0.9999999)
  expect_equal(a$chrTrain, as.character(1:22))
  expect_equal(a$normal, c(0.2, 0.4, 0.5, 0.6, 0.8))
})

test_that(".resolve_ichor_args validates names and values", {
  f <- CNAppR:::.resolve_ichor_args
  expect_error(f(list(maxcn = 5)), "Unknown ichor_args: maxcn")
  expect_error(f(list(maxcn = 5)), "Valid names: normal, ploidy")
  expect_error(f(list(5)), "must be named")
  expect_error(f(list(normal = 1.5)), "normal")
  expect_error(f(list(includeHOMD = "yes")), "TRUE or FALSE")
  expect_error(f(list(normalPanel = "does_not_exist.rds")), "panel of normals")
  expect_equal(f(list(normal_init = c(0.9, 0.95)))$normal, c(0.9, 0.95))
  expect_equal(f(list(chrTrain = c("chr1", "chr2")))$chrTrain, c("1", "2"))
})

test_that("ichor_args wins over the legacy arguments", {
  a <- CNAppR:::.resolve_ichor_args(list(maxiter = 10),
                                    base = list(maxiter = 50, normal = 0.5))
  expect_equal(a$maxiter, 10L)
  expect_equal(a$normal, 0.5)
})

test_that("run_bam_pipeline rejects a misspelt ichor_args before reading the BAM", {
  skip_if_not_installed("mockery")
  called <- FALSE
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) { called <<- TRUE; fake_qc() })
  expect_error(suppressMessages(run_bam_pipeline("x.bam", ichor_args = list(plody = 3))),
               "Unknown ichor_args: plody")
  expect_false(called)
})

test_that("ichorCNA runs with ploidy restarts, subclonal states and user purity", {
  skip_if_not_installed("HMMcopy")
  skip_on_cran()
  gc_path <- CNAppR:::.find_wig("gc_hg38_1000kb.wig")
  skip_if(is.null(gc_path))
  wig <- CNAppR:::.read_wig_fixedStep(gc_path)
  wig <- wig[wig$chr %in% paste0("chr", 1:22), ]
  set.seed(10)
  gain  <- ifelse(wig$chr == "chr8", 1.6, ifelse(wig$chr == "chr17", 0.6, 1))
  reads <- rpois(nrow(wig), 300 * gain)
  qc <- data.frame(chr = wig$chr, loc.start = wig$start,
                   loc.end = wig$start + 1e6 - 1, reads = reads,
                   reads_raw = reads, log2_ratio = log2(reads / median(reads)),
                   bin_type = "wgs")
  ichor <- CNAppR:::.resolve_ichor_args(list(ploidy = c(2, 3), maxiter = 5,
                                             scStates = c(1, 3),
                                             normal = c(0.3, 0.6)))
  # sample_id with a space and a hyphen; purity/sample_type given by the user
  # (in v1.5.0 this raised "formal argument matched by multiple actual arguments")
  res <- suppressMessages(CNAppR:::.run_ichorcna(
    qc, sample_id = "S-01 x", coverage = 0.5, genome_build = "hg38",
    bin_size = 1e6, ichor = ichor, purity = 0.5, sample_type = "solid_tumor"))
  expect_s3_class(res, "CNAppR_segments")
  expect_equal(nrow(res$metadata$ichor_solutions), 4L)   # 2 normal x 2 ploidy
  expect_equal(sum(res$metadata$ichor_solutions$selected), 1L)
  expect_true(res$tumor_fraction > 0 && res$tumor_fraction < 1)
  expect_true("call" %in% names(res$raw_segments))
  chr8 <- res$raw_segments[res$raw_segments$chr == 8, ]
  expect_true(weighted.mean(chr8$seg.mean, chr8$loc.end - chr8$loc.start) > 0.1)
})

# --- Panel of Normals messages ------------------------------------------------

test_that("run_bam_pipeline says when it runs without a Panel of Normals", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) fake_qc())
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 30)
  mockery::stub(run_bam_pipeline, "run_cbs_segmentation", fake_cbs)
  expect_message(run_bam_pipeline("S.bam", method = "CBS"),
                 "without a Panel of Normals")
  res <- suppressMessages(run_bam_pipeline("S.bam", method = "CBS"))
  expect_equal(res$metadata$pon_used, "none")
})

test_that("a CNAppR pon in the ichorCNA branch triggers a warning", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) fake_qc())
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 0.5)
  mockery::stub(run_bam_pipeline, ".run_ichorcna", function(...) {
    segs <- data.frame(ID = "S", chr = 1L, loc.start = 1L, loc.end = 1e8L,
                       seg.mean = 0.02)
    CNAppR:::new_cnapp_segments(segs, "ichorCNA", 0.5, 0.1, 2,
                                metadata = list(sample_id = "S"))
  })
  expect_warning(suppressMessages(run_bam_pipeline("S.bam", pon = list(x = 1))),
                 "not applied in the ichorCNA branch")
})

# --- raw segments, plots and output files -------------------------------------

test_that("CBS branch keeps raw segments and writes plots and tables", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) fake_qc())
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 30)
  mockery::stub(run_bam_pipeline, "run_cbs_segmentation", fake_cbs)
  od  <- tempfile("out")
  res <- suppressMessages(run_bam_pipeline("S01.bam", method = "CBS",
                                           plot = TRUE, out_dir = od))
  expect_equal(nrow(res$raw_segments), 2L)
  expect_named(res$plots, c("segmentation", "genome_wide"))
  b <- ggplot2::ggplot_build(res$plots$segmentation)
  expect_gt(nrow(b$data[[1]]), 0)
  expect_true(all(file.exists(file.path(od, c("S01_segments.tsv", "S01_scores.tsv",
                                              "S01_segmentation.png",
                                              "S01_genome_wide.png")))))
  expect_output(print(res), "before re-segmentation")
})

test_that("re-segmentation arguments reach resegment_sample() from the pipeline", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_pipeline, "read_bam_qc", function(...) fake_qc())
  mockery::stub(run_bam_pipeline, ".estimate_coverage", function(...) 30)
  mockery::stub(run_bam_pipeline, "run_cbs_segmentation", fake_cbs)
  seen <- NULL
  mockery::stub(run_bam_pipeline, "resegment_sample", function(data, sample_id, ...) {
    seen <<- list(...); data
  })
  suppressMessages(run_bam_pipeline("S.bam", method = "CBS", min_length = 5e5,
                                    low_gain = 0.15, acrocentric = FALSE))
  expect_equal(seen$min_length, 5e5)
  expect_equal(seen$low_gain, 0.15)
  expect_false(seen$acrocentric)
})

# --- run_bam_batch ------------------------------------------------------------

make_bam_dir <- function(ids, index = TRUE) {
  d <- tempfile("bams"); dir.create(d)
  for (i in ids) {
    file.create(file.path(d, paste0(i, ".bam")))
    if (index) file.create(file.path(d, paste0(i, ".bam.bai")))
  }
  d
}

fake_pipeline <- function(bam_path, sample_id, ...) {
  if (sample_id == "bad") stop("simulated failure")
  segs <- data.frame(ID = sample_id, chr = c(1L, 8L), loc.start = 1L,
                     loc.end = c(2.4e8L, 1.4e8L), seg.mean = c(0, 0.5),
                     score = c(0, 2), classified = c("diploid", "chromosomal"),
                     type = c(NA, "Gain"), intensity = c(NA, "Low"),
                     weight = c(0, 1), stringsAsFactors = FALSE)
  out <- CNAppR:::new_cnapp_segments(segs, "CBS", 20,
                                     metadata = list(sample_id = sample_id),
                                     raw_segments = segs[, 1:5])
  out
}

test_that("run_bam_batch stops before running if an index is missing", {
  d <- make_bam_dir(c("A", "B"))
  file.remove(file.path(d, "B.bam.bai"))
  expect_error(run_bam_batch(d), "nothing was run")
  expect_error(run_bam_batch(d), "B.bam")
})

test_that("run_bam_batch rejects duplicated sample IDs", {
  d <- make_bam_dir(c("A", "B"))
  expect_error(run_bam_batch(d, sample_ids = c("x", "x")), "Duplicated sample IDs: x")
})

test_that("run_bam_batch continues after a failing sample and writes outputs", {
  skip_if_not_installed("mockery")
  mockery::stub(run_bam_batch, "run_bam_pipeline", fake_pipeline)
  d  <- make_bam_dir(c("A", "bad", "C"))
  od <- tempfile("res")
  res <- suppressMessages(run_bam_batch(d, out_dir = od, plot = FALSE))
  st <- setNames(res$summary$status, res$summary$sample_id)
  expect_equal(st[c("A", "bad", "C")], c(A = "ok", bad = "error", C = "ok"))
  expect_match(res$summary$error[res$summary$sample_id == "bad"],
               "simulated failure")
  expect_named(res$results, c("A", "C"))
  expect_equal(sort(unique(res$segments$ID)), c("A", "C"))
  expect_equal(rownames(res$scores), c("A", "C"))
  expect_true(all(file.exists(file.path(od, c("segments.tsv", "raw_segments.tsv",
                                              "scores.tsv", "summary.tsv",
                                              "errors.log")))))
  expect_match(readLines(file.path(od, "errors.log")), "bad.*simulated failure")
})

# --- GC/mappability annotation with Ensembl-style chromosome names ------------

test_that(".load_bin_annotations matches BAMs named 1,2,... and chr1,chr2,...", {
  skip_if_not_installed("GenomicRanges")
  mk <- function(chr) GenomicRanges::GRanges(
    chr, IRanges::IRanges(start = c(1, 1000001, 2000001), width = 1e6))
  a_ucsc <- CNAppR:::.load_bin_annotations(mk("chr1"), "hg38", 1e6)
  a_ens  <- CNAppR:::.load_bin_annotations(mk("1"),    "hg38", 1e6)
  expect_false(any(is.na(a_ucsc$gc)))
  expect_equal(a_ens$gc, a_ucsc$gc)
  expect_warning(CNAppR:::.load_bin_annotations(mk("contigX"), "hg38", 1e6),
                 "No bin of the BAM matched")
})
