# Tests for external ichorCNA import and column standardisation (v1.6.0)

# Writes a minimal external ichorCNA output (formats of runIchorCNA.R /
# ichorCNA output.R) into a temporary folder and returns its path.
write_fake_ichor <- function(id = "S01", bins = c("correctedDepth", "cna.seg"),
                             params = TRUE) {
  bins <- match.arg(bins)
  d <- tempfile("ichor"); dir.create(d)
  seg <- data.frame(
    ID = id, chrom = c(1, 1, 8, 17), start = c(1, 5e7 + 1, 1, 1),
    end = c(5e7, 2.4e8, 1.4e8, 8e7), num.mark = c(50, 190, 140, 80),
    seg.median.logR = c(0.01, -0.35, 0.40, -0.30),
    copy.number = c(2, 1, 3, 1), call = c("NEUT", "HETD", "GAIN", "HETD"),
    subclone.status = 0, logR_Copy_Number = c(2, 1.3, 2.9, 1.4),
    Corrected_Copy_Number = c(2, 1, 3, 1),
    Corrected_Call = c("NEUT", "HETD", "GAIN", "HETD")
  )
  write.table(seg, file.path(d, paste0(id, ".seg.txt")), sep = "\t",
              quote = FALSE, row.names = FALSE)
  st  <- seq(1, 1.4e8, by = 1e6)
  bin <- rbind(data.frame(chr = 1, start = st, end = st + 1e6 - 1),
               data.frame(chr = 8, start = st, end = st + 1e6 - 1))
  bin$val <- ifelse(bin$chr == 8, 0.4, 0) + rnorm(nrow(bin), 0, 0.1)
  if (bins == "correctedDepth") {
    names(bin)[4] <- "log2_TNratio_corrected"
    write.table(bin, file.path(d, paste0(id, ".correctedDepth.txt")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    cna <- data.frame(bin[, 1:3], 2, "NEUT", bin$val, 0)
    names(cna)[4:7] <- paste0(id, c(".copy.number", ".event", ".logR",
                                    ".subclone.status"))
    write.table(cna, file.path(d, paste0(id, ".cna.seg")), sep = "\t",
                quote = FALSE, row.names = FALSE)
  }
  if (params)
    writeLines(c(id, "Gender:\tfemale", "Tumor Fraction:\t0.3521",
                 "Ploidy:\t2.104", "Subclone Fraction:\tNA"),
               file.path(d, paste0(id, ".params.txt")))
  d
}

test_that(".standardize_bins renames ichorCNA correctedDepth columns", {
  df <- data.frame(chr = "chr1", start = 1, end = 1e6,
                   log2_TNratio_corrected = 0.1)
  out <- suppressMessages(CNAppR:::.standardize_bins(df))
  expect_true(all(c("chr", "loc.start", "loc.end", "log2_ratio") %in% names(out)))
  expect_equal(out$log2_ratio, 0.1)
  expect_message(CNAppR:::.standardize_bins(df), "log2_TNratio_corrected -> log2_ratio")
})

test_that(".standardize_bins finds the <id>.logR column of a .cna.seg", {
  df <- data.frame(chr = 1, start = 1, end = 1e6, S01.copy.number = 2,
                   S01.logR = -0.2, check.names = FALSE)
  out <- suppressMessages(CNAppR:::.standardize_bins(df))
  expect_equal(out$log2_ratio, -0.2)
})

test_that(".standardize_bins gives a clear error listing the columns found", {
  df <- data.frame(chromosome = 1, pos = 1, value = 0)
  expect_error(CNAppR:::.standardize_bins(df, "bins_data"),
               "missing required column.*Columns found: chromosome, pos, value")
})

test_that(".standardize_bins leaves CNAppR tables untouched (no message)", {
  df <- data.frame(chr = 1, loc.start = 1, loc.end = 1e6, log2_ratio = 0)
  expect_silent(out <- CNAppR:::.standardize_bins(df))
  expect_identical(names(out), names(df))
})

test_that(".standardize_segments maps the ichorCNA .seg.txt header", {
  df <- data.frame(ID = "S", chrom = 1, start = 1, end = 5e7,
                   seg.median.logR = 0.3, call = "GAIN")
  out <- suppressMessages(CNAppR:::.standardize_segments(df))
  expect_equal(out$seg.mean, 0.3)
  expect_equal(out$loc.end, 5e7)
  expect_equal(out$call, "GAIN")
})

test_that("read_ichorcna imports seg.txt + correctedDepth + params", {
  set.seed(2)
  d   <- write_fake_ichor("S01", "correctedDepth")
  res <- suppressMessages(read_ichorcna(file.path(d, "S01.seg.txt")))
  expect_s3_class(res, "CNAppR_segments")
  expect_equal(res$method, "ichorCNA (external)")
  expect_equal(res$tumor_fraction, 0.3521)
  expect_equal(res$ploidy, 2.104)
  expect_equal(res$metadata$sample_id, "S01")
  expect_named(res$raw_segments,
               c("ID", "chr", "loc.start", "loc.end", "seg.mean", "call"))
  expect_equal(nrow(res$raw_segments), 4L)
  expect_named(res$metadata$qc_data, c("chr", "loc.start", "loc.end", "log2_ratio"))
  expect_true(all(c("score", "type") %in% names(res$segments)))  # re-segmented
  expect_false(is.null(res$scores))
  expect_output(print(res), "ichorCNA \\(external\\)")
})

test_that("read_ichorcna accepts .cna.seg bins and resegment = FALSE", {
  set.seed(3)
  d   <- write_fake_ichor("S02", "cna.seg", params = FALSE)
  res <- suppressMessages(read_ichorcna(file.path(d, "S02.seg.txt"),
                                        resegment = FALSE))
  expect_true(is.na(res$tumor_fraction))
  expect_identical(res$segments, res$raw_segments)
  expect_equal(nrow(res$metadata$qc_data), 280L)
})

test_that("read_ichorcna passes re-segmentation arguments through ...", {
  set.seed(4)
  d  <- write_fake_ichor("S03")
  r1 <- suppressMessages(read_ichorcna(file.path(d, "S03.seg.txt")))
  r2 <- suppressMessages(read_ichorcna(file.path(d, "S03.seg.txt"),
                                       purity = NULL, sample_type = "solid_tumor",
                                       min_length = 1e8))
  expect_s3_class(r2, "CNAppR_segments")
  expect_true(nrow(r2$segments) <= nrow(r1$segments))
})

test_that("Laia's call works with an external ichorCNA result", {
  set.seed(5)
  d      <- write_fake_ichor("S01")
  result <- suppressMessages(read_ichorcna(file.path(d, "S01.seg.txt")))
  p <- suppressMessages(plot_genome_wide_cna(
    bins_data      = result$metadata$qc_data,
    seg_data       = as.data.frame(result),
    sample_id      = "S01",
    tumor_fraction = result$tumor_fraction,
    ploidy         = result$ploidy
  ))
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  expect_gt(nrow(b$data[[1]]), 0)   # bins drawn
  expect_gt(nrow(b$data[[2]]), 0)   # segments drawn
})

test_that("plot_genome_wide_cna accepts raw ichorCNA files without renaming", {
  set.seed(6)
  d    <- write_fake_ichor("S01")
  bins <- read.delim(file.path(d, "S01.correctedDepth.txt"))
  segs <- read.delim(file.path(d, "S01.seg.txt"))
  p <- suppressMessages(plot_genome_wide_cna(bins, segs, sample_id = "S01"))
  b <- ggplot2::ggplot_build(p)
  expect_gt(nrow(b$data[[1]]), 0)
  expect_gt(nrow(b$data[[2]]), 0)
})

test_that("plot_genome_wide_cna explains a NULL bins_data", {
  segs <- data.frame(chr = 1, loc.start = 1, loc.end = 1e6, seg.mean = 0)
  expect_error(plot_genome_wide_cna(NULL, segs), "bins_data is NULL")
})

test_that("plot_segmentation draws segments when chr is 'chr1'-style", {
  orig  <- data.frame(ID = "S", chr = c("chr1", "chr2"), loc.start = 1,
                      loc.end = 5e7, seg.mean = c(0.3, -0.3))
  reseg <- orig
  p <- suppressMessages(plot_segmentation(orig, reseg, sample_id = "S"))
  b <- ggplot2::ggplot_build(p)
  expect_equal(nrow(b$data[[1]]), 2L)
  expect_equal(nrow(b$data[[2]]), 2L)
})

test_that("plot_segmentation errors instead of returning an empty plot", {
  bad <- data.frame(ID = "S", chr = "chrUn", loc.start = 1, loc.end = 5e7,
                    seg.mean = 0.3)
  expect_error(plot_segmentation(bad, bad), "No segment could be placed")
})
