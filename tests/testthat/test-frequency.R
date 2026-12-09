# One 100-unit region on chr1
ref <- data.frame(chr = 1, start = 0, end = 100, name = "r1")

seg_df <- function(start, end, mean) {
  data.frame(chr = 1, loc.start = start, loc.end = end, seg.mean = mean)
}

test_that("compute_region_frequencies() averages over the covered part by default", {
  # Complete segmentation: half of the region at +0.5, half neutral -> mean 0.25
  full <- list(s1 = seg_df(c(0, 50), c(50, 100), c(0.5, 0)))
  freq <- compute_region_frequencies(full, ref)
  expect_equal(freq$gain_freq, 1)
  expect_equal(freq$loss_freq, 0)
})

test_that("both gap modes agree when segments cover the whole region", {
  full <- list(s1 = seg_df(c(0, 50), c(50, 100), c(0.5, 0)),
               s2 = seg_df(c(0, 30), c(30, 100), c(-0.9, -0.1)))
  a <- compute_region_frequencies(full, ref, gaps = "ignore")
  b <- compute_region_frequencies(full, ref, gaps = "neutral")
  expect_equal(a$gain_freq, b$gain_freq)
  expect_equal(a$loss_freq, b$loss_freq)
})

test_that("gaps = 'neutral' counts uncovered stretches as unaltered", {
  # Only an altered 10-unit segment is listed (deep loss); the rest is missing
  sparse <- list(s1 = seg_df(0, 10, -1))
  ign <- suppressWarnings(compute_region_frequencies(sparse, ref, gaps = "ignore"))
  neu <- compute_region_frequencies(sparse, ref, gaps = "neutral")
  expect_equal(ign$loss_freq, 1)   # mean over covered part = -1
  expect_equal(neu$loss_freq, 0)   # mean over region = -0.1, not called
})

test_that("sparse input triggers a warning only with gaps = 'ignore'", {
  sparse <- list(s1 = seg_df(0, 10, -1), s2 = seg_df(40, 60, 0.6))
  expect_warning(compute_region_frequencies(sparse, ref), "gaps = \"neutral\"")
  expect_no_warning(compute_region_frequencies(sparse, ref, gaps = "neutral"))
  full <- list(s1 = seg_df(c(0, 50), c(50, 100), c(0.5, 0)))
  expect_no_warning(compute_region_frequencies(full, ref))
})

test_that("regions without segments are neutral and gaps is validated", {
  ref2 <- rbind(ref, data.frame(chr = 2, start = 0, end = 100, name = "r2"))
  full <- list(s1 = seg_df(c(0, 50), c(50, 100), c(0.5, 0)))
  freq <- suppressWarnings(compute_region_frequencies(full, ref2))
  expect_equal(freq$gain_freq, c(1, 0))
  expect_equal(freq$loss_freq, c(0, 0))
  expect_error(compute_region_frequencies(full, ref, gaps = "zero"))
})
