#' Compute CNA Frequency Profiles by Reference Regions
#'
#' Computes per-region copy-number gain and loss frequencies across a cohort
#' using the weighted-mean methodology of the original CNApp tool
#' (Franch-Expósito et al. 2020, eLife 50267).
#'
#' @param resegmented_list List of re-segmented data frames, one per sample
#'   (output from \code{resegment_sample()}). Each data frame must have at
#'   minimum the columns \code{chr} (integer or character), \code{loc.start},
#'   \code{loc.end}, and \code{seg.mean}.
#' @param reference_file Either a data frame with at least three columns
#'   (chr, start, end) or a path to a tab-delimited file with the same
#'   structure (no header). A fourth column \code{name} is preserved in the
#'   output if present.
#' @param gain_thr Numeric gain threshold in log2 copy-number ratio
#'   (default 0.2, corresponding to the CNApp "default" thresholds).
#' @param loss_thr Numeric loss threshold in log2 copy-number ratio
#'   (default -0.2).
#' @param sample_names Character vector of sample identifiers. If \code{NULL}
#'   (default) the names of \code{resegmented_list} are used; if the list is
#'   unnamed, samples are labelled \code{"sample_1"}, \code{"sample_2"}, etc.
#' @param gaps How to treat the parts of a region that no segment covers.
#'   \code{"ignore"} (default) averages over the covered part only, as the
#'   CNApp application does; use it for complete segmentations, where gaps are
#'   stretches without data (centromeres, unmappable or filtered bins).
#'   \code{"neutral"} counts uncovered stretches as unaltered (log2 ratio 0),
#'   as in the formula of the CNApp paper; use it when the input lists only
#'   altered segments, otherwise a short focal event would stand for the whole
#'   region.
#'
#' @return A data frame with the same rows as \code{reference_file} plus two
#'   additional columns:
#'   \describe{
#'     \item{gain_freq}{Proportion of samples (0-1) with a weighted-mean
#'       copy-number ratio \eqn{\ge} \code{gain_thr} in that region.}
#'     \item{loss_freq}{Proportion of samples (0-1) with a weighted-mean
#'       copy-number ratio \eqn{\le} \code{loss_thr} in that region.}
#'   }
#'
#' @details
#' For each sample x reference region, the function computes a length-weighted
#' mean copy-number ratio from all overlapping copy-number segments, with
#' weights \eqn{w_j = \min(\ell_j^{\cap} / L_{\text{region}}, 1)}, where
#' \eqn{\ell_j^{\cap}} is the overlap length between segment \eqn{j} and the
#' region and \eqn{L_{\text{region}}} is the region length.
#'
#' With \code{gaps = "ignore"} the mean is taken over the covered part of the
#' region,
#' \deqn{\bar{m} = \frac{\sum_j m_j \cdot w_j}{\sum_j w_j},}
#' which is what the CNApp application computes
#' (\code{compare.locations.extract.means}). With \code{gaps = "neutral"} it is
#' taken over the whole region,
#' \deqn{\bar{m} = \sum_j m_j \cdot w_j,}
#' which is the window mean given in the Methods of Franch-Expósito et al.
#' (2020). Both are identical when the segments cover the region completely.
#'
#' The weighted mean is then classified against \code{gain_thr} and
#' \code{loss_thr}. A region with no overlapping segments receives a mean of
#' zero (neutral).
#'
#' When \code{gaps = "ignore"} and the segments of a typical sample cover less
#' than half of the reference regions, a warning suggests
#' \code{gaps = "neutral"}: such sparse input usually lists only the altered
#' segments, and averaging over the covered part alone would inflate the
#' frequencies.
#'
#' This replicates the pipeline used in the original CNApp Shiny application
#' for cohorts with \eqn{\ge 150} samples (functions
#' \code{scoring.segments}, \code{compare.locations.extract.means}, and
#' \code{classify.values}).
#'
#' @examples
#' demo <- system.file("extdata", "demo_coad_12.txt", package = "CNAppR")
#' data <- read_cna_file(demo)
#' ids  <- unique(data$ID)[1:3]
#' reseg_list <- lapply(ids, function(id) resegment_sample(data, sample_id = id))
#' names(reseg_list) <- ids
#'
#' # Arm-level frequencies (hg19 autosomal arms) with default thresholds
#' arms <- get_cytobands_data("level3")
#' arms <- arms[arms$chr <= 22, c("chr", "start", "end", "label")]
#' freq <- compute_region_frequencies(reseg_list, arms)
#' head(freq)
#'
#' # Input that lists only altered segments: count gaps as unaltered
#' freq_n <- compute_region_frequencies(reseg_list, arms, gaps = "neutral")
#'
#' @export
compute_region_frequencies <- function(resegmented_list,
                                       reference_file,
                                       gain_thr    = 0.2,
                                       loss_thr    = -0.2,
                                       sample_names = NULL,
                                       gaps        = c("ignore", "neutral")) {

  gaps <- match.arg(gaps)

  # -- validate inputs ----------------------------------------------------------
  if (!is.list(resegmented_list))
    stop("'resegmented_list' must be a list of data frames.")

  if (is.null(sample_names)) {
    sample_names <- names(resegmented_list)
    if (is.null(sample_names))
      sample_names <- paste0("sample_", seq_along(resegmented_list))
  }
  n <- length(resegmented_list)

  # -- load reference file ------------------------------------------------------
  if (is.character(reference_file) && length(reference_file) == 1L) {
    reference_file <- utils::read.table(reference_file, header = FALSE,
                                        sep = "\t", stringsAsFactors = FALSE)
  }
  if (!is.data.frame(reference_file))
    stop("'reference_file' must be a data frame or a path to a tab-delimited file.")
  if (ncol(reference_file) < 3L)
    stop("'reference_file' must have at least 3 columns: chr, start, end.")

  colnames(reference_file)[1:3] <- c("chr", "start", "end")
  reference_file$start <- as.numeric(reference_file$start)
  reference_file$end   <- as.numeric(reference_file$end)

  # Ensure "chr" prefix in the reference chr column
  reference_file$chr <- ifelse(
    grepl("^chr", reference_file$chr),
    reference_file$chr,
    paste0("chr", reference_file$chr)
  )

  nr          <- nrow(reference_file)
  gain_counts <- integer(nr)
  loss_counts <- integer(nr)

  # Covered length per sample, to detect input that lists only altered segments
  ref_len   <- reference_file$end - reference_file$start
  ref_total <- sum(ref_len[ref_len > 0])
  coverage  <- numeric(n)

  # Pre-group reference regions by chromosome (done once, outside sample loop)
  ref_by_chr <- split(seq_len(nr), reference_file$chr)

  # -- per-sample loop ----------------------------------------------------------
  for (si in seq_len(n)) {
    seg <- resegmented_list[[si]]
    if (is.null(seg) || nrow(seg) == 0L) next

    seg$chr_c <- paste0("chr", as.character(seg$chr))
    seg <- seg[!is.na(seg$seg.mean) & seg$loc.end > seg$loc.start, , drop = FALSE]
    if (nrow(seg) == 0L) next

    # Pre-group segments by chromosome
    seg_by_chr <- split(seq_len(nrow(seg)), seg$chr_c)

    # -- per-chromosome vectorised overlap ------------------------------------
    for (ch in intersect(names(ref_by_chr), names(seg_by_chr))) {
      ri_idx <- ref_by_chr[[ch]]
      si_idx <- seg_by_chr[[ch]]

      r_start <- reference_file$start[ri_idx]
      r_end   <- reference_file$end[ri_idx]
      r_len   <- r_end - r_start
      valid_r <- r_len > 0
      if (!any(valid_r)) next

      ri_v    <- ri_idx[valid_r]
      r_start <- r_start[valid_r]
      r_end   <- r_end[valid_r]
      r_len   <- r_len[valid_r]

      s_start <- seg$loc.start[si_idx]
      s_end   <- seg$loc.end[si_idx]
      s_mean  <- seg$seg.mean[si_idx]

      # Overlap matrix: m regions x k segments (all in C via outer)
      ov_len <- pmax(
        outer(r_end, s_end, pmin) - outer(r_start, s_start, pmax),
        0
      )

      coverage[si] <- coverage[si] + sum(pmin(rowSums(ov_len), r_len))

      # Weight = overlap / region_length (row-wise divide), capped at 1
      wt     <- pmin(sweep(ov_len, 1L, r_len, "/"), 1)
      wt_sum <- rowSums(wt)

      if (gaps == "neutral") {
        # Mean over the whole region: uncovered stretches count as 0
        wmean <- as.numeric(rowSums(wt * s_mean))
      } else {
        # Mean over the covered part of the region (0 where no overlap)
        wmean        <- numeric(length(ri_v))
        has_overlap  <- wt_sum > 0
        wmean[has_overlap] <- rowSums(wt * s_mean)[has_overlap] /
                              wt_sum[has_overlap]
      }

      gain_counts[ri_v] <- gain_counts[ri_v] +
        as.integer(!is.na(wmean) & wmean >= gain_thr)
      loss_counts[ri_v] <- loss_counts[ri_v] +
        as.integer(!is.na(wmean) & wmean <= loss_thr)
    }
  }

  if (gaps == "ignore" && n > 0L && ref_total > 0) {
    med_cov <- stats::median(coverage / ref_total)
    if (is.finite(med_cov) && med_cov < 0.5)
      warning(sprintf(paste0(
        "Segments cover a median of %.0f%% of the reference regions. ",
        "If the input lists only altered segments, use gaps = \"neutral\" ",
        "so that uncovered stretches count as unaltered."), 100 * med_cov),
        call. = FALSE)
  }

  # -- assemble output ----------------------------------------------------------
  out           <- reference_file
  out$gain_freq <- gain_counts / n
  out$loss_freq <- loss_counts / n

  out
}
