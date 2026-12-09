# --- Column standardisation helpers -----------------------------------------
#
# CNAppR uses the column names chr / loc.start / loc.end / log2_ratio (bins)
# and chr / loc.start / loc.end / seg.mean / call (segments). Files written by
# other tools (most importantly an external ichorCNA run) use other names.
# These helpers rename the known aliases and fail with a clear message that
# lists what was expected and what was found.

# First alias present in `cols` (exact match), or NA.
.first_present <- function(cols, aliases) {
  hit <- aliases[aliases %in% cols]
  if (length(hit) == 0L) NA_character_ else hit[1L]
}

# First column whose name ends with one of `suffixes` (for ichorCNA .cna.seg,
# where columns are prefixed with the sample id, e.g. "S01.logR").
.first_suffix <- function(cols, suffixes) {
  for (sfx in suffixes) {
    hit <- cols[endsWith(cols, sfx)]
    if (length(hit) > 0L) return(hit[1L])
  }
  NA_character_
}

.rename_cols <- function(df, mapping, what, required) {
  renamed <- character(0)
  for (target in names(mapping)) {
    src <- mapping[[target]]
    if (!is.na(src) && src != target) {
      df[[target]] <- df[[src]]
      renamed <- c(renamed, paste0(src, " -> ", target))
    }
  }
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0L)
    stop(what, " is missing required column(s): ",
         paste(missing, collapse = ", "), ".\n",
         "Columns found: ", paste(colnames(df), collapse = ", "), ".\n",
         "Accepted names - see ?plot_genome_wide_cna (section 'Input columns').",
         call. = FALSE)
  if (length(renamed) > 0L)
    message("  ", what, ": renamed ", paste(renamed, collapse = ", "))
  df
}

# Bins: chr, loc.start, loc.end, log2_ratio
.standardize_bins <- function(df, what = "bins_data") {
  df   <- as.data.frame(df, stringsAsFactors = FALSE)
  cols <- colnames(df)
  log2_src <- .first_present(cols, c("log2_ratio", "log2_TNratio_corrected",
                                     "logR", "log2R", "log2", "copy"))
  if (is.na(log2_src)) log2_src <- .first_suffix(cols, c(".logR"))
  mapping <- list(
    chr        = .first_present(cols, c("chr", "chrom", "chromosome", "space",
                                        "seqnames", "Chromosome")),
    loc.start  = .first_present(cols, c("loc.start", "start", "Start",
                                        "startpos")),
    loc.end    = .first_present(cols, c("loc.end", "end", "End", "endpos")),
    log2_ratio = log2_src
  )
  .rename_cols(df, mapping, what,
               required = c("chr", "loc.start", "loc.end", "log2_ratio"))
}

# Segments: chr, loc.start, loc.end, seg.mean (+ call and ID when available)
.standardize_segments <- function(df, what = "seg_data") {
  df   <- as.data.frame(df, stringsAsFactors = FALSE)
  cols <- colnames(df)
  mapping <- list(
    ID        = .first_present(cols, c("ID", "sample", "Sample", "sample_id")),
    chr       = .first_present(cols, c("chr", "chrom", "chromosome", "space",
                                       "seqnames", "Chromosome")),
    loc.start = .first_present(cols, c("loc.start", "start", "Start",
                                       "startpos")),
    loc.end   = .first_present(cols, c("loc.end", "end", "End", "endpos")),
    seg.mean  = .first_present(cols, c("seg.mean", "seg.median.logR", "median",
                                       "logR", "log2_ratio")),
    call      = .first_present(cols, c("call", "event", "Corrected_Call"))
  )
  .rename_cols(df, mapping, what,
               required = c("chr", "loc.start", "loc.end", "seg.mean"))
}


# --- External ichorCNA import ----------------------------------------------

# Parse an ichorCNA <id>.params.txt file ("Tumor Fraction:\t0.12" ...).
.read_ichor_params <- function(path) {
  lines <- readLines(path, warn = FALSE)
  get <- function(key) {
    ln <- grep(paste0("^", key, ":"), lines, value = TRUE)
    if (length(ln) == 0L) return(NA_real_)
    suppressWarnings(as.numeric(trimws(sub(paste0("^", key, ":"), "", ln[1L]))))
  }
  list(tumor_fraction = get("Tumor Fraction"), ploidy = get("Ploidy"))
}

# Strip the ichorCNA output suffix to get the file prefix ("dir/S01").
.ichor_prefix <- function(path) {
  sub("\\.(seg\\.txt|seg|cna\\.seg|correctedDepth\\.txt|params\\.txt)$", "",
      path)
}

#' Import the results of an external ichorCNA run
#'
#' Reads the files written by the standalone ichorCNA tool
#' (\code{runIchorCNA.R}) and returns a \code{CNAppR_segments} object - the
#' same object that \code{run_bam_pipeline()} returns - so that every
#' downstream function (\code{plot_genome_wide_cna()},
#' \code{plot_segmentation()}, \code{calculate_cna_scores()}, ...) works
#' without renaming any column by hand.
#'
#' Use this function when ichorCNA was run outside CNAppR. If you start from a
#' BAM file, \code{run_bam_pipeline(method = "ichorCNA")} runs CNAppR's own
#' ichorCNA implementation and you do not need this function.
#'
#' @param seg_file Path to the ichorCNA segment file: \code{<id>.seg.txt}
#'   (preferred) or \code{<id>.seg}.
#' @param bins_file Path to the ichorCNA bin-level file:
#'   \code{<id>.correctedDepth.txt} (preferred) or \code{<id>.cna.seg}.
#'   Default \code{NULL}: looked up next to \code{seg_file} with the same
#'   prefix. Needed only for \code{plot_genome_wide_cna()}.
#' @param params_file Path to \code{<id>.params.txt}, from which the tumour
#'   fraction and ploidy are read. Default \code{NULL}: looked up next to
#'   \code{seg_file}.
#' @param sample_id Character sample identifier. Default \code{NULL}: taken
#'   from the \code{ID} column of the segment file, or from the file name.
#' @param resegment Logical. If \code{TRUE} (default) the segments are
#'   re-segmented and classified with \code{resegment_sample()} using the
#'   ichorCNA tumour fraction as \code{purity}, and CNA scores are computed -
#'   exactly as \code{run_bam_pipeline()} does for its own ichorCNA branch.
#'   If \code{FALSE}, \code{segments} holds the ichorCNA segments unchanged.
#' @param ... Further arguments passed to \code{resegment_sample()} (for
#'   example \code{min_length}, \code{low_gain}, \code{purity},
#'   \code{sample_type}). They override the defaults
#'   \code{sample_type = "liquid_biopsy"} and \code{purity = <tumour fraction>}.
#'
#' @return A \code{CNAppR_segments} object with:
#'   \describe{
#'     \item{segments}{Re-segmented and classified segments (or the raw
#'       ichorCNA segments when \code{resegment = FALSE}).}
#'     \item{raw_segments}{The ichorCNA segments in CNAppR format
#'       (\code{ID, chr, loc.start, loc.end, seg.mean, call}).}
#'     \item{scores}{FCS / BCS / GCS (only when \code{resegment = TRUE}).}
#'     \item{tumor_fraction, ploidy}{From \code{params.txt} (\code{NA} if not
#'       found).}
#'     \item{metadata$qc_data}{Bin table in CNAppR format
#'       (\code{chr, loc.start, loc.end, log2_ratio}), or \code{NULL} if no
#'       bin file was found.}
#'   }
#'
#' @section Column mapping:
#' \tabular{lll}{
#'   \strong{ichorCNA file} \tab \strong{ichorCNA column} \tab \strong{CNAppR column} \cr
#'   .seg.txt \tab ID \tab ID \cr
#'   .seg.txt \tab chrom \tab chr \cr
#'   .seg.txt \tab start / end \tab loc.start / loc.end \cr
#'   .seg.txt \tab seg.median.logR \tab seg.mean \cr
#'   .seg.txt \tab call \tab call \cr
#'   .correctedDepth.txt \tab chr / start / end \tab chr / loc.start / loc.end \cr
#'   .correctedDepth.txt \tab log2_TNratio_corrected \tab log2_ratio \cr
#'   .cna.seg \tab <id>.logR \tab log2_ratio \cr
#'   .params.txt \tab Tumor Fraction / Ploidy \tab tumor_fraction / ploidy
#' }
#'
#' @examples
#' # A minimal ichorCNA output written to a temporary folder
#' d <- tempfile("ichor"); dir.create(d)
#' seg <- data.frame(ID = "S01", chrom = c(1, 1, 2), start = c(1, 5e7 + 1, 1),
#'                   end = c(5e7, 2.4e8, 2.4e8), num.mark = c(50, 190, 240),
#'                   seg.median.logR = c(0.02, -0.35, 0.30),
#'                   copy.number = c(2, 1, 3), call = c("NEUT", "HETD", "GAIN"))
#' write.table(seg, file.path(d, "S01.seg.txt"), sep = "\t",
#'             quote = FALSE, row.names = FALSE)
#' writeLines(c("S01", "Tumor Fraction:\t0.35", "Ploidy:\t2.05"),
#'            file.path(d, "S01.params.txt"))
#'
#' res <- read_ichorcna(file.path(d, "S01.seg.txt"))
#' res
#' head(res$raw_segments)
#'
#' @seealso \code{\link{plot_genome_wide_cna}}, \code{\link{run_bam_pipeline}}
#' @export
read_ichorcna <- function(seg_file,
                          bins_file   = NULL,
                          params_file = NULL,
                          sample_id   = NULL,
                          resegment   = TRUE,
                          ...) {
  if (!file.exists(seg_file))
    stop("Segment file not found: ", seg_file, call. = FALSE)
  prefix <- .ichor_prefix(seg_file)

  find_sibling <- function(suffixes) {
    for (s in suffixes) {
      p <- paste0(prefix, s)
      if (file.exists(p)) return(p)
    }
    NULL
  }
  if (is.null(bins_file))
    bins_file <- find_sibling(c(".correctedDepth.txt", ".cna.seg"))
  if (is.null(params_file))
    params_file <- find_sibling(".params.txt")

  # -- segments ---------------------------------------------------------------
  seg_raw <- utils::read.delim(seg_file, stringsAsFactors = FALSE,
                               check.names = FALSE)
  seg <- .standardize_segments(seg_raw, what = basename(seg_file))
  if (is.null(sample_id))
    sample_id <- if (!is.null(seg$ID)) as.character(seg$ID[1L])
                 else basename(prefix)
  seg$ID  <- sample_id
  seg$chr <- .norm_chr_to_int(seg$chr)
  seg     <- seg[!is.na(seg$chr), , drop = FALSE]
  keep    <- intersect(c("ID", "chr", "loc.start", "loc.end", "seg.mean",
                         "call"), colnames(seg))
  raw_segments <- seg[, keep, drop = FALSE]
  raw_segments$loc.start <- as.integer(raw_segments$loc.start)
  raw_segments$loc.end   <- as.integer(raw_segments$loc.end)
  rownames(raw_segments) <- NULL

  # -- bins -------------------------------------------------------------------
  bins <- NULL
  if (!is.null(bins_file)) {
    if (!file.exists(bins_file))
      stop("Bin file not found: ", bins_file, call. = FALSE)
    bins_raw <- utils::read.delim(bins_file, stringsAsFactors = FALSE,
                                  check.names = FALSE)
    bins <- .standardize_bins(bins_raw, what = basename(bins_file))
    bins <- bins[, c("chr", "loc.start", "loc.end", "log2_ratio")]
  } else {
    message("  No ichorCNA bin file (.correctedDepth.txt or .cna.seg) found ",
            "next to the segment file: metadata$qc_data will be NULL and ",
            "plot_genome_wide_cna() will need a bin table.")
  }

  # -- tumour fraction / ploidy ----------------------------------------------
  tf <- NA_real_; ploidy <- NA_real_
  if (!is.null(params_file)) {
    p <- .read_ichor_params(params_file)
    tf <- p$tumor_fraction; ploidy <- p$ploidy
  } else {
    message("  No ichorCNA params.txt found: tumor_fraction and ploidy are NA.")
  }

  # -- re-segmentation ---------------------------------------------------------
  segments <- raw_segments
  scores   <- NULL
  if (resegment) {
    reseg_args <- list(sample_type = "liquid_biopsy",
                       purity      = if (is.na(tf)) NULL else tf)
    reseg_args <- utils::modifyList(reseg_args, list(...))
    seg_in <- raw_segments[, c("ID", "chr", "loc.start", "loc.end", "seg.mean")]
    segments <- do.call(resegment_sample,
                        c(list(data = seg_in, sample_id = sample_id),
                          reseg_args))
    scores <- tryCatch(
      calculate_cna_scores(stats::setNames(list(segments), sample_id)),
      error = function(e) {
        warning("Score computation failed: ", conditionMessage(e)); NULL
      })
  }

  out <- new_cnapp_segments(
    segments       = segments,
    method         = "ichorCNA (external)",
    coverage       = NA_real_,
    tumor_fraction = tf,
    ploidy         = ploidy,
    scores         = scores,
    metadata       = list(sample_id = sample_id,
                          seg_file  = seg_file,
                          bins_file = bins_file,
                          qc_data   = bins),
    raw_segments   = raw_segments
  )
  out
}
