#' Run the BAM pipeline on many BAM files
#'
#' Runs \code{run_bam_pipeline()} on every BAM of a folder (or a vector of
#' paths), keeps going when one sample fails, and collects everything in a
#' few tables plus one plot per sample. Use it instead of writing your own
#' loop when you have tens or hundreds of samples.
#'
#' Before the first sample is processed, all files and their indexes are
#' checked, so a missing \code{.bai} is reported at the start and not after
#' hours of work. Sample IDs come from the file names (see
#' \code{run_bam_pipeline()}) unless \code{sample_ids} is given; duplicated
#' IDs stop the run.
#'
#' @param bam_files A folder (every \code{*.bam} file inside it is used) or a
#'   character vector of BAM paths.
#' @param out_dir Folder for the output files (created if needed). Default
#'   \code{NULL}: nothing is written, results are only returned.
#' @param sample_ids Optional character vector of sample IDs, same length and
#'   order as the BAM files. Default \code{NULL}: from the file names.
#' @param plot Logical, draw the segmentation and genome-wide plots of every
#'   sample (default TRUE).
#' @param workers Integer number of samples processed in parallel (default 1).
#'   Values > 1 use a \code{parallel} PSOCK cluster (works on Windows); each
#'   worker loads CNAppR, so the package must be installed, and each needs
#'   memory for one BAM.
#' @param create_index Logical, create missing BAM indexes (see
#'   \code{run_bam_pipeline()}). Default FALSE.
#' @param ... Any argument of \code{run_bam_pipeline()} (\code{method},
#'   \code{sequencing_type}, \code{genome_build}, \code{bin_size},
#'   \code{ichor_args}, ...) and of \code{resegment_sample()}; the same values
#'   are used for every sample.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{results}{Named list of \code{CNAppR_segments} objects (successful
#'       samples).}
#'     \item{segments}{All re-segmented segments in one data frame.}
#'     \item{raw_segments}{All segments before re-segmentation.}
#'     \item{scores}{FCS, BCS and GCS computed over the whole batch (GCS is
#'       normalised across samples, so it is only meaningful here, not in a
#'       single-sample run).}
#'     \item{summary}{One row per BAM: sample_id, file, status (ok / error),
#'       method, coverage, tumor_fraction, ploidy, number of segments,
#'       error message.}
#'   }
#'   With \code{out_dir} the same tables are written as
#'   \code{segments.tsv}, \code{raw_segments.tsv}, \code{scores.tsv},
#'   \code{summary.tsv}, plus \code{errors.log} (failed samples),
#'   \code{plots/<sample_id>_segmentation.png},
#'   \code{plots/<sample_id>_genome_wide.png} and
#'   \code{genome_wide_all.pdf} (all genome-wide plots, one page each).
#'
#' @examples
#' \dontrun{
#'   res <- run_bam_batch("bams/", out_dir = "results",
#'                        method = "auto", sequencing_type = "nanopore",
#'                        genome_build = "hg38", workers = 4)
#'   res$summary
#'   head(res$scores)
#' }
#'
#' @seealso \code{\link{run_bam_pipeline}}
#' @export
run_bam_batch <- function(bam_files,
                          out_dir      = NULL,
                          sample_ids   = NULL,
                          plot         = TRUE,
                          workers      = 1L,
                          create_index = FALSE,
                          ...) {
  # -- resolve the list of BAM files -------------------------------------------
  if (length(bam_files) == 1L && dir.exists(bam_files)) {
    bams <- list.files(bam_files, pattern = "\\.bam$", full.names = TRUE,
                       ignore.case = TRUE)
    if (length(bams) == 0L)
      stop("No .bam files found in folder: ", bam_files, call. = FALSE)
  } else {
    bams <- as.character(bam_files)
  }
  if (length(bams) == 0L) stop("bam_files is empty.", call. = FALSE)

  ids <- if (is.null(sample_ids)) vapply(bams, .sample_id_from_path, "")
         else as.character(sample_ids)
  if (length(ids) != length(bams))
    stop("sample_ids must have one value per BAM file (", length(bams), ").",
         call. = FALSE)
  ids <- unname(ids)
  dup <- unique(ids[duplicated(ids)])
  if (length(dup) > 0L)
    stop("Duplicated sample IDs: ", paste(dup, collapse = ", "),
         ". Rename the files or give sample_ids.", call. = FALSE)

  # -- check every BAM and index before starting --------------------------------
  message("run_bam_batch: checking ", length(bams), " BAM file(s) and indexes...")
  problems <- character(0)
  for (k in seq_along(bams)) {
    msg <- tryCatch({ .check_bam(bams[k], create_index = create_index); NULL },
                    error = function(e) conditionMessage(e))
    if (!is.null(msg))
      problems <- c(problems, paste0("- ", basename(bams[k]), ": ",
                                     strsplit(msg, "\n")[[1]][1]))
  }
  if (length(problems) > 0L)
    stop("Some BAM files cannot be processed (nothing was run):\n",
         paste(problems, collapse = "\n"),
         "\nCreate the missing indexes (samtools index) or use create_index = TRUE.",
         call. = FALSE)

  # -- run ---------------------------------------------------------------------
  dots <- list(...)
  run_one <- function(k) {
    t0  <- Sys.time()
    res <- tryCatch(
      do.call(run_bam_pipeline,
              c(list(bam_path = bams[k], sample_id = ids[k], plot = plot,
                     out_dir = NULL, create_index = FALSE), dots)),
      error = function(e) structure(list(message = conditionMessage(e)),
                                    class = "cnappr_batch_error"))
    list(res = res, minutes = as.numeric(difftime(Sys.time(), t0,
                                                  units = "mins")))
  }

  workers <- max(1L, as.integer(workers))
  if (workers > 1L && length(bams) > 1L) {
    .check_pkg("parallel")
    message("run_bam_batch: ", length(bams), " samples on ", workers,
            " workers...")
    cl <- parallel::makeCluster(min(workers, length(bams)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(CNAppR)))
    runs <- parallel::parLapply(cl, seq_along(bams), run_one)
  } else {
    runs <- lapply(seq_along(bams), function(k) {
      message("\n=== run_bam_batch [", k, "/", length(bams), "] ", ids[k],
              " ===")
      run_one(k)
    })
  }

  # -- collect -----------------------------------------------------------------
  ok      <- vapply(runs, function(r) !inherits(r$res, "cnappr_batch_error"),
                    logical(1))
  results <- stats::setNames(lapply(runs[ok], `[[`, "res"), ids[ok])

  num_or_na <- function(x) if (is.null(x) || length(x) == 0L) NA_real_
                           else as.numeric(x)
  summary <- data.frame(
    sample_id      = ids,
    file           = basename(bams),
    status         = ifelse(ok, "ok", "error"),
    method         = vapply(runs, function(r)
      if (inherits(r$res, "cnappr_batch_error")) NA_character_
      else as.character(r$res$method), ""),
    coverage       = vapply(runs, function(r) num_or_na(r$res$coverage), 0),
    tumor_fraction = vapply(runs, function(r) num_or_na(r$res$tumor_fraction), 0),
    ploidy         = vapply(runs, function(r) num_or_na(r$res$ploidy), 0),
    n_raw_segments = vapply(runs, function(r)
      if (is.data.frame(r$res$raw_segments)) nrow(r$res$raw_segments)
      else NA_integer_, 0L),
    n_segments     = vapply(runs, function(r)
      if (is.data.frame(r$res$segments)) nrow(r$res$segments)
      else NA_integer_, 0L),
    minutes        = round(vapply(runs, `[[`, 0, "minutes"), 2),
    error          = vapply(runs, function(r)
      if (inherits(r$res, "cnappr_batch_error")) r$res$message
      else NA_character_, ""),
    stringsAsFactors = FALSE
  )

  bind <- function(field) {
    dfs <- lapply(results, `[[`, field)
    dfs <- Filter(is.data.frame, dfs)
    if (length(dfs) == 0L) return(NULL)
    cols <- Reduce(union, lapply(dfs, colnames))
    dfs  <- lapply(dfs, function(d) {
      for (cc in setdiff(cols, colnames(d))) d[[cc]] <- NA
      d[, cols, drop = FALSE]
    })
    out <- do.call(rbind, unname(dfs)); rownames(out) <- NULL; out
  }
  segments     <- bind("segments")
  raw_segments <- bind("raw_segments")

  scores <- NULL
  if (length(results) > 0L)
    scores <- tryCatch(
      calculate_cna_scores(lapply(results, `[[`, "segments")),
      error = function(e) {
        warning("Batch score computation failed: ", conditionMessage(e),
                call. = FALSE); NULL })

  n_err <- sum(!ok)
  message("\nrun_bam_batch: ", sum(ok), " sample(s) ok, ", n_err, " failed.")
  if (n_err > 0L)
    message(paste0("  - ", ids[!ok], ": ", summary$error[!ok], collapse = "\n"))

  # -- write -------------------------------------------------------------------
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    wt <- function(df, f) if (!is.null(df))
      utils::write.table(df, file.path(out_dir, f), sep = "\t", quote = FALSE,
                         row.names = FALSE)
    wt(segments, "segments.tsv")
    wt(raw_segments, "raw_segments.tsv")
    if (!is.null(scores))
      wt(data.frame(sample_id = rownames(scores), scores, check.names = FALSE),
         "scores.tsv")
    wt(summary, "summary.tsv")
    writeLines(if (n_err > 0L) paste0(ids[!ok], "\t", basename(bams[!ok]), "\t",
                                      summary$error[!ok])
               else "No errors.",
               file.path(out_dir, "errors.log"))
    if (isTRUE(plot) && length(results) > 0L) {
      pdir <- file.path(out_dir, "plots")
      dir.create(pdir, showWarnings = FALSE)
      for (sid in names(results)) {
        pl <- results[[sid]]$plots
        if (!is.null(pl$segmentation))
          ggplot2::ggsave(file.path(pdir, paste0(sid, "_segmentation.png")),
                          pl$segmentation, width = 12, height = 4, dpi = 150)
        if (!is.null(pl$genome_wide))
          ggplot2::ggsave(file.path(pdir, paste0(sid, "_genome_wide.png")),
                          pl$genome_wide, width = 12, height = 4, dpi = 150)
      }
      gw <- Filter(Negate(is.null), lapply(results, function(r) r$plots$genome_wide))
      if (length(gw) > 0L) {
        grDevices::pdf(file.path(out_dir, "genome_wide_all.pdf"),
                       width = 12, height = 4)
        for (g in gw) print(g)
        grDevices::dev.off()
      }
    }
    message("run_bam_batch: results written to ", normalizePath(out_dir))
  }

  invisible(list(results = results, segments = segments,
                 raw_segments = raw_segments, scores = scores,
                 summary = summary))
}
