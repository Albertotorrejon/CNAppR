# --- CNAppR_segments S3 class ------------------------------------------------

#' Constructor for CNAppR_segments
#' @keywords internal
new_cnapp_segments <- function(segments,
                                method,
                                coverage,
                                tumor_fraction = NA_real_,
                                ploidy         = NA_real_,
                                scores         = NULL,
                                metadata       = list(),
                                raw_segments   = NULL) {
  structure(
    list(
      segments       = segments,
      raw_segments   = raw_segments,
      method         = method,
      coverage       = coverage,
      tumor_fraction = tumor_fraction,
      ploidy         = ploidy,
      scores         = scores,
      metadata       = metadata,
      plots          = NULL
    ),
    class = "CNAppR_segments"
  )
}

#' Print method for CNAppR_segments
#' @param x A \code{CNAppR_segments} object.
#' @param ... Ignored.
#' @export
print.CNAppR_segments <- function(x, ...) {
  cat("CNAppR_segments\n")
  if (!is.null(x$metadata$sample_id))
    cat("  Sample  :", x$metadata$sample_id, "\n")
  cat("  Method  :", x$method, "\n")
  if (!is.na(x$coverage))
    cat("  Coverage:", round(x$coverage, 2), "x\n")
  if (!is.na(x$tumor_fraction))
    cat("  Tumor fraction:", round(x$tumor_fraction, 4), "\n")
  if (!is.na(x$ploidy))
    cat("  Ploidy  :", round(x$ploidy, 4), "\n")
  if (is.data.frame(x$segments))
    cat("  Segments:", nrow(x$segments),
        if (is.data.frame(x$raw_segments))
          paste0("(", nrow(x$raw_segments), " before re-segmentation)")
        else "", "\n")
  if (!is.null(x$plots))
    cat("  Plots   :", paste(names(x$plots), collapse = ", "), "\n")
  invisible(x)
}

#' Coerce CNAppR_segments to data.frame
#'
#' Returns the segment table, making CNAppR_segments directly usable with all
#' existing downstream functions (calculate_cna_scores, plot_genome_wide_cna, etc.).
#'
#' @param x A CNAppR_segments object.
#' @param ... Ignored.
#' @export
as.data.frame.CNAppR_segments <- function(x, ...) x$segments

#' Estimate mean sequencing coverage from read_bam_qc output
#'
#' When \code{read_length} is \code{NULL} and \code{qc_data} carries the
#' \code{"read_stats"} attribute written by \code{read_bam_qc()}, coverage is
#' computed from the real aligned nucleotides (correct for long reads).
#' Otherwise it is mean reads per bin x \code{read_length} / bin width.
#' @param qc_data Data frame from read_bam_qc().
#' @param read_length Integer read length in bp, or NULL (default) to use the
#'   real read lengths measured in the BAM (falls back to 150 bp).
#' @return Numeric estimated mean coverage (x-fold).
#' @keywords internal
.estimate_coverage <- function(qc_data, read_length = NULL) {
  rs <- attr(qc_data, "read_stats")
  if (is.null(read_length) && !is.null(rs) && isTRUE(rs$bases_in_bins > 0))
    return(rs$nucleotides / rs$bases_in_bins)
  if (is.null(read_length)) read_length <- 150L
  valid <- !is.na(qc_data$reads) & qc_data$reads > 0
  if (!any(valid)) return(0)
  bin_size <- stats::median(
    qc_data$loc.end[valid] - qc_data$loc.start[valid],
    na.rm = TRUE
  )
  if (is.na(bin_size) || bin_size <= 0) return(0)
  mean(qc_data$reads[valid]) * as.integer(read_length) / bin_size
}


# --- internal helpers --------------------------------------------------------

.check_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Required package not installed: ", pkg,
         "\nInstall with: BiocManager::install('", pkg, "')")
}

# Returns the path of the BAM index, accepting both naming conventions:
# sample.bam.bai (samtools default) and sample.bai (Picard / GATK).
.find_bai <- function(bam_path) {
  cands <- unique(c(paste0(bam_path, ".bai"),
                    sub("\\.bam$", ".bai", bam_path, ignore.case = TRUE)))
  cands <- cands[cands != bam_path]
  hit   <- cands[file.exists(cands)]
  if (length(hit) == 0L) NULL else hit[1L]
}

# Checks that the BAM and its index exist. With create_index = TRUE a missing
# index is built with Rsamtools::indexBam() (same result as samtools index).
.check_bam <- function(bam_path, create_index = FALSE) {
  if (!file.exists(bam_path))
    stop("BAM file not found: ", bam_path, call. = FALSE)
  bai <- .find_bai(bam_path)
  if (is.null(bai)) {
    if (isTRUE(create_index)) {
      .check_pkg("Rsamtools")
      message("  No index found for ", basename(bam_path),
              ": creating it with Rsamtools::indexBam()...")
      bai <- Rsamtools::indexBam(bam_path)
    } else {
      stop("BAM index not found for ", basename(bam_path), ".\n",
           "Looked for: ", basename(bam_path), ".bai and ",
           sub("\\.bam$", ".bai", basename(bam_path), ignore.case = TRUE),
           " in the same folder.\n",
           "Create it with:  samtools index ", basename(bam_path), "\n",
           "or in R:         Rsamtools::indexBam(\"", basename(bam_path), "\")\n",
           "or call the function with create_index = TRUE.", call. = FALSE)
    }
  }
  invisible(unname(bai))
}

# Validates that a paired normal BAM is compatible with the tumor BAM:
# same chromosome names and lengths (same reference genome).
.check_bam_compatibility <- function(tumor_bam, normal_bam,
                                     create_index = FALSE) {
  .check_bam(normal_bam, create_index = create_index)
  t_hdr <- Rsamtools::scanBamHeader(tumor_bam)[[1]]$targets
  n_hdr <- Rsamtools::scanBamHeader(normal_bam)[[1]]$targets
  common <- intersect(names(t_hdr), names(n_hdr))
  if (length(common) == 0L)
    stop("Tumor and normal BAM share no chromosome names.\n",
         "Tumor:  ", paste(head(names(t_hdr), 4), collapse = ", "), "\n",
         "Normal: ", paste(head(names(n_hdr), 4), collapse = ", "))
  mismatched <- common[t_hdr[common] != n_hdr[common]]
  if (length(mismatched) > 0L)
    stop("Tumor and normal BAM have different lengths for: ",
         paste(head(mismatched, 4), collapse = ", "),
         ".\nEnsure both were aligned to the same reference genome.")
  invisible(TRUE)
}

# Resolves a capture_kit name to a BED file path bundled in inst/extdata/.
# Supported kits: "standard", "agilent_v7", "agilent_v6",
#   "illumina_truseq", "twist_exome", "idt_xgen".
# Falls back to the standard exome BED with a warning if the kit BED is
# not bundled (e.g. because only the standard BED was shipped with the
# package - kit-specific BEDs must be generated separately).
.kit_to_bed <- function(capture_kit, genome_build) {
  kit_map <- c(
    standard        = "standard_exome",
    agilent_v7      = "agilent_sureselect_v7",
    agilent_v6      = "agilent_sureselect_v6",
    illumina_truseq = "illumina_truseq",
    twist_exome     = "twist_exome",
    idt_xgen        = "idt_xgen"
  )
  base <- kit_map[capture_kit]
  if (is.na(base))
    stop("Unknown capture_kit '", capture_kit, "'.\n",
         "Supported values: ", paste(names(kit_map), collapse = ", "))

  fname <- sprintf("%s_%s.bed", base, genome_build)
  fpath <- system.file("extdata", fname, package = "CNAppR")
  if (nzchar(fpath) && file.exists(fpath)) return(fpath)

  # Kit-specific BED not found - try the standard fallback
  if (capture_kit != "standard") {
    warning("BED for capture_kit='", capture_kit, "' (", fname, ") not found ",
            "in inst/extdata/. Falling back to standard exome BED.")
    fallback <- system.file("extdata",
                            sprintf("standard_exome_%s.bed", genome_build),
                            package = "CNAppR")
    if (nzchar(fallback) && file.exists(fallback)) return(fallback)
  }
  stop("No BED file found for capture_kit='", capture_kit,
       "' or the standard exome fallback (genome_build='", genome_build, "').\n",
       "Generate it with inst/scripts/generate_standard_exome_bed.R.")
}

# Loads a WES capture kit BED file and converts it to GRanges
# with chromosome names matching the BAM header.
.load_targets_bed <- function(targets_bed, chr_lens) {
  if (!file.exists(targets_bed))
    stop("Targets BED file not found: ", targets_bed)

  bed_raw <- readLines(targets_bed)
  bed_raw <- bed_raw[!grepl("^(#|track|browser)", bed_raw)]
  bed <- read.table(text = paste(bed_raw, collapse = "\n"), header = FALSE,
                    sep = "\t", stringsAsFactors = FALSE, fill = TRUE)[, 1:3]
  colnames(bed) <- c("chr", "start", "end")
  bed$start <- suppressWarnings(as.integer(bed$start))
  bed$end   <- suppressWarnings(as.integer(bed$end))
  bed <- bed[!is.na(bed$start) & !is.na(bed$end) & bed$end > bed$start, ]
  if (nrow(bed) == 0)
    stop("BED file contains no valid regions: ", targets_bed)

  bam_chrs   <- names(chr_lens)
  has_prefix <- any(grepl("^chr", bam_chrs))
  bed$chr <- if (has_prefix) {
    ifelse(grepl("^chr", bed$chr), bed$chr, paste0("chr", bed$chr))
  } else {
    gsub("^chr", "", bed$chr)
  }

  bed <- bed[bed$chr %in% bam_chrs, ]
  if (nrow(bed) == 0)
    stop("No BED targets match the BAM chromosomes.\n",
         "BAM chromosomes: ", paste(head(bam_chrs, 5), collapse = ", "), "...")

  # BED is 0-based half-open -> GRanges is 1-based closed
  GenomicRanges::GRanges(
    seqnames = bed$chr,
    ranges   = IRanges::IRanges(start = bed$start + 1L, end = bed$end)
  )
}

# Loads the pre-computed bin annotation table (GC + mappability)
# and joins it with the BAM bins by chromosomal position.
.load_bin_annotations <- function(bins, genome_build, bin_size) {
  bin_kb  <- round(bin_size / 1000)
  fname   <- sprintf("bins_%s_%dkb.rds", genome_build, bin_kb)
  fpath   <- system.file("extdata", fname, package = "CNAppR")

  if (!nzchar(fpath) || !file.exists(fpath)) {
    warning("Annotation table not found: ", fname,
            "\nGC correction will use reads directly (no pre-computed GC/mappability).",
            "\nAvailable bin sizes: 500kb, 1000kb, 2000kb, 10000kb",
            "\nAvailable genomes: hg19, hg38",
            "\nGenerate the table with inst/scripts/generate_bin_annotations.R")
    n <- length(bins)
    return(list(gc = rep(NA_real_, n), mappability = rep(NA_real_, n)))
  }

  ann <- readRDS(fpath)

  # Join key: chr + loc.start. The chromosome is compared without the "chr"
  # prefix, so BAMs aligned to Ensembl/NCBI references ("1", "2", ...) match
  # the UCSC-style table ("chr1", ...). Before 1.6.0 such BAMs got no GC or
  # mappability values at all and GC correction was silently skipped.
  bam_key <- paste(sub("^chr", "", as.character(GenomicRanges::seqnames(bins))),
                   GenomicRanges::start(bins))
  ann_key <- paste(sub("^chr", "", as.character(ann$chr)), ann$loc.start)
  m <- match(bam_key, ann_key)

  n_match <- sum(!is.na(m))
  if (n_match == 0L)
    warning("No bin of the BAM matched the GC/mappability table ", fname,
            " (check genome_build and chromosome names); GC correction ",
            "will be skipped.", call. = FALSE)

  list(gc = ann$gc[m], mappability = ann$mappability[m])
}

# HMMcopy-style LOESS GC correction: outlier filtering + reads ~ GC regression.
# span: LOESS bandwidth - 0.03 (HMMcopy default) for Illumina short reads;
#   use 0.75 for Nanopore to avoid overfitting noisier coverage profiles.
.correct_gc_loess <- function(reads, gc, span = 0.03) {
  # Step 1: base filter matching HMMcopy (valid GC and bin with reads)
  base_valid <- !is.na(gc) & gc > 0.2 & gc < 0.8 & reads > 0
  if (sum(base_valid) < 10) {
    warning("Too few valid bins for GC correction, skipping.")
    return(reads)
  }

  # Step 2: remove read outliers by IQR (matching HMMcopy, threshold 2.5)
  r      <- reads[base_valid]
  iqr    <- stats::IQR(r)
  q      <- stats::quantile(r, c(0.25, 0.75))
  in_iqr <- r >= (q[1] - 2.5 * iqr) & r <= (q[2] + 2.5 * iqr)

  fit_valid <- base_valid
  fit_valid[base_valid] <- in_iqr

  if (sum(fit_valid) < 10) {
    warning("Too few bins after outlier filtering, skipping GC correction.")
    return(reads)
  }

  # Step 3: LOESS fitted on clean data; span is caller-controlled
  gc_fit    <- gc[fit_valid]
  reads_fit <- reads[fit_valid]
  fit       <- stats::loess(reads_fit ~ gc_fit, span = span)
  predicted <- stats::predict(fit, newdata = data.frame(gc_fit = gc), se = FALSE)

  median_pred <- stats::median(predicted[fit_valid], na.rm = TRUE)

  corrected   <- reads / predicted * median_pred

  # Bins without a valid prediction retain their original value
  bad <- is.na(corrected) | !is.finite(corrected) | corrected < 0
  corrected[bad] <- reads[bad]
  return(corrected)
}

# WES-specific: GC normalization in log2 space (CNVkit flat-reference style).
# Fits LOESS on log2(reads) ~ GC using ONLY the bins indicated by use_for_fit
# (target bins), then predicts for ALL bins.  This avoids the two-population
# problem when target (~100x) and antitarget (~0.1x) bins have very different
# depths: the LOESS learns the GC-depth curve from the reliable target bins and
# applies it to antitarget bins as well.
# Returns NULL if there are not enough fit bins (caller falls back to median).
.wes_loess_log2 <- function(reads, gc, span = 0.3, use_for_fit = NULL) {
  log2_reads <- log2(reads)
  log2_reads[!is.finite(log2_reads)] <- NA_real_

  # Bins eligible for fitting: valid GC, positive reads, within GC range
  eligible <- !is.na(reads) & reads > 0 & !is.na(gc) & gc > 0.2 & gc < 0.8

  # Restrict fitting to the subset indicated by use_for_fit (e.g. target bins)
  fit_eligible <- if (!is.null(use_for_fit)) eligible & use_for_fit else eligible

  if (sum(fit_eligible) < 30L) {
    warning("Too few valid WES bins for GC-LOESS (need >= 30); ",
            "falling back to median normalization.")
    return(NULL)
  }

  # IQR outlier filter on the fit-eligible subset
  r        <- log2_reads[fit_eligible]
  iqr      <- stats::IQR(r)
  q        <- stats::quantile(r, c(0.25, 0.75))
  fit_mask <- fit_eligible
  fit_mask[fit_eligible] <- r >= (q[1] - 2.5 * iqr) & r <= (q[2] + 2.5 * iqr)

  if (sum(fit_mask) < 30L) {
    warning("Too few WES bins after IQR filter; falling back to median normalization.")
    return(NULL)
  }

  # Fit LOESS on target bins, predict for ALL bins
  fit <- stats::loess(log2_reads[fit_mask] ~ gc[fit_mask], span = span)
  predicted <- tryCatch(
    stats::predict(fit, newdata = data.frame(`gc[fit_mask]` = gc,
                                              check.names  = FALSE), se = FALSE),
    error = function(e) rep(NA_real_, length(gc))
  )

  # Residual = log2(observed / GC-expected) - diploid bins cluster around 0
  log2_ratio <- log2_reads - predicted
  log2_ratio[is.na(reads) | reads == 0L] <- NA_real_
  log2_ratio
}

# Splits large target bins into sub-bins of approximately bin_size bp,
# mirroring CNVkit's `target --split` command.
# Strategy: try valr::bed_makewindows() first (BED-standard, no edge-case
# arithmetic); fall back to the original loop implementation if valr is
# unavailable or raises an error.
.split_target_bins <- function(targets_gr, bin_size = 1000L) {
  bin_size <- as.integer(bin_size)

  # -- valr path --------------------------------------------------------------
  if (requireNamespace("valr", quietly = TRUE)) {
    result <- tryCatch({
      bed_df <- data.frame(
        chrom = as.character(GenomicRanges::seqnames(targets_gr)),
        start = GenomicRanges::start(targets_gr) - 1L,   # GRanges->0-based
        end   = GenomicRanges::end(targets_gr),
        stringsAsFactors = FALSE
      )
      split_df <- valr::bed_makewindows(bed_df, win_size = bin_size)
      .valr_to_granges(split_df)
    }, error = function(e) {
      warning("valr::bed_makewindows failed in .split_target_bins (",
              conditionMessage(e), "); using loop fallback.")
      NULL
    })
    if (!is.null(result)) return(result)
  }

  # -- original loop fallback -------------------------------------------------
  starts   <- GenomicRanges::start(targets_gr)
  ends     <- GenomicRanges::end(targets_gr)
  chrs     <- as.character(GenomicRanges::seqnames(targets_gr))
  widths   <- ends - starts + 1L
  n_bins   <- pmax(1L, as.integer(round(widths / bin_size)))

  total   <- sum(n_bins)
  out_chr <- character(total)
  out_s   <- integer(total)
  out_e   <- integer(total)

  pos <- 1L
  for (i in seq_along(targets_gr)) {
    n <- n_bins[i]
    if (n == 1L) {
      out_chr[pos] <- chrs[i]
      out_s[pos]   <- starts[i]
      out_e[pos]   <- ends[i]
      pos <- pos + 1L
    } else {
      bp <- as.integer(round(seq(starts[i], ends[i] + 1L, length.out = n + 1L)))
      for (j in seq_len(n)) {
        out_chr[pos] <- chrs[i]
        out_s[pos]   <- bp[j]
        out_e[pos]   <- max(bp[j + 1L] - 1L, bp[j])   # guard against out_e < out_s
        pos <- pos + 1L
      }
    }
  }

  GenomicRanges::GRanges(
    seqnames = out_chr,
    ranges   = IRanges::IRanges(start = out_s, end = out_e)
  )
}

# Computes antitarget bins for WES: genomic gaps between captured exons,
# split into fixed-size windows.  Mirrors the CNVkit antitarget strategy.
# min_size  - minimum gap width to keep as antitarget (default 10 kb)
# bin_size  - split large gaps into bins of this size (default 100 kb)
#
# Strategy: try valr (bed_complement + bed_makewindows) first; fall back to
# the original nested-loop implementation if valr is unavailable or errors.
.compute_antitarget_bins <- function(targets_gr, chr_lens,
                                      min_size = 10000L,
                                      bin_size  = 100000L) {
  min_size <- as.integer(min_size)
  bin_size <- as.integer(bin_size)

  # -- valr path --------------------------------------------------------------
  if (requireNamespace("valr", quietly = TRUE)) {
    result <- tryCatch({
      genome_df <- data.frame(
        chrom = names(chr_lens),
        size  = as.integer(chr_lens),
        stringsAsFactors = FALSE
      )
      bed_df <- data.frame(
        chrom = as.character(GenomicRanges::seqnames(targets_gr)),
        start = GenomicRanges::start(targets_gr) - 1L,   # GRanges->0-based
        end   = GenomicRanges::end(targets_gr),
        stringsAsFactors = FALSE
      )
      merged  <- valr::bed_merge(bed_df)
      gaps    <- valr::bed_complement(merged, genome_df)
      gaps    <- gaps[gaps$end - gaps$start >= min_size, , drop = FALSE]
      if (nrow(gaps) == 0L) return(NULL)
      anti_df <- valr::bed_makewindows(gaps, win_size = bin_size)
      anti_df <- anti_df[anti_df$end - anti_df$start >= min_size, , drop = FALSE]
      if (nrow(anti_df) == 0L) return(NULL)
      .valr_to_granges(anti_df)
    }, error = function(e) {
      warning("valr failed in .compute_antitarget_bins (",
              conditionMessage(e), "); using loop fallback.")
      structure(list(), class = "valr_error_sentinel")
    })
    # Return GRanges or NULL (no antitargets); only fall through on valr error
    if (!inherits(result, "valr_error_sentinel")) return(result)
  }

  # -- original nested-loop fallback -----------------------------------------
  targets_merged  <- GenomicRanges::reduce(targets_gr)
  antitarget_list <- list()

  for (ch in names(chr_lens)) {
    chr_len  <- as.integer(chr_lens[[ch]])
    chr_tgts <- targets_merged[
      as.character(GenomicRanges::seqnames(targets_merged)) == ch
    ]

    t_starts <- sort(GenomicRanges::start(chr_tgts))
    t_ends   <- sort(GenomicRanges::end(chr_tgts))

    if (length(t_starts) == 0L) {
      gap_s <- 1L
      gap_e <- chr_len
    } else {
      gap_s <- c(1L,            t_ends   + 1L)
      gap_e <- c(t_starts - 1L, chr_len)
    }

    gap_len <- gap_e - gap_s + 1L
    keep    <- gap_len >= min_size & gap_s <= gap_e & gap_s >= 1L
    gap_s   <- gap_s[keep]
    gap_e   <- gap_e[keep]

    if (length(gap_s) == 0L) next

    bins_s <- bins_e <- integer(0)
    for (j in seq_along(gap_s)) {
      s      <- gap_s[j]
      e      <- gap_e[j]
      starts <- seq(s, e, by = bin_size)
      ends   <- pmin(starts + bin_size - 1L, e)
      ok     <- (ends - starts + 1L) >= min_size
      bins_s <- c(bins_s, starts[ok])
      bins_e <- c(bins_e, ends[ok])
    }

    if (length(bins_s) == 0L) next

    antitarget_list[[ch]] <- GenomicRanges::GRanges(
      seqnames = ch,
      ranges   = IRanges::IRanges(start = bins_s, end = bins_e)
    )
  }

  if (length(antitarget_list) == 0L) return(NULL)
  do.call(c, unname(antitarget_list))
}

# Computes GC content per bin directly from BSgenome (WES mode).
# BSgenome packages always use UCSC chr-prefixed names; the function
# temporarily normalises seqnames for the lookup regardless of BAM naming.
.compute_wes_gc <- function(targets_gr, genome_build) {
  bsgenome_pkg <- switch(genome_build,
    hg19 = "BSgenome.Hsapiens.UCSC.hg19",
    hg38 = "BSgenome.Hsapiens.UCSC.hg38",
    stop("genome_build must be 'hg19' or 'hg38' for WES GC correction.")
  )
  for (pkg in c(bsgenome_pkg, "Biostrings")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("WES GC correction requires ", pkg, ".\n",
           "Install with: BiocManager::install('", pkg, "')")
  }

  bsg <- getExportedValue(bsgenome_pkg, bsgenome_pkg)

  # BSgenome uses chr prefix; rename seqlevels if BAM-normalised GRanges lacks it
  lookup_gr  <- targets_gr
  cur_levels <- GenomeInfoDb::seqlevels(lookup_gr)
  if (!all(grepl("^chr", cur_levels))) {
    new_levels <- ifelse(grepl("^chr", cur_levels),
                         cur_levels, paste0("chr", cur_levels))
    lookup_gr <- GenomeInfoDb::renameSeqlevels(
      lookup_gr, stats::setNames(new_levels, cur_levels)
    )
  }

  # Restrict to chromosomes present in the BSgenome object
  bsg_chrs <- as.character(GenomeInfoDb::seqnames(bsg))
  valid    <- as.character(GenomicRanges::seqnames(lookup_gr)) %in% bsg_chrs
  gc_out   <- rep(NA_real_, length(lookup_gr))

  if (sum(valid) > 0) {
    seqs <- BSgenome::getSeq(bsg, lookup_gr[valid])
    gc_out[valid] <- as.numeric(
      Biostrings::letterFrequency(seqs, "GC", as.prob = TRUE)[, 1]
    )
  }
  gc_out
}

# Normalizes chromosome names to UCSC style "chrN" (with chr prefix)
.norm_chr_to_ucsc <- function(x) {
  x <- as.character(x)
  x[x == "23"] <- "X"
  x[x == "24"] <- "Y"
  ifelse(grepl("^chr", x), x, paste0("chr", x))
}

# Normalizes chromosome names to integer (no prefix; X->23, Y->24)
.norm_chr_to_int <- function(x) {
  x <- gsub("^chr", "", as.character(x))
  x[x == "X"] <- "23"
  x[x == "Y"] <- "24"
  suppressWarnings(as.integer(x))
}

# Converts a valr-style BED data.frame (chrom, start, end; 0-based half-open)
# to a GRanges object (1-based closed) required by Rsamtools::countBam().
# Extra columns (e.g. .win_id from bed_makewindows) are silently ignored.
.valr_to_granges <- function(bed_df) {
  GenomicRanges::GRanges(
    seqnames = bed_df[["chrom"]],
    ranges   = IRanges::IRanges(start = bed_df[["start"]] + 1L,
                                end   = bed_df[["end"]])
  )
}


# --- read_bam_qc -------------------------------------------------------------

#' Per-bin read counting from a BAM file
#'
#' Divides the genome into fixed-size bins, counts reads per bin using
#' Rsamtools, and computes the median-normalised log2 ratio.
#' This is the required input for run_cbs_segmentation().
#'
#' @param bam_path Character path to the BAM file (must be indexed, .bai).
#' @param bin_size Integer bin size in bp. Default NULL = auto: 500,000 bp
#'   for Illumina, 1,000,000 bp for Nanopore low-pass WGS. Ignored in WES
#'   mode when a targets BED is provided.
#' @param genome_build Character "hg19" or "hg38" (default "hg19"). Used
#'   only as metadata; chromosome sizes are read from the BAM header.
#' @param min_mapq Integer minimum mapping quality to include (default 20).
#' @param gc_correction Logical, apply GC content correction (default FALSE).
#'   WGS: HMMcopy-style LOESS on raw reads using pre-computed tables.
#'   WES: CNVkit flat-reference style LOESS in log2 space via BSgenome.
#'   Recommended for all experiment types.
#' @param sequencing_type Character "illumina" or "nanopore". Controls
#'   CBS smooth.region, default bin_size and GC LOESS span (and the
#'   mappability filter when the annotation table has mappability values;
#'   the bundled tables contain GC only). Does NOT determine WGS vs WES.
#' @param experiment_type Character "wes" or "wgs" (default "wgs").
#'   "wes": bins from targets_bed; zero-read bins become NA.
#'   "wgs": fixed genome-wide bins; zero-read bins keep large negative log2
#'   (needed to detect deep deletions).
#' @param min_mappability Numeric minimum mappability threshold for filtering
#'   Illumina WGS bins (default 0.9). Ignored for Nanopore.
#' @param gc_loess_span Numeric LOESS bandwidth for WGS GC correction.
#'   Default NULL = auto: 0.03 for Illumina (HMMcopy default, tight fit);
#'   0.75 for Nanopore (smoother fit, less prone to overfitting noisy
#'   low-pass coverage). Override with any value in (0, 1].
#' @param normal_bam Character path to a matched normal BAM file (optional).
#'   When provided, read counts are depth-normalised and the log2 ratio is
#'   computed as log2(tumour/normal), removing systematic capture bias without
#'   needing BSgenome or a Panel of Normals. gc_correction and pon are ignored
#'   when normal_bam is supplied. The normal BAM must have a .bai index and
#'   must have been aligned to the same reference genome as the tumour BAM.
#'   Default NULL (no paired normal).
#' @param capture_kit Character name of the capture kit used for WES.
#'   When provided, automatically selects the corresponding BED file bundled
#'   in inst/extdata/ for the specified genome_build. Supported values:
#'   "standard" (default), "agilent_v7", "agilent_v6", "illumina_truseq",
#'   "twist_exome", "idt_xgen". If the kit-specific BED is not bundled,
#'   falls back to the standard exome BED with a warning. Ignored when
#'   targets_bed is explicitly provided. Default NULL.
#' @param targets_bed Character path to a BED file with capture kit regions.
#'   Only used when experiment_type = "wes". When NULL and capture_kit is also
#'   NULL, the standard exome BED bundled in the package is used automatically.
#'   Takes precedence over capture_kit when both are provided. Default NULL.
#' @param min_reads Integer minimum number of reads for a bin to be considered
#'   valid. Applied only to target bins in WES mode; antitarget bins are
#'   filtered by the LOESS IQR step instead (default 0, no filtering).
#' @param use_antitarget Logical, only used when experiment_type = "wes".
#'   If TRUE, computes off-target bins (complement of the capture kit regions)
#'   and includes them in read counting and GC-LOESS normalisation, mirroring
#'   CNVkit's antitarget strategy.  Improves detection in gene-poor regions.
#'   Requires gc_correction = TRUE (BSgenome).  Default FALSE.
#' @param antitarget_bin_size Integer bin size for antitarget regions in bp
#'   (default 100000 = 100 kb).  Large gaps are split into bins of this size.
#' @param split_targets Logical or NULL. Only used when experiment_type = "wes".
#'   If TRUE, splits each capture region into sub-bins of approximately
#'   target_bin_size bp, mirroring CNVkit's \code{target --split} command.
#'   This increases resolution within large exons and gives the GC-LOESS fit
#'   more data points, improving GC correction accuracy.
#'   NULL (default) means automatic: TRUE for WES, FALSE for WGS.
#' @param target_bin_size Integer target sub-bin size in bp when
#'   split_targets = TRUE (default 1000 bp).  Exons smaller than this value
#'   are kept as single bins. The original CNVkit default (267 bp) creates
#'   exon-level bins and causes CBS over-segmentation (~2500 segments) in WES;
#'   1000 bp gives a more balanced segmentation comparable to CNVkit's output.
#' @param pon Optional Panel of Normals object produced by build_pon(). When
#'   provided, the per-bin PoN median log2 is subtracted from the tumour log2
#'   ratios after GC correction, removing systematic protocol-specific
#'   artefacts that are consistent across samples.  Must have been built with
#'   the same genome_build, experiment_type, targets_bed, and gc_correction
#'   settings.  Default NULL (no PoN normalization).
#' @param create_index Logical. The BAM must be coordinate-sorted and indexed.
#'   The index may be named \code{sample.bam.bai} (samtools) or
#'   \code{sample.bai} (Picard / GATK) and must sit next to the BAM. If no
#'   index is found and \code{create_index = TRUE}, it is created with
#'   \code{Rsamtools::indexBam()}; with \code{FALSE} (default) the function
#'   stops and prints the command to create it.
#'
#' @return Data frame with columns: chr, loc.start, loc.end, reads, log2_ratio,
#'   bin_type.  If gc_correction = TRUE also includes gc.
#'   If pon is provided, log2_ratio reflects PoN-normalised values.
#'   The attribute \code{"read_stats"} stores the number of reads counted, the
#'   aligned nucleotides and the mean read length, used to estimate coverage.
#'
#' @details
#' Requires: Rsamtools, GenomicRanges (BiocManager::install(...))
#'
#' **WES vs WGS mode**
#' Use experiment_type = "wes" for exome/targeted data and "wgs" for
#' whole-genome. sequencing_type only affects the default bin size, the GC
#' LOESS span and CBS smoothing - you can have Illumina WGS or Nanopore WES independently.
#'
#' **Automatic standard exome BED**
#' When experiment_type = "wes" and targets_bed = NULL, the function
#' automatically uses the standard exome BED bundled in the package
#' (inst/extdata/standard_exome_hg19.bed or standard_exome_hg38.bed).
#' Generate it once with: source("inst/scripts/generate_standard_exome_bed.R")
#'
#' **GC correction - WGS vs WES**
#' For WGS, GC correction follows the HMMcopy approach: IQR-based outlier
#' filtering + LOESS regression (span = 0.03) on raw read counts, then
#' median normalisation. Pre-computed GC tables are used (500kb, 1Mb,
#' 2Mb, 10Mb; hg19/hg38); they contain no mappability values.
#'
#' For WES with gc_correction = TRUE, a different (CNVkit flat-reference style)
#' approach is used: LOESS is fitted on log2(reads) ~ GC in log2 space
#' (span = 0.3). The residuals are the GC-corrected log2 ratios with a diploid
#' baseline of 0, making them directly comparable to CNVkit output and
#' robust to tumour-wide ploidy shifts that would bias median normalisation.
#'
#' @examples
#' \dontrun{
#'   # Nanopore low-pass WGS
#'   qc <- read_bam_qc("sample.bam", bin_size = 1e6,
#'                      sequencing_type = "nanopore", experiment_type = "wgs")
#'
#'   # Illumina WGS (NOT exome)
#'   qc <- read_bam_qc("illumina_wgs.bam", bin_size = 5e5,
#'                      sequencing_type = "illumina", experiment_type = "wgs")
#'
#'   # Illumina WES - standard exome BED used automatically
#'   qc <- read_bam_qc("sample_wes.bam",
#'                      sequencing_type = "illumina", experiment_type = "wes",
#'                      min_reads = 10L)
#'
#'   # Illumina WES - override with your own capture kit BED
#'   qc <- read_bam_qc("sample_wes.bam", targets_bed = "capture_kit.bed",
#'                      sequencing_type = "illumina", experiment_type = "wes",
#'                      min_reads = 10L)
#' }
#'
#' @export
read_bam_qc <- function(bam_path, bin_size = NULL, genome_build = "hg19",
                         min_mapq = 20L, gc_correction = FALSE,
                         sequencing_type = c("illumina", "nanopore"),
                         experiment_type  = NULL,
                         min_mappability = 0.9,
                         targets_bed = NULL,
                         capture_kit = NULL,
                         normal_bam = NULL,
                         min_reads = 0L,
                         use_antitarget = FALSE,
                         antitarget_bin_size = 100000L,
                         split_targets = NULL,
                         target_bin_size = 1000L,
                         gc_loess_span = NULL,
                         pon = NULL,
                         create_index = FALSE) {
  sequencing_type <- match.arg(sequencing_type)

  # Auto-detect experiment_type when not provided: presence of a BED or kit -> WES
  if (is.null(experiment_type)) {
    experiment_type <- if (!is.null(targets_bed) || !is.null(capture_kit)) "wes" else "wgs"
    message("  experiment_type auto-detected: '", experiment_type, "'.",
            if (experiment_type == "wgs") " Provide targets_bed or capture_kit for WES." else "")
  }
  experiment_type <- match.arg(experiment_type, c("wgs", "wes"))

  # Auto bin size: 500 kb for Illumina WGS/WES, 1 Mb for Nanopore low-pass WGS
  if (is.null(bin_size))
    bin_size <- if (sequencing_type == "nanopore") 1000000L else 500000L
  bin_size <- as.integer(bin_size)

  # Auto GC LOESS span: tight (0.03, HMMcopy) for Illumina short reads;
  # smoother (0.75) for Nanopore to avoid overfitting noisy coverage profiles.
  if (is.null(gc_loess_span))
    gc_loess_span <- if (sequencing_type == "nanopore") 0.75 else 0.03

  # split_targets = NULL -> auto: TRUE for WES (best default), FALSE for WGS
  if (is.null(split_targets))
    split_targets <- (experiment_type == "wes")

  # Resolve capture_kit -> targets_bed (only when targets_bed not explicitly given)
  if (!is.null(capture_kit) && is.null(targets_bed) && experiment_type == "wes")
    targets_bed <- .kit_to_bed(capture_kit, genome_build)

  # Normal BAM: gc_correction and pon are superseded by the paired ratio
  if (!is.null(normal_bam)) {
    if (gc_correction)
      message("  normal_bam provided: gc_correction will be skipped ",
              "(GC bias is cancelled by the tumour/normal ratio).")
    if (!is.null(pon))
      message("  normal_bam provided: pon will be ignored ",
              "(paired normal replaces the Panel of Normals).")
    pon <- NULL
  }

  # Auto-use standard exome BED in WES mode when no BED is provided.
  # Works regardless of sequencing_type (handles Illumina WES and any other).
  if (experiment_type == "wes" && is.null(targets_bed)) {
    std_bed <- system.file("extdata",
                            sprintf("standard_exome_%s.bed", genome_build),
                            package = "CNAppR")
    if (nzchar(std_bed) && file.exists(std_bed)) {
      targets_bed <- std_bed
      message("  Using standard exome BED (", genome_build,
              "). Override with the targets_bed parameter.")
    } else {
      warning("Standard exome BED not found for ", genome_build, ".\n",
              "Run inst/scripts/generate_standard_exome_bed.R once ",
              "to generate it.")
    }
  }

  .check_bam(bam_path, create_index = create_index)
  .check_pkg("Rsamtools")
  .check_pkg("GenomicRanges")

  # Chromosome sizes from the BAM header (no BSgenome dependency)
  header   <- Rsamtools::scanBamHeader(bam_path)[[1]]
  chr_lens <- header$targets   # named integer: chr_name -> length

  # Keep only standard chromosomes (1-22, X, Y), with or without "chr" prefix
  keep     <- grepl("^(chr)?([0-9]{1,2}|X|Y)$", names(chr_lens))
  chr_lens <- chr_lens[keep]
  if (length(chr_lens) == 0)
    stop("No standard chromosomes found in the BAM header.")

  # Create bins: from targets BED (WES) or fixed genome-wide windows (WGS)
  if (!is.null(targets_bed)) {
    message("  WES mode: loading targets from BED...")
    original_targets <- .load_targets_bed(targets_bed, chr_lens)

    if (split_targets && experiment_type == "wes") {
      message("  Splitting target bins (~", target_bin_size, " bp each, ",
              "CNVkit style)...")
      bins <- .split_target_bins(original_targets,
                                  bin_size = as.integer(target_bin_size))
      message("  ", length(original_targets), " exons -> ",
              length(bins), " bins after split")
    } else {
      bins <- original_targets
    }
  } else {
    original_targets <- NULL
    # WGS tiling: try valr::bed_makewindows() first; fall back to tileGenome.
    if (requireNamespace("valr", quietly = TRUE)) {
      bins <- tryCatch({
        genome_df <- data.frame(
          chrom = names(chr_lens),
          size  = as.integer(chr_lens),
          stringsAsFactors = FALSE
        )
        .valr_to_granges(
          valr::bed_makewindows(genome_df, win_size = as.integer(bin_size))
        )
      }, error = function(e) {
        warning("valr::bed_makewindows failed for WGS tiling (",
                conditionMessage(e), "); using tileGenome fallback.")
        GenomicRanges::tileGenome(
          seqlengths             = chr_lens,
          tilewidth              = as.integer(bin_size),
          cut.last.tile.in.chrom = TRUE
        )
      })
    } else {
      bins <- GenomicRanges::tileGenome(
        seqlengths             = chr_lens,
        tilewidth              = as.integer(bin_size),
        cut.last.tile.in.chrom = TRUE
      )
    }
  }

  # WES antitarget bins: genomic gaps between captured exons.
  # Computed from the ORIGINAL (pre-split) exon regions so that the
  # complement is correct regardless of whether split_targets is TRUE.
  n_target <- length(bins)
  bin_type <- rep(if (experiment_type == "wes") "target" else "wgs", n_target)

  if (experiment_type == "wes" && use_antitarget) {
    if (!gc_correction && is.null(normal_bam))
      message("  use_antitarget without gc_correction or normal_bam: ",
              "antitarget bins will use median normalization (less accurate). ",
              "Consider gc_correction = TRUE or supplying a normal_bam.")
    anti_source <- if (!is.null(original_targets)) original_targets else bins
    message("  Computing antitarget bins (bin size: ",
            round(antitarget_bin_size / 1000), " kb, min gap: 10 kb)...")
    anti_gr <- .compute_antitarget_bins(anti_source, chr_lens,
                                         min_size = 10000L,
                                         bin_size  = as.integer(antitarget_bin_size))
    if (!is.null(anti_gr)) {
      message("  Antitarget bins: ", length(anti_gr),
              "  (target bins: ", n_target, ")")
      bins     <- c(bins, anti_gr)
      bin_type <- c(rep("target",     n_target),
                    rep("antitarget", length(anti_gr)))
    } else {
      message("  No antitarget regions found.")
    }
  }

  # Count reads per bin (only reads with MAPQ >= min_mapq)
  param  <- Rsamtools::ScanBamParam(
    which       = bins,
    mapqFilter  = as.integer(min_mapq)
  )
  counts <- Rsamtools::countBam(bam_path, param = param)

  reads <- counts$records
  # Real read statistics (used for coverage estimation): countBam reports the
  # number of aligned nucleotides, so the mean read length comes for free.
  read_stats <- list(
    reads            = sum(as.numeric(counts$records)),
    nucleotides      = sum(as.numeric(counts$nucleotides)),
    bases_in_bins    = sum(as.numeric(GenomicRanges::width(bins))),
    mean_read_length = if (sum(counts$records) > 0)
      sum(as.numeric(counts$nucleotides)) / sum(as.numeric(counts$records))
    else NA_real_
  )
  total <- sum(reads)
  if (total == 0)
    stop("No reads counted in '", basename(bam_path),
         "'. Check that the BAM is not empty and the index is valid.")

  gc          <- NULL
  mappability <- NULL
  log2_ratio  <- NULL   # set directly for WES + gc_correction or normal_bam path

  # -- Paired normal BAM: depth-normalised log2(tumour / normal) --------------
  if (!is.null(normal_bam)) {
    message("  Paired normal BAM: validating compatibility...")
    .check_bam_compatibility(bam_path, normal_bam,
                             create_index = create_index)

    message("  Counting reads in normal BAM...")
    normal_param  <- Rsamtools::ScanBamParam(which      = bins,
                                              mapqFilter = as.integer(min_mapq))
    normal_counts <- Rsamtools::countBam(normal_bam, param = normal_param)
    normal_reads  <- normal_counts$records

    if (sum(normal_reads) == 0L)
      stop("No reads counted in normal BAM '", basename(normal_bam), "'.")

    # Depth-normalised ratio: log2[(tumour+0.5)/med_t / (normal+0.5)/med_n]
    # pseudocount 0.5 avoids log(0) for zero-read bins while being negligible
    # at typical WES coverage depths (>30x).
    med_t <- stats::median(reads[reads > 0L], na.rm = TRUE)
    med_n <- stats::median(normal_reads[normal_reads > 0L], na.rm = TRUE)
    if (is.na(med_t) || med_t == 0)
      stop("Tumour BAM has zero median coverage - check the BAM or the BED.")
    if (is.na(med_n) || med_n == 0)
      stop("Normal BAM has zero median coverage - check the BAM or the BED.")

    tumor_norm  <- (reads         + 0.5) / med_t
    normal_norm <- (normal_reads  + 0.5) / med_n
    log2_ratio  <- log2(tumor_norm / normal_norm)

    # WES: zero-read tumour bins are uncaptured regions -> NA
    if (experiment_type == "wes")
      log2_ratio[is.na(reads) | reads == 0L] <- NA_real_

    message("  log2(tumour/normal) ratio computed from ",
            sum(!is.na(log2_ratio)), " bins.")
  }

  if (gc_correction && is.null(log2_ratio)) {
    if (experiment_type == "wes") {
      # WES: compute GC per exon from BSgenome, then normalise in log2 space
      # (CNVkit flat-reference style: residuals of log2(reads) ~ GC LOESS).
      # min_reads filter is applied before the fit so low-coverage bins don't
      # bias the regression.
      message("  Computing GC content per exon from BSgenome (", genome_build, ")...")
      gc          <- .compute_wes_gc(bins, genome_build)
      mappability <- NULL

      reads_filtered <- reads
      if (min_reads > 0L) {
        # Apply min_reads only to target bins; antitarget bins have inherently
        # lower coverage and are cleaned by the LOESS IQR filter instead.
        target_idx <- bin_type == "target"
        reads_filtered[target_idx & !is.na(reads_filtered) &
                         reads_filtered < min_reads] <- NA_real_
      }

      message("  Applying GC-LOESS in log2 space (WES flat-reference normalization)...")
      log2_ratio <- .wes_loess_log2(reads_filtered, gc,
                                     use_for_fit = (bin_type == "target"))

      if (!is.null(log2_ratio)) {
        reads <- reads_filtered   # store filtered counts in output
      } else {
        message("  GC-LOESS fallback: using median normalization.")
        reads <- reads_filtered
      }
    } else {
      message("  Loading bin annotations (GC + mappability)...")
      ann         <- .load_bin_annotations(bins, genome_build, bin_size)
      gc          <- ann$gc
      mappability <- ann$mappability

      # Filter bins with low mappability (Illumina only; Nanopore maps long reads)
      if (sequencing_type == "illumina" && !all(is.na(mappability))) {
        low_map        <- !is.na(mappability) & mappability < min_mappability
        reads[low_map] <- NA_real_
        message("  Bins filtered by mappability < ", min_mappability, ": ", sum(low_map))
      }

      reads_raw <- reads   # preserve raw counts before correction (used by IchorCNA path)
      message("  Applying LOESS GC correction (span=", gc_loess_span, ")...")
      reads_for_loess        <- reads
      reads_for_loess[is.na(reads_for_loess)] <- 0
      reads_corrected        <- .correct_gc_loess(reads_for_loess, gc,
                                                   span = gc_loess_span)
      reads_corrected[is.na(reads)] <- NA_real_
      reads <- reads_corrected
    }
  }

  # -- Median normalization (WGS, or WES without gc_correction, or LOESS fallback)
  if (is.null(log2_ratio)) {
    # Minimum reads filter (target bins only in WES mode)
    if (min_reads > 0L) {
      target_idx <- bin_type == "target"
      reads[target_idx & !is.na(reads) & reads < min_reads] <- NA_real_
    }

    valid_reads <- reads[!is.na(reads) & reads > 0]
    if (length(valid_reads) == 0)
      stop("No valid reads after filtering.")
    median_reads <- stats::median(valid_reads)

    if (experiment_type == "wes") {
      # WES: bins with 0 reads are uncaptured regions -> NA instead of large negative log2
      log2_ratio <- ifelse(is.na(reads) | reads == 0L, NA_real_,
                           log2(reads / median_reads))
    } else {
      # WGS: pmax avoids log2(0); zero-read bins keep a large negative log2
      # so deep deletions are visible to CBS
      log2_ratio <- log2(pmax(reads, 0.5) / median_reads)
      log2_ratio[is.na(reads)] <- NA_real_
    }
  }

  out <- data.frame(
    chr        = as.character(GenomicRanges::seqnames(bins)),
    loc.start  = GenomicRanges::start(bins),
    loc.end    = GenomicRanges::end(bins),
    reads      = reads,
    log2_ratio = log2_ratio,
    bin_type   = bin_type,
    stringsAsFactors = FALSE
  )
  if (!is.null(gc))           out$gc           <- gc
  if (!is.null(mappability))  out$mappability  <- mappability
  if (exists("normal_reads", inherits = FALSE)) out$normal_reads <- normal_reads
  if (exists("reads_raw",    inherits = FALSE)) out$reads_raw    <- reads_raw
  attr(out, "read_stats") <- read_stats

  # -- PoN normalization ------------------------------------------------------
  if (!is.null(pon)) {
    if (!is.list(pon) || is.null(pon$median_log2) || is.null(pon$bins))
      stop("pon must be a PoN object produced by build_pon().")

    if (!isTRUE(pon$gc_correction == gc_correction))
      warning("PoN was built with gc_correction = ", pon$gc_correction,
              " but this call uses gc_correction = ", gc_correction,
              ". Log2 values may not be on the same scale.")

    tumor_key <- paste(out$chr, out$loc.start)
    pon_key   <- paste(pon$bins$chr, pon$bins$loc.start)
    pon_idx   <- match(tumor_key, pon_key)

    n_matched <- sum(!is.na(pon_idx))
    if (n_matched == 0L)
      stop("No bins matched between tumour and PoN. ",
           "Ensure the same genome_build, experiment_type, and targets_bed.")
    if (n_matched < nrow(out))
      warning(nrow(out) - n_matched,
              " tumour bins have no PoN entry; their log2_ratio set to NA.")

    pon_log2          <- rep(NA_real_, nrow(out))
    matched           <- !is.na(pon_idx)
    pon_log2[matched] <- pon$median_log2[pon_idx[matched]]

    out$log2_ratio <- out$log2_ratio - pon_log2
    message("  PoN normalization: ", n_matched, "/", nrow(out),
            " bins matched (", pon$n_samples, " normals in PoN).")
  }

  out
}


# --- run_cbs_segmentation ----------------------------------------------------

#' CBS segmentation (Circular Binary Segmentation)
#'
#' Runs CBS on the log2 ratios produced by read_bam_qc() and returns a
#' table in the input format expected by resegment_sample().
#'
#' @param qc_data Data frame output from read_bam_qc().
#' @param sample_id Character sample identifier.
#' @param alpha Numeric CBS significance level (default 0.01).
#' @param nperm Integer number of CBS permutations (default 10000).
#' @param sequencing_type Character "illumina" or "nanopore". Controls
#'   outlier smoothing: more aggressive for Nanopore long reads.
#'
#' @return Data frame with columns: ID, chr, loc.start, loc.end, seg.mean.
#'   Ready to pass directly to resegment_sample().
#'
#' @details
#' Requires: DNAcopy (BiocManager::install("DNAcopy"))
#'
#' CBS is the most widely used segmentation algorithm for detecting
#' log ratios in copy number data. Implemented in the R package DNAcopy.
#'
#' @examples
#' \dontrun{
#'   qc  <- read_bam_qc("sample.bam", bin_size = 1e6)
#'   seg <- run_cbs_segmentation(qc, sample_id = "sample_01")
#'   head(seg)
#' }
#'
#' @export
run_cbs_segmentation <- function(qc_data, sample_id,
                                  alpha = 0.01, nperm = 10000L,
                                  sequencing_type = c("illumina", "nanopore")) {
  sequencing_type <- match.arg(sequencing_type)
  .check_pkg("DNAcopy")

  if (!all(c("chr", "loc.start", "loc.end", "log2_ratio") %in% colnames(qc_data)))
    stop("qc_data must have columns: chr, loc.start, loc.end, log2_ratio.",
         "\nUse read_bam_qc() to generate it.")

  # Normalize chromosomes to integer for DNAcopy
  chr_int <- .norm_chr_to_int(qc_data$chr)
  valid   <- !is.na(chr_int)
  if (!any(valid)) stop("No valid chromosomes in qc_data.")

  qc_data <- qc_data[valid, ]
  chr_int <- chr_int[valid]

  # Bin midpoint as coordinate for CBS
  pos <- as.integer((qc_data$loc.start + qc_data$loc.end) / 2L)

  # CNA object for DNAcopy
  cna_obj <- DNAcopy::CNA(
    genomdat  = qc_data$log2_ratio,
    chrom     = chr_int,
    maploc    = pos,
    data.type = "logratio",
    sampleid  = sample_id
  )

  # Outlier smoothing (more aggressive for Nanopore due to long-read noise)
  smooth_region <- if (sequencing_type == "nanopore") 5L else 2L
  cna_smooth    <- DNAcopy::smooth.CNA(cna_obj, smooth.region = smooth_region)

  # Segmentation
  seg    <- DNAcopy::segment(cna_smooth,
                              alpha   = alpha,
                              nperm   = as.integer(nperm),
                              verbose = 0)
  seg_df <- seg$output

  if (nrow(seg_df) == 0)
    stop("CBS produced no segments for sample '", sample_id, "'.")

  # CNAppR format: ID, chr, loc.start, loc.end, seg.mean
  data.frame(
    ID        = sample_id,
    chr       = as.integer(seg_df$chrom),
    loc.start = as.integer(seg_df$loc.start),
    loc.end   = as.integer(seg_df$loc.end),
    seg.mean  = as.numeric(seg_df$seg.mean),
    stringsAsFactors = FALSE
  )
}


# --- build_pon ---------------------------------------------------------------

#' Build a Panel of Normals (PoN) for copy-number normalisation
#'
#' Processes a set of normal BAM files through the same read-counting and
#' GC-correction pipeline used by read_bam_qc(), then computes a per-bin
#' median log2 that represents the expected diploid baseline for the protocol.
#' The resulting PoN object can be passed to read_bam_qc(pon = ...) or
#' run_bam_pipeline(pon = ...) to remove systematic protocol-specific
#' artefacts - wave patterns, GC bias, consistently poorly-captured exons -
#' that are not removed by single-sample GC correction alone.
#'
#' @param bam_paths Character vector of paths to normal BAM files.  Each must
#'   have a corresponding .bai index.  Use at least 5 normals for stable
#'   medians; 10-20 is typical.
#' @param genome_build Character "hg19" or "hg38" (default "hg19").
#' @param sequencing_type Character "illumina" or "nanopore".
#' @param experiment_type Character "wgs" or "wes".
#' @param bin_size Integer bin size in bp (WGS only; default 500000).
#' @param targets_bed Character path to the capture kit BED (WES only).
#'   When NULL the standard exome BED bundled in the package is used.
#' @param min_mapq Integer minimum mapping quality (default 20).
#' @param gc_correction Logical, apply GC correction when counting each normal
#'   (default TRUE).  Must match the gc_correction argument used in the tumour
#'   call so that log2 values are on the same scale.
#' @param use_antitarget Logical, include antitarget bins (WES only, requires
#'   gc_correction = TRUE; default FALSE).
#' @param antitarget_bin_size Integer bin size for antitarget regions in bp
#'   (default 100000).
#' @param output_file Character path to save the PoN as an RDS file (optional).
#'   Reload later with pon <- readRDS(output_file).
#'
#' @return A named list (invisibly) containing:
#'   \describe{
#'     \item{bins}{Data frame: chr, loc.start, loc.end, bin_type}
#'     \item{median_log2}{Numeric vector, per-bin median log2 across normals}
#'     \item{n_samples}{Number of normal BAMs processed}
#'     \item{genome_build, experiment_type, sequencing_type, gc_correction}{
#'       Parameters used - must match the tumour call}
#'     \item{created}{POSIXct timestamp}
#'   }
#'
#' @examples
#' \dontrun{
#'   normals <- c("normal1.bam", "normal2.bam", "normal3.bam")
#'   pon <- build_pon(normals,
#'                    genome_build    = "hg19",
#'                    experiment_type = "wes",
#'                    gc_correction   = TRUE,
#'                    output_file     = "my_pon.rds")
#'
#'   # Later:
#'   pon <- readRDS("my_pon.rds")
#'   qc  <- read_bam_qc("tumour.bam",
#'                       experiment_type = "wes",
#'                       gc_correction   = TRUE,
#'                       pon             = pon)
#' }
#'
#' @inheritParams read_bam_qc
#' @export
build_pon <- function(bam_paths,
                      genome_build        = "hg19",
                      sequencing_type     = c("illumina", "nanopore"),
                      experiment_type     = c("wgs", "wes"),
                      bin_size            = NULL,
                      targets_bed         = NULL,
                      capture_kit         = NULL,
                      min_mapq            = 20L,
                      gc_correction       = TRUE,
                      use_antitarget      = FALSE,
                      antitarget_bin_size = 100000L,
                      split_targets       = FALSE,
                      target_bin_size     = 1000L,
                      output_file         = NULL) {
  sequencing_type <- match.arg(sequencing_type)
  experiment_type <- match.arg(experiment_type)

  if (length(bam_paths) == 0L)
    stop("bam_paths must contain at least one BAM file.")
  if (length(bam_paths) < 2L)
    warning("A PoN with a single sample has limited statistical power; ",
            "use >= 5 normals for reliable medians.")

  message("Building Panel of Normals from ", length(bam_paths), " sample(s)...")

  log2_list <- vector("list", length(bam_paths))
  bins_ref  <- NULL

  for (i in seq_along(bam_paths)) {
    message("  [", i, "/", length(bam_paths), "] ", basename(bam_paths[i]))
    qc_i <- read_bam_qc(
      bam_path            = bam_paths[i],
      bin_size            = bin_size,
      genome_build        = genome_build,
      min_mapq            = min_mapq,
      gc_correction       = gc_correction,
      sequencing_type     = sequencing_type,
      experiment_type     = experiment_type,
      targets_bed         = targets_bed,
      capture_kit         = capture_kit,
      min_reads           = 0L,
      use_antitarget      = use_antitarget,
      antitarget_bin_size = antitarget_bin_size,
      split_targets       = split_targets,
      target_bin_size     = target_bin_size
    )

    if (is.null(bins_ref)) {
      bins_ref <- qc_i[, c("chr", "loc.start", "loc.end", "bin_type")]
    } else if (nrow(qc_i) != nrow(bins_ref)) {
      stop("BAM [", i, "] produced ", nrow(qc_i), " bins but expected ",
           nrow(bins_ref), ". All normals must use the same genome_build ",
           "and targets_bed.")
    }

    log2_list[[i]] <- qc_i$log2_ratio
  }

  # Per-bin median log2 across all normal samples (NA-aware)
  log2_mat    <- do.call(cbind, log2_list)
  median_log2 <- apply(log2_mat, 1L,
                       function(x) stats::median(x, na.rm = TRUE))

  n_valid <- sum(!is.na(median_log2))
  message("PoN complete: ", nrow(bins_ref), " bins, ",
          n_valid, " with valid median log2.")

  pon <- list(
    bins            = bins_ref,
    median_log2     = median_log2,
    n_samples       = length(bam_paths),
    genome_build    = genome_build,
    experiment_type = experiment_type,
    sequencing_type = sequencing_type,
    gc_correction   = gc_correction,
    # store the bin size actually used (WGS), so run_bam_pipeline() can reuse it
    bin_size        = if (experiment_type == "wgs" && is.null(bin_size))
      as.integer(if (sequencing_type == "nanopore") 1000000L else 500000L)
      else bin_size,
    created         = Sys.time()
  )

  if (!is.null(output_file)) {
    saveRDS(pon, output_file)
    message("PoN saved to: ", output_file)
  }

  invisible(pon)
}


# --- run_bam_pipeline --------------------------------------------------------

#' Coverage-aware BAM -> segmentation -> CNAppR pipeline
#'
#' Runs the whole analysis of one BAM file in a single call: counts reads per
#' bin (\code{read_bam_qc()}), estimates the coverage, segments the genome
#' with CBS (high coverage) or ichorCNA (low coverage / cfDNA), re-segments
#' and classifies the segments (\code{resegment_sample()}) and computes the
#' CNA scores (FCS, BCS, GCS). Optionally draws and saves the plots.
#'
#' @section Input requirements:
#' \itemize{
#'   \item A coordinate-sorted BAM aligned to hg19 or hg38, \strong{with its
#'     index} next to it (\code{sample.bam.bai} or \code{sample.bai}). Without
#'     an index the function stops; \code{create_index = TRUE} creates it.
#'   \item Chromosomes named \code{1..22, X, Y} or \code{chr1..chr22, chrX,
#'     chrY}; other contigs are ignored.
#'   \item WES: a capture kit BED (\code{targets_bed}) or a bundled kit
#'     (\code{capture_kit}).
#' }
#'
#' @section Method choice:
#' With \code{method = "auto"} the estimated coverage decides:
#' \code{< coverage_threshold} (10x) -> ichorCNA (HMM, also estimates tumour
#' fraction and ploidy); \code{>= coverage_threshold} -> CBS. Coverage is
#' computed from the aligned nucleotides actually counted in the BAM, so it is
#' correct for long reads too. Force a method with \code{method = "CBS"} or
#' \code{method = "ichorCNA"}.
#'
#' @section Bin size:
#' The bin size is the resolution of the analysis: smaller bins see smaller
#' alterations but each bin has fewer reads, so the profile is noisier. It
#' therefore depends on \strong{coverage, not on the platform}: a
#' high-coverage Nanopore run is analysed at 500 kb like Illumina, a
#' low-pass Illumina run at 1 Mb. Bundled annotation:
#' \tabular{lll}{
#'   \strong{bin_size} \tab \strong{CBS branch} \tab \strong{ichorCNA branch} \cr
#'   500 kb, 1 Mb \tab GC (CNAppR tables) \tab GC + mappability (ichorCNA WIG) \cr
#'   2 Mb, 10 Mb \tab GC (CNAppR tables) \tab GC from the CNAppR tables, no mappability filter \cr
#'   other \tab no GC correction \tab no correction (log2 ratios of read_bam_qc())
#' }
#'
#' @section Panel of Normals:
#' \strong{By default the pipeline runs without a Panel of Normals (PoN)}, and
#' says so in the console. Without a PoN each bin is corrected only for GC
#' content (and, in the ichorCNA branch, mappability); recurrent, protocol-specific biases of some bins
#' remain and appear as noise, mostly at low coverage and low tumour fraction.
#' \itemize{
#'   \item CBS branch: build a PoN with \code{build_pon()} from >= 5 normal
#'     BAMs processed with the same protocol and pass it as \code{pon}.
#'   \item ichorCNA branch: \code{pon} is \strong{not} used (ichorCNA
#'     re-corrects the raw read counts with its own GC/mappability files).
#'     Pass an ichorCNA panel instead:
#'     \code{ichor_args = list(normalPanel = "PoN.rds")} - e.g. the panels
#'     distributed with ichorCNA (\code{HD_ULP_PoN_hg38_1Mb_median_normAutosome_median.rds})
#'     or one made with ichorCNA's \code{createPanelOfNormals.R}. Genome build
#'     and bin size must match.
#'   \item A matched normal (\code{normal_bam}) replaces the PoN in the CBS
#'     branch.
#' }
#'
#' @section ichorCNA parameters (\code{ichor_args}):
#' CNAppR contains its own R implementation of the ichorCNA model, so all its
#' parameters can be set. Names and meaning follow \code{runIchorCNA.R}:
#' \tabular{lll}{
#'   \strong{Name} \tab \strong{Default} \tab \strong{What it controls} \cr
#'   normal \tab c(0.2, 0.4, 0.5, 0.6, 0.8) \tab Starting values for the normal
#'     contamination (1 - tumour fraction). One run per value. For very low
#'     tumour fraction use c(0.95, 0.99, 0.995, 0.999). \cr
#'   ploidy \tab 2 \tab Starting tumour ploidy; several values = several runs
#'     (ichorCNA recommends c(2, 3)). \cr
#'   maxCN \tab 7 \tab Highest copy-number state. 3-5 for low tumour fraction. \cr
#'   scStates \tab NULL \tab Subclonal states, e.g. c(1, 3). NULL = no
#'     subclonal states. \cr
#'   includeHOMD \tab FALSE \tab Add the homozygous deletion state (CN 0). \cr
#'   txnE \tab 0.9999999 \tab Self-transition probability. Higher = fewer
#'     segments. \cr
#'   txnStrength \tab 1e7 \tab Pseudo-counts of the transition prior; keep its
#'     exponent equal to the decimals of txnE. \cr
#'   chrTrain \tab 1:22 \tab Chromosomes used to estimate the parameters. \cr
#'   mapScoreThres \tab 0.9 \tab Minimum mappability; bins below are removed. \cr
#'   lambdaScaleHyperParam \tab 3 \tab Prior on the variance of each state. \cr
#'   estimateNormal / estimatePloidy / estimateScPrevalence \tab TRUE \tab
#'     Estimate tumour fraction / ploidy / subclonal prevalence. \cr
#'   maxFracCNASubclone / maxFracGenomeSubclone \tab 0.7 / 0.5 \tab Solutions
#'     with more subclonal alterations than this are not selected. \cr
#'   maxiter \tab 50 \tab Maximum EM iterations per run. \cr
#'   normalPanel \tab NULL \tab Path to an ichorCNA panel of normals (.rds).
#' }
#' A misspelt name stops with the list of valid names. The arguments
#' \code{maxiter}, \code{estimateNormal}, \code{estimatePloidy} and
#' \code{normal_init} are kept for compatibility; \code{ichor_args} wins if
#' both are given. All runs are stored in
#' \code{result$metadata$ichor_solutions}.
#'
#' @section Re-segmentation from the pipeline:
#' Every argument not listed here is passed through \code{...} to
#' \code{resegment_sample()}, in both branches: \code{min_length},
#' \code{max_dist_segm}, \code{dev_btw_segs}, \code{dev_tozero},
#' \code{low_gain}, \code{low_loss}, \code{chrom_percent},
#' \code{arm_percent}, \code{acrocentric}, \code{purity},
#' \code{sample_type}, ... (see \code{?resegment_sample}). In the ichorCNA
#' branch the defaults are \code{sample_type = "liquid_biopsy"} and
#' \code{purity = <estimated tumour fraction>}; passing them overrides these
#' defaults (\code{purity = NULL} switches off purity-scaled thresholds).
#'
#' @section Output files:
#' With \code{out_dir} set, the function writes
#' \code{<sample_id>_segments.tsv}, \code{<sample_id>_scores.tsv} and, if
#' \code{plot = TRUE}, \code{<sample_id>_segmentation.png} (segments before
#' vs after re-segmentation) and \code{<sample_id>_genome_wide.png}
#' (per-bin log2 ratios and segments).
#'
#' @param bam_path Character path to the coordinate-sorted BAM file.
#' @param sample_id Character sample identifier. Default \code{NULL}: taken
#'   from the file name (\code{"tumour_01.bam"} -> \code{"tumour_01"}),
#'   with spaces and unusual characters replaced by \code{"_"}.
#' @param method Character one of \code{"auto"} (default), \code{"CBS"}, or
#'   \code{"ichorCNA"}. \code{"auto"} selects based on coverage vs
#'   \code{coverage_threshold}; \code{"CBS"} or \code{"ichorCNA"} forces the
#'   method regardless of coverage.
#' @param coverage_threshold Numeric threshold (default 10). Samples with
#'   estimated coverage below this value are routed to ichorCNA; samples at or
#'   above are routed to CBS. Only used when \code{method = "auto"}.
#' @param sequencing_type Character \code{"illumina"} (default) or
#'   \code{"nanopore"}. Affects the GC LOESS span and the CBS smoothing (and
#'   the bin size only if the coverage cannot be estimated from the index).
#' @param bin_size Integer bin size in bp for read counting (WGS). Default
#'   \code{NULL}: chosen by coverage, whatever the platform - 500000 (500 kb)
#'   if the coverage estimated from the BAM index is \code{>= coverage_threshold},
#'   1000000 (1 Mb) below it; with a \code{pon}, the PoN's bin size. A value
#'   given by the user is always respected. See \emph{Bin size}.
#' @param genome_build Character \code{"hg19"} or \code{"hg38"} (default).
#' @param min_mapq Integer minimum mapping quality (default 20).
#' @param gc_correction Logical, apply GC correction (default TRUE). Required
#'   for reliable ichorCNA results.
#' @param alpha Numeric CBS significance level (default 0.01). CBS only.
#' @param nperm Integer CBS permutations (default 10000). CBS only.
#' @param experiment_type Character "wgs" or "wes", or NULL (default):
#'   auto-detected - "wes" if \code{targets_bed} or \code{capture_kit} is
#'   given, "wgs" otherwise.
#' @param targets_bed Character path to a BED file with capture kit regions
#'   (WES). Default NULL.
#' @param min_reads Integer minimum number of reads per bin (default 0).
#' @param pon Optional Panel of Normals from \code{build_pon()} (CBS branch
#'   only - see \emph{Panel of Normals}). Default NULL.
#' @param read_length Integer read length used to estimate coverage. Default
#'   \code{NULL}: measured from the reads counted in the BAM.
#' @param maxiter,estimateNormal,estimatePloidy,normal_init ichorCNA settings
#'   kept for compatibility; prefer \code{ichor_args} (\code{normal_init} is
#'   \code{ichor_args$normal}). Defaults: 50, TRUE, TRUE,
#'   \code{c(0.2, 0.4, 0.5, 0.6, 0.8)}.
#' @param ichor_args Named list of ichorCNA parameters (see
#'   \emph{ichorCNA parameters}). Default \code{list()} (ichorCNA defaults).
#' @param plot Logical. If TRUE, the segmentation plot and the genome-wide
#'   plot are created and stored in \code{result$plots} (and saved as PNG when
#'   \code{out_dir} is set). Default FALSE.
#' @param out_dir Character folder where tables (and plots) are written.
#'   Created if needed. Default NULL (nothing is written).
#' @param ... Arguments passed to \code{resegment_sample()} (see
#'   \emph{Re-segmentation from the pipeline}).
#'
#' @return A \code{CNAppR_segments} object (a list) with:
#'   \describe{
#'     \item{segments}{Re-segmented and classified CNA segments.
#'       \code{as.data.frame(result)} returns this table.}
#'     \item{raw_segments}{Segments straight from CBS / ichorCNA, before
#'       re-segmentation (needed by \code{plot_segmentation()}).}
#'     \item{scores}{FCS, BCS and GCS of the sample.}
#'     \item{method}{\code{"CBS"} or \code{"ichorCNA"}.}
#'     \item{coverage}{Estimated mean coverage.}
#'     \item{tumor_fraction, ploidy}{Estimated by ichorCNA (\code{NA} for
#'       CBS).}
#'     \item{plots}{List of ggplot objects when \code{plot = TRUE}.}
#'     \item{metadata}{List: sample_id, genome_build, bin_size, qc_data (per-bin
#'       table used by \code{plot_genome_wide_cna()}), pon_used and, for
#'       ichorCNA, ichor_args and ichor_solutions.}
#'   }
#'
#' @examples
#' \dontrun{
#'   # Minimal call: method chosen by coverage, sample_id from the file name
#'   result <- run_bam_pipeline("S01.bam", genome_build = "hg38")
#'   result
#'   result$scores
#'
#'   # Low-pass Nanopore cfDNA, ichorCNA tuned for low tumour fraction,
#'   # plots and tables written to results/
#'   result <- run_bam_pipeline(
#'     "LB01.bam",
#'     method          = "ichorCNA",
#'     sequencing_type = "nanopore",
#'     ichor_args      = list(normal   = c(0.95, 0.99, 0.995, 0.999),
#'                            ploidy   = 2,
#'                            maxCN    = 3,
#'                            scStates = NULL),
#'     plot    = TRUE,
#'     out_dir = "results"
#'   )
#'
#'   # Same, with the ichorCNA panel of normals
#'   result <- run_bam_pipeline(
#'     "LB01.bam", method = "ichorCNA", sequencing_type = "nanopore",
#'     ichor_args = list(normalPanel =
#'       "HD_ULP_PoN_hg38_1Mb_median_normAutosome_median.rds")
#'   )
#'
#'   # High-coverage WGS with CBS and custom re-segmentation (passed by ...)
#'   result <- run_bam_pipeline(
#'     "ST01.bam",
#'     method        = "CBS",
#'     min_length    = 500000,
#'     max_dist_segm = 2e6,
#'     low_gain      = 0.15,
#'     low_loss      = -0.15,
#'     purity        = 0.6
#'   )
#'
#'   # WES with a capture kit BED and a Panel of Normals
#'   pon <- build_pon(c("N1.bam", "N2.bam", "N3.bam", "N4.bam", "N5.bam"),
#'                    experiment_type = "wes", targets_bed = "kit.bed",
#'                    genome_build = "hg38")
#'   result <- run_bam_pipeline("T01.bam", targets_bed = "kit.bed",
#'                              pon = pon, min_reads = 10L)
#' }
#'
#' @seealso \code{\link{run_bam_batch}} for many BAM files,
#'   \code{\link{read_ichorcna}} for results of an external ichorCNA run.
#' @inheritParams read_bam_qc
#' @export
run_bam_pipeline <- function(bam_path,
                              sample_id           = NULL,
                              method              = c("auto", "CBS", "ichorCNA"),
                              coverage_threshold  = 10,
                              sequencing_type     = c("illumina", "nanopore"),
                              experiment_type     = NULL,
                              bin_size            = NULL,
                              genome_build        = "hg38",
                              min_mapq            = 20L,
                              gc_correction       = TRUE,
                              alpha               = 0.01,
                              nperm               = 10000L,
                              targets_bed         = NULL,
                              capture_kit         = NULL,
                              normal_bam          = NULL,
                              min_reads           = 0L,
                              use_antitarget      = FALSE,
                              antitarget_bin_size = 100000L,
                              split_targets       = NULL,
                              target_bin_size     = 1000L,
                              gc_loess_span       = NULL,
                              pon                 = NULL,
                              read_length         = NULL,
                              maxiter             = 50L,
                              estimateNormal      = TRUE,
                              estimatePloidy      = TRUE,
                              normal_init         = c(0.2, 0.4, 0.5, 0.6, 0.8),
                              ichor_args          = list(),
                              create_index        = FALSE,
                              plot                = FALSE,
                              out_dir             = NULL,
                              ...) {
  method          <- match.arg(method)
  sequencing_type <- match.arg(sequencing_type)
  if (!is.null(experiment_type))
    experiment_type <- match.arg(experiment_type, c("wgs", "wes"))

  if (is.null(sample_id)) {
    sample_id <- .sample_id_from_path(bam_path)
    message("  sample_id taken from the file name: '", sample_id, "'")
  }
  if (!is.character(sample_id) || length(sample_id) != 1L || !nzchar(sample_id))
    stop("sample_id must be a single non-empty character string.", call. = FALSE)

  # Validate ichorCNA settings before the (slow) read counting
  ichor <- .resolve_ichor_args(
    ichor_args,
    base = list(maxiter = maxiter, estimateNormal = estimateNormal,
                estimatePloidy = estimatePloidy, normal = normal_init)
  )

  if (!gc_correction && method %in% c("auto", "ichorCNA"))
    warning("gc_correction = FALSE is not recommended for ichorCNA; ",
            "tumor fraction estimates may be unreliable.")

  if (is.null(pon) && is.null(normal_bam) && is.null(ichor$normalPanel))
    message("  Running without a Panel of Normals (pon = NULL): bins are ",
            "corrected for GC only (ichorCNA branch: GC + mappability). See ?run_bam_pipeline ",
            "('Panel of Normals').")

  # Bin size chosen by coverage (WGS, when the user did not fix it):
  # a quick estimate from the BAM index decides 500 kb (>= threshold) or
  # 1 Mb (< threshold), whatever the platform. A PoN fixes its own bin size.
  is_wes <- identical(experiment_type, "wes") || !is.null(targets_bed) ||
            !is.null(capture_kit)
  if (is.null(bin_size) && !is_wes) {
    if (!is.null(pon) && !is.null(pon$bin_size)) {
      bin_size <- as.integer(pon$bin_size)
      message("  bin_size taken from the Panel of Normals: ", bin_size, " bp")
    } else {
      pre_cov <- .probe_coverage(bam_path, read_length = read_length)
      if (!is.na(pre_cov)) {
        bin_size <- if (pre_cov < coverage_threshold) 1000000L else 500000L
        message("  Pre-estimated coverage from the BAM index: ",
                round(pre_cov, 2), "x -> bin_size ", bin_size / 1000, " kb ",
                "(set bin_size to override)")
      }
    }
  }

  message("run_bam_pipeline [1/3]: Counting reads per bin...")
  qc_data <- read_bam_qc(
    bam_path            = bam_path,
    bin_size            = bin_size,
    genome_build        = genome_build,
    min_mapq            = min_mapq,
    gc_correction       = gc_correction,
    sequencing_type     = sequencing_type,
    experiment_type     = experiment_type,
    targets_bed         = targets_bed,
    capture_kit         = capture_kit,
    normal_bam          = normal_bam,
    min_reads           = min_reads,
    use_antitarget      = use_antitarget,
    antitarget_bin_size = antitarget_bin_size,
    split_targets       = split_targets,
    target_bin_size     = target_bin_size,
    gc_loess_span       = gc_loess_span,
    pon                 = pon,
    create_index        = create_index
  )

  coverage <- .estimate_coverage(
    qc_data, read_length = if (is.null(read_length)) NULL else as.integer(read_length))
  message("  Estimated coverage: ", round(coverage, 2), "x")

  chosen <- switch(method,
    auto     = if (coverage < coverage_threshold) "ichorCNA" else "CBS",
    CBS      = "CBS",
    ichorCNA = "ichorCNA"
  )
  if (method == "auto")
    message("  Coverage ", round(coverage, 2), "x ",
            if (chosen == "ichorCNA") "<" else ">=",
            " threshold ", coverage_threshold, "x -> ", chosen)

  resolved_bin_size <- if (is.null(bin_size)) {
    if (sequencing_type == "nanopore") 1000000L else 500000L
  } else {
    as.integer(bin_size)
  }

  if (chosen == "ichorCNA" && !is.null(pon))
    warning("pon (from build_pon()) is not applied in the ichorCNA branch: ",
            "ichorCNA re-corrects the raw read counts with its own ",
            "GC/mappability files. Use ichor_args = list(normalPanel = ",
            "'<ichorCNA PoN .rds>') instead.", call. = FALSE)
  if (chosen == "CBS" && !is.null(ichor$normalPanel))
    message("  ichor_args$normalPanel is ignored: CBS was selected ",
            "(use pon = build_pon(...) for CBS).")

  if (chosen == "CBS") {
    message("run_bam_pipeline [2/3]: CBS segmentation (", sequencing_type, ")...")
    seg_data <- run_cbs_segmentation(
      qc_data         = qc_data,
      sample_id       = sample_id,
      alpha           = alpha,
      nperm           = as.integer(nperm),
      sequencing_type = sequencing_type
    )
    message("run_bam_pipeline [3/3]: Re-segmentation and classification...")
    reseg <- resegment_sample(seg_data, sample_id = sample_id, ...)
    out <- new_cnapp_segments(
      segments       = reseg,
      method         = "CBS",
      coverage       = coverage,
      tumor_fraction = NA_real_,
      ploidy         = NA_real_,
      metadata       = list(sample_id    = sample_id,
                            genome_build = genome_build,
                            bin_size     = resolved_bin_size,
                            qc_data      = qc_data),
      raw_segments   = seg_data
    )
  } else {
    message("run_bam_pipeline [2/3]: IchorCNA HMM segmentation...")
    res <- .run_ichorcna(
      qc_data        = qc_data,
      sample_id      = sample_id,
      coverage       = coverage,
      genome_build   = genome_build,
      bin_size       = resolved_bin_size,
      ichor          = ichor,
      ...
    )
    out <- res
  }
  out$metadata$pon_used <- if (chosen == "CBS" && !is.null(pon)) "pon (build_pon)"
    else if (chosen == "CBS" && !is.null(normal_bam)) "normal_bam"
    else if (chosen == "ichorCNA" && !is.null(ichor$normalPanel))
      basename(ichor$normalPanel)
    else "none"

  # Compute CNA scores and attach to the result object
  seg_list <- stats::setNames(list(out$segments), sample_id)
  out$scores <- tryCatch(
    calculate_cna_scores(seg_list),
    error = function(e) { warning("Score computation failed: ", e$message); NULL }
  )

  if (isTRUE(plot)) out$plots <- .pipeline_plots(out)
  if (!is.null(out_dir)) .write_pipeline_outputs(out, out_dir)

  out
}


# --- pipeline helpers ---------------------------------------------------------

# Fast coverage estimate before counting: mapped reads on chromosomes 1-22, X,
# Y from the BAM index (idxstats) x mean read length (from the first reads, or
# read_length) / length of those chromosomes. Returns NA if it cannot be
# computed (no index, unusual BAM); the caller then keeps its defaults.
.probe_coverage <- function(bam_path, read_length = NULL, n_reads = 20000L) {
  tryCatch({
    if (!requireNamespace("Rsamtools", quietly = TRUE)) return(NA_real_)
    bai <- .find_bai(bam_path)
    if (is.null(bai)) return(NA_real_)
    st  <- Rsamtools::idxstatsBam(bam_path, index = bai)
    std <- grepl("^(chr)?([0-9]{1,2}|X|Y)$", st$seqnames)
    if (!any(std)) return(NA_real_)
    if (is.null(read_length)) {
      bf <- Rsamtools::BamFile(bam_path, index = bai, yieldSize = n_reads)
      open(bf); on.exit(close(bf), add = TRUE)
      qw <- Rsamtools::scanBam(bf, param = Rsamtools::ScanBamParam(
        what = "qwidth",
        flag = Rsamtools::scanBamFlag(isUnmappedQuery = FALSE)))[[1]]$qwidth
      qw <- qw[!is.na(qw)]
      if (length(qw) == 0L) return(NA_real_)
      read_length <- mean(qw)
    }
    sum(as.numeric(st$mapped[std])) * as.numeric(read_length) /
      sum(as.numeric(st$seqlength[std]))
  }, error = function(e) NA_real_)
}

# "dir/Tumour 01.sorted.bam" -> "Tumour_01.sorted"
.sample_id_from_path <- function(path) {
  id <- sub("\\.bam$", "", basename(path), ignore.case = TRUE)
  id <- gsub("[^A-Za-z0-9._-]+", "_", id)
  id <- gsub("^_+|_+$", "", id)
  if (!nzchar(id)) id <- "sample"
  id
}

# Segmentation plot (before vs after re-segmentation) and genome-wide plot.
.pipeline_plots <- function(res) {
  sid   <- res$metadata$sample_id
  plots <- list()
  if (is.data.frame(res$raw_segments) && nrow(res$raw_segments) > 0L)
    plots$segmentation <- tryCatch(
      plot_segmentation(res$raw_segments, res$segments, sample_id = sid),
      error = function(e) {
        warning("Segmentation plot failed for ", sid, ": ",
                conditionMessage(e), call. = FALSE); NULL })
  if (is.data.frame(res$metadata$qc_data))
    plots$genome_wide <- tryCatch(
      plot_genome_wide_cna(
        res$metadata$qc_data, res$segments, sample_id = sid,
        tumor_fraction = if (is.na(res$tumor_fraction)) NULL else res$tumor_fraction,
        ploidy         = if (is.na(res$ploidy)) NULL else res$ploidy),
      error = function(e) {
        warning("Genome-wide plot failed for ", sid, ": ",
                conditionMessage(e), call. = FALSE); NULL })
  Filter(Negate(is.null), plots)
}

.write_pipeline_outputs <- function(res, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sid <- res$metadata$sample_id
  utils::write.table(res$segments, file.path(out_dir, paste0(sid, "_segments.tsv")),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(res$scores))
    utils::write.table(data.frame(sample = rownames(res$scores), res$scores,
                                  check.names = FALSE),
                       file.path(out_dir, paste0(sid, "_scores.tsv")),
                       sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(res$plots$segmentation))
    ggplot2::ggsave(file.path(out_dir, paste0(sid, "_segmentation.png")),
                    res$plots$segmentation, width = 12, height = 4, dpi = 150)
  if (!is.null(res$plots$genome_wide))
    ggplot2::ggsave(file.path(out_dir, paste0(sid, "_genome_wide.png")),
                    res$plots$genome_wide, width = 12, height = 4, dpi = 150)
  invisible(out_dir)
}
