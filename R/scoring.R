#' Calculate CNA Scores
#'
#' Computes FCS (Focal Copy Number Score), BCS (Broad Copy Number Score),
#' and GCS (Global Copy Number Score) for samples.
#'
#' @param reseg_list Named list of re-segmented data frames, one per sample (output from resegment_sample()).
#' @param sample_names Character vector of sample IDs (optional; inferred from names if list is named).
#'
#' @return Data frame with columns: FCS, BCS, GCS and row names as sample_names.
#'
#' @details
#' Scores are sums of the per-segment weights assigned by
#' \code{resegment_sample()} (column \code{score}), following CNApp:
#' - **BCS** = sum of the amplitude weights of chromosomal and arm-level
#'   alterations (1 low-level, 2 medium-level, 3 high-level; 2 for CN-LOH)
#' - **FCS** = sum over focal alterations of amplitude weight x size weight,
#'   where the size weight is 1 to 4 according to the fraction of the arm
#'   covered (up to 5\%, 15\%, 30\% or more)
#' - **GCS** = (FCS - mean(FCS)) / sd(FCS) + (BCS - mean(BCS)) / sd(BCS),
#'   so it is relative to the cohort scored together
#'
#' If all scores are 0, normalization is skipped.
#'
#' @examples
#' demo <- system.file("extdata", "demo_coad_12.txt", package = "CNAppR")
#' data <- read_cna_file(demo)
#' ids  <- unique(data$ID)[1:3]
#' reseg_list <- lapply(ids, function(id) resegment_sample(data, sample_id = id))
#' names(reseg_list) <- ids
#'
#' scores <- calculate_cna_scores(reseg_list)
#' scores   # GCS is normalised across the samples scored together
#'
#' @export
calculate_cna_scores <- function(reseg_list, sample_names = NULL) {
  if (is.data.frame(reseg_list)) {
    reseg_list <- list(reseg_list)
    if (!is.null(sample_names) && length(sample_names) == 1) {
      names(reseg_list) <- sample_names
    }
  }

  if (is.null(sample_names)) {
    sample_names <- names(reseg_list)
    if (is.null(sample_names)) {
      sample_names <- paste0("sample_", seq_along(reseg_list))
    }
  }

  if (length(sample_names) != length(reseg_list)) {
    stop("Length of sample_names must match length of reseg_list.")
  }

  fcs <- numeric(length(reseg_list))
  bcs <- numeric(length(reseg_list))

  for (i in seq_along(reseg_list)) {
    reseg <- reseg_list[[i]]

    n_focal       <- sum(reseg$score[reseg$classified == "focal"], na.rm = TRUE)
    n_chromosomal <- sum(reseg$score[reseg$classified == "chromosomal"], na.rm = TRUE)
    n_arm         <- sum(reseg$score[reseg$classified == "arm"], na.rm = TRUE)

    fcs[i] <- n_focal
    bcs[i] <- n_chromosomal + n_arm
  }

  norm_fcs <- .normalize_score(fcs)
  norm_bcs <- .normalize_score(bcs)

  gcs <- norm_fcs + norm_bcs

  scores <- data.frame(
    FCS = fcs,
    BCS = bcs,
    GCS = gcs,
    row.names = sample_names,
    stringsAsFactors = FALSE
  )

  return(scores)
}


#' Internal: Normalize Score Vector
#'
#' Standardizes a score vector (mean 0, sd 1) if not all identical.
#'
#' @param score Numeric vector of scores.
#'
#' @return Numeric vector (normalized, or zeros if all values are identical or
#'   fewer than 2 samples).
#'
#' @keywords internal
.normalize_score <- function(score) {
  if (length(score) < 2L || stats::sd(score) == 0) {
    return(rep(0, length(score)))
  }
  (score - mean(score)) / stats::sd(score)
}


#' Test Clinical Association
#'
#' Tests each CNA score against each clinical variable: ANOVA (parametric) and
#' Kruskal-Wallis (non-parametric) for categorical variables, Pearson and
#' Spearman correlation for numeric ones. With two groups ANOVA gives the same
#' p-value as Student's t-test and Kruskal-Wallis is equivalent to the Wilcoxon
#' rank-sum test.
#'
#' @param scores Data frame with CNA scores (rows = samples, cols = FCS, BCS, GCS, etc.).
#' @param clinical_data Data frame with clinical variables (rows = samples, cols = variables).
#' @param method Character "parametric", "nonparametric", or "both" (default).
#'
#' @return List containing:
#'   - pval_parametric: Data frame of p-values (parametric tests)
#'   - pval_nonparametric: Data frame of p-values (non-parametric tests)
#'
#' @details
#' - **Parametric**: Pearson correlation (numeric vs numeric), ANOVA (categorical vs numeric)
#' - **Non-parametric**: Spearman correlation (numeric vs numeric), Kruskal-Wallis (categorical vs numeric)
#'
#' @examples
#' demo <- system.file("extdata", "demo_coad_12.txt", package = "CNAppR")
#' data <- read_cna_file(demo)
#' ids  <- unique(data$ID)
#' reseg_list <- lapply(ids, function(id) resegment_sample(data, sample_id = id))
#' names(reseg_list) <- ids
#' scores <- calculate_cna_scores(reseg_list)
#'
#' # one row per sample, named by sample ID
#' clinical <- unique(data[, c("ID", "gender", "tumorLocation")])
#' rownames(clinical) <- clinical$ID
#' clinical$ID <- NULL
#' res <- test_clinical_association(scores, clinical)
#' res$pval_nonparametric
#'
#' @export
test_clinical_association <- function(scores, clinical_data, method = "both") {
  if (is.null(clinical_data) || nrow(clinical_data) == 0) {
    warning("No clinical data provided.")
    return(list(pval_parametric = NULL, pval_nonparametric = NULL))
  }

  # Match rows
  common_samples <- intersect(rownames(scores), rownames(clinical_data))
  scores <- scores[common_samples, , drop = FALSE]
  clinical_data <- clinical_data[common_samples, , drop = FALSE]

  # Initialize p-value matrices
  pval_parametric <- data.frame(matrix(NA, nrow = ncol(clinical_data), ncol = ncol(scores)))
  colnames(pval_parametric) <- colnames(scores)
  rownames(pval_parametric) <- colnames(clinical_data)

  pval_nonparametric <- pval_parametric

  # Test each clinical variable against each score
  for (j in seq_len(ncol(clinical_data))) {
    groups <- clinical_data[, j]

    # Determine variable class
    var_class <- class(groups)

    for (k in seq_len(ncol(scores))) {
      score_col <- scores[, k]

      # Remove NA pairs
      valid_idx <- !is.na(groups) & !is.na(score_col)
      if (sum(valid_idx) < 4) next # Require at least 4 observations

      groups_valid <- groups[valid_idx]
      score_valid <- score_col[valid_idx]

      # Numeric vs Numeric: Correlation
      if (var_class %in% c("numeric", "integer")) {
        groups_num <- as.numeric(groups_valid)

        if (method %in% c("parametric", "both")) {
          res <- stats::cor.test(groups_num, score_valid, method = "pearson")
          pval_parametric[j, k] <- res$p.value
        }

        if (method %in% c("nonparametric", "both")) {
          res <- stats::cor.test(groups_num, score_valid, method = "spearman")
          pval_nonparametric[j, k] <- res$p.value
        }
      }

      # Categorical vs Numeric: Kruskal-Wallis / ANOVA
      if (var_class %in% c("character", "factor")) {
        groups_factor <- as.factor(groups_valid)

        if (method %in% c("nonparametric", "both")) {
          res <- stats::kruskal.test(score_valid ~ groups_factor)
          pval_nonparametric[j, k] <- res$p.value
        }

        if (method %in% c("parametric", "both")) {
          # ANOVA
          aov_res <- stats::aov(score_valid ~ groups_factor)
          pval_parametric[j, k] <- stats::anova(aov_res)$`Pr(>F)`[1]
        }
      }
    }
  }

  return(list(
    pval_parametric = pval_parametric,
    pval_nonparametric = pval_nonparametric
  ))
}
