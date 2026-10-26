#' Error Message for Missing Values
#' @param y Dependent variable.
#' @param X Covariate matrix.
#' @return A character string.
#' @keywords internal
qardl_na_message <- function(y, X) {
  bad <- is.na(y) | rowSums(is.na(X)) > 0
  idx <- which(bad)
  sprintf(paste0(
    "%d of %d rows contain missing values (first at row %d, last at row %d). ",
    "QARDL lags require one contiguous sample: subset the data to the ",
    "complete, contiguous rows before calling qardl() or qardl_bic_select()."),
    length(idx), length(y), idx[1], idx[length(idx)])
}
