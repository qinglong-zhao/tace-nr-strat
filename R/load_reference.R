#' Load the frozen reference model
#'
#' Loads the frozen discovery-cohort reference model shipped with the package.
#'
#' @return The frozen reference model used by \code{\link{score_expression}}.
#'
#' @export
#' @examples
#' model <- load_frozen_reference()
#' names(model)
load_frozen_reference <- function() {
  path <- system.file("extdata", "Frozen_Reference.rds", package = "TACENRStrat")
  if (!nzchar(path)) {
    stop("Frozen_Reference.rds was not found in the installed package.", call. = FALSE)
  }
  readRDS(path)
}

#' Load the public example expression matrix
#'
#' Loads the public example expression matrix shipped with the package.
#'
#' @return A gene-by-sample numeric expression matrix.
#'
#' @export
#' @examples
#' expr <- load_example_expression()
#' dim(expr)
load_example_expression <- function() {
  path <- system.file("extdata", "Public_Example_Expression.rds", package = "TACENRStrat")
  if (!nzchar(path)) {
    stop("Public_Example_Expression.rds was not found in the installed package.", call. = FALSE)
  }
  readRDS(path)
}
