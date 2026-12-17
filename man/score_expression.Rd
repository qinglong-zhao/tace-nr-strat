\name{score_expression}
\alias{score_expression}
\title{Score expression against the frozen TACE-NR-Strat reference}
\usage{
score_expression(expression, model)
}
\arguments{
\item{expression}{A named numeric vector (single sample), or a numeric matrix
with genes as row names and samples as columns, on the same gene-level log2
scale and assay as the frozen reference.}

\item{model}{The frozen reference model, for example loaded with
\code{\link{load_frozen_reference}}.}
}
\value{
A data frame with one row per sample containing template projections,
template compatibility, correlation margins, LEN/ICI expression scores,
reference medians and the expression quadrant.
}
\description{
Projects one or more gene-level log2 expression profiles onto the frozen
discovery-cohort reference and returns template, LEN, ICI and quadrant
annotations. Research use only; no estimated treatment benefit is provided.
}
\examples{
model <- load_frozen_reference()
expr <- load_example_expression()
score_expression(expr, model)
}
