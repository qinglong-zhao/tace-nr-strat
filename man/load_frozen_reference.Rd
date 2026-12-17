\name{load_frozen_reference}
\alias{load_frozen_reference}
\title{Load the frozen reference model}
\usage{
load_frozen_reference()
}
\value{
The frozen reference model used by \code{\link{score_expression}}.
}
\description{
Loads the frozen discovery-cohort reference model shipped with the package.
}
\examples{
model <- load_frozen_reference()
names(model)
}
