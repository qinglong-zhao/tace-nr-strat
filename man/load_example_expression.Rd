\name{load_example_expression}
\alias{load_example_expression}
\title{Load the public example expression matrix}
\usage{
load_example_expression()
}
\value{
A gene-by-sample numeric expression matrix.
}
\description{
Loads the public example expression matrix shipped with the package.
}
\examples{
expr <- load_example_expression()
dim(expr)
}
