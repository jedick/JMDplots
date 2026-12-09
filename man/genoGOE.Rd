\encoding{UTF-8}
\name{genoGOE}
\alias{genoGOE}
\alias{genoGOE_1}
\alias{genoGOE_2}
\alias{genoGOE_3}
\alias{genoGOE_4}
\alias{genoGOE_5}
\alias{genoGOE_6}
\alias{genoGOE_S1}
\alias{genoGOE_S2}
\alias{genoGOE_S3}
\alias{source_data}
\title{Evolutionary oxidation of proteins in Earth's history}
\description{
Plots from the paper by Dick et al. (2026).
}

\usage{
  genoGOE_1(pdf = FALSE, write_sd = FALSE, for_slide = FALSE)
  genoGOE_2(pdf = FALSE, write_sd = FALSE)
  genoGOE_3(pdf = FALSE, write_sd = FALSE, panel = NULL)
  genoGOE_4(pdf = FALSE, write_sd = FALSE)
  genoGOE_5(pdf = FALSE, write_sd = FALSE, for_slide = FALSE)
  genoGOE_6(pdf = FALSE, write_sd = FALSE, panel = NULL)
  genoGOE_S1(pdf = FALSE, write_sd = FALSE)
  genoGOE_S2(pdf = FALSE)
  genoGOE_S3(pdf = FALSE)
  source_data()
}

\arguments{
  \item{pdf}{logical, make a PDF file?}
  \item{write_sd}{logical, write source data (CSV) files?}
  \item{for_slide}{logical, make modifications for a presentation slide?}
  \item{panel}{character, create only this panel (disables figure layout, PDF output, and panel labeling)}
}

\details{

\tabular{ll}{
  \code{genoGOE_1} \tab Ranges of carbon oxidation state for organic compounds, amino acids, and proteins \cr
  \code{genoGOE_2} \tab Correlation of GC content and Zc with oxygen tolerance and growth temperature \cr
  \code{genoGOE_3} \tab Genome-wide differences of oxidation state between two lineages of methanogens \cr
  \code{genoGOE_4} \tab Carbon oxidation state of proteins in eukaryotic gene age groups \cr
  \code{genoGOE_5} \tab Carbon oxidation state of reconstructed ancestral sequences and extant proteins \cr
  \code{genoGOE_6} \tab Relative stabilities of proteins as a function of environmental variables \cr
  \code{genoGOE_S1} \tab Zc of ancestral and extant nitrogenases \cr
  \code{genoGOE_S2} \tab Relative stabilities for Rubisco (pairwise and groupwise affinities) \cr
  \code{genoGOE_S3} \tab Relative stabilities for Rubisco (individual datasets) \cr
}

Note: run \code{library(patchwork)} before calling \code{genoGOE_2}.

\code{source_data()} creates a single XLSX file (\file{source_data.xlsx}) with the source data for the figures.
It should be run in the directory that contains all the CSV files written by the plotting functions with \code{write_sd = TRUE}.
This function depends on the \pkg{xlsx} package and will print a message if the package is not installed.
}

\references{
Dick JM, Tan J, Jiang H and LaRowe DE (2026) Evolutionary oxidation of proteins in Earth's history. \emph{Nat. Commun.} \bold{17}, 12053. \doi{10.1038/s41467-026-78774-5}
}

\examples{
genoGOE_1()

genoGOE_5()
}
