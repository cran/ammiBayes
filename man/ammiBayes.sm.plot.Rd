\name{ammiBayes.sm.plot}
\alias{ammiBayes.sm.plot}

\title{Plot Method for Bayesian Stability Mahalanobis Distance (SM_i)}

\description{
    Plot the SM_i Stability Index and Genotype Posterior Mean for the SM_i
}

\usage{
ammiBayes.sm.plot(x, xlab = "Genotype Posterior Mean",
                               ylab = "Bayesian Stability Index (SM_i)",
                               line.col = "darkblue", main = NULL, text.col = "red",
                               pch = 16, cex = 1.5, lwd = 1.5, lty = 2,
                               ylimits = 0.1, grid.col = "gray50"
                              )
}



\arguments{
  \item{x}{An object of class \code{ammiBayes.sm}.}
  \item{xlab}{Character string for the X-axis label. Default is \code{"Genotype Posterior Mean"}.}
  \item{ylab}{Character string for the Y-axis label. Default is \code{"Bayesian Stability Index (SM_i)"}.}
  \item{line.col}{Color for the points and error bars. Default is \code{"darkblue"}.}
  \item{main}{Character string or expression for the plot title. Default is \code{NULL}.}
  \item{text.col}{Color for the genotype text labels. Default is \code{"red"}.}
  \item{pch}{Plotting character symbol. Default is \code{16}}
  \item{cex}{Font size for genotype labels. Default is \code{1.5}}
  \item{lwd}{Numeric value for the thickness of the HPD error bars. Default is \code{1.5}.}
  \item{lty}{Integer or character for the reference grid lines (quadrants). Default is \code{2} (dashed).}
  \item{ylimits}{Numeric adjustment padding for the Y-axis limits. Default is \code{0.1}.}
  \item{grid.col}{Color for the reference quadrant lines. Default is \code{"gray50"}.}
}



\author{
        Luciano A. Oliveira \cr
        Carlos P. Silva \cr
        Cristian T. E. Mendes \cr
        Alessandra Q. Silva \cr
        Joel J. Nuvunga \cr
        Larissa C. V. Boas \cr
        Julio S. S. Bueno-Filho \cr
        Diogenes F. Filho \cr
		Fabio M. Correa
}


\examples{

library(ammiBayes)
data(ammiData)

Env  <- factor(ammiData$amb)
Rep <- factor(ammiData$rep)
Gen  <- factor(ammiData$gen)
Y  <- ammiData$prod

model <- ammiBayes(Y=Y, Gen=Gen, Env=Env, Rep=Rep, iter=10, 
									 burn=1, jump=2, chains=2)

out <- sm.index(model)


ammiBayes.sm.plot(out)

}
\keyword{package}

