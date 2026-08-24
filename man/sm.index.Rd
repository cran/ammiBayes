\name{sm.index}
\alias{sm.index}

\title{Bayesian Stability Mahalanobis Distance Index}

\description{
    Computes the Bayesian Stability Mahalanobis Distance index for genotypes 
    based on MCMC samples from ammiBayes function.
}

\usage{
sm.index(object, prob=0.95)
}

\arguments{
  \item{object}{An object of class \code{ammiBayes}.}
  \item{prob}{A numeric scalar between 0 and 1 giving the target probability interval (default is 0.95).}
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


\references{
Nascimento, A.C.C, Nascimento, M., Sagae, V.S., Jarquin, D. (2005). Bayesian AMMI-based indexes for genotype selection: 
Integrating novel stability measures for enhaced G x E inference. Crop Science, e20732.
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
print(out$statistics)

}
\keyword{package}

