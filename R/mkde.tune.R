########################
#### Multivariate kernel density estimation: tuning the bandwidth h
#### using the maximum likelihood cross validation
#### Tsagris Michail 2/2015
#### mtsagris@yahoo.gr
#### References: Arsalane Chouaib Guidoum (2015)
#### Kernel Estimator and Bandwidth Selection for Density
#### and its Derivatives. The kedd package
#### http://cran.r-project.org/web/packages/kedd/vignettes/kedd.pdf
#### M.P. Wand and M.C. Jones (1995)
#### Kernel smoothing, pages 91-92.
#### B.W. Silverman (1986)
#### Density estimation for statistics and data analysis, pages 76-78.
################################
mkde.tune <- function(x, low = 0.1, up = 3) {
  n <- dim(x)[1]  ;  p <- dim(x)[2]
  s <- Rfast::colVars(x, std = TRUE)
  m <- Rfast::colmeans(x)
  z <- t( ( t(x) - m ) / s )        ## standardized data, only once
  d <- Rfast::Dist(z, square = TRUE) / 2   ## computed only once
  con <- log(n - 1) + sum( log(s) ) + 0.5 * p * log(2 * pi)

  tune <- function(h) {
    f <- Rfast::colsums( exp( -d / h^2 ) ) - 1   ## leave-one-out kernel sums
    mean( log(f) ) - p * log(h) - con
  }

  bar <- optimize(tune, c(low, up), maximum = TRUE)
  list( hopt = bar$maximum, maximum = bar$objective )
}