################################
#### Contour plot of the kernel density estimate in S^2
#### Tsagris Michail 2/2015
#### mtsagris@yahoo.gr
################################
comp.kerncontour <- function(x, type = "alr", n = 50, cont.line = FALSE) {
  ## x contains the compositional data
  ## type determines which log-ratio transformation will be used.
  ## If type='alr' (the default) the additive
  ## log-ratio transformation is used.
  ## If type='ilr', the isometric log-ratio is used
  ## n is the number of points of each axis used
  nam <- c("X1", "X2", "X3")
  nu <- dim(x)[1]  ## sample size
  sqrt3 <- sqrt(3)
  ha <- t( Compositional::helm(3) )

  if ( !type %in% c("alr", "ilr") )  stop("type must be either 'alr' or 'ilr'")
  if ( type == "alr" )  z <- Compositional::alr(x)  ## alr transformation
  if ( type == "ilr" ) {  ## isometric log-ratio transformation
    zx <- log(x)
    z <- zx - Rfast::rowmeans( zx )
    z <- z %*% ha
  }

  m <- Rfast::colmeans(z)
  s <- Rfast::colVars(z, std = TRUE)
  zs <- t( ( t(z) - m ) / s )    ## standardized data, standardized only once
  ## maximum likelihood leave-one-out cross-validation for h (standardized scale)
  d <- Rfast::Dist(zs, square = TRUE) / 2
  ## each point leaves out itself and all its exact duplicates, so that
  ## repeated compositions do not drive h towards the lower limit
  ndup <- Rfast::colsums( d == 0 )
  tune <- function(h)  mean( log( Rfast::colsums( exp(-d / h^2) ) - ndup ) ) - 2 * log(h)
  hopt <- optimize(tune, c(0.1, 3), maximum = TRUE)$maximum
  rm(d)
  tzs <- t(zs)    ## standardized data (2 x nu), used in the grid loop below
  con <- 1 / ( nu * 2 * pi * hopt^2 * prod(s) )   ## normalizing constant, p = 2
  x1 <- seq(0.001, 0.999, length = n)
  x2 <- seq(0.001, sqrt3/2 - 0.001, length = n)
  mat <- matrix(nrow = n, ncol = n)

  ## all grid points; those outside the triangle are moved just inside it,
  ## so the colours reach the edges, and the outside is masked when plotting
  a1 <- rep(x1, times = n)  ;  a2 <- rep(x2, each = n)
  ina <- seq_len(n * n)
  w3 <- 2 * a2 / sqrt3
  w2 <- a1 - a2 / sqrt3
  w1 <- 1 - w2 - w3
  w <- cbind(w1, w2, w3)
  w[w < 1e-4] <- 1e-4
  w <- w / Rfast::rowsums(w)
  if ( type == "alr" )  y <- log( w[, -1] / w[, 1] )  ## alr transformation
  if ( type == "ilr" ) {  ## isometric log-ratio transformation
    y <- log(w)
    y <- ( y - Rfast::rowmeans(y) ) %*% ha
  }
  ys <- t( ( t(y) - m ) / s )   ## grid points standardized with the same m and s

  f <- numeric( length(ina) )
  for ( k in seq_along(ina) ) {  ## one grid point at a time, memory O(nu)
    d <- Rfast::colsums( ( tzs - ys[k, ] )^2 )
    f[k] <- sum( exp( -0.5 * d / hopt^2 ) )
  }
  f <- con * f
  f[ !is.finite(f) ] <- NA
  mat[ina] <- f

  # Create triangle corners
  b1 <- c(0.5, 0, 1, 0.5)
  b2 <- c(sqrt3/2, 0, 0, sqrt3/2)
  b <- cbind(b1, b2)
  # Axes
  b_x1 <- seq(from = 0, to = 1, length.out = 11)
  b_y1 <- rep(0, times = 11)
  b_x2 <- seq(from = 0.5, to = 0, length.out = 11)
  b_y2 <- seq(from = sqrt3/2, to = 0, length.out = 11)
  b_x4 <- seq(from = 1, to = 0.5, length.out = 11)
  b_y4 <- seq(from = 0, to = sqrt3/2, length.out = 11)

  proj <- matrix(c(0, 1, 0.5, 0, 0, sqrt3/2), ncol = 2)
  da <- x %*% proj
  nam2 <- colnames(x)
  if ( !is.null(nam2) )  nam <- nam2

  ##### C A U T I O N !!!
  # Continuous color legend
  # Note that it disappears EVERY BLACK LINE!!!!!!
  # So, for the ones you want, you must do col = "black"
  # For more, see here
  # https://stackoverflow.com/questions/8068366/removing-lines-within-filled-contour-legend
  oldpar <- par(no.readonly = TRUE)
  on.exit( par(oldpar) )
  par(fg = NA)
  # Filled contoure plot in base R
  filled.contour(x1, x2, mat,
                 # Number of levels
                 # the greater the more interpolate
                 nlevels = 200,
                 # Colors with base R
                 # Select color function
                 color.palette =  colorRampPalette( c( "blue",
                                                       "cyan",
                                                       "yellow",
                                                       "red") ),
                 # Adjust axes to points
                 plot.axes = {
                   ## mask the area outside the triangle
                   polygon( c(-0.2, 0, 0.5, -0.2), c(0, 0, sqrt3/2, 1.2),
                            col = "white", border = NA );
                   polygon( c(1.2, 1, 0.5, 1.2), c(0, 0, sqrt3/2, 1.2),
                            col = "white", border = NA );
                   polygon( c(-0.2, 1.2, 1.2, -0.2), c(sqrt3/2, sqrt3/2, 1.2, 1.2),
                            col = "white", border = NA );
                   ## Manual axes
                   # Axis 1
                   text(b_x1, b_y1,
                        c("","0.1", "0.2", "0.3", "0.4", "0.5",
                          "0.6", "0.7", "0.8", "0.9", ""),
                        adj = c(0.5, 1.5),
                        col = "black",
                        cex = 1);

                   # Axis 2
                   text(b_x2, b_y2,
                        c("","0.1", "0.2", "0.3", "0.4", "0.5",
                          "0.6", "0.7", "0.8", "0.9", ""),
                        adj = c(1.25, -0.15),
                        col = "black",
                        cex = 1);

                   # Axis 4
                   text(b_x4, b_y4,
                        c("","0.1", "0.2", "0.3", "0.4", "0.5",
                          "0.6", "0.7", "0.8", "0.9", ""),
                        adj = c(-0.25, -0.15),
                        col = "black",
                        cex = 1);

                   # Draw triangle in two dimensions
                   points(b[, 1], b[, 2],
                          type = "l",
                          lwd = 2,
                          col = "black");

                   # Add 3-part compositional data
                   points(da[, 1], da[, 2], col = "black");
                   # Show corner titles
                   text( b[1, 1], b[1, 2] + 0.07, nam[3], cex = 1, col = "black", font = 2 );
                   text( b[2:3, 1], b[2:3, 2] - 0.07, nam[1:2], cex = 1, col = "black", font = 2 );
                   # Add contour lines
                   if ( cont.line ) {
                     contour(x1, x2, mat,
                             pt = "s",
                             # Color of contour lines
                             # Otherwise par(fg = NA) will
                             # disappear them...
                             col="black",
                             # Number of levels
                             nlevels = 10,
                             # Size of contour numbers
                             labcex = 0.8,
                             # Width of contour lines
                             lwd = 1.5,
                             add = TRUE)
                   }
                 },

                 # Legend tick lines
                 key.axes = {axis(4, col = "black")},
                 # Axes labs
                 xlab = "",
                 ylab = "",
                 # Plot limits
                 xlim = c(-0.1, 1.1),
                 ylim = c(-0.1, 1.1) )
  # Reset Plot window
}
