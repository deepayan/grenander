


grenanderDensityNaive <- function(x, cdf = FALSE, concave = TRUE, offset = 0)
{
    x[] <- x + offset
    ans <-
        .Call(grenander_density_naive,
              sort(x), as.integer(concave))
    names(ans) <- c("x", "y")
    ans$x <- ans$x - offset
    if (cdf)
        approxfun(x = ans$x, y = ans$y)
    else
        stepfun(x = ans$x,
                y = c(0, diff(ans$y) / diff(ans$x), 0),
                right = FALSE)
}





