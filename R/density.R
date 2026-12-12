

grenanderDensity <-
    function(x, cdf = FALSE,
             concave = TRUE, offset = 0,
	     method = c("pava", "naive"))
{
    method <- match.arg(method)
    fcall <- if (method == "naive") grenander_density_naive else grenander_density_pava
    x[] <- x + offset
    ans <- .Call(fcall, sort(x), as.integer(concave))
    names(ans) <- c("x", "y")
    ans$x <- ans$x - offset
    if (cdf)
        approxfun(x = ans$x, y = ans$y)
    else
        stepfun(x = ans$x,
                y = c(0, diff(ans$y) / diff(ans$x), 0),
                right = FALSE)
}


## Reference implementation using stats::isoreg()

grenanderDensityIsoreg <-
    function(x, cdf = FALSE, concave = TRUE, offset = 0)
{
    x <- sort(x + offset)
    n <- length(x)
    dx <- diff(c(0, x))
    iso <- if (concave) isoreg(dx) else isoreg(-dx)
    k <- iso$iKnots
    ans_x <- c(0, x[k]) - offset
    ans_y <- c(0, k / n)
    if (cdf)
        approxfun(x = ans_x, y = ans_y)
    else
        stepfun(x = ans_x,
                y = c(0, diff(ans_y) / diff(ans_x), 0),
                right = FALSE)
}

