

.prepare_x <- function(x, offset)
{
    if (!is.numeric(offset) || length(offset) != 1L || !is.finite(offset))
        stop("'offset' must be a single finite numeric value")
    x <- as.double(x) + as.double(offset)
    if (length(x) == 0L)
        stop("'x' must have positive length")
    if (any(!is.finite(x)))
        stop("'x' must contain only finite, non-missing values")
    if (any(x <= 0))
        stop("all values of 'x + offset' must be positive")
    sort(x)
}

grenanderDensity <-
    function(x, cdf = FALSE,
             concave = TRUE, offset = 0,
	     method = c("pava", "naive"))
{
    method <- match.arg(method)
    fcall <- if (method == "naive") grenander_density_naive else grenander_density_pava
    x <- .prepare_x(x, offset)
    ans <- .Call(fcall, x, as.integer(concave))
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
    x <- .prepare_x(x, offset)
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

