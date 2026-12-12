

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






