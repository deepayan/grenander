\name{grenanderDensity}
\alias{grenanderDensity}
\alias{grenanderDensityIsoreg}
\title{Grenander Estimator for a Monotone Density}
\description{
  Computes the Grenander nonparametric maximum likelihood estimator
  (NPMLE) of a monotone (non-increasing or non-decreasing) probability
  density function, or its corresponding cumulative distribution
  function.
}
\usage{
grenanderDensity(x, cdf = FALSE, concave = TRUE, offset = 0,
                 method = c("pava", "naive"))

grenanderDensityIsoreg(x, cdf = FALSE, concave = TRUE, offset = 0)
}
\arguments{
  \item{x}{
    A numeric vector of observations. After shifting by \code{offset},
    the values \code{x + offset} are assumed to be positive (i.e.,
    supported on \eqn{(0, \infty)}).
  }
  \item{cdf}{
    Logical; if \code{TRUE}, return the estimated cumulative
    distribution function (least concave majorant or greatest convex
    minorant of the empirical CDF) as a piecewise linear function via
    \code{\link[stats]{approxfun}}. If \code{FALSE} (the default),
    return the estimated density as a step function via
    \code{\link[stats]{stepfun}}.
  }
  \item{concave}{
    Logical; if \code{TRUE} (the default), compute the least concave
    majorant of the empirical CDF, yielding a non-increasing density
    estimate. If \code{FALSE}, compute the greatest convex minorant,
    yielding a non-decreasing density estimate.
  }
  \item{offset}{
    Numeric scalar shift added to \code{x} prior to estimation and
    subtracted from the resulting knots, allowing estimation on
    \eqn{(-\mathrm{offset}, \infty)}{(-offset, Inf)}.
  }
  \item{method}{
    Character string specifying the algorithm to use in
    \code{grenanderDensity}: \code{"pava"} (the default) uses the
    linear-time Pool Adjacent Violators Algorithm, while \code{"naive"}
    uses a quadratic-time slope-scanning algorithm.
  }
}
\details{
  For observations \eqn{x_1 \le \dots \le x_n}{x[1] <= ... <= x[n]} on
  \eqn{(0, \infty)}, the Grenander estimator of a non-increasing density
  is the derivative of the least concave majorant (LCM) of the empirical
  distribution function passing through \eqn{(0, 0), (x_1, 1/n), \dots,
  (x_n, 1)}{(0, 0), (x[1], 1/n), ..., (x[n], 1)}. Similarly, setting
  \code{concave = FALSE} computes the greatest convex minorant (GCM) for
  a non-decreasing density.

  \code{grenanderDensity} implements the computation in C using either
  the \eqn{O(n)} Pool Adjacent Violators Algorithm (\code{method =
  "pava"}) or a naive \eqn{O(n^2)} slope-scanning algorithm
  (\code{method = "naive"}).

  \code{grenanderDensityIsoreg} is a pure-R reference implementation
  provided for comparison and verification. It exploits the fact that
  swapping the axes of the empirical CDF places the points on an equally
  spaced vertical grid, allowing the LCM (or GCM) knots to be obtained
  via \code{\link[stats]{isoreg}} applied to the spacings of the sorted
  data. Note that \code{\link[stats]{isoreg}} currently uses an \eqn{O(n^2)}
  algorithm internally, so can be slower for large samples.
}
\value{
  If \code{cdf = FALSE}, a step function (of class \code{"stepfun"}
  from \code{\link[stats]{stepfun}}) representing the estimated
  monotone density.

  If \code{cdf = TRUE}, a function (from \code{\link[stats]{approxfun}})
  representing the estimated piecewise linear cumulative distribution
  function.
}
\references{
  Grenander, U. (1956). On the theory of mortality measurement, Part II.
  \emph{Skandinavisk Aktuarietidskrift}, 39, 125--153.
  \doi{10.1080/03461238.1956.10414944}

  de Leeuw, J., Hornik, K., and Mair, P. (2009). Isotone Optimization in
  R: Pool-Adjacent-Violators Algorithm (PAVA) and Active Set Methods.
  \emph{Journal of Statistical Software}, 32(5), 1--24.
  \doi{10.18637/jss.v032.i05}

  Groeneboom, P. and Jongbloed, G. (2014). \emph{Nonparametric
  Estimation under Shape Constraints: Estimators, Algorithms and
  Asymptotics}. Cambridge University Press.
  \doi{10.1017/CBO9781139020893}
}
\seealso{
  \code{\link[stats]{isoreg}}, \code{\link[stats]{stepfun}},
  \code{\link[stats]{approxfun}}
}
\examples{

## 1. Exponential distribution: X ~ Exp(rate)

x_exp <- rexp(500, rate = 1.5)
g_exp <- grenanderDensity(x_exp)
g_exp_ref <- grenanderDensityIsoreg(x_exp)
stopifnot(all.equal(knots(g_exp), knots(g_exp_ref)))

## Parametric MLE for Exp(rate) is rate_hat = 1 / mean(x)

rate_mle <- 1 / mean(x_exp)
grid_exp <- seq(0, max(x_exp), length.out = 300)
mle_exp <- dexp(grid_exp, rate = rate_mle)

plot(g_exp, do.points = FALSE, verticals = TRUE,
     ylim = c(0, max(g_exp(knots(g_exp)), mle_exp)),
     xlab = "x", ylab = "Density",
     main = "Exponential(1.5): Grenander vs Parametric MLE")
lines(grid_exp, mle_exp, col = "red", lwd = 2)
legend("topright",
       legend = c("Grenander (PAVA)", "Exponential MLE"),
       col = c("black", "red"), lwd = c(1, 2), bty = "n")

## 2. Half-normal distribution: |X| where X ~ N(0, sigma^2)

sigma_true <- 2
x_hn <- abs(rnorm(100, mean = 0, sd = sigma_true))
g_hn <- grenanderDensity(x_hn)

## Parametric MLE for half-normal scale is sqrt(mean(x^2))

sigma_mle <- sqrt(mean(x_hn^2))
grid_hn <- seq(0, max(x_hn), length.out = 300)
mle_hn <- 2 * dnorm(grid_hn, mean = 0, sd = sigma_mle)

plot(g_hn, do.points = FALSE, verticals = TRUE,
     ylim = c(0, max(g_hn(knots(g_hn)), mle_hn)),
     xlab = "x", ylab = "Density",
     main = "Half-Normal(sigma = 2): Grenander vs Parametric MLE")
lines(grid_hn, mle_hn, col = "blue", lwd = 2)
legend("topright",
       legend = c("Grenander (PAVA)", "Half-normal MLE"),
       col = c("black", "blue"), lwd = c(1, 2), bty = "n")

## Compare empirical CDF, Grenander CDF (LCM), and parametric MLE CDF
G_hn <- grenanderDensity(x_hn, cdf = TRUE)
mle_cdf_hn <- 2 * pnorm(grid_hn, mean = 0, sd = sigma_mle) - 1

plot(ecdf(x_hn), do.points = FALSE, verticals = TRUE,
     xlim = c(0, max(x_hn)), ylim = c(0, 1),
     xlab = "x", ylab = "CDF",
     main = "Half-Normal(sigma = 2): Empirical, Grenander, and MLE CDF")
lines(grid_hn, G_hn(grid_hn), col = "red")
lines(grid_hn, mle_cdf_hn, col = "blue")
legend("bottomright",
       legend = c("Empirical CDF", "Grenander CDF (LCM)", "Half-normal MLE CDF"),
       col = c("black", "red", "blue"), lwd = c(1, 1, 1),
       lty = c(1, 1, 1), bty = "n")
}

\keyword{nonparametric}
\keyword{smooth}
\keyword{distribution}
