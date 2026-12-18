#' Quantiles of duration of speciation under protracted birth-death model of
#' diversification
#'
#' pbd_durspec_quantile computes a quantile of the duration of speciation under
#' the protracted speciation model for a given set of parameters
#'
#'
#' @param pars Vector of parameters: \cr \cr \code{pars[1]} corresponds to b (=
#' la_3 in Etienne & Rosindell R2012) = speciation initiation rate \cr
#' \code{pars[2]} corresponds to la_1 (= la_2 in Etienne & Rosindell 2012) =
#' speciation completion rate \cr \code{pars[3]} corresponds to mu_2 (= mu_i in
#' ER2012) = extinction rate of incipient species \cr
#' @param p Probability (or vector of probabilities) between 0 and 1 (e.g.
#' p = 0.5 gives the median)
#' @return The quantile(s) of the duration of speciation. For \code{p = 1}
#' this is \code{Inf} (if the completion rate is finite), and for \code{p = 0}
#' it is 0. The quantile is computed exactly by inverting the cumulative
#' density of \code{\link{pbd_durspec_cumdensity}}.
#' @author Rampal S. Etienne
#' @seealso \code{\link{pbd_durspec_density}}\cr
#' \code{\link{pbd_durspec_cumdensity}}\cr \code{\link{pbd_durspec_mean}}\cr
#' \code{\link{pbd_durspec_mode}}\cr \code{\link{pbd_durspec_moment}}\cr
#' \code{\link{pbd_durspec_var}}
#' @keywords models
#' @examples
#'  pbd_durspec_quantile(pars = c(0.5,0.3,0.1),0.5)
#'  pbd_durspec_quantile(pars = c(0.5,0.3,0.1),c(0.025,0.5,0.975))
#' @export pbd_durspec_quantile
pbd_durspec_quantile <- function(pars,p)
{
   if(!is.numeric(p) || length(p) == 0 || any(is.na(p)) || any(p < 0) || any(p > 1))
   {
      stop("p must be a probability (or vector of probabilities) between 0 and 1")
   }
   q <- rep(0, length(p))
   expdurspec <- pbd_durspec_mean(pars)
   if(!is.na(expdurspec) && expdurspec < 1E-7)
   {
      # (Nearly) instantaneous speciation completion
      return(q)
   }
   # Closed-form inverse of the cumulative density (see pbd_durspec_cumdensity).
   # Before PBD 1.7.1 the quantile was found by expanding a bracket until the
   # numerically integrated cumulative density exceeded p, which never ended
   # for p = 1 (and for p very close to 1).
   la3 <- pars[1]
   la2 <- pars[2]
   mu2 <- pars[3]
   phi <- la2 - la3 + mu2
   D <- sqrt((la2 + la3)^2 + 2*(la2 - la3) * mu2 + mu2^2)
   pos <- p > 0
   if(!is.finite(D) || !(D + phi > 0))
   {
      # No finite duration: speciation is never completed
      q[pos] <- Inf
   } else {
      pp <- p[pos]
      q[pos] <- (log1p(pp * (D - phi) / (D + phi)) - log1p(-pp)) / D
   }
   return(q)
}
