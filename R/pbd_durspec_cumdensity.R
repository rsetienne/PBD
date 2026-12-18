#' Cumulative density of duration of speciation under protracted birth-death
#' model of diversification
#'
#' pbd_durspec_cumdensity computes the cumulative density of the duration of
#' speciation under the protracted speciation model for a given set of
#' parameters
#'
#'
#' @param pars Vector of parameters: \cr \cr \code{pars[1]} corresponds to b (=
#' la_3 in Etienne & Rosindell R2012) = speciation initiation rate \cr
#' \code{pars[2]} corresponds to la_1 (= la_2 in Etienne & Rosindell 2012) =
#' speciation completion rate \cr \code{pars[3]} corresponds to mu_2 (= mu_i in
#' ER2012) = extinction rate of incipient species \cr
#' @param tau Value (or vector of values) of the duration of speciation at
#' which the cumulative density must be computed
#' @return The cumulative density of the duration of speciation (the exact
#' integral of \code{\link{pbd_durspec_density}} from 0 to \code{tau})
#' @author Rampal S. Etienne
#' @seealso \code{\link{pbd_durspec_density}}\cr
#' \code{\link{pbd_durspec_mean}}\cr \code{\link{pbd_durspec_mode}}\cr
#' \code{\link{pbd_durspec_quantile}}\cr \code{\link{pbd_durspec_moment}}\cr
#' \code{\link{pbd_durspec_var}}
#' @keywords models
#' @examples
#'  pbd_durspec_cumdensity(pars = c(0.5,0.3,0.1),3)
#' @export pbd_durspec_cumdensity
pbd_durspec_cumdensity <- function(pars,tau)
{
   # Closed form of the integral of pbd_durspec_density from 0 to tau. Before
   # PBD 1.7.1 this was computed with stats::integrate, which returned values
   # near 0 instead of 1 for tau larger than about 10^4 times the mean
   # duration of speciation.
   la3 <- pars[1]
   la2 <- pars[2]
   mu2 <- pars[3]
   if(la2 == Inf)
   {
      return(as.numeric(tau >= 0))
   }
   phi <- la2 - la3 + mu2
   D <- sqrt((la2 + la3)^2 + 2*(la2 - la3) * mu2 + mu2^2)
   if(!(D + phi > 0))
   {
      # Speciation is never completed
      return(0 * tau)
   }
   tau0 <- pmax(tau, 0)
   F <- (D + phi) * (-expm1(-D * tau0)) / (D + phi + exp(-D * tau0) * (D - phi))
   return(F)
}
