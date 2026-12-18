pbd_loglik_rhs <- function(t,x,pars)
{
   b <- pars[[1]](t,as.numeric(pars[5:length(pars)]))
   mu_g <- pars[[2]](t,as.numeric(pars[5:length(pars)]))
   la2 <- pars[[3]](t,as.numeric(pars[5:length(pars)]))
   mu_i <- pars[[4]](t,as.numeric(pars[5:length(pars)]))
   H <- x[1]
   p_i <- x[2]
   q_i <- x[3]
   q_g <- x[4]
   if(is.infinite(la2))
   {
      # no protractedness (la2 = Inf): an incipient species is good at once, so p_i, q_i and q_g are all the probability
      # that a lineage has no descendants at the present in the birth-death model with rates b and mu_g (the limit of
      # the equations below; the initial value of p_i is then 0, see pbd_ode_init())
      dH <- -H * b * (1 - p_i)
      dx <- c(dH,pbd_bd_q_rhs(p_i,b,mu_g),pbd_bd_q_rhs(q_i,b,mu_g),pbd_bd_q_rhs(q_g,b,mu_g))
      return(list(dx))
   }
   nu2 <- la2 + mu_i
   dH <- -H * b * (1 - p_i)
   dp_i <- -(nu2 + b) * p_i + la2 * q_g + mu_i + b*p_i^2
   dq_i <- -(nu2 + b) * q_i + la2 * q_g + mu_i + b*q_i^2
   dq_g <- -(mu_g + b) * q_g + mu_g + b*q_i*q_g
   dx <- c(dH,dp_i,dq_i,dq_g)
   return(list(dx))
}
