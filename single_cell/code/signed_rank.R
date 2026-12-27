exact_signed_rank <- function(x) {
  x <- x[is.finite(x) & x!=0]; n <- length(x)
  if (!n) return(1)
  if (n>16) stop('Exact enumeration intended for small patient cohorts')
  r <- rank(abs(x),ties.method='average'); observed <- abs(sum(sign(x)*r))
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),n)))
  mean(abs(as.numeric(signs %*% r))>=observed-1e-10)
}
