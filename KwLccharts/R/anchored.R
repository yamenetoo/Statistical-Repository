# Reference R implementation of the revised paper. Legacy functions in bootcc.R
# are deliberately unchanged so the preliminary investigation can be reproduced.

.kwl_validate <- function(x) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x) | x <= 0))
    stop("Observations must be finite and strictly positive")
  invisible(x)
}
.kwl_log1mexp <- function(z) {
  out <- numeric(length(z))
  i <- z < -log(2)
  out[i] <- log1p(-exp(z[i]))
  out[!i] <- log(-expm1(z[!i]))
  out
}
.kwl_parts <- function(x, theta, a) {
  z <- theta*x
  ls <- log1p(z/(theta+1))-z
  lg <- .kwl_log1mexp(ls)
  lt <- .kwl_log1mexp(a*lg)
  i <- ls < -35
  lt[i] <- log(a)+ls[i]
  list(lg=lg, lt=lt, logg=2*log(theta)-log1p(theta)+log1p(x)-z)
}


# Stable quantile inversion in z=theta*x; equivalent to Lambert W(-1).
# The old qKwL is retained unchanged for preliminary-study reproduction.
qKwL_stable <- function(u,theta,a,b) {
  stopifnot(all(is.finite(u)),all(u>=0 & u<=1),theta>0,a>0,b>0)
  out <- numeric(length(u)); out[u==1] <- Inf
  i <- u>0 & u<1
  if (any(i)) {
    lq <- log1p(-u[i])/b
    lg <- .kwl_log1mexp(lq)/a
    t <- -.kwl_log1mexp(lg)
    tail <- lq < -35
    t[tail] <- -lq[tail]+log(a)
    lo <- rep(0,length(t)); hi <- t*(theta+1)/theta
    for (j in seq_len(70)) {
      mid <- (lo+hi)/2
      below <- mid-log1p(mid/(theta+1))<t
      lo[below] <- mid[below]; hi[!below] <- mid[!below]
    }
    out[i] <- (lo+hi)/(2*theta)
  }
  out
}
rKwL_stable <- function(n,theta,a,b) {
  qKwL_stable(pmax(stats::runif(n),.Machine$double.xmin),theta,a,b)
}

# Profile b in closed form; constrain all parameters to the declared box.
fit_KwL_profile <- function(x, lower=1e-3, upper=50) {
  .kwl_validate(x)
  stopifnot(is.finite(lower), is.finite(upper), lower>0, upper>lower)
  score <- function(z, details=FALSE) {
    theta <- exp(z[1]); a <- exp(z[2])
    p <- .kwl_parts(x,theta,a)
    s <- sum(p$lt)
    b <- min(upper,max(lower,if (s<0) -length(x)/s else upper))
    ll <- length(x)*(log(a)+log(b))+sum(p$logg)+(a-1)*sum(p$lg)+(b-1)*s
    if (details) return(c(theta=theta,a=a,b=b,logLik=ll))
    if (is.finite(ll)) -ll else 1e100
  }
  starts <- rbind(c(1,1),c(.5,1),c(2,1),c(1,2),c(1,.5))
  opts <- lapply(seq_len(nrow(starts)),function(i)
    try(stats::optim(pmin(log(upper),pmax(log(lower),log(starts[i,]))),score,
          method="L-BFGS-B",lower=rep(log(lower),2),upper=rep(log(upper),2)),silent=TRUE))
  valid <- vapply(opts,function(o) !inherits(o,"try-error") && o$convergence==0 && is.finite(o$value),logical(1))
  if (!any(valid)) stop("No converged profile-likelihood fit")
  opts <- opts[valid]
  best <- opts[[which.min(vapply(opts,function(o) o$value,numeric(1)))]]
  f <- score(best$par,TRUE)
  p <- f[1:3]
  list(theta=unname(p[1]),a=unname(p[2]),b=unname(p[3]),logLik=unname(f[4]),
       value=-unname(f[4]),boundary=any(abs(p-lower)<=1e-4*lower | abs(p-upper)<=1e-4*upper),
       converged=TRUE)
}

fit_KwL_anchored <- function(x,a,b,lower=1e-3,upper=50) {
  .kwl_validate(x)
  stopifnot(is.finite(a),is.finite(b),a>0,b>0,lower>0,upper>lower)
  objective <- function(z) {
    p <- .kwl_parts(x,exp(z),a)
    -sum(log(a)+log(b)+p$logg+(a-1)*p$lg+(b-1)*p$lt)
  }
  opt <- stats::optimize(objective,c(log(lower),log(upper)),tol=1e-9)
  z <- c(log(lower),opt$minimum,log(upper))
  i <- which.min(vapply(z,objective,numeric(1)))
  list(theta=exp(z[i]),a=a,b=b,logLik=-objective(z[i]),boundary=i!=2,converged=TRUE)
}

KwL_rank_design <- function(alpha=.0027,k=27L,B=NULL) {
  stopifnot(length(alpha)==1L,alpha>0,alpha<1,k>=1,k==as.integer(k))
  if (is.null(B)) B <- round(2*k/alpha)-1
  stopifnot(B>=2*k,B==as.integer(B))
  list(B=as.integer(B),k=as.integer(k),alpha=alpha,
       rank_probability=2*k/(B+1),marginal_ARL=(B+1)/(2*k))
}

.kwl_stat <- function(x,theta,a,b,u,method) {
  if (method=="SA") return(fit_KwL_anchored(x,a,b)$theta)
  f <- fit_KwL_profile(x)
  qKwL_stable(u,f$theta,f$a,f$b)
}
.kwl_boot_stats <- function(B,n,theta,a,b,u,method,anchor_a=a,anchor_b=b) {
  vapply(seq_len(B),function(i)
    .kwl_stat(rKwL_stable(n,theta,a,b),theta,anchor_a,anchor_b,u,method),numeric(1))
}

KwL_chart <- function(theta,a,b,n=5L,u=.05,alpha=.0027,k=27L,B=NULL,
                      method=c("SA","FR"),history=NULL) {
  method <- match.arg(method)
  if (!is.null(history)) {
    f <- fit_KwL_profile(history)
    theta <- f$theta; a <- f$a; b <- f$b
  }
  stopifnot(n>=2,n==as.integer(n),u>0,u<1,all(is.finite(c(theta,a,b))),min(theta,a,b)>0)
  d <- KwL_rank_design(alpha,k,B)
  x <- sort(.kwl_boot_stats(d$B,n,theta,a,b,u,method))
  if (length(x)!=d$B || any(!is.finite(x))) stop("Invalid statistic; cannot claim rank calibration")
  limits <- c(x[d$k],x[d$B+1L-d$k])
  display <- if (method=="SA") qKwL_stable(u,limits[2],a,b) else limits[1]
  LCL <- display
  UCL <- if (method=="SA") qKwL_stable(u,limits[1],a,b) else limits[2]
  structure(list(method=method,theta=theta,a=a,b=b,n=n,u=u,design=d,
    stat_limits=limits,LCL=LCL,UCL=UCL,ties=anyDuplicated(x)>0,
    estimated=!is.null(history)),class="KwLchart")
}

KwL_monitor <- function(chart,x) {
  if (is.vector(x)) x <- matrix(x,nrow=1)
  stopifnot(is.matrix(x),ncol(x)==chart$n)
  z <- apply(x,1,.kwl_stat,theta=chart$theta,a=chart$a,b=chart$b,u=chart$u,method=chart$method)
  q <- if (chart$method=="SA") vapply(z,function(t) qKwL_stable(chart$u,t,chart$a,chart$b),numeric(1)) else z
  data.frame(statistic=z,percentile=q,signal=z<chart$stat_limits[1] | z>chart$stat_limits[2])
}

KwL_evaluate <- function(chart,theta=chart$theta,a=chart$a,b=chart$b,
                         M=100000L,conf.level=.95) {
  z <- .kwl_boot_stats(M,chart$n,theta,a,b,chart$u,chart$method,chart$a,chart$b)
  hits <- sum(z<chart$stat_limits[1] | z>chart$stat_limits[2])
  p <- hits/M
  ci <- unname(stats::binom.test(hits,M,conf.level=conf.level)$conf.int)
  list(hits=hits,M=M,p=p,ARL=1/p,p_CI=ci,ARL_CI=rev(1/ci),MCSE=sqrt(p*(1-p)/M))
}

KwL_calibrate <- function(history,n=5L,u=.05,alpha=.0027,k=27L,B=NULL,
                           R=100L,M=20000L,mode=c("guaranteed","median"),
                           target=NULL,coverage=.9,verbose=FALSE) {
  mode <- match.arg(mode)
  stopifnot(R>=1,M>=1,coverage>0,coverage<1)
  if (is.null(target)) target <- if (mode=="median") 370 else 200
  f <- fit_KwL_profile(history); d <- KwL_rank_design(alpha,k,B)
  kmax <- min(d$k,floor(alpha*(d$B+1)/2+1e-12))
  if (kmax<1) stop("Insufficient rank resolution")
  ks <- seq_len(kmax); arls <- matrix(NA_real_,R,kmax)
  for (i in seq_len(R)) {
    ff <- fit_KwL_profile(rKwL_stable(length(history),f$theta,f$a,f$b))
    boot <- sort(.kwl_boot_stats(d$B,n,ff$theta,ff$a,ff$b,u,"SA"))
    ref <- .kwl_boot_stats(M,n,f$theta,f$a,f$b,u,"SA",ff$a,ff$b)
    arls[i,] <- vapply(ks,function(j) 1/mean(ref<boot[j] | ref>boot[d$B+1-j]),numeric(1))
    if (verbose) message("Calibration ",i,"/",R)
  }
  q <- if (mode=="median") .5 else 1-coverage
  quant <- apply(arls,2,stats::quantile,probs=q,type=1,names=FALSE)
  candidates <- ks[quant>=target]
  if (!length(candidates)) return(list(feasible=FALSE,chart=NULL,fit=f,rank=ks,bootstrap_quantile=quant))
  selected <- max(candidates)
  chart <- KwL_chart(f$theta,f$a,f$b,n,u,alpha,selected,d$B)
  chart$estimated <- TRUE
  list(feasible=TRUE,chart=chart,fit=f,alpha_prime=chart$design$rank_probability,
       rank=ks,bootstrap_quantile=quant,mode=mode,target=target)
}
