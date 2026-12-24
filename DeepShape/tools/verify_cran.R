# Explicit opt-in only: loads a trusted package already installed by the researcher.
# Usage: Rscript tools/verify_cran.R PACKAGE SUFFIX param=value ...
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2)
pkg <- args[1]; suffix <- args[2]
stopifnot(grepl('^[A-Za-z][A-Za-z0-9.]*$',pkg), grepl('^[A-Za-z][A-Za-z0-9._]*$',suffix))
if (!requireNamespace(pkg, quietly=TRUE)) stop('Install and review the package in an isolated R environment first.')
pars <- list()
if (length(args)>2) for (a in args[-c(1,2)]) {
  pair <- strsplit(a,'=',fixed=TRUE)[[1]]
  stopifnot(length(pair)==2, grepl('^[A-Za-z][A-Za-z0-9._]*$',pair[1]))
  val <- as.numeric(pair[2]); stopifnot(is.finite(val)); pars[[pair[1]]] <- val
}
d <- getExportedValue(pkg,paste0('d',suffix)); p <- getExportedValue(pkg,paste0('p',suffix)); q <- getExportedValue(pkg,paste0('q',suffix))
u <- (seq_len(199)-.5)/199
x <- do.call(q,c(list(u),pars)); cdf <- do.call(p,c(list(x),pars)); pdf <- do.call(d,c(list(x),pars))
err <- max(abs(cdf-u)); ok <- all(is.finite(x)) && all(is.finite(cdf)) && all(is.finite(pdf)) && all(pdf>=0) && all(cdf>=0 & cdf<=1) && all(diff(x)>0) && all(diff(cdf)>=-1e-12) && err<1e-5
mass <- NA_real_
if (ok) {
  mass <- tryCatch(integrate(function(z) do.call(d,c(list(z),pars)), lower=-Inf, upper=Inf, rel.tol=1e-5, subdivisions=1000L)$value, error=function(e) NA_real_)
  ok <- is.finite(mass) && abs(mass-1)<2e-3
}
cat(sprintf('pdf_integral_estimate=%s; numerical screen only\n',format(mass,digits=12)))
cat(sprintf('package=%s suffix=%s version=%s passed=%s cdf_ppf_error=%.12g\n',pkg,suffix,packageVersion(pkg),ok,err))
if (!ok) quit(status=1)
