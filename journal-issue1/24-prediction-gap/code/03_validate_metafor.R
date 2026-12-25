# metafor reference for 03_validate_metafor.py. Usage: Rscript 03_validate_metafor.R in.csv out.csv
suppressMessages(library(metafor))
a <- commandArgs(TRUE); d <- read.csv(a[1]); out <- list()
for (id in unique(d$id)) {
  x <- d[d$id == id, ]
  fit <- function(test) {
    for (ctl in list(list(threshold = 1e-12, maxiter = 1000), list(threshold = 1e-12, maxiter = 10000, stepadj = 0.5), list(threshold = 1e-12, maxiter = 10000, stepadj = 0.1))) {
      f <- tryCatch(rma(yi = x$yi, sei = x$sei, method = "REML", test = test, control = ctl), error = function(e) NULL)
      if (!is.null(f)) return(f)
    }
    NULL
  }
  r <- fit("z"); rk <- fit("knha")
  if (is.null(r) || is.null(rk)) { message("metafor REML did not converge for id ", id); next }
  rdl <- rma(yi = x$yi, sei = x$sei, method = "DL")
  ci <- confint(r, control = list(tol = 1e-10, tau2.max = 1e6, maxiter = 10000))$random
  pk <- predict(rk)
  out[[length(out) + 1]] <- data.frame(id = id, mu = coef(r), se = r$se, tau2 = r$tau2, I2 = r$I2,
    ci_lo = r$ci.lb, ci_hi = r$ci.ub, tau2_lb = ci["tau^2", "ci.lb"], tau2_ub = ci["tau^2", "ci.ub"],
    knha_lo = rk$ci.lb, knha_hi = rk$ci.ub, pi_knha_lo = pk$pi.lb, pi_knha_hi = pk$pi.ub, tau2_dl = rdl$tau2)
}
write.csv(do.call(rbind, out), a[2], row.names = FALSE)
