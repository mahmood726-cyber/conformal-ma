suppressMessages(library(metafor))
# Paths are relative to this script; the data folder comes from PAIRWISE70_DIR, with the same default as 01_prepare.py.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])))
P <- paste0(normalizePath(file.path(here, "..", ".."), winslash="/"), "/")
DATA <- Sys.getenv("PAIRWISE70_DIR", unset=file.path(P, "..", "..", "..", "Pairwise70", "data"))
A <- read.csv(paste0(P,"results/analyses.csv")); F <- read.csv(paste0(P,"results/fits.csv"))
A <- A[A$use_A_primary=="True" | A$use_A_primary==TRUE,]
cat("primary n", nrow(A), "\n")
set.seed(777); samp <- A[sample(nrow(A), 60),]
Z <- qnorm(.975)
getdat <- function(rev,g,n){
  e <- new.env(); load(paste0(DATA,"/",rev,".rda"), envir=e); d <- get(ls(e)[1], e)
  x <- d[d$Analysis.group==g & d$Analysis.number==n,]; x }
res <- list(); symm <- c()
for(i in seq_len(nrow(samp))){
  s <- samp[i,]; x <- getdat(s$review,s$group,s$number)
  m <- as.numeric(x$Mean); lo <- as.numeric(x$CI.start); hi <- as.numeric(x$CI.end)
  if(s$scale=="ratio"){ ok <- is.finite(m)&is.finite(lo)&is.finite(hi)&m>0&lo>0&hi>0; y <- log(m); se <- (log(hi)-log(lo))/(2*Z)
     symm <- c(symm, median(abs((log(hi)-log(m))-(log(m)-log(lo)))[ok]/(log(hi)-log(lo))[ok]))
  } else { ok <- is.finite(m)&is.finite(lo)&is.finite(hi); y <- m; se <- (hi-lo)/(2*Z)
     symm <- c(symm, median(abs((hi-m)-(m-lo))[ok]/(hi-lo)[ok]))}
  ok <- ok & is.finite(se) & se>0 & is.finite(y); y <- y[ok]; se <- se[ok]; k <- length(y)
  nsub <- if("Subgroup.number" %in% names(x)) length(unique(na.omit(x$Subgroup.number))) else 0
  dup <- any(duplicated(as.character(x$Study)[ok]))
  r <- rma(y, sei=se, method="REML", test="z", control=list(threshold=1e-12,maxiter=10000,stepadj=0.5))
  tq1 <- qt(.975,k-1); tq2 <- qt(.975,k-2); h <- sqrt(r$tau2+r$se^2)
  pi1 <- c(r$beta-tq1*h, r$beta+tq1*h); pi2 <- c(r$beta-tq2*h, r$beta+tq2*h)
  rk <- rma(y, sei=se, method="REML", test="knha", control=list(threshold=1e-12,maxiter=10000,stepadj=0.5)); pk <- predict(rk)
  f <- F[F$review==s$review & F$group==s$group & F$number==s$number,]
  sig <- (r$ci.lb>0)|(r$ci.ub<0)
  res[[i]] <- data.frame(review=s$review,g=s$group,n=s$number,k=k,k_file=s$k,nsub=nsub,dup=dup,
    d_mu=abs(r$beta-f$mu), d_se=abs(r$se-f$se), d_tau2=abs(r$tau2-f$tau2), d_pi1=max(abs(pi1-c(f$pi1_lo,f$pi1_hi))), d_pi2=max(abs(pi2-c(f$pi2_lo,f$pi2_hi))),
    d_pik=max(abs(c(pk$pi.lb,pk$pi.ub)-c(f$pi1_lo_knha,f$pi1_hi_knha))),
    sig=sig, sig_f=(f$ci_lo>0|f$ci_hi<0), inc1=(pi1[1]<=0&pi1[2]>=0), inc1_f=(f$pi1_lo<=0&f$pi1_hi>=0), inc2=(pi2[1]<=0&pi2[2]>=0), inc2_f=(f$pi2_lo<=0&f$pi2_hi>=0))
}
R <- do.call(rbind,res); print(summary(R[,c("d_mu","d_se","d_tau2","d_pi1","d_pi2","d_pik")]))
cat("k mismatch", sum(R$k!=R$k_file), " nsub>1:", sum(R$nsub>1), " dup:", sum(R$dup), "\n")
cat("verdict mismatches sig:", sum(R$sig!=R$sig_f), " inc1:", sum(R$inc1!=R$inc1_f), " inc2:", sum(R$inc2!=R$inc2_f), "\n")
cat("sig n", sum(R$sig), "inc1 among sig", sum(R$sig&R$inc1), "\n")
cat("CI symmetry median rel asymmetry (max over sample):", max(symm,na.rm=TRUE), "\n")
write.csv(R, "A_check.csv", row.names=FALSE)
