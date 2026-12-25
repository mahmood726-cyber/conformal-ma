suppressMessages(library(metafor))
# Paths are relative to this script; the data folder comes from PAIRWISE70_DIR, with the same default as 01_prepare.py.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])))
P <- paste0(normalizePath(file.path(here, "..", ".."), winslash="/"), "/")
DATA <- Sys.getenv("PAIRWISE70_DIR", unset=file.path(P, "..", "..", "..", "Pairwise70", "data"))
O <- read.csv(paste0(P,"results/oos_time.csv")); A <- read.csv(paste0(P,"results/analyses.csv"))

set.seed(4242); O <- O[O$bad_year=="False",]; samp <- O[sample(nrow(O),80),]
Z <- qnorm(.975)
dl <- function(y,v){ w<-1/v; mu<-sum(w*y)/sum(w); Q<-sum(w*(y-mu)^2); C<-sum(w)-sum(w^2)/sum(w); t2<-max(0,(Q-(length(y)-1))/C); ws<-1/(v+t2); list(mu=sum(ws*y)/sum(ws), se=sqrt(1/sum(ws)), tau2=t2, k=length(y), ws=ws)}
out <- list()
for(i in seq_len(nrow(samp))){
  s <- samp[i,]; a <- A[A$review==s$review&A$group==s$group&A$number==s$number,]
  e <- new.env(); load(paste0(DATA,"/",s$review,".rda"),envir=e); d<-get(ls(e)[1],e)
  x <- d[d$Analysis.group==s$group & d$Analysis.number==s$number,]
  m <- as.numeric(x$Mean); lo<-as.numeric(x$CI.start); hi<-as.numeric(x$CI.end); yr <- as.numeric(x$Study.year)
  if(a$scale=="ratio"){ok<-is.finite(m)&is.finite(lo)&is.finite(hi)&m>0&lo>0&hi>0; y<-log(m); se<-(log(hi)-log(lo))/(2*Z)} else {ok<-is.finite(m)&is.finite(lo)&is.finite(hi); y<-m; se<-(hi-lo)/(2*Z)}
  ok <- ok&is.finite(se)&se>0; y<-y[ok]; se<-se[ok]; yr<-yr[ok]
  stopifnot(all(is.finite(yr)), sum(yr==max(yr))==1)
  li <- which.max(yr); ye<-y[-li]; ve<-se[-li]^2; yn<-y[li]; vn<-se[li]^2; m_<-length(ye)
  ctl <- list(threshold=1e-12,maxiter=10000,stepadj=0.5)
  r <- rma(ye,vi=ve,method="REML",test="z",control=ctl); rk <- rma(ye,vi=ve,method="REML",test="knha",control=ctl)
  iv <- function(mu,var_mu,t2,df){h<-qt(.975,df)*sqrt(t2+var_mu+vn); c(mu-h,mu+h)}
  M1 <- iv(r$beta,r$se^2,r$tau2,m_-1); M2 <- iv(r$beta,r$se^2,r$tau2,m_-2); M3 <- iv(r$beta,rk$se^2,r$tau2,m_-1)
  f <- dl(ye,ve); h4<-qt(.975,m_-2)*sqrt(f$tau2+f$se^2+vn); M4<-f$mu+c(-1,1)*h4
  q <- max(1,sum(f$ws*(ye-f$mu)^2)/(m_-1)); h5<-qt(.975,m_-1)*sqrt(f$tau2+q/sum(f$ws)+vn); M5<-f$mu+c(-1,1)*h5
  sc <- sapply(seq_len(m_), function(j){g<-dl(ye[-j],ve[-j]); abs(ye[j]-g$mu)/sqrt(g$tau2+g$se^2+ve[j])})
  mm <- ceiling(.95*(m_+1)); qq <- if(mm<=m_) sort(sc)[mm] else max(sc); h6<-qq*sqrt(f$tau2+f$se^2+vn); M6<-f$mu+c(-1,1)*h6
  cv <- function(I) as.numeric(I[1]<=yn & yn<=I[2])
  out[[i]] <- data.frame(review=s$review,m=m_,
    c1=cv(M1),c2=cv(M2),c3=cv(M3),c4=cv(M4),c5=cv(M5),c6=cv(M6),
    f1=s$M1_REML_t.m.1..cov,f2=s$M2_REML_t.m.2..cov,f3=s$M3_REML_HKSJ_t.m.1..cov,f4=s$M4_DL_t.m.2..cov,f5=s$M5_DL_HKSJfloor_t.m.1..cov,f6=s$M6_conformal_LOO.cov,
    w1=diff(M1)-s$M1_REML_t.m.1..w, w6=diff(M6)-s$M6_conformal_LOO.w, w4=diff(M4)-s$M4_DL_t.m.2..w)
}
R<-do.call(rbind,out); write.csv(R,"B_check.csv",row.names=FALSE)
cat("n",nrow(R),"\n"); for(j in 1:6) cat("M",j," mismatches:",sum(R[[paste0("c",j)]]!=R[[paste0("f",j)]]," cov own:",mean(R[[paste0("c",j)]])," file:",mean(R[[paste0("f",j)]]),"\n"))
cat("max width diffs",max(abs(R$w1)),max(abs(R$w4)),max(abs(R$w6)),"\n")
