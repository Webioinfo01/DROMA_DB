suppressMessages({library(DBI); library(RSQLite); library(parallel)})
args <- commandArgs(TRUE)
NSAMP <- if (length(args) >= 1) as.integer(args[1]) else 0   # 0 = 全量
# 路径：环境变量优先，默认按本脚本在仓库里的位置推导。
# 脚本在 Input/scripts/，仓库根是它的上一级。
# Rscript 下脚本路径在 commandArgs(FALSE) 的 --file= 里。
.script_path <- (function() {
  a <- commandArgs(FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m)) return(normalizePath(sub("^--file=", "", m[1]), mustWork = FALSE))
  NA_character_
})()
REPO <- if (!is.na(.script_path)) normalizePath(file.path(dirname(.script_path), "..", ".."), mustWork = FALSE) else normalizePath(".", mustWork = FALSE)
DB <- Sys.getenv("DROMA_DB", file.path(REPO, "Input", "droma.sqlite"))
OUTDIR <- Sys.getenv("IC50_OUT", file.path(REPO, "scratch", "pilot_ic50"))
PROJ <- if (nzchar(Sys.getenv("PROJ"))) strsplit(Sys.getenv("PROJ"), ",")[[1]] else c("CCLE","CTRP2","GDSC1","GDSC2","Prism","gCSI")
CORES <- if (nzchar(Sys.getenv("CORES"))) as.integer(Sys.getenv("CORES")) else 2L

hill <- function(p, x) p[2] + (1-p[2])/(1 + 10^((x-p[3])*p[1]))

# 4 参数 Hill，多起点 L-BFGS-B（同一模型 PharmacoGx 用，但用真最小二乘）
fit_hill <- function(d, v) {
  if (length(d) < 3) return(NULL)
  x <- log10(d); y <- pmin(pmax(v/100, 0), 1)
  sst <- sum((y-mean(y))^2)
  best <- NULL
  anchor <- x[which.min(abs(y-0.5))]
  for (off in c(0, -1.5, 1.5)) {
    g <- c(1, min(y), max(-6, min(6, anchor+off)))
    r <- tryCatch(optim(g, function(p) sum((hill(p,x)-y)^2), method="L-BFGS-B",
                        lower=c(0,0,-6), upper=c(4,0.999,6),
                        control=list(maxit=300, factr=1e7)), error=function(e) NULL)
    if (!is.null(r) && all(is.finite(r$par)) && (is.null(best) || r$value < best$value)) best <- r
  }
  if (is.null(best)) return(NULL)
  list(HS=best$par[1], E_inf=100*best$par[2], EC50=10^best$par[3],
       Rsquare=if (sst > 1e-12) 1-best$value/sst else NA_real_)
}

interp <- function(d, v) {                      # 交叉验证用
  o <- order(d); d<-d[o]; v<-v[o]
  b <- which(v <= 50); if (!length(b)) return(NA_real_)
  j <- b[1]; if (j == 1) return(NA_real_)
  v0<-v[j-1]; v1<-v[j]; if (v0==v1) return(NA_real_)
  exp(log(d[j-1]) + (50-v0)/(v1-v0)*(log(d[j])-log(d[j-1])))
}

con <- dbConnect(SQLite(), DB)
for (pj in PROJ) {
  outcsv <- file.path(OUTDIR, paste0("ic50_", pj, ".csv"))
  if (file.exists(outcsv) && Sys.getenv("SKIP_EXISTING") == "1") {
    cat(sprintf("%-6s 已有全量结果，跳过\n", pj)); next
  }
  dt <- paste0(pj,"_drug_dose"); vt <- paste0(pj,"_drug_viability")
  dc <- grep("^dose", dbListFields(con,dt), value=TRUE, ignore.case=TRUE)
  vc <- grep("^dose", dbListFields(con,vt), value=TRUE, ignore.case=TRUE)
  nc <- min(length(dc),length(vc)); dc<-dc[1:nc]; vc<-vc[1:nc]
  D <- dbGetQuery(con, sprintf("SELECT cells,drugs,%s FROM %s", paste(sprintf('"%s"',dc),collapse=","), dt))
  V <- dbGetQuery(con, sprintf("SELECT cells,drugs,%s FROM %s", paste(sprintf('"%s"',vc),collapse=","), vt))
  stopifnot(identical(D$cells,V$cells), identical(D$drugs,V$drugs))
  if (NSAMP > 0 && nrow(D) > NSAMP) { set.seed(1); keep <- sample(nrow(D), NSAMP) } else keep <- seq_len(nrow(D))
  Dm <- as.matrix(D[keep, dc, drop=FALSE]); Vm <- as.matrix(V[keep, vc, drop=FALSE])
  fit_block <- function(i) {
    d <- as.numeric(Dm[i,]); v <- as.numeric(Vm[i,])
    ok <- is.finite(d) & is.finite(v) & d > 0
    if (sum(ok) < 3) return(NULL)
    d<-d[ok]; v<-v[ok]
    f <- fit_hill(d,v); if (is.null(f)) return(NULL)
    dmin<-min(d); dmax<-max(d); vmin<-min(v)
    ic50_fit <- if (f$E_inf < 50) { n<-0.5; e<-f$E_inf/100
                                    f$EC50*((n-1)/(e-n))^(1/f$HS) } else NA_real_
    cens <- "none"; val <- ic50_fit
    if (is.na(ic50_fit) || vmin > 50) { cens<-"right"; val<-dmax }
    else if (ic50_fit < dmin) { cens<-"left"; val<-dmin }
    else if (ic50_fit > dmax) { cens<-"extrapolated_high" }
    list(cell=D$cells[keep[i]], drug=D$drugs[keep[i]], n_pts=length(d),
         dmin=dmin, dmax=dmax, vmin=vmin, ic50=val, censor=cens,
         ic50_fit=ic50_fit, ic50_lin=interp(d,v), E_inf=f$E_inf, r2=f$Rsquare)
  }
  B <- 100000; blocks <- list()
  for (b0 in seq(1, nrow(Dm), by=B)) {
    b1 <- min(nrow(Dm), b0+B-1)
    rr <- mclapply(b0:b1, fit_block, mc.cores=CORES)
    rr <- rr[!sapply(rr,is.null)]
    if (length(rr)) blocks[[length(blocks)+1]] <- as.data.frame(do.call(rbind, lapply(rr, as.data.frame)))
    rm(rr); gc(verbose=FALSE)
  }
  R <- do.call(rbind, blocks)
  write.csv(R, file.path(OUTDIR, paste0("ic50_", pj, ".csv")), row.names=FALSE)
  cat(sprintf("%-6s %7d 条 | right %5.1f%% left %4.1f%% extr_high %5.1f%% | R2中位 %.3f\n",
      pj, nrow(R), 100*mean(R$censor=="right"), 100*mean(R$censor=="left"),
      100*mean(R$censor=="extrapolated_high"), median(R$r2, na.rm=TRUE)))
  rm(D,V,Dm,Vm,blocks,R); gc()
}
dbDisconnect(con)
