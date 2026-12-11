run.all <- sys.nframe() == 0L
script.path <- if (run.all) {
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
} else {
  for (frame in rev(sys.frames())) {
    candidate <- if (!is.null(frame$ofile)) frame$ofile else frame$file
    if (is.character(candidate) && length(candidate)==1L &&
        basename(candidate)=="simu.R" && file.exists(candidate)) break
    candidate <- NULL
  }
  if (is.null(candidate)) "simu.R" else candidate
}
script.dir <- dirname(normalizePath(script.path,mustWork=TRUE))
for (module in c("main.R","main_others.R","gener_da.R"))
  sys.source(file.path(script.dir,module), envir=environment())

p.values <- c(10, 20)
penalty.values <- c("MIC", "LASSO", "SCAD&ALASSO", "MCP", "SICA", "SELO", "GSELO")
n.values <- c(400, 600)
mm <- 100
n.cores <- 20
max.loops <- 5000
tol <- 1e-3
c.grid <- seq(0.1, 0.5, by = 0.1)
lambda.range.beta <- c(1e-04, 0.15)
lambda.range.theta <- c(5e-04, 0.15)
a.range.beta <- c(150, 200)
a.range.theta <- c(150, 200)
gselo.a.range.beta <- c(150, 200)
gselo.a.range.theta <- c(150, 200)
n.coarse.lambda <- 10
n.coarse.a <- 10
n.fine <- 5
initial.dir <- "初值"
tau <- 10
inspection.rate <- 4
seed.base <- 2000
overwrite <- FALSE
output.dir <- "results"

workflow_methods <- function(penalty) {
  switch(penalty, `SCAD&ALASSO`=c("SCAD","ALASSO"), penalty)
}

run_simulation <- function(p=10, penalty="MIC", n=400, mm=100, n.cores=1,
                           max.loops=5000, tol=1e-3, output.dir=NULL,
                           version=NULL, verbose=FALSE,
                           c.grid=seq(0.1, 0.5, by = 0.1),
                           lambda.range.beta=c(1e-04, 0.15), lambda.range.theta=c(5e-04, 0.15),
                           a.range.beta=c(150, 200), a.range.theta=c(150, 200),
                           gselo.a.range.beta=c(150, 200), gselo.a.range.theta=c(150, 200),
                           n.coarse.lambda=10, n.coarse.a=10, n.fine=5,
                           initial.dir="初值", tau=10, inspection.rate=4, seed.base=2000, overwrite=FALSE) {
  library(doParallel)
  library(doRNG)
  if (!p %in% c(10, 20)) stop("p 只能为 10 或 20。")
  if (penalty == "SCAD") penalty <- "SCAD&ALASSO"
  if (!penalty %in% c("MIC","LASSO","ALASSO","SCAD&ALASSO","MCP","SICA","SELO","GSELO")) stop("未知的惩罚方法。")
  if (mm < 1 || mm != as.integer(mm) || n.cores < 1 || n.cores != as.integer(n.cores)) stop("mm、n.cores 应为正整数。")
  methods.current <- workflow_methods(penalty)
  scenario <- prepare_hub_scenario(p,n)
  initial.file <- file.path(initial.dir,paste0("zeta_est_hub",p,"_n",n,".txt"))
  if (!file.exists(initial.file))
    stop("缺少初值文件 ",initial.file,"，请先运行 gener_ini.R。")
  zeta.est <- scan(initial.file,quiet=TRUE)
  if (length(zeta.est) != scenario$q || any(!is.finite(zeta.est)))
    stop("初值长度或数值不正确：",initial.file)
  if (!is.null(output.dir)) {
    if (!is.null(version)) output.dir <- file.path(output.dir,version)
    summary.files <- file.path(output.dir,methods.current,"summary.csv")
    for (file in summary.files) read_previous_summary(file,n,p,overwrite)
  }

  if (n.cores > 1) {
    ccl <- makeCluster(n.cores)
    on.exit({stopCluster(ccl); registerDoSEQ()}, add=TRUE)
    registerDoParallel(ccl)
  } else {
    registerDoSEQ()
  }
  xxx <- foreach(m=seq_len(mm), .packages=NULL, .errorhandling="pass",
                 .export=c("table2_metrics","prepare_metrics_cache","simulate_hub_data",
                           "fit_mic","fit_other_penalties")) %dopar% {
    data.rep <- simulate_hub_data(scenario,m,tau,inspection.rate,seed.base,max.loops)
    data.rep$ini.zeta <- zeta.est
    metrics.cache.rep <- prepare_metrics_cache(data.rep)
    if (penalty=="MIC") {
      result <- fit_mic(data.rep,c.grid,a.range.beta,a.range.theta,n.coarse.a,
                        n.fine,max.loops,tol,metrics.cache.rep)
    } else {
      result <- fit_other_penalties(data.rep,penalty,lambda.range.beta,lambda.range.theta,
                                    gselo.a.range.beta,gselo.a.range.theta,n.coarse.lambda,
                                    n.coarse.a,n.fine,max.loops,tol,metrics.cache.rep)
    }
    metrics <- lapply(result$fits, function(item) table2_metrics(item$zeta.est,data.rep))
    list(results=result$results,metrics=metrics)
  }
  failed <- vapply(xxx,inherits,logical(1),what="error")
  failures <- data.frame(m=which(failed),message=vapply(xxx[failed],conditionMessage,character(1)))
  if (any(failed)) warning(sum(failed)," 次重复失败，汇总使用成功返回估计的重复。")
  successful <- xxx[!failed]

  report <- summarize_table2(successful,n,p,methods.current)
  if (!is.null(output.dir)) {
    for (i in seq_along(summary.files))
      save_method_summary(report[i,,drop=FALSE],summary.files[i],overwrite)
  }
  list(p=p,penalty=penalty,version=version,results=lapply(successful,`[[`,"results"),
       summary=report,failures=failures,out=output.dir,method.summary=report)
}

prepare_metrics_cache <- function(d) {
  if (!is.null(d$metrics.cache)) return(d$metrics.cache)
  p <- d$p
  list(beta=cov(d$x[,seq_len(p),drop=FALSE]),theta=cov(d$x[,-seq_len(p),drop=FALSE]))
}

table2_metrics <- function(z,d) {
  p <- d$p
  beta <- z[seq_len(p)]
  theta <- z[-seq_len(p)]
  true.beta <- d$truth$beta0 != 0
  true.theta <- d$truth$theta0 != 0
  beta.error <- beta-d$truth$beta0
  Theta <- matrix(0,p,p)
  Theta[upper.tri(Theta)] <- theta/2
  Theta.error <- Theta+t(Theta)-d$truth$Theta0
  c(TPb=sum(beta[true.beta]!=0),FPb=sum(beta[!true.beta]!=0),
    mean_l1_b=sum(abs(beta.error)),mean_l2_b=sqrt(sum(beta.error^2)),
    FPPt=mean(theta[!true.theta]==0),TPPt=mean(theta[true.theta]!=0),
    mean_l1_t=max(colSums(abs(Theta.error))),mean_l2_t=sqrt(sum(Theta.error^2)))
}

summarize_table2 <- function(replicates,n,p,methods) {
  columns <- c("TPb","FPb","mean_l1_b","mean_l2_b","FPPt","TPPt","mean_l1_t","mean_l2_t")
  rows <- lapply(methods,function(method) {
    summary <- data.frame(n=n,p=p,method=method)
    for (column in columns) {
      values <- vapply(replicates,function(rep) rep$metrics[[method]][[column]],numeric(1))
      finite <- values[is.finite(values)]
      summary[[column]] <- if (length(finite)) mean(finite) else NA_real_
    }
    summary
  })
  do.call(rbind,rows)
}

read_previous_summary <- function(file,n,p,overwrite) {
  if (!file.exists(file)) return(NULL)
  previous <- read.csv(file)
  same.case <- previous$n==n & previous$p==p
  if (any(same.case) && !overwrite)
    stop("该样本量和维数的结果已存在，请另设 output.dir 或设置 overwrite=TRUE：",file)
  previous[!same.case,,drop=FALSE]
}

save_method_summary <- function(row,file,overwrite) {
  previous <- read_previous_summary(file,row$n,row$p,overwrite)
  combined <- rbind(previous,row)
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  write.csv(combined[order(combined$n,combined$p),,drop=FALSE],file,row.names=FALSE,na="NA")
}

run_selected_simulations <- function(p.values,n.values,penalty.values,output.dir,
                                     ...) {
  results <- list()
  comparison <- NULL
  penalty.values[penalty.values=="SCAD"] <- "SCAD&ALASSO"
  penalty.values <- unique(penalty.values)
  if ("SCAD&ALASSO" %in% penalty.values)
    penalty.values <- setdiff(penalty.values,"ALASSO")
  for (n in n.values) for (p in p.values) for (penalty in penalty.values) {
    cat("正在运行：n =",n,", p =",p,", penalty =",penalty,"\n")
    ans <- tryCatch(run_simulation(p=p,penalty=penalty,n=n,output.dir=output.dir,...),
      error=function(e) {
        cat("运行失败：n =",n,", p =",p,", penalty =",penalty,"：",conditionMessage(e),"\n")
        NULL
      })
    if (is.null(ans)) next
    results[[paste0("n",n,"_p",p,"_",penalty)]] <- ans
    current <- ans$method.summary
    if (is.null(current) || !nrow(current)) next
    if (!is.null(comparison)) {
      keep <- !(comparison$p==p & comparison$n==n & comparison$method %in% current$method)
      comparison <- comparison[keep,,drop=FALSE]
    }
    comparison <- rbind(comparison,current)
    if (!is.null(ans$out) && length(unique(comparison$method))>1L)
      write.csv(comparison,file.path(ans$out,"hub_all_penalties.csv"),
                row.names=FALSE,na="NA",fileEncoding="UTF-8")
    print(current)
  }
  invisible(list(results=results,comparison=comparison))
}

if (run.all) {
  run_selected_simulations(p.values,n.values,penalty.values,output.dir,
    mm=mm,n.cores=n.cores,max.loops=max.loops,tol=tol,c.grid=c.grid,
    lambda.range.beta=lambda.range.beta,lambda.range.theta=lambda.range.theta,
    a.range.beta=a.range.beta,a.range.theta=a.range.theta,
    gselo.a.range.beta=gselo.a.range.beta,gselo.a.range.theta=gselo.a.range.theta,
    n.coarse.lambda=n.coarse.lambda,n.coarse.a=n.coarse.a,n.fine=n.fine,
    initial.dir=initial.dir,tau=tau,inspection.rate=inspection.rate,
    seed.base=seed.base,overwrite=overwrite)
}
