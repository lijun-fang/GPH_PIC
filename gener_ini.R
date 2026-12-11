run.all <- sys.nframe() == 0L
script.path <- if (run.all) {
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
} else {
  for (frame in rev(sys.frames())) {
    candidate <- if (!is.null(frame$ofile)) frame$ofile else frame$file
    if (is.character(candidate) && length(candidate)==1L &&
        basename(candidate)=="gener_ini.R" && file.exists(candidate)) break
    candidate <- NULL
  }
  if (is.null(candidate)) "gener_ini.R" else candidate
}
script.dir <- dirname(normalizePath(script.path,mustWork=TRUE))
sys.source(file.path(script.dir,"gener_da.R"),envir=environment())

library(glmnet)
tau <- 10
inspection.rate <- 4
n.values <- c(400,600)
mm <- 20
p.values <- c(10, 20)
lambda.min.ratio <- list(
  "400" = c("10"=0.02,    "20"=0.035),
  "600" = c("10"=0.00025, "20"=0.0225)
)

glm_one <- function(m, scenario) {
  obs <- generate_hub_observations(scenario,m,tau=tau,inspection.rate=inspection.rate)
  L <- obs$L; R <- obs$R
  n <- scenario$n
  p <- scenario$p
  r_d = ifelse(R == Inf, 0, 1)
  Y_r = ifelse(R == Inf, L, (L + R)/2)
  obs_r = cbind(time = Y_r, status = r_d)
  cox <- glmnet(obs$x, obs_r, family="cox", alpha=1, cox.ties="breslow",
                lambda.min.ratio=lambda.min.ratio[[as.character(n)]][[as.character(p)]])
  obj1 = -deviance(cox) + log(n) * cox$df
  coef.zeta1 = as.vector(cox$beta[, which.max(obj1)])
  coef.zeta1[abs(coef.zeta1) < 0.1] = 0
  coef.zeta1
}

if (run.all) {
  output.dir <- file.path(script.dir,"初值")
  if (!dir.exists(output.dir) && !dir.create(output.dir, recursive=TRUE))
    stop("无法创建初值目录：", output.dir)
  for (n in n.values) for (p in p.values) {
    scenario <- prepare_hub_scenario(p,n)
    coefficients <- sapply(seq_len(mm),glm_one,scenario=scenario)
    zeta.est <- rowMeans(coefficients)
    file <- file.path(output.dir, paste0("zeta_est_hub", p, "_n", n, ".txt"))
    write.table(zeta.est, file=file, row.names=FALSE, col.names=FALSE)
    cat("HUB", p, "n =", n, "->", file, "\n")
  }
}
