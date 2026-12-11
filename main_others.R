fit_other_penalties <- local({
  grid_search <- function(seq1, seq2, fit.bic, log.scale, n.fine=0L) {
    if(length(n.fine)!=1L || !is.finite(n.fine) || n.fine!=as.integer(n.fine) ||
       (n.fine!=0L && n.fine<2L))stop("n.fine应为0或不小于2的整数。")
    cand <- list(); records <- list()
    started <- proc.time()[["elapsed"]]
    run_grid <- function(g1,g2,stage="coarse") for(v1 in g1) for(v2 in g2) {
      key <- sprintf("%.12g_%.12g",v1,v2)
      if(is.null(cand[[key]])) {
        ti <- proc.time()[["elapsed"]]
        scored <- fit.bic(v1,v2)
        seconds <- proc.time()[["elapsed"]]-ti
        cand[[key]] <<- c(list(v1=v1,v2=v2),scored)
        records[[key]] <<- data.frame(candidate=length(cand),stage=stage,v1=v1,v2=v2,
          c=scored$c,threshold=scored$threshold,BIC=as.numeric(scored$BIC),
          df=scored$df,converged=isTRUE(scored$converged),seconds=seconds)
      }
    }
    pick <- function() {
      conv <- vapply(cand,function(z)isTRUE(z$converged),logical(1))
      valid <- vapply(cand,function(z)any(is.finite(z$BIC)),logical(1))
      use <- if(any(conv&valid))cand[conv&valid]else cand[valid]
      if(!length(use))stop("无有限的 BIC 候选。")
      bic <- matrix(sapply(use,function(z)z$BIC),ncol=length(use))
      if(!any(is.finite(bic)))stop("无有限的 BIC 候选。")
      idx <- which(bic==min(bic[is.finite(bic)]),arr.ind=TRUE)[1,]
      list(v1=use[[idx[2]]]$v1,v2=use[[idx[2]]]$v2,k=unname(idx[1]))
    }
    run_grid(seq1,seq2)
    b <- pick()
    boundary <- c(b$v1%in%range(seq1),b$v2%in%range(seq2))
    fine1 <- seq1; fine2 <- seq2
    if(n.fine>0L) {
      refine <- function(grid,best) {
        i <- which.min(abs(grid-best))
        lo <- grid[max(1L,i-1L)];hi <- grid[min(length(grid),i+1L)]
        fine <- if(log.scale)exp(seq(log(lo),log(hi),length.out=n.fine))else
          seq(lo,hi,length.out=n.fine)
        fine[c(1L,n.fine)] <- c(lo,hi)
        if(i>1L && i<length(grid) && n.fine%%2L==1L)
          fine[(n.fine+1L)/2L] <- grid[i]
        fine
      }
      fine1 <- refine(seq1,b$v1); fine2 <- refine(seq2,b$v2)
      run_grid(fine1,fine2,stage="fine")
      b <- pick()
    }
    c(b,list(boundary1=boundary[1],boundary2=boundary[2],n.fits=length(cand),fine1=fine1,fine2=fine2,
      tuning=do.call(rbind,records),tuning_seconds=proc.time()[["elapsed"]]-started))
  }

  loglike <- function(n, q, K, x, L, R, d0, d1, d2, d3,Ml,Mr,Il,Ir,I,zeta.hat,g.hat){
    obs <- list(n=n,q=q,K=K,x=x,d0=d0,d1=d1,d2=d2,d3=d3,Ml=Ml,Il=Il,Ir=Ir,I=I)
    -n * observed_likelihood(zeta.hat,g.hat,obs,gradient=FALSE)$value
  }

  qfun <- function(v) {
    out<-numeric(length(v));small<-abs(v)<1e-6
    out[small]<-1-v[small]/2+v[small]^2/12
    out[!small]<-v[!small]*exp(-v[!small])/(-expm1(-v[!small]))
    out
  }

  prepare_EM_cache <- function(d) {
    if(!is.null(d$em.cache))return(d$em.cache)
    q<-if(is.null(d$q))ncol(d$x)else d$q
    K<-if(is.null(d$K))ncol(d$Il)else d$K
    left.rows<-which(d$d1==1);interval.rows<-which(d$d2==1)
    list(C.mat=if(is.null(d$C.mat))d$Il*(d$d0+d$d3)+d$Ir*(d$d1+d$d2)else d$C.mat,
      Ir.t=t(d$Ir),I.t=t(d$I),Ml.t=t(d$Ml),d1.zero=d$d1==0,d2.zero=d$d2==0,
      zero.q=numeric(q),left.rows=left.rows,interval.rows=interval.rows,
      i0=which(d$d0==1),i1=left.rows,i2=interval.rows,i3=which(d$d3==1),
      lower=c(rep(-Inf,q),rep(0,K)),parscale=c(rep(1,q),rep(1,K)))
  }

  observed_likelihood <- function(zeta,g,d,gradient=TRUE) {
    invalid<-function()list(value=Inf,g.zeta=rep(NA_real_,d$q),g.g=rep(NA_real_,d$K))
    if(any(!is.finite(c(zeta,g))) || any(g<0))return(invalid())
    eta<-drop(d$x%*%zeta);risk<-exp(eta)
    HL<-drop(d$Il%*%g);HR<-drop(d$Ir%*%g);gap<-drop(d$I%*%g)
    A<-HL*risk;B<-HR*risk;delta<-gap*risk;haz<-drop(d$Ml%*%g)
    if(is.null(d$em.cache)) {
      i0<-which(d$d0==1);i1<-which(d$d1==1);i2<-which(d$d2==1);i3<-which(d$d3==1)
    } else {
      i0<-d$em.cache$i0;i1<-d$em.cache$i1;i2<-d$em.cache$i2;i3<-d$em.cache$i3
    }
    if(any(!is.finite(c(risk,A,B,delta))) || any(haz[i0]<=0) ||
       any(B[i1]<=0) || any(delta[i2]<=0))return(invalid())
    ll<-numeric(d$n)
    if(gradient){ge<-A;gg<-crossprod(d$Il,risk)}
    if(length(i0)) {
      ll[i0]<-log(haz[i0])+eta[i0]-A[i0]
      if(gradient){ge[i0]<-A[i0]-1;gg<-gg-colSums(d$Ml[i0,,drop=FALSE]/haz[i0])}
    }
    if(length(i1)) {
      ll[i1]<-log(-expm1(-B[i1]))
      if(gradient){q1<-qfun(B[i1]);ge[i1]<--q1;gg<-gg-colSums(d$Ir[i1,,drop=FALSE]*(q1/HR[i1]))}
    }
    if(length(i2)) {
      ll[i2]<--A[i2]+log(-expm1(-delta[i2]))
      if(gradient){q2<-qfun(delta[i2]);ge[i2]<-A[i2]-q2;gg<-gg-colSums(d$I[i2,,drop=FALSE]*(q2/gap[i2]))}
    }
    ll[i3]<--A[i3]
    if(!gradient)return(list(value=-sum(ll)/d$n))
    list(value=-sum(ll)/d$n,g.zeta=drop(crossprod(d$x,ge))/d$n,g.g=drop(gg)/d$n)
  }

  function(data, penalty, lambda.range.beta=c(1e-04,0.15),
           lambda.range.theta=c(5e-04,0.15), gselo.a.range.beta=c(150,200),
           gselo.a.range.theta=c(150,200), n.coarse.lambda=10,
           n.coarse.a=10, n.fine=5, max.loops=5000, tol=1e-3,
           metrics.cache.rep=NULL) {
    if (penalty == "SCAD") penalty <- "SCAD&ALASSO"
    if (!penalty %in% c("LASSO","ALASSO","SCAD&ALASSO","MCP","SICA","SELO","GSELO"))
      stop("未知的惩罚方法。")
    fields <- c("n","p","q","K","x","L","R","d0","d1","d2","d3",
                "Ml","Mr","Il","Ir","I","g.start.rep")
    list2env(data[fields], envir=environment())
    beta0 <- data$truth$beta0
    theta0 <- data$truth$theta0
    zeta.est <- data$ini.zeta
    q1 <- q - p
    obs.data.rep <- data
    obs.data.rep$em.cache <- prepare_EM_cache(obs.data.rep)
    if (is.null(metrics.cache.rep)) {
      metrics.cache.rep <- list(beta=cov(x[,seq_len(p),drop=FALSE]),
                                theta=cov(x[,-seq_len(p),drop=FALSE]))
    }
    lamb2.seq = seq(lambda.range.theta[1], lambda.range.theta[2], length.out = n.coarse.lambda)
    lamb1.seq = seq(lambda.range.beta[1], lambda.range.beta[2], length.out = n.coarse.lambda)
    gselo.a1.seq = seq(gselo.a.range.beta[1], gselo.a.range.beta[2], length.out = n.coarse.a)
    gselo.a2.seq = seq(gselo.a.range.theta[1], gselo.a.range.theta[2], length.out = n.coarse.a)
    if (penalty %in% c("SCAD&ALASSO","ALASSO")) a = 3.7
    if (penalty == "MCP") a = 3
    if (penalty == "SICA") a = 0.2
    if (penalty == "SELO") a = 0.1


    PICPenEM <- function(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, ini.zeta, lambda, penalty, weight = rep(1,
        q), a = NULL, ppsi = NULL, sigma = 1e-04, obs.data = NULL, cache=NULL) {
        if (is.null(obs.data)) obs.data <- obs.data.rep
        ini.g <- g.start.rep
        ini.tk = 2
        tk = ini.tk
        alpha = 0.8
        max.tk = 1e+08
        loops = 0
        tk.final = NA_real_
        diff.xi = 100
        zeta.hat = ini.zeta
        g.hat = ini.g
        w.fixed <- weight
        pen_value <- function(z) {
            t <- abs(z)
            if (penalty %in% c("LASSO", "ALASSO")) {
                v <- lambda * w.fixed * t
                v[t == 0] <- 0
                return(sum(v))
            }
            if (penalty == "SCAD")
                return(sum(lambda * ifelse(t <= lambda, t, ifelse(t <= a * lambda, lambda + (a * lambda * (t - lambda) -
                    (t^2 - lambda^2)/2)/((a - 1) * lambda), lambda * (a + 1)/2))))
            if (penalty == "MCP")
                return(sum(ifelse(t <= a * lambda, lambda * t - t^2/(2 * a), a * lambda^2/2)))
            if (penalty == "SICA")
                return(sum(lambda * (a + 1) * t/(a + t)))
            if (penalty == "SELO")
                return(sum(lambda * log((2 * t + a)/(t + a))/log(2)))
            if (penalty == "GSELO")
                return(sum(lambda * (1 - exp(-ppsi * z^2))))
        }
        if (is.null(obs.data)) stop("EM-ST的观测目标有效性检查需要obs.data。")
        if(is.null(cache))cache<-prepare_EM_cache(obs.data)
        Phi.old = observed_likelihood(zeta.hat, g.hat, obs.data,gradient=FALSE)$value + pen_value(zeta.hat)
        if (!is.finite(Phi.old)) stop("初始观测惩罚目标非有限。")
        profile_ratio = function(U, D) {
            ans = U/D
            ans[U == 0 & D == 0] = 0
            ans
        }
        C.mat = cache$C.mat
        Ir.t = cache$Ir.t; I.t = cache$I.t; Ml.t = cache$Ml.t
        d1.zero = cache$d1.zero; d2.zero = cache$d2.zero
        zero.q = cache$zero.q
        left.rows = cache$left.rows; interval.rows = cache$interval.rows
        estep.needed = TRUE
        estep.fail = FALSE
        Q_eta = function(eta,g,risk.eta=exp(eta),D=NULL) {
            if(is.null(D))D<-crossprod(C.mat,risk.eta)
            D = as.vector(D)
            active.U = Uout > 0
            if (any(!is.finite(D[active.U])) || any(D[active.U] <= 0)) return(Inf)
            log.term = sum(Uout[active.U] * (log(Uout[active.U]) - log(D[active.U])))
            -(sum(count * eta) + log.term - sum(Uout))/n
        }
        while (diff.xi >= tol && loops < max.loops && tk <= max.tk) {
            if (estep.needed) {
                xz = x %*% zeta.hat
                risk = exp(as.vector(xz))
                Ir.g = as.vector(Ir %*% g.hat)
                BB = Ir.g * risk
                gap = as.vector(I %*% g.hat)
                delta = gap * risk
                dz = -expm1(-BB)
                dz[d1.zero] = 1
                dz[which(dz == 0)] = 0.001
                dw0 = -expm1(-delta)
                dw0[d2.zero] = 1
                dw0[which(dw0 == 0)] = 0.001
                E.Z = as.vector(d1 * BB/dz)
                E.W = as.vector(d2 * delta/dw0)
                E.Zil = matrix(0, n, K); E.Wil = matrix(0, n, K)
                if (length(left.rows))
                    E.Zil[left.rows, ] = (t(Ir.t * as.vector(g.hat))[left.rows, , drop=FALSE]/Ir.g[left.rows]) * E.Z[left.rows]
                if (length(interval.rows))
                    E.Wil[interval.rows, ] = (t(I.t * as.vector(g.hat))[interval.rows, , drop=FALSE]/gap[interval.rows]) * E.W[interval.rows]
                Mlg = as.vector(Ml %*% g.hat)
                Mlg[Mlg == 0] <- 0.001
                E.Uil <- d0 * t(Ml.t * as.vector(g.hat))/Mlg
                Uout = colSums(E.Uil + E.Zil + E.Wil)
                EE <- C.mat * risk
                denom <- colSums(EE)
                count = d0 + E.Z + E.W
                g.old = profile_ratio(Uout, denom)
                l_p <- -crossprod(x, count - EE %*% g.old)/n
                if (penalty == "SCAD") {
                    weight = (abs(zeta.hat) <= lambda) + (a * lambda - abs(zeta.hat)) * (a * lambda > abs(zeta.hat))/(lambda *
                      (a - 1)) * (abs(zeta.hat) > lambda)
                }
                else if (penalty == "MCP") {
                    weight = (abs(zeta.hat) <= a * lambda) * ((a * lambda - abs(zeta.hat))/(a * lambda))
                }
                else if (penalty == "SICA") {
                    weight = (a * (a + 1))/(a + abs(zeta.hat))^2
                }
                else if (penalty == "SELO") {
                    weight = a * (log(2) * (abs(zeta.hat) + a) * (2 * abs(zeta.hat) + a))^(-1)
                }
                else if (penalty == "GSELO") {
                    weight = 2 * ppsi * abs(zeta.hat) * exp(-ppsi * zeta.hat^2)
                }
                estep.needed = FALSE
                if (any(!is.finite(l_p))) {
                    estep.fail = TRUE
                    break
                }
                Fold = Q_eta(xz, g.old) + pen_value(zeta.hat)
                lams = lambda * weight
            }
            zeta_tilde <- zeta.hat - l_p/tk
            zeta.est = pmax(zero.q, (abs(zeta_tilde) - lams/tk)) * sign(zeta_tilde)
            eta.est = x %*% zeta.est
            risk.est = exp(eta.est)
            D.est = crossprod(C.mat, risk.est)
            g.est = profile_ratio(Uout, D.est)
            diff_z = zeta.est - zeta.hat
            Fnew = Q_eta(eta.est,g.est,risk.est,D=D.est) + pen_value(zeta.est)
            if (all(is.finite(c(zeta.est, g.est, Fnew, Fold))) && all(g.est >= 0) && Fnew <= Fold - sigma * tk/2 *
                sum(diff_z^2)) {
                Phi.new = observed_likelihood(zeta.est, g.est, obs.data,gradient=FALSE)$value + pen_value(zeta.est)
                if (!is.finite(Phi.new)) {
                    estep.fail = TRUE
                    break
                }
                diff.xi = max(max(abs(zeta.est - zeta.hat)), max(abs(g.est - g.hat)))
                tk.final = tk
                zeta.hat = zeta.est
                g.hat = g.est
                loops = loops + 1
                estep.needed = TRUE
                tk = max(ini.tk, tk * alpha)
            }
            else {
                tk = tk/alpha
            }
        }
        return(list(zeta.hat = zeta.hat, g.hat = g.hat, loops = loops, tk = tk, tk.final = tk.final, converged = (diff.xi < tol && !estep.fail)))
    }

    if (penalty == "LASSO") {
      weight = rep(1, q)
      fit.bic.LASSO = function(lamb1.LASSO, lamb2.LASSO) {
        lambda.LASSO = c(rep(lamb1.LASSO, p), rep(lamb2.LASSO, q1))
        re.BIC.LASSO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.LASSO, penalty="LASSO", weight=weight)
        zeta.BIC.LASSO = re.BIC.LASSO$zeta.hat
        g.BIC.LASSO = re.BIC.LASSO$g.hat
        zeta.BIC.LASSO[abs(zeta.BIC.LASSO) < 0.05] = 0
        df = length(zeta.BIC.LASSO[zeta.BIC.LASSO != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.LASSO, g.BIC.LASSO)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.LASSO$converged,df=df,c=NA_real_,threshold=.05)
      }
      tune.LASSO = grid_search(lamb1.seq, lamb2.seq, fit.bic.LASSO, log.scale = FALSE, n.fine = n.fine)
      lambda1.LASSO = tune.LASSO$v1
      lambda2.LASSO = tune.LASSO$v2
      lamb.LASSO = c(rep(lambda1.LASSO, p), rep(lambda2.LASSO, q1))
      t0.LASSO = proc.time()[["elapsed"]]
      resu.LASSO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.LASSO, penalty="LASSO", weight=weight)
      time.LASSO = proc.time()[["elapsed"]] - t0.LASSO
      zeta.est.LASSO = resu.LASSO$zeta.hat
      g.est.LASSO = resu.LASSO$g.hat
      loops.LASSO = resu.LASSO$loops
      conv.LASSO = resu.LASSO$converged
      tk.LASSO = resu.LASSO$tk.final
      zeta.est.LASSO[abs(zeta.est.LASSO) < 0.05] = 0
      b.est.LASSO = zeta.est.LASSO[1:p]
      the.est.LASSO = zeta.est.LASSO[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.LASSO <- matrix(c(b.est.LASSO - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.LASSO - beta0), 1, p))
      MSEt.LASSO <- matrix(c(the.est.LASSO - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.LASSO - theta0), 1, q1))
      TPb.LASSO <- sum(as.numeric(b.est.LASSO[beta0 != 0] != 0))
      TPt.LASSO <- sum(as.numeric(the.est.LASSO[theta0 != 0] != 0))
      FPb.LASSO <- sum(as.numeric(b.est.LASSO[beta0 == 0] != 0))
      FPt.LASSO <- sum(as.numeric(the.est.LASSO[theta0 == 0] != 0))
      TPPt.LASSO <- sum(as.numeric(the.est.LASSO[theta0 != 0] != 0))/(sum(theta0 != 0))
      FPPt.LASSO <- sum(as.numeric(the.est.LASSO[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      Nb.select = 1 * (b.est.LASSO != 0)
      Nt.select = 1 * (the.est.LASSO != 0)
      res = list(zeta.est.LASSO = zeta.est.LASSO, g.est.LASSO = g.est.LASSO, loops.LASSO = loops.LASSO, conv.LASSO = conv.LASSO, MSEb.LASSO = MSEb.LASSO, MSEt.LASSO = MSEt.LASSO,
          TPb.LASSO = TPb.LASSO, TPt.LASSO = TPt.LASSO, FPb.LASSO = FPb.LASSO, FPt.LASSO = FPt.LASSO, FPPt.LASSO = FPPt.LASSO, TPPt.LASSO = TPPt.LASSO,
          Nb.select.LASSO = Nb.select, Nt.select.LASSO = Nt.select, lambda1.LASSO = lambda1.LASSO, lambda2.LASSO = lambda2.LASSO)
    }
    if (penalty %in% c("SCAD&ALASSO","ALASSO")) {
      fit.bic.SCAD = function(lamb1.SCAD, lamb2.SCAD) {
        lambda.SCAD = c(rep(lamb1.SCAD, p), rep(lamb2.SCAD, q1))
        re.BIC.SCAD = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.SCAD, penalty="SCAD", a=a)
        zeta.BIC.SCAD = re.BIC.SCAD$zeta.hat
        g.BIC.SCAD = re.BIC.SCAD$g.hat
        zeta.BIC.SCAD[abs(zeta.BIC.SCAD) < 0.001] = 0
        df = length(zeta.BIC.SCAD[zeta.BIC.SCAD != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.SCAD, g.BIC.SCAD)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.SCAD$converged,df=df,c=NA_real_,threshold=.001)
      }
      tune.SCAD = grid_search(lamb1.seq, lamb2.seq, fit.bic.SCAD, log.scale = FALSE, n.fine = n.fine)
      lambda1.SCAD = tune.SCAD$v1
      lambda2.SCAD = tune.SCAD$v2
      lamb.SCAD = c(rep(lambda1.SCAD, p), rep(lambda2.SCAD, q1))
      t0.SCAD = proc.time()[["elapsed"]]
      resu.SCAD = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.SCAD, penalty="SCAD", a=a)
      time.SCAD = proc.time()[["elapsed"]] - t0.SCAD
      zeta.est.SCAD = resu.SCAD$zeta.hat
      g.est.SCAD = resu.SCAD$g.hat
      loops.SCAD = resu.SCAD$loops
      conv.SCAD = resu.SCAD$converged
      tk.SCAD = resu.SCAD$tk.final
      zeta.est.SCAD[abs(zeta.est.SCAD) < 0.001] = 0
      b.est.SCAD = zeta.est.SCAD[1:p]
      the.est.SCAD = zeta.est.SCAD[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.SCAD <- matrix(c(b.est.SCAD - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.SCAD - beta0), 1, p))
      MSEt.SCAD <- matrix(c(the.est.SCAD - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.SCAD - theta0), 1, q1))
      TPb.SCAD <- sum(as.numeric(b.est.SCAD[beta0 != 0] != 0))
      TPt.SCAD <- sum(as.numeric(the.est.SCAD[theta0 != 0] != 0))
      FPb.SCAD <- sum(as.numeric(b.est.SCAD[beta0 == 0] != 0))
      FPt.SCAD <- sum(as.numeric(the.est.SCAD[theta0 == 0] != 0))
      TPPt.SCAD <- sum(as.numeric(the.est.SCAD[theta0 != 0] != 0))/(sum(theta0 != 0))
      FPPt.SCAD <- sum(as.numeric(the.est.SCAD[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      Nb.select.SCAD = 1 * (b.est.SCAD != 0)
      Nt.select.SCAD = 1 * (the.est.SCAD != 0)
      res = list(zeta.est.SCAD = zeta.est.SCAD, g.est.SCAD = g.est.SCAD, loops.SCAD = loops.SCAD, conv.SCAD = conv.SCAD, MSEb.SCAD = MSEb.SCAD, MSEt.SCAD = MSEt.SCAD,
          TPb.SCAD = TPb.SCAD, TPt.SCAD = TPt.SCAD, FPb.SCAD = FPb.SCAD, FPt.SCAD = FPt.SCAD, Nb.select.SCAD = Nb.select.SCAD, Nt.select.SCAD = Nt.select.SCAD,
          FPPt.SCAD = FPPt.SCAD, TPPt.SCAD = TPPt.SCAD, lambda1.SCAD = lambda1.SCAD, lambda2.SCAD = lambda2.SCAD, tk.SCAD = tk.SCAD)
      weight.ALASSO = 1/pmax(abs(zeta.est.SCAD), 0.02)
      ttA1 = Sys.time()
      fit.bic.ALASSO = function(lamb1.ALASSO, lamb2.ALASSO) {
        lambda.ALASSO = c(rep(lamb1.ALASSO, p), rep(lamb2.ALASSO, q1))
        re.BIC.ALASSO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.ALASSO, penalty="ALASSO", weight=weight.ALASSO)
        zeta.BIC.ALASSO = re.BIC.ALASSO$zeta.hat
        g.BIC.ALASSO = re.BIC.ALASSO$g.hat
        zeta.BIC.ALASSO[abs(zeta.BIC.ALASSO) < 0.001] = 0
        df = length(zeta.BIC.ALASSO[zeta.BIC.ALASSO != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.ALASSO, g.BIC.ALASSO)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.ALASSO$converged,df=df,c=NA_real_,threshold=.001)
      }
      tune.ALASSO = grid_search(lamb1.seq, lamb2.seq, fit.bic.ALASSO, log.scale = FALSE, n.fine = n.fine)
      ttA2 = Sys.time()
      tttA1 <- as.numeric(difftime(ttA2, ttA1, units = "secs"))
      ttA3 = Sys.time()
      lambda1.ALASSO = tune.ALASSO$v1
      lambda2.ALASSO = tune.ALASSO$v2
      lamb.ALASSO = c(rep(lambda1.ALASSO, p), rep(lambda2.ALASSO, q1))
      t0.ALASSO = proc.time()[["elapsed"]]
      resu.ALASSO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.ALASSO, penalty="ALASSO", weight=weight.ALASSO)
      time.ALASSO = proc.time()[["elapsed"]] - t0.ALASSO
      resu.ALASSO$weight.source = "SCAD"
      resu.ALASSO$weight = weight.ALASSO
      resu.ALASSO$pilot.zeta = zeta.est.SCAD
      zeta.est.ALASSO = resu.ALASSO$zeta.hat
      g.est.ALASSO = resu.ALASSO$g.hat
      loops.ALASSO = resu.ALASSO$loops
      conv.ALASSO = resu.ALASSO$converged
      tk.ALASSO = resu.ALASSO$tk.final
      zeta.est.ALASSO[abs(zeta.est.ALASSO) < 0.001] = 0
      b.est.ALASSO = zeta.est.ALASSO[1:p]
      the.est.ALASSO = zeta.est.ALASSO[(p + 1):q]
      ttA4 = Sys.time()
      tttA2 <- as.numeric(difftime(ttA4, ttA3, units = "secs"))
      MSEb.ALASSO <- matrix(c(b.est.ALASSO - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.ALASSO - beta0), 1, p))
      MSEt.ALASSO <- matrix(c(the.est.ALASSO - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.ALASSO - theta0), 1, q1))
      TPb.ALASSO <- sum(as.numeric(b.est.ALASSO[beta0 != 0] != 0))
      TPt.ALASSO <- sum(as.numeric(the.est.ALASSO[theta0 != 0] != 0))
      FPb.ALASSO <- sum(as.numeric(b.est.ALASSO[beta0 == 0] != 0))
      FPt.ALASSO <- sum(as.numeric(the.est.ALASSO[theta0 == 0] != 0))
      TPPt.ALASSO <- sum(as.numeric(the.est.ALASSO[theta0 != 0] != 0))/(sum(theta0 != 0))
      FPPt.ALASSO <- sum(as.numeric(the.est.ALASSO[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      Nb.select.ALASSO = 1 * (b.est.ALASSO != 0)
      Nt.select.ALASSO = 1 * (the.est.ALASSO != 0)
      res = c(res, list(zeta.est.ALASSO = zeta.est.ALASSO, g.est.ALASSO = g.est.ALASSO, loops.ALASSO = loops.ALASSO, conv.ALASSO = conv.ALASSO, MSEb.ALASSO = MSEb.ALASSO, MSEt.ALASSO = MSEt.ALASSO,
          TPb.ALASSO = TPb.ALASSO, TPt.ALASSO = TPt.ALASSO, FPb.ALASSO = FPb.ALASSO, FPt.ALASSO = FPt.ALASSO, FPPt.ALASSO = FPPt.ALASSO, TPPt.ALASSO = TPPt.ALASSO,
          Nb.select.ALASSO = Nb.select.ALASSO, Nt.select.ALASSO = Nt.select.ALASSO, lamb.ALASSO = lamb.ALASSO))
    }
    if (penalty == "MCP") {
      fit.bic.MCP = function(lamb1.MCP, lamb2.MCP) {
        lambda.MCP = c(rep(lamb1.MCP, p), rep(lamb2.MCP, q1))
        re.BIC.MCP = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.MCP, penalty="MCP", a=a)
        zeta.BIC.MCP = re.BIC.MCP$zeta.hat
        g.BIC.MCP = re.BIC.MCP$g.hat
        zeta.BIC.MCP[abs(zeta.BIC.MCP) < 0.001] = 0
        df = length(zeta.BIC.MCP[zeta.BIC.MCP != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.MCP, g.BIC.MCP)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.MCP$converged,df=df,c=NA_real_,threshold=.001)
      }
      tune.MCP = grid_search(lamb1.seq, lamb2.seq, fit.bic.MCP, log.scale = FALSE, n.fine = n.fine)
      lambda1.MCP = tune.MCP$v1
      lambda2.MCP = tune.MCP$v2
      lamb.MCP = c(rep(lambda1.MCP, p), rep(lambda2.MCP, q1))
      t0.MCP = proc.time()[["elapsed"]]
      resu.MCP = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.MCP, penalty="MCP", a=a)
      time.MCP = proc.time()[["elapsed"]] - t0.MCP
      zeta.est.MCP = resu.MCP$zeta.hat
      g.est.MCP = resu.MCP$g.hat
      loops.MCP = resu.MCP$loops
      conv.MCP = resu.MCP$converged
      tk.MCP = resu.MCP$tk.final
      zeta.est.MCP[abs(zeta.est.MCP) < 0.001] = 0
      b.est.MCP = zeta.est.MCP[1:p]
      the.est.MCP = zeta.est.MCP[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.MCP <- matrix(c(b.est.MCP - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.MCP - beta0), 1, p))
      MSEt.MCP <- matrix(c(the.est.MCP - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.MCP - theta0), 1, q1))
      TPb.MCP <- sum(as.numeric(b.est.MCP[beta0 != 0] != 0))
      TPt.MCP <- sum(as.numeric(the.est.MCP[theta0 != 0] != 0))
      FPb.MCP <- sum(as.numeric(b.est.MCP[beta0 == 0] != 0))
      FPt.MCP <- sum(as.numeric(the.est.MCP[theta0 == 0] != 0))
      FPPt.MCP <- sum(as.numeric(the.est.MCP[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      TPPt.MCP <- sum(as.numeric(the.est.MCP[theta0 != 0] != 0))/(sum(theta0 != 0))
      Nb.select = 1 * (b.est.MCP != 0)
      Nt.select = 1 * (the.est.MCP != 0)
      res = list(zeta.est.MCP = zeta.est.MCP, g.est.MCP = g.est.MCP, loops.MCP = loops.MCP, conv.MCP = conv.MCP, MSEb.MCP = MSEb.MCP, MSEt.MCP = MSEt.MCP,
          TPb.MCP = TPb.MCP, TPt.MCP = TPt.MCP, FPb.MCP = FPb.MCP, FPt.MCP = FPt.MCP, Nb.select = Nb.select, Nt.select = Nt.select,
          FPPt.MCP = FPPt.MCP, TPPt.MCP = TPPt.MCP, lambda1.MCP = lambda1.MCP, lambda2.MCP = lambda2.MCP, tk.MCP = tk.MCP)
    }
    if (penalty == "SICA") {
      fit.bic.SICA = function(lamb1.SICA, lamb2.SICA) {
        lambda.SICA = c(rep(lamb1.SICA, p), rep(lamb2.SICA, q1))
        re.BIC.SICA = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.SICA, penalty="SICA", a=a)
        zeta.BIC.SICA = re.BIC.SICA$zeta.hat
        g.BIC.SICA = re.BIC.SICA$g.hat
        zeta.BIC.SICA[abs(zeta.BIC.SICA) < 0.001] = 0
        df = length(zeta.BIC.SICA[zeta.BIC.SICA != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.SICA, g.BIC.SICA)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.SICA$converged,df=df,c=NA_real_,threshold=.001)
      }
      tune.SICA = grid_search(lamb1.seq, lamb2.seq, fit.bic.SICA, log.scale = FALSE, n.fine = n.fine)
      lambda1.SICA = tune.SICA$v1
      lambda2.SICA = tune.SICA$v2
      lamb.SICA = c(rep(lambda1.SICA, p), rep(lambda2.SICA, q1))
      t0.SICA = proc.time()[["elapsed"]]
      resu.SICA = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.SICA, penalty="SICA", a=a)
      time.SICA = proc.time()[["elapsed"]] - t0.SICA
      zeta.est.SICA = resu.SICA$zeta.hat
      g.est.SICA = resu.SICA$g.hat
      loops.SICA = resu.SICA$loops
      conv.SICA = resu.SICA$converged
      tk.SICA = resu.SICA$tk.final
      zeta.est.SICA[abs(zeta.est.SICA) < 0.001] = 0
      b.est.SICA = zeta.est.SICA[1:p]
      the.est.SICA = zeta.est.SICA[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.SICA <- matrix(c(b.est.SICA - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.SICA - beta0), 1, p))
      MSEt.SICA <- matrix(c(the.est.SICA - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.SICA - theta0), 1, q1))
      TPb.SICA <- sum(as.numeric(b.est.SICA[beta0 != 0] != 0))
      TPt.SICA <- sum(as.numeric(the.est.SICA[theta0 != 0] != 0))
      FPb.SICA <- sum(as.numeric(b.est.SICA[beta0 == 0] != 0))
      FPt.SICA <- sum(as.numeric(the.est.SICA[theta0 == 0] != 0))
      FPPt.SICA <- sum(as.numeric(the.est.SICA[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      TPPt.SICA <- sum(as.numeric(the.est.SICA[theta0 != 0] != 0))/(sum(theta0 != 0))
      Nb.select = 1 * (b.est.SICA != 0)
      Nt.select = 1 * (the.est.SICA != 0)
      res = list(zeta.est.SICA = zeta.est.SICA, g.est.SICA = g.est.SICA, loops.SICA = loops.SICA, conv.SICA = conv.SICA, MSEb.SICA = MSEb.SICA, MSEt.SICA = MSEt.SICA,
          TPb.SICA = TPb.SICA, TPt.SICA = TPt.SICA, FPb.SICA = FPb.SICA, FPt.SICA = FPt.SICA, Nb.select = Nb.select, Nt.select = Nt.select,
          FPPt.SICA = FPPt.SICA, TPPt.SICA = TPPt.SICA, lambda1.SICA = lambda1.SICA, lambda2.SICA = lambda2.SICA, tk.SICA = tk.SICA)
    }
    if (penalty == "SELO") {
      fit.bic.SELO = function(lamb1.SELO, lamb2.SELO) {
        lambda.SELO = c(rep(lamb1.SELO, p), rep(lamb2.SELO, q1))
        re.BIC.SELO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda.SELO, penalty="SELO", a=a)
        zeta.BIC.SELO = re.BIC.SELO$zeta.hat
        g.BIC.SELO = re.BIC.SELO$g.hat
        zeta.BIC.SELO[abs(zeta.BIC.SELO) < 0.001] = 0
        df = length(zeta.BIC.SELO[zeta.BIC.SELO != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.SELO, g.BIC.SELO)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.SELO$converged,df=df,c=NA_real_,threshold=.001)
      }
      tune.SELO = grid_search(lamb1.seq, lamb2.seq, fit.bic.SELO, log.scale = FALSE, n.fine = n.fine)
      lambda1.SELO = tune.SELO$v1
      lambda2.SELO = tune.SELO$v2
      lamb.SELO = c(rep(lambda1.SELO, p), rep(lambda2.SELO, q1))
      t0.SELO = proc.time()[["elapsed"]]
      resu.SELO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lamb.SELO, penalty="SELO", a=a)
      time.SELO = proc.time()[["elapsed"]] - t0.SELO
      zeta.est.SELO = resu.SELO$zeta.hat
      g.est.SELO = resu.SELO$g.hat
      loops.SELO = resu.SELO$loops
      conv.SELO = resu.SELO$converged
      tk.SELO = resu.SELO$tk.final
      zeta.est.SELO[abs(zeta.est.SELO) < 0.001] = 0
      b.est.SELO = zeta.est.SELO[1:p]
      the.est.SELO = zeta.est.SELO[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.SELO <- matrix(c(b.est.SELO - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.SELO - beta0), 1, p))
      MSEt.SELO <- matrix(c(the.est.SELO - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.SELO - theta0), 1, q1))
      TPb.SELO <- sum(as.numeric(b.est.SELO[beta0 != 0] != 0))
      TPt.SELO <- sum(as.numeric(the.est.SELO[theta0 != 0] != 0))
      FPb.SELO <- sum(as.numeric(b.est.SELO[beta0 == 0] != 0))
      FPt.SELO <- sum(as.numeric(the.est.SELO[theta0 == 0] != 0))
      FPPt.SELO <- sum(as.numeric(the.est.SELO[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      TPPt.SELO <- sum(as.numeric(the.est.SELO[theta0 != 0] != 0))/(sum(theta0 != 0))
      Nb.select = 1 * (b.est.SELO != 0)
      Nt.select = 1 * (the.est.SELO != 0)
      res = list(zeta.est.SELO = zeta.est.SELO, g.est.SELO = g.est.SELO, loops.SELO = loops.SELO, conv.SELO = conv.SELO, MSEb.SELO = MSEb.SELO, MSEt.SELO = MSEt.SELO,
          TPb.SELO = TPb.SELO, TPt.SELO = TPt.SELO, FPb.SELO = FPb.SELO, FPt.SELO = FPt.SELO, Nb.select = Nb.select, Nt.select = Nt.select,
          FPPt.SELO = FPPt.SELO, TPPt.SELO = TPPt.SELO, lambda1.SELO = lambda1.SELO, lambda2.SELO = lambda2.SELO, tk.SELO = tk.SELO)
    }
    if (penalty == "GSELO") {
      lambda = log(sum(d0 == 1) + sum(d1 == 1) + sum(d2 == 1))/n
      fit.bic.GSELO = function(a1.GSELO, a2.GSELO) {
        a.GSELO = c(rep(a1.GSELO, p), rep(a2.GSELO, q1))
        re.BIC.GSELO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
            lambda=lambda, penalty="GSELO", ppsi=a.GSELO)
        zeta.BIC.GSELO = re.BIC.GSELO$zeta.hat
        g.BIC.GSELO = re.BIC.GSELO$g.hat
        zeta.BIC.GSELO[abs(zeta.BIC.GSELO) < 0.02] = 0
        df = length(zeta.BIC.GSELO[zeta.BIC.GSELO != 0])
        loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.GSELO, g.BIC.GSELO)
        list(BIC = -2 * loglike.BIC + df * log(n), converged = re.BIC.GSELO$converged,df=df,c=NA_real_,threshold=.02)
      }
      tune.GSELO = grid_search(gselo.a1.seq, gselo.a2.seq, fit.bic.GSELO, log.scale = FALSE, n.fine = n.fine)
      a1.GSELO = tune.GSELO$v1
      a2.GSELO = tune.GSELO$v2
      a.GSELO = c(rep(a1.GSELO, p), rep(a2.GSELO, q1))
      t0.GSELO = proc.time()[["elapsed"]]
      resu.GSELO = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lambda, penalty="GSELO", ppsi=a.GSELO)
      time.GSELO = proc.time()[["elapsed"]] - t0.GSELO
      zeta.est.GSELO = resu.GSELO$zeta.hat
      g.est.GSELO = resu.GSELO$g.hat
      loops.GSELO = resu.GSELO$loops
      conv.GSELO = resu.GSELO$converged
      tk.GSELO = resu.GSELO$tk.final
      zeta.est.GSELO[abs(zeta.est.GSELO) < 0.02] = 0
      b.est.GSELO = zeta.est.GSELO[1:p]
      the.est.GSELO = zeta.est.GSELO[(p + 1):q]
      VarCovM_b = metrics.cache.rep$beta
      VarCovM_t = metrics.cache.rep$theta
      MSEb.GSELO <- matrix(c(b.est.GSELO - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.GSELO - beta0), 1, p))
      MSEt.GSELO <- matrix(c(the.est.GSELO - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.GSELO - theta0),
          1, q1))
      TPb.GSELO <- sum(as.numeric(b.est.GSELO[beta0 != 0] != 0))
      TPt.GSELO <- sum(as.numeric(the.est.GSELO[theta0 != 0] != 0))
      FPb.GSELO <- sum(as.numeric(b.est.GSELO[beta0 == 0] != 0))
      FPt.GSELO <- sum(as.numeric(the.est.GSELO[theta0 == 0] != 0))
      TPPt.GSELO <- sum(as.numeric(the.est.GSELO[theta0 != 0] != 0))/(sum(theta0 != 0))
      FPPt.GSELO <- sum(as.numeric(the.est.GSELO[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
      Nb.select = 1 * (b.est.GSELO != 0)
      Nt.select = 1 * (the.est.GSELO != 0)
      res = list(zeta.est.GSELO = zeta.est.GSELO, g.est.GSELO = g.est.GSELO, loops.GSELO = loops.GSELO, conv.GSELO = conv.GSELO, MSEb.GSELO = MSEb.GSELO,
          MSEt.GSELO = MSEt.GSELO, TPb.GSELO = TPb.GSELO, TPt.GSELO = TPt.GSELO, FPb.GSELO = FPb.GSELO, FPt.GSELO = FPt.GSELO,
          Nb.select = Nb.select, tk.GSELO = tk.GSELO, Nt.select = Nt.select, FPPt.GSELO = FPPt.GSELO, TPPt.GSELO = TPPt.GSELO,
          a1.GSELO = a1.GSELO, a2.GSELO = a2.GSELO)
    }
    for (tn in ls(pattern = "^tune\\.")) {
      mth <- sub("^tune\\.", "", tn); tv <- get(tn)
      res[[paste0("boundary1.", mth)]] <- tv$boundary1
      res[[paste0("boundary2.", mth)]] <- tv$boundary2
      res[[paste0("n.fits.", mth)]] <- tv$n.fits
      res[[paste0("time.", mth)]] <- get(paste0("time.", mth))
    }
    fits <- list()
    for (name in ls(pattern="^resu\\.")) {
      method <- sub("^resu\\.", "", name)
      fit <- get(name)
      res[[paste0("zeta.raw.",method)]] <- fit$zeta.hat
      res[[paste0("tk.",method)]] <- fit$tk.final
      res[[paste0("tk.next.",method)]] <- fit$tk
      fits[[method]] <- list(method=method,fit=fit,zeta.est=get(paste0("zeta.est.",method)),
                             tuning=get(paste0("tune.",method)),runtime=get(paste0("time.",method)))
    }
    if (penalty == "ALASSO") {
      res <- res[!grepl("[.]SCAD$",names(res))]
      fits <- fits["ALASSO"]
    }
    list(results=res, fits=fits)
  }
})
