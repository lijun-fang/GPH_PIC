fit_mic <- local({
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

  function(data, c.grid=seq(0.1,0.5,by=0.1),
           a.range.beta=c(150,200), a.range.theta=c(150,200),
           n.coarse.a=10, n.fine=5, max.loops=5000, tol=1e-3,
           metrics.cache.rep=NULL) {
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
    a2.seq = seq(a.range.theta[1], a.range.theta[2], length.out = n.coarse.a)
    a1.seq = seq(a.range.beta[1], a.range.beta[2], length.out = n.coarse.a)

    PICPenEM <- function(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, ini.zeta, lambda, aw,
                       sigma = 1e-04, obs.data = NULL, cache=NULL) {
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
        pen_value <- function(z) sum(lambda * tanh(aw * z^2))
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
                weight = 2 * aw * abs(zeta.hat)/cosh(pmin(aw * zeta.hat^2, 350))^2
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

    lambda = log(sum(d0 == 1) + sum(d1 == 1) + sum(d2 == 1))/n
    tau.grid = c.grid*sqrt(lambda)
    fit.bic.MIC = function(a1.MIC, a2.MIC) {
      a.MIC = c(rep(a1.MIC, p), rep(a2.MIC, q1))
      re.BIC.MIC = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
          lambda=lambda, aw=a.MIC)
      zeta.raw.MIC = re.BIC.MIC$zeta.hat
      g.BIC.MIC = re.BIC.MIC$g.hat
      BIC.k = rep(NA_real_, length(c.grid))
      df.k = integer(length(c.grid))
      for (k in seq_along(c.grid)) {
          zeta.BIC.MIC = zeta.raw.MIC
          zeta.BIC.MIC[abs(zeta.BIC.MIC) < tau.grid[k]] = 0
          df = length(zeta.BIC.MIC[zeta.BIC.MIC != 0])
          df.k[k] = df
          loglike.BIC = loglike(n, q, K, x, L, R, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.BIC.MIC, g.BIC.MIC)
          BIC.k[k] = -2 * loglike.BIC + df * log(n)
      }
      list(BIC = BIC.k, converged = re.BIC.MIC$converged,df=df.k,c=c.grid,threshold=tau.grid)
    }
    tune.MIC = grid_search(a1.seq, a2.seq, fit.bic.MIC, log.scale = FALSE, n.fine = n.fine)
    a1.MIC = tune.MIC$v1
    a2.MIC = tune.MIC$v2
    c.MIC = c.grid[tune.MIC$k]
    tau.MIC = tau.grid[tune.MIC$k]
    a.MIC = c(rep(a1.MIC, p), rep(a2.MIC, q1))
    t0.MIC = proc.time()[["elapsed"]]
    resu.MIC = PICPenEM(n, q, K, x, d0, d1, d2, d3, Ml, Mr, Il, Ir, I, zeta.est,
        lambda=lambda, aw=a.MIC)
    time.MIC = proc.time()[["elapsed"]] - t0.MIC
    zeta.est.MIC = resu.MIC$zeta.hat
    g.est.MIC = resu.MIC$g.hat
    loops.MIC = resu.MIC$loops
    conv.MIC = resu.MIC$converged
    tk.MIC = resu.MIC$tk.final
    zeta.est.MIC[abs(zeta.est.MIC) < tau.MIC] = 0
    b.est.MIC = zeta.est.MIC[1:p]
    the.est.MIC = zeta.est.MIC[(p + 1):q]
    VarCovM_b = metrics.cache.rep$beta
    VarCovM_t = metrics.cache.rep$theta
    MSEb.MIC <- matrix(c(b.est.MIC - beta0), 1, p) %*% VarCovM_b %*% t(matrix(c(b.est.MIC - beta0), 1, p))
    MSEt.MIC <- matrix(c(the.est.MIC - theta0), 1, q1) %*% VarCovM_t %*% t(matrix(c(the.est.MIC - theta0), 1, q1))
    TPb.MIC <- sum(as.numeric(b.est.MIC[beta0 != 0] != 0))
    TPt.MIC <- sum(as.numeric(the.est.MIC[theta0 != 0] != 0))
    FPb.MIC <- sum(as.numeric(b.est.MIC[beta0 == 0] != 0))
    FPt.MIC <- sum(as.numeric(the.est.MIC[theta0 == 0] != 0))
    TPPt.MIC <- sum(as.numeric(the.est.MIC[theta0 != 0] != 0))/(sum(theta0 != 0))
    FPPt.MIC <- sum(as.numeric(the.est.MIC[theta0 == 0] == 0))/(p * (p - 1)/2 - sum(theta0 != 0))
    Nb.select = 1 * (b.est.MIC != 0)
    Nt.select = 1 * (the.est.MIC != 0)
    res = list(zeta.est.MIC = zeta.est.MIC, g.est.MIC = g.est.MIC, loops.MIC = loops.MIC, conv.MIC = conv.MIC, MSEb.MIC = MSEb.MIC,
        MSEt.MIC = MSEt.MIC, TPb.MIC = TPb.MIC, TPt.MIC = TPt.MIC, FPb.MIC = FPb.MIC, FPt.MIC = FPt.MIC, Nb.select = Nb.select,
        Nt.select = Nt.select, FPPt.MIC = FPPt.MIC, TPPt.MIC = TPPt.MIC, tk.MIC = tk.MIC, a1.MIC = a1.MIC, a2.MIC = a2.MIC, c.MIC = c.MIC, tau.MIC = tau.MIC)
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
    list(results=res, fits=fits)
  }
})
