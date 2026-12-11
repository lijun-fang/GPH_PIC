prepare_hub_scenario <- function(p, n) {
  if (!p %in% c(10, 20)) stop("p 只能为 10 或 20。")
  if (p == 10) {
    beta0 <- c(rep(0.7, 6), rep(0, 4))
    d <- 4
  } else {
    beta0 <- c(rep(0.7, 12), rep(0, 8))
    d <- 8
  }
  p <- length(beta0)
  Theta0 <- matrix(0, nrow = p, ncol = p)
  the = -0.2
  set.seed(123)
  connected_nodes <- sample(2:p, d)
  Theta0[1, connected_nodes] <- the
  Theta0[connected_nodes, 1] <- the
  theta0 = 2 * Theta0[upper.tri(Theta0, FALSE)]
  zeta0 = c(beta0, theta0)
  q <- length(zeta0)
  n.int = 5
  order = 3
  list(p=p,n=n,beta0=beta0,Theta0=Theta0,theta0=theta0,zeta0=zeta0,
       q=q,n.int=n.int,order=order)
}

Mspline<-function(x,order,knots){


  k1=order
  m=length(knots)
  n1=m-2+k1
  t1=c(rep(1,k1)*knots[1], knots[2:(m-1)], rep(1,k1)*knots[m])

  tem1=array(rep(0,(n1+k1-1)*length(x)),dim=c(n1+k1-1, length(x)))
  for (l in k1:n1){
    tem1[l,]=(x>=t1[l] & x<t1[l+1])/(t1[l+1]-t1[l])
  }

  if (order==1){
    mbases=tem1
  }else{
    mbases=tem1
    for (ii in 1:(order-1)){
      tem=array(rep(0,(n1+k1-1-ii)*length(x)),dim=c(n1+k1-1-ii, length(x)))
      for (i in (k1-ii):n1){
        tem[i,]=(ii+1)*((x-t1[i])*mbases[i,]+(t1[i+ii+1]-x)*mbases[i+1,])/(t1[i+ii+1]-t1[i])/ii
      }
      mbases=tem
    }
  }

  return(mbases)
}

Ispline<-function(x,order,knots){

  k=order+1
  m=length(knots)
  n=m-2+k
  t=c(rep(1,k)*knots[1], knots[2:(m-1)], rep(1,k)*knots[m])

  yy1=array(rep(0,(n+k-1)*length(x)),dim=c(n+k-1, length(x)))
  for (l in k:n){
    yy1[l,]=(x>=t[l] & x<t[l+1])/(t[l+1]-t[l])
  }

  yytem1=yy1
  for (ii in 1:order){
    yytem2=array(rep(0,(n+k-1-ii)*length(x)),dim=c(n+k-1-ii, length(x)))
    for (i in (k-ii):n){
      yytem2[i,]=(ii+1)*((x-t[i])*yytem1[i,]+(t[i+ii+1]-x)*yytem1[i+1,])/(t[i+ii+1]-t[i])/ii
    }
    yytem1=yytem2
  }

  index=rep(0,length(x))
  for (i in 1:length(x)){
    index[i]=sum(t<=x[i])
  }

  yy=array(rep(0,(n-1)*length(x)),dim=c(n-1,length(x)))

  if (order==1){
    for (i in 2:n){
      yy[i-1,]=(i<index-order+1)+(i==index)*(t[i+order+1]-t[i])*yytem2[i,]/(order+1)
    }
  }else{
    for (j in 1:length(x)){
      for (i in 2:n){
        if (i<(index[j]-order+1)){
          yy[i-1,j]=1
        }else if ((i<=index[j]) && (i>=(index[j]-order+1))){
          yy[i-1,j]=(t[(i+order+1):(index[j]+order+1)]-t[i:index[j]])%*%yytem2[i:index[j],j]/(order+1)
        }else{
          yy[i-1,j]=0
        }
      }
    }
  }
  return(yy)
}

gibbs_sam <- function(n_samples, p, beta, Theta) {
  X <- matrix(0, nrow=n_samples, ncol=p)
  X[1, ] <- rnorm(p)
  for (t in 2:n_samples) {
    X[t, ] <- X[t-1, ]
    for (r in 1:p) {
      mean_r <- beta[r] + sum(Theta[r, ] * X[t, ])
      X[t, r] <- rnorm(1, mean=mean_r, sd=1)
    }
  }
  return(X)
}

generate_hub_observations <- local({
  gibbs_sam <- gibbs_sam
  function(scenario, m, tau=10, inspection.rate=4, seed.base=2000) {
    p <- scenario$p
    n <- scenario$n
    set.seed(seed.base + m)
    n_samples <- 1000 + n
    samples <- gibbs_sam(n_samples, p, scenario$beta0, scenario$Theta0)
    burn <- 1000
    x_s <- samples[(burn + 1):n_samples, ]
    x_s = scale(x_s)
    x <- t(apply(x_s, 1, function(row) {
        graph <- row %*% t(row)
        graph <- graph - diag(diag(graph))
        c(row, graph[upper.tri(graph, diag = FALSE)])
    }))
    v <- runif(n, 0, 1)
    t <- 5 * (-log(v) * (exp(x %*% scenario$zeta0))^(-1))
    exact_rate = 0.15
    obv_times <- 1 + rpois(n, 4)
    L = R = numeric(n)
    d0 = d1 = d2 = d3 = rep(0, n)
    ind <- sort(sample(1:n, round(n * exact_rate), replace = FALSE))
    for (i in seq_len(n)) {
      if (i %in% ind) {
        if (t[i] <= tau) {
          L[i] <- t[i]; R[i] <- t[i]; d0[i] <- 1
        } else {
          L[i] <- tau; R[i] <- Inf; d3[i] <- 1
        }
      } else {
        time_lag <- rexp(obv_times[i], rate = inspection.rate)
        Sn <- cumsum(time_lag)
        if (any(Sn > tau)) {
          NN <- min(which(Sn > tau)) - 1L
          time_seq <- c(0, Sn[seq_len(NN)])
        } else time_seq <- c(0, Sn)
        if (length(time_seq) == 1L) {
          L[i] <- 0; R[i] <- Inf; d3[i] <- 1
        } else if (t[i] <= time_seq[2]) {
          L[i] <- 0; R[i] <- time_seq[2]; d1[i] <- 1
        } else if (t[i] <= max(time_seq)) {
          R.ind <- which(time_seq >= t[i])[1]
          L[i] <- time_seq[R.ind - 1L]; R[i] <- time_seq[R.ind]; d2[i] <- 1
        } else {
          L[i] <- max(time_seq); R[i] <- Inf; d3[i] <- 1
        }
      }
    }
    list(x=x,x_s=x_s,L=L,R=R,d0=d0,d1=d1,d2=d2,d3=d3,
         t_gen=as.vector(t),exact_flag=seq_len(n)%in%ind)
  }
})

simulate_hub_data <- local({
  Mspline <- Mspline
  Ispline <- Ispline
  generate_hub_observations <- generate_hub_observations
  function(scenario, m, tau=10, inspection.rate=4, seed.base=2000,
           max.loops=5000) {
    list2env(scenario, envir=environment())
    observations <- generate_hub_observations(scenario,m,tau,inspection.rate,seed.base)
    list2env(observations, envir=environment())
    mx = max(setdiff(c(R, L), Inf)) + 0.01
    knots = seq(0, mx, length.out = n.int + 2)
    K = order + n.int
    Ml = t(Mspline(L, order, knots))
    Mr = t(Mspline(R, order, knots))
    Il = t(Ispline(L, order, knots))
    Ir = t(Ispline(R, order, knots))
    I = matrix(0, n, K)
    I[d2 == 1, ] = Ir[d2 == 1, ] - Il[d2 == 1, ]
    g.start.rep = rexp(n.int + order, 10)
    if (sum(d0+d1+d2) <= 1) stop("n0<=1，不能使用当前MIC/GSELO设置。")
    data.rep <- list(structure="hub",p=p,n=n,q=q,K=K,n.int=n.int,order=order,m=m,
      truth=list(beta0=beta0,Theta0=Theta0,theta0=theta0,zeta0=zeta0),
      x=x,x_s=x_s,L=L,R=R,d0=d0,d1=d1,d2=d2,d3=d3,Ml=Ml,Mr=Mr,Il=Il,Ir=Ir,I=I,
      knots=knots,g.start.rep=g.start.rep,n0=sum(d0+d1+d2),
      lambda.MIC=log(sum(d0+d1+d2))/n,C.mat=Il*(d0+d3)+Ir*(d1+d2),
      followup.tau=tau,visit.rate=inspection.rate,t_gen=t_gen,exact_flag=exact_flag,
      max.loops=max.loops)
    data.rep
  }
})
