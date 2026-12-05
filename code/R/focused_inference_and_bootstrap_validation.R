# REVIEWER49 FOCUSED CONTINUATION V2 | Copy all to RStudio Console; choose Reviewer49_FOLLOWUP_INPUTS.zip once.
# Not a certified final analysis. Previous results never recalculated.
local({
clamp01 <- function(x, eps = 1e-6) pmax(eps, pmin(1 - eps, x))
logit <- function(x) qlogis(clamp01(x))
expit <- plogis
create_dir <- function(path) { dir.create(path, recursive = TRUE, showWarnings = FALSE); normalizePath(path, mustWork = FALSE) }
save_csv <- function(x, path) { write.csv(x, file = path, row.names = FALSE, na = ""); cat("Saved:", path, "\n"); invisible(x) }
make_folds <- function(n, K = 5L) { out <- integer(n); out[sample.int(n)] <- rep(seq_len(K), length.out = n); out }

# Conditional P(T1=1,T2=1): Fréchet-compatible covariance interpolation.
# rho is a coupling strength, NOT the actual binary Pearson correlation.
paired_frechet <- function(a, b, rho) {
  stopifnot(length(a) == length(b), all(a >= 0 & a <= 1), all(b >= 0 & b <= 1), rho >= -1, rho <= 1)
  lo <- pmax(0, a + b - 1); hi <- pmin(a, b)
  joint <- if (rho >= 0) a*b + rho*(hi - a*b) else a*b + (-rho)*(lo - a*b)
  t1 <- as.integer(runif(length(a)) < a)
  pp1 <- ifelse(a > 1e-12, joint/pmax(a, 1e-12), 0)
  pp0 <- ifelse(1-a > 1e-12, (b-joint)/pmax(1-a, 1e-12), 0)
  t2 <- as.integer(runif(length(a)) < clamp01(ifelse(t1 == 1L, pp1, pp0), 0))
  list(t1 = t1, t2 = t2)
}

# Original Appendix N describes a common-uniform mixture; this implements
# those conditional marginal probabilities, not archival random draw order.
paired_shared <- function(a, b, mix = .25) {
  n <- length(a); common <- runif(n); separate <- runif(n)
  use_common <- runif(n) < mix
  list(t1 = as.integer(common < a),
       t2 = as.integer(ifelse(use_common, common, separate) < b))
}

# With binary X, 5-fold Jeffreys-smoothed conditional proportions.
fit_nuisance_binary <- function(x, y, folds) {
  n <- length(y); pred <- rep(NA_real_, n)
  for (k in sort(unique(folds))) {
    tr <- folds != k; te <- !tr
    for (xx in 0:1) {
      here <- tr & x == xx
      den <- sum(here)
      pred[te & x == xx] <- (sum(y[here]) + 0.5)/(den + 1)
    }
  }
  if (any(!is.finite(pred))) stop("Nonfinite binary nuisance probabilities")
  pred
}

# Cross-fitted bias-reduced GLM (brglm2 AS_mean); independent implementation,
# not an exact reproduction of the original spline program.
# 'spline' fits ns(age, df=3); 'linear' deliberately tests misspecification.
# Degenerate training outcomes use a Jeffreys-smoothed constant fallback.
fit_nuisance_age <- function(age, y, folds, learner = "spline") {
  n <- length(y); pred <- rep(NA_real_, n); fallback <- 0L
  for (k in sort(unique(folds))) {
    tr <- folds != k; te <- !tr
    yt <- y[tr]; xt <- age[tr]
    constant <- (sum(yt) + .5)/(length(yt) + 1)
    if (length(unique(yt)) < 2L || length(yt) < 15L) {
      pred[te] <- constant; fallback <- fallback + 1L; next
    }
    train <- data.frame(age = xt, y = yt)
    test <- data.frame(age = age[te])
    frm <- if (learner == "spline")
      y ~ splines::ns(age, df = 3, Boundary.knots = c(20, 75))
    else y ~ age
    fit <- tryCatch(suppressWarnings(stats::glm(frm, data = train,
      family = stats::binomial(), method=brglm2::brglmFit, type="AS_mean", control = stats::glm.control(maxit = 200))),
      error = function(e) NULL)
    newp <- if (is.null(fit) || !isTRUE(fit$converged) || any(!is.finite(coef(fit)))) NULL else tryCatch(suppressWarnings(
      predict(fit, newdata = test, type = "response")), error = function(e) NULL)
    if (is.null(newp) || length(newp) != sum(te) || any(!is.finite(newp))) {
      pred[te] <- constant; fallback <- fallback + 1L
    } else pred[te] <- clamp01(newp)
  }
  if (any(!is.finite(pred))) stop("Nonfinite continuous-age nuisance predictions")
  list(pred = pred, fallback_folds = fallback)
}

fit_three <- function(x, d, t1, t2, folds, learner = "binary") {
  if (learner == "binary") return(list(
    p = fit_nuisance_binary(x,d,folds), q1=fit_nuisance_binary(x,t1,folds),
    q2=fit_nuisance_binary(x,t2,folds), fallback_folds=0L))
  a <- fit_nuisance_age(x,d,folds,learner)
  b <- fit_nuisance_age(x,t1,folds,learner)
  cc <- fit_nuisance_age(x,t2,folds,learner)
  list(p=a$pred,q1=b$pred,q2=cc$pred,
       fallback_folds=a$fallback_folds+b$fallback_folds+cc$fallback_folds)
}

# ORTHOGONAL COMPONENTS AND PAIRED INFLUENCE FUNCTION.
# R score: g(p,q,c) + (c-q)(D-p) + (1-c-p)(T-q).
# Single-unit s=1 by default, but arbitrary positive s(X) is permitted.
estimate_pair <- function(d,t1,t2,p,q1,q2,c,s=1) {
  n <- length(d); c <- rep_len(c,n); s <- rep_len(s,n)
  if (n < 3 || any(!is.finite(base::c(p,q1,q2)))) stop("Bad nuisance inputs")
  if (any(c < 0 | c > 1 | s <= 0)) stop("Bad loss policy")
  component <- function(t,q) {
    u <- s*(d-p)*(t-q)
    gg <- s*(c*p*(1-q)+(1-c)*(1-p)*q)
    v <- gg+s*((c-q)*(d-p)+(1-c-p)*(t-q))
    C <- mean(u); R <- mean(v)
    list(C=C,R=R, u=u,v=v,kappa=if (R>1e-8*mean(s)) C/R else NA_real_)
  }
  a <- component(t1,q1); b <- component(t2,q2)
  if (!is.finite(a$kappa) || !is.finite(b$kappa))
    return(list(valid=FALSE, reason="nonpositive_chance_denominator"))
  phi1 <- ((a$u-a$C)-a$kappa*(a$v-a$R))/a$R
  phi2 <- ((b$u-b$C)-b$kappa*(b$v-b$R))/b$R
  phi <- phi1-phi2
  se <- stats::sd(phi)/sqrt(n)
  if (!is.finite(se) || se <= 0)
    return(list(valid=FALSE, reason="nonpositive_standard_error"))
  list(valid=TRUE, delta=a$kappa-b$kappa, se=se, phi=phi,
       C1=a$C,C2=b$C,R1=a$R,R2=b$R,kappa1=a$kappa,kappa2=b$kappa)
}

summarize_repetitions <- function(reps, truth) {
  good <- Filter(function(z) isTRUE(z$valid), reps)
  invalid <- length(reps)-length(good)
  if (length(good) < 2L) return(data.frame(valid=length(good), invalid=invalid,
    bias=NA_real_,rmse=NA_real_,coverage=NA_real_,mean_se=NA_real_,emp_sd=NA_real_,
    se_sd_ratio=NA_real_,rejection_at_zero=NA_real_,coverage_mcse=NA_real_))
  est <- vapply(good,`[[`,0.0,"delta"); se <- vapply(good,`[[`,0.0,"se")
  cover <- mean(abs(est-truth)<=stats::qnorm(.975)*se)
  sdv <- stats::sd(est)
  data.frame(valid=length(good),invalid=invalid,
    bias=mean(est-truth), rmse=sqrt(mean((est-truth)^2)), coverage=cover,
    mean_se=mean(se), emp_sd=sdv,
    se_sd_ratio=if (sdv>0) mean(se)/sdv else NA_real_,
    rejection_at_zero=mean(abs(est/se)>stats::qnorm(.975)),
    coverage_mcse=sqrt(cover*(1-cover)/length(good)))
}

# -----------------------------------------------------------------------------
# 1. GRID 324: nine prevalence levels x nine loss policies x four sample sizes.
# Sample size, prevalence and loss policy define 324 evaluation cells; within
# each (n, prevalence), NREPS simulated datasets are reused across nine c values.
# -----------------------------------------------------------------------------
grid_probabilities <- function(prevalence) {
  p <- prevalence+c(-1,1)*(.35*prevalence*(1-prevalence))
  list(p=p, se1=c(.83,.79),sp1=c(.84,.88),se2=c(.89,.85),sp2=c(.78,.82))
}

grid_truth <- function(prevalence, weight) {
  z <- grid_probabilities(prevalence); p <- z$p
  one <- function(se,sp) {
    q <- p*se+(1-p)*(1-sp)
    C <- mean(p*(1-p)*(se+sp-1))
    R <- mean(weight*p*(1-q)+(1-weight)*(1-p)*q)
    list(C=C,R=R)
  }
  a <- one(z$se1,z$sp1); b <- one(z$se2,z$sp2)
  B <- a$C*b$R-b$C*a$R
  formula <- .0402*prevalence*(1-prevalence)*
    (1-.1225*prevalence*(1-prevalence))*(1-prevalence-weight)
  if (abs(B-formula)>1e-11) stop("Grid sign identity failed; review original formula")
  list(delta=a$C/a$R-b$C/b$R,B=B,
       exact_null=abs(prevalence+weight-1)<1e-10)
}

grid_dataset <- function(n, prevalence) {
  z <- grid_probabilities(prevalence)
  x <- stats::rbinom(n,1,.5); p <- z$p[x+1]
  d <- as.integer(stats::runif(n)<p)
  a <- ifelse(d==1,z$se1[x+1],1-z$sp1[x+1])
  b <- ifelse(d==1,z$se2[x+1],1-z$sp2[x+1])
  t <- paired_shared(a,b,.25)
  nuisance <- fit_three(x,d,t$t1,t$t2,make_folds(n),"binary")
  c(list(x=x,d=d,t1=t$t1,t2=t$t2),nuisance)
}

run_grid324 <- function(reps=400,out_dir="Reviewer49_results",smoke=FALSE) {
  create_dir(out_dir)
  ns <- if (smoke) c(100,250) else c(100,250,500,1000)
  prevs <- if (smoke) c(.1,.5,.9) else seq(.1,.9,by=.1)
  weights <- if (smoke) c(.1,.5,.9) else seq(.1,.9,by=.1)
  if (smoke) reps <- min(reps,3L)
  set.seed(20261019); rows <- list(); ii <- 0L
  for (n in ns) for (prev in prevs) {
    records <- lapply(weights,function(.) vector("list",reps))
    for (rr in seq_len(reps)) {
      z <- grid_dataset(n,prev)
      for (j in seq_along(weights))
        records[[j]][[rr]] <- estimate_pair(z$d,z$t1,z$t2,z$p,z$q1,z$q2,weights[j])
    }
    for (j in seq_along(weights)) {
      c0 <- weights[j]; tr <- grid_truth(prev,c0)
      ii <- ii+1L; rows[[ii]] <- data.frame(n=n,prevalence=prev,c=c0,replications=reps,
        true_delta=tr$delta,true_B=tr$B,exact_null=tr$exact_null,
        summarize_repetitions(records[[j]],tr$delta))
    }
    save_csv(do.call(rbind,rows),file.path(out_dir,"R_grid324_checkpoint.csv"))
    cat(sprintf("Grid: n=%d, prevalence=%0.2f finished\n",n,prev))
  }
  df <- do.call(rbind,rows)
  save_csv(df,file.path(out_dir,"R_grid324_cells.csv"))
  nul <- df[df$exact_null,]
  save_csv(nul,file.path(out_dir,"R_grid324_exact_null.csv"))
  by_n <- do.call(rbind,lapply(split(df,df$n),function(x)
    data.frame(n=x$n[1],mean_coverage=mean(x$coverage,na.rm=TRUE),
      worst_coverage=min(x$coverage,na.rm=TRUE),mean_bias=mean(x$bias,na.rm=TRUE),
      invalid=sum(x$invalid))))
  save_csv(by_n,file.path(out_dir,"R_grid324_by_n.csv"))
  cat("Grid finished: ",nrow(df),"cells; base datasets=",length(ns)*length(prevs)*reps,
    "; policy evaluations=",nrow(df)*reps,"\n",sep="")
  invisible(df)
}

# -----------------------------------------------------------------------------
# 2. CONTINUOUS-AGE STRESS DESIGN: reviewer comments 16,24-29,31,35.
# Includes prevalences 5%,20%,50%; negative/zero/positive coupling; age-crossing
# sensitivity/specificity; correct-ish flexible spline vs misspecified linear GLM.
# NOT A REPRODUCTION of original 120-cell spline/Firth trial.
# -----------------------------------------------------------------------------
calibrate_intercept <- function(eta, target) {
  stats::uniroot(function(b) mean(expit(b+eta))-target,c(-20,20),tol=1e-11)$root
}
continuous_probabilities <- function(age,prevalence,scenario) {
  z <- (age-47.5)/27.5
  eta <- 1.7*z+1.25*(z^2-.33)+.55*sin(3*z)
  zz <- seq(-1,1,length.out=3001)
  bb <- calibrate_intercept(1.7*zz+1.25*(zz^2-.33)+.55*sin(3*zz),prevalence)
  p <- expit(bb+eta)
  se1 <- expit(1.50+.28*z); sp1 <- expit(1.65-.30*z)
  if (scenario=="equal") { se2 <- se1;sp2 <- sp1 }
  else if (scenario=="crossing") {
    se2 <- expit(1.50-.95*z);sp2 <- expit(1.65+.95*z)
  } else if (scenario=="tradeoff") {
    se2 <- expit(1.70+.35*z);sp2 <- expit(1.45-.25*z)
  } else if (scenario=="t2adv") {
    se2 <- expit(1.80+.28*z);sp2 <- expit(1.95-.30*z)
  } else stop("Unknown continuous-age scenario")
  list(p=p,se1=se1,sp1=sp1,se2=se2,sp2=sp2)
}
continuous_truth <- function(prevalence,scenario,c=.75) {
  z <- continuous_probabilities(seq(20,75,length.out=20001),prevalence,scenario)
  getk <- function(se,sp) {
    q <- z$p*se+(1-z$p)*(1-sp)
    C <- mean(z$p*(1-z$p)*(se+sp-1))
    R <- mean(c*z$p*(1-q)+(1-c)*(1-z$p)*q)
    C/R
  }
  getk(z$se1,z$sp1)-getk(z$se2,z$sp2)
}
continuous_dataset <- function(n,prev,scenario,rho) {
  age <- runif(n,20,75); z <- continuous_probabilities(age,prev,scenario)
  d <- as.integer(runif(n)<z$p)
  aa <- ifelse(d==1,z$se1,1-z$sp1)
  bb <- ifelse(d==1,z$se2,1-z$sp2)
  t <- paired_frechet(aa,bb,rho)
  list(age=age,d=d,t1=t$t1,t2=t$t2,
    correlation=if (sd(t$t1)>0 && sd(t$t2)>0) cor(t$t1,t$t2) else NA_real_,
    cor_d0=if (sum(d==0)>3 && sd(t$t1[d==0])>0 && sd(t$t2[d==0])>0)
      cor(t$t1[d==0],t$t2[d==0]) else NA_real_,
    cor_d1=if (sum(d==1)>3 && sd(t$t1[d==1])>0 && sd(t$t2[d==1])>0)
      cor(t$t1[d==1],t$t2[d==1]) else NA_real_)
}

run_continuous <- function(reps=300,out_dir="Reviewer49_results",smoke=FALSE) {
  create_dir(out_dir)
  ns <- if (smoke) 150 else c(250,500,1000)
  prevs <- if (smoke) c(.05,.20) else c(.05,.20,.50)
  scenarios <- if (smoke) c("equal","crossing") else c("equal","crossing","tradeoff","t2adv")
  rhos <- if (smoke) c(-.45,0,.55) else c(-.45,0,.55)
  learners <- c("linear","spline")
  if (smoke) reps <- min(reps,2L)
  set.seed(20261104); rows <- list();ii <- 0L
  for (n in ns) for (prev in prevs) for (sc in scenarios) for (rho in rhos) {
    truth <- continuous_truth(prev,sc)
    rec <- list(linear=vector("list",reps),spline=vector("list",reps))
    corrs <- rep(NA_real_,reps); cr0 <- cr1 <- corrs
    diseased <- fallbacks <- linear_fallbacks <- numeric(reps)
    for (rr in seq_len(reps)) {
      ds <- continuous_dataset(n,prev,sc,rho); fold <- make_folds(n)
      diseased[rr] <- sum(ds$d);corrs[rr] <- ds$correlation
      cr0[rr] <- ds$cor_d0;cr1[rr] <- ds$cor_d1
      for (learner in learners) {
        np <- fit_three(ds$age,ds$d,ds$t1,ds$t2,fold,learner)
        rec[[learner]][[rr]] <- estimate_pair(ds$d,ds$t1,ds$t2,np$p,np$q1,np$q2,.75)
        if (learner=="spline") fallbacks[rr] <- np$fallback_folds else linear_fallbacks[rr] <- np$fallback_folds
      }
    }
    for (learner in learners) {
      ii <- ii+1L;rows[[ii]] <- data.frame(n=n,prevalence=prev,scenario=sc,
        coupling_rho=rho,learner=learner,replications=reps,true_delta=truth,
        actual_binary_cor=mean(corrs,na.rm=TRUE),
        actual_binary_cor_d0=mean(cr0,na.rm=TRUE),
        actual_binary_cor_d1=mean(cr1,na.rm=TRUE),
        mean_diseased=mean(diseased),spline_fallback_folds=if (learner=="spline") sum(fallbacks) else NA,
        linear_fallback_folds=if (learner=="linear") sum(linear_fallbacks) else NA,
        summarize_repetitions(rec[[learner]],truth))
    }
    save_csv(do.call(rbind,rows),file.path(out_dir,"R_continuous_checkpoint.csv"))
    cat(sprintf("Continuous age: n=%d prev=%.2f %s rho=%.2f\n",n,prev,sc,rho))
  }
  df <- do.call(rbind,rows)
  save_csv(df,file.path(out_dir,"R_continuous_stress_cells.csv"))
  if (!smoke) {
    worst <- df[order(df$coverage,decreasing=FALSE,na.last=TRUE),]
    save_csv(head(worst,30),file.path(out_dir,"R_continuous_worst30.csv"))
  }
  invisible(df)
}

# -----------------------------------------------------------------------------
# 3. MATHEMATICAL IDENTITIES, SMOOTHING, SCALING -- comments 9,18,20,32.
# -----------------------------------------------------------------------------
soft_element <- function(h,L,U,tau,direction="lower") {
  if (tau<=0) stop("tau must be positive")
  a <- L*h; b <- U*h
  aa <- if (direction=="lower") -a/tau else a/tau
  bb <- if (direction=="lower") -b/tau else b/tau
  mx <- pmax(aa,bb); es1 <- exp(aa-mx);es2 <- exp(bb-mx)
  lse <- mx+log(es1+es2)
  g <- if (direction=="lower") -tau*lse else tau*lse
  w <- (es1*L+es2*U)/(es1+es2)
  list(g=g, derivative=w)
}

run_math_checks <- function(out_dir="Reviewer49_results") {
  create_dir(out_dir);set.seed(20261202)
  n <- 1000L;d <- rbinom(n,1,.35);t1 <- rbinom(n,1,.55)
  p <- runif(n,.03,.9);q <- runif(n,.04,.9);s <- runif(n,.1,3);c <- runif(n,.05,.95)
  # Pointwise algebraic identity, without requiring the simulated p,q to be true.
  A <- s*(c*d*(1-t1)+(1-c)*(1-d)*t1)
  R <- s*(c*p*(1-q)+(1-c)*(1-p)*q)
  # The equality is for expectations with true nuisance functions, not arbitrary
  # realized D,T,p,q. Check symbolic 2x2 conditional table for each row instead.
  r <- p*q+runif(n,-.01,.01)
  r <- pmax(pmax(0,p+q-1),pmin(pmin(p,q),r))
  A_pop <- s*(c*(p-r)+(1-c)*(q-r))
  R_pop <- s*(c*p*(1-q)+(1-c)*(1-p)*q)
  cov_pop <- s*(r-p*q)
  iderr <- max(abs(R_pop-A_pop-cov_pop))
  stopifnot(iderr<1e-12)
  # Sign/affine identity from the ORIGINAL conditional probability model.
  z <- grid_probabilities(.35);tt <- grid_truth(.35,.65)
  stopifnot(abs(tt$B)<1e-12,tt$exact_null)
  ds <- grid_dataset(800,.35)
  np <- list(p=ds$p,q1=ds$q1,q2=ds$q2)
  c1 <- mean((ds$d-np$p)*(ds$t1-np$q1))
  c2 <- mean((ds$d-np$p)*(ds$t2-np$q2))
  v1 <- mean((1-np$p)*np$q1-np$q1*(ds$d-np$p)+(1-np$p)*(ds$t1-np$q1))
  v2 <- mean((1-np$p)*np$q2-np$q2*(ds$d-np$p)+(1-np$p)*(ds$t2-np$q2))
  b0 <- c1*v2-c2*v1
  h <- c1*(np$p-np$q2)-c2*(np$p-np$q1)
  scales <- c(.25,1,3,10);taus <- c(.0001,.0005,.002)
  rows <- list();j <- 0L
  for (tau in taus) for (a in scales) {
    bs <- a*a*b0;hs <- a*a*h
    sm <- soft_element(hs,.4,.9,a*a*tau,"lower")
    ci <- estimate_pair(ds$d,ds$t1,ds$t2,np$p,np$q1,np$q2,.75,s=a)
    j <- j+1L
    rows[[j]] <- data.frame(base_tau=tau,scale=a,scaled_tau=a*a*tau,
      normalized_lower=(bs+mean(sm$g))/(a*a),delta=ci$delta)
  }
  tab <- do.call(rbind,rows)
  for (tau in taus) {
    q <- tab[tab$base_tau==tau,]
    stopifnot(diff(range(q$normalized_lower))<1e-11,
              diff(range(q$delta))<1e-11)
  }
  save_csv(tab,file.path(out_dir,"R_tau_scaling_check.csv"))
  checks <- data.frame(check=c("conditional_covariance_identity_max_err",
    "exact_grid_null_B","scaled_lower_invariance_max_err"),
    value=c(iderr,tt$B,max(sapply(split(tab,tab$base_tau),function(d)
      diff(range(d$normalized_lower))))))
  save_csv(checks,file.path(out_dir,"R_math_checks.csv"))
  cat("Analytic/scaling checks PASSED. These are independent consistency checks.\n")
  invisible(checks)
}

# -----------------------------------------------------------------------------
# 4. EXACT BOUNDARY LAW + SIX COMPONENT TEST SIMULATION -- comments 32-34.
# This implementation is a numerical review-stage protocol and MUST be checked
# against the manuscript's exact influence-function algebra before publication.
# -----------------------------------------------------------------------------
boundary_law <- function(t,zstar=31795402/38109275) {
  list(p=.3-t/10,se1=.8+t/20,sp1=(32-4*t)/35,
       se2=.8-t/20,sp2=32/35+(zstar-32/35)*t)
}

boundary_integral <- function(fun,tie=.35) {
  tie*fun(0)+(1-tie)*stats::integrate(fun,lower=0,upper=1,
    subdivisions=1000,rel.tol=1e-10)$value
}

boundary_parameters <- function(zstar=31795402/38109275,tie=.35,L=.4,U=.9) {
  calc <- function(j) {
    cv <- function(t) {
      zz <- boundary_law(t,zstar)
      se <- if (j==1) zz$se1 else zz$se2
      sp <- if (j==1) zz$sp1 else zz$sp2
      zz$p*(1-zz$p)*(se+sp-1)
    }
    vv <- function(t) {
      zz <- boundary_law(t,zstar)
      se <- if (j==1) zz$se1 else zz$se2
      sp <- if (j==1) zz$sp1 else zz$sp2
      q <- zz$p*se+(1-zz$p)*(1-sp)
      (1-zz$p)*q
    }
    c(C=boundary_integral(cv,tie),V=boundary_integral(vv,tie))
  }
  aa <- calc(1);bb <- calc(2)
  b0 <- aa["C"]*bb["V"]-bb["C"]*aa["V"]
  hfun <- function(t) {
    zz <- boundary_law(t,zstar)
    q1 <- zz$p*zz$se1+(1-zz$p)*(1-zz$sp1)
    q2 <- zz$p*zz$se2+(1-zz$p)*(1-zz$sp2)
    as.numeric(aa["C"])*(zz$p-q2)-as.numeric(bb["C"])*(zz$p-q1)
  }
  lower <- as.numeric(b0)+boundary_integral(function(t) pmin(L*hfun(t),U*hfun(t)),tie)
  upper <- as.numeric(b0)+boundary_integral(function(t) pmax(L*hfun(t),U*hfun(t)),tie)
  list(C1=as.numeric(aa["C"]),C2=as.numeric(bb["C"]),
       V1=as.numeric(aa["V"]),V2=as.numeric(bb["V"]),
       b0=as.numeric(b0),lower=lower,upper=upper,h_at_atom=hfun(0),zstar=zstar,tie=tie)
}

run_boundary_exact <- function(out_dir="Reviewer49_results") {
  create_dir(out_dir)
  ans <- boundary_parameters()
  if (abs(ans$lower)>1e-8) warning("Intended boundary lower is not close to zero!")
  save_csv(as.data.frame(ans),file.path(out_dir,"R_boundary_exact_integral.csv"))
  cat("Exact boundary lower:",ans$lower," upper:",ans$upper,"\n")
  invisible(ans)
}

simulate_boundary <- function(n, rho=.25, tie=.35, zstar=31795402/38109275,swap=FALSE) {
  tt <- ifelse(runif(n)<tie,0,runif(n));zz <- boundary_law(tt,zstar)
  d <- as.integer(runif(n)<zz$p)
  a <- ifelse(d==1,zz$se1,1-zz$sp1)
  b <- ifelse(d==1,zz$se2,1-zz$sp2)
  pair <- paired_shared(a,b,rho)
  q1 <- zz$p*zz$se1+(1-zz$p)*(1-zz$sp1)
  q2 <- zz$p*zz$se2+(1-zz$p)*(1-zz$sp2)
  if (swap) { temp <- pair$t1;pair$t1 <- pair$t2;pair$t2 <- temp;
    temp <- q1;q1 <- q2;q2 <- temp }
  list(age=30+45*tt,d=d,t1=pair$t1,t2=pair$t2,
       p=zz$p,q1=q1,q2=q2)
}

cv_components <- function(d,t1,t2,p,q1,q2) {
  C1 <- mean((d-p)*(t1-q1)); C2 <- mean((d-p)*(t2-q2))
  vscore <- function(t,q) (1-p)*q-q*(d-p)+(1-p)*(t-q)
  V1 <- mean(vscore(t1,q1));V2 <- mean(vscore(t2,q2))
  list(C1=C1,C2=C2,V1=V1,V2=V2,
    IC1=(d-p)*(t1-q1)-C1,IC2=(d-p)*(t2-q2)-C2,
    IV1=vscore(t1,q1)-V1,IV2=vscore(t2,q2)-V2)
}

one_step_bound <- function(d,t1,t2,p,q1,q2,tau,direction="lower",L=.4,U=.9) {
  zz <- cv_components(d,t1,t2,p,q1,q2)
  C1 <- zz$C1;C2 <- zz$C2;V1 <- zz$V1;V2 <- zz$V2
  h <- C1*(p-q2)-C2*(p-q1)
  smooth <- soft_element(h,L,U,tau,direction)
  g <- smooth$g;w <- smooth$derivative
  correction <- w*((C1-C2)*(d-p)+C2*(t1-q1)-C1*(t2-q2))
  target <- C1*V2-C2*V1+mean(g+correction)
  alpha1 <- mean(w*(p-q2));alpha2 <- mean(w*(p-q1))
  IF <- (V2+alpha1)*zz$IC1-(V1+alpha2)*zz$IC2+
        C1*zz$IV2-C2*zz$IV1+(g-mean(g))+correction
  se <- sd(IF)/sqrt(length(d))
  list(target=target,se=se,valid=is.finite(se)&&se>0,IF=IF)
}

run_boundary_mc <- function(reps=300,out_dir="Reviewer49_results",smoke=FALSE) {
  create_dir(out_dir);set.seed(20261019)
  ns <- if (smoke) 250 else c(250,858,1500)
  rhos <- if (smoke) .25 else c(0,.25,.55,.85)
  taus <- c(.0001,.0005,.002)
  tieprops <- if (smoke) .35 else c(.35,.20,.50,0)
  if (smoke) reps <- min(2L,reps)
  alpha_component <- .05/(2*length(taus))
  threshold <- stats::qnorm(1-alpha_component)
  rows <- list();i <- 0L
  for (tie in tieprops) {
    # For non-original tie levels, use exact ORIGINAL zstar but do NOT claim
    # these are calibrated exact boundary nulls. Report truth bounds instead.
    par0 <- boundary_parameters(tie=tie)
    for (n in ns) for (rho in rhos) for (learner in c("oracle","spline"))
      for (swap in c(FALSE,TRUE)) {
      rejection <- matrix(FALSE,nrow=reps,ncol=2*length(taus))
      colnames(rejection) <- as.vector(rbind(paste0("lower_tau_",taus),paste0("upper_tau_",taus)))
      fit_fallbacks <- 0L
      for (rr in seq_len(reps)) {
        dd <- simulate_boundary(n,rho,tie=tie,swap=swap)
        if (learner=="oracle") { pp <- dd$p; q1 <- dd$q1;q2 <- dd$q2 }
        else {
          nu <- fit_three(dd$age,dd$d,dd$t1,dd$t2,make_folds(n),"spline")
          pp <- nu$p;q1 <- nu$q1;q2 <- nu$q2;fit_fallbacks<-fit_fallbacks+nu$fallback_folds
        }
        for (j in seq_along(taus)) for (direction in c("lower","upper")) {
          z <- one_step_bound(dd$d,dd$t1,dd$t2,pp,q1,q2,taus[j],direction)
          col <- 2L*(j-1L)+ifelse(direction=="lower",1L,2L)
          rejection[rr,col] <- isTRUE(z$valid) && if (direction=="lower")
            (z$target-threshold*z$se>0) else (z$target+threshold*z$se<0)
        }
      }
      vals <- colMeans(rejection)
      i <- i+1L; rows[[i]] <- data.frame(tie_mass=tie,n=n,coupling_rho=rho,
        nuisance_mode=learner,orientation=ifelse(swap,"swapped","original"),
        original_zstar_used=TRUE, true_lower=ifelse(swap,-par0$upper,par0$lower),
        true_upper=ifelse(swap,-par0$lower,par0$upper),
        replications=reps,fwer_like_any_certificate=mean(rowSums(rejection)>0),
        alpha_component=alpha_component,fallback_folds=fit_fallbacks,
        as.list(stats::setNames(as.numeric(vals),paste0("rate_",colnames(rejection)))))
      save_csv(do.call(rbind,rows),file.path(out_dir,"R_boundary_checkpoint.csv"))
      cat(sprintf("Boundary: tie=%.2f n=%d rho=%.2f %s %s\n",tie,n,rho,learner,ifelse(swap,"swap","original")))
    }
  }
  df <- do.call(rbind,rows)
  # For tie != .35, original zstar need not give exact null! The report
  # is descriptive and must not label the any-certificate rate type-I error.
  save_csv(df,file.path(out_dir,"R_boundary_component_rates.csv"))
  invisible(df)
}

# -----------------------------------------------------------------------------
# 5. EXPLORATORY LOCAL AGE-SPECIFIC BOOTSTRAP BAND: comment 36.
# Deliberately different from the paper's original ridge-spline local band.
# Bootstrap is expensive (2000 replicates recommended for full run).
# -----------------------------------------------------------------------------
local_curve <- function(age,d,t1,t2,ages=seq(25,70,by=9),costs=c(.2,.5,.8)) {
  pp <- function(y,idx=rep(TRUE,length(age))) {
    if (sum(idx)<10 || length(unique(y[idx]))<2) return(NULL)
    fit <- tryCatch(suppressWarnings(stats::glm(y~splines::ns(age,df=3,
      Boundary.knots=c(20,75)), data=data.frame(y=y[idx],age=age[idx]),
      family=binomial(),method=brglm2::brglmFit,type="AS_mean",control=glm.control(maxit=200))),error=function(e) NULL)
    if (is.null(fit) || !isTRUE(fit$converged) || any(!is.finite(coef(fit)))) return(NULL)
    prediction <- tryCatch(suppressWarnings(predict(fit,
      newdata=data.frame(age=ages),type="response")),error=function(e) NULL)
    if (is.null(prediction)||any(!is.finite(prediction)))return(NULL)
    clamp01(prediction)
  }
  p <- pp(d);if (is.null(p))return(NULL)
  getk <- function(t) {
    se <- pp(t,d==1);pFP <- pp(t,d==0)
    if (is.null(se)||is.null(pFP))return(NULL)
    sp <- 1-pFP; q <- p*se+(1-p)*(1-sp)
    C <- p*(1-p)*(se+sp-1)
    do.call(c,lapply(costs,function(cost) C/
      pmax(cost*p*(1-q)+(1-cost)*(1-p)*q,1e-8)))
  }
  k1 <- getk(t1);k2 <- getk(t2)
  if (is.null(k1)||is.null(k2))return(NULL)
  k1-k2
}

local_truth <- function(ages,costs,prev,scenario) {
  z <- continuous_probabilities(ages,prev,scenario)
  one <- function(se,sp) {
    q <- z$p*se+(1-z$p)*(1-sp)
    C <- z$p*(1-z$p)*(se+sp-1)
    unlist(lapply(costs,function(c) C/(c*z$p*(1-q)+(1-c)*(1-z$p)*q)))
  }
  one(z$se1,z$sp1)-one(z$se2,z$sp2)
}

run_local_band <- function(reps=200,boot=2000,out_dir="Reviewer49_results",smoke=FALSE) {
  create_dir(out_dir);set.seed(20261105)
  ns <- if (smoke) 250 else c(250,858)
  scenarios <- if (smoke) "crossing" else c("equal","crossing")
  if (smoke) {reps <- 1L;boot <- 8L}
  ages <- c(25,34,43,52,61,70);costs <- c(.2,.5,.8)
  rows <- list();ridx <- 0L
  for (n in ns) for (scenario in scenarios) {
    true <- local_truth(ages,costs,.20,scenario)
    for (rr in seq_len(reps)) {
      ds <- continuous_dataset(n,.20,scenario,.25)
      point <- local_curve(ds$age,ds$d,ds$t1,ds$t2,ages,costs)
      if (is.null(point))next
      bb <- matrix(NA_real_,nrow=boot,ncol=length(point))
      for (i in seq_len(boot)) {
        idx <- sample.int(n,n,replace=TRUE)
        bz <- local_curve(ds$age[idx],ds$d[idx],ds$t1[idx],ds$t2[idx],ages,costs)
        if (!is.null(bz) && all(is.finite(bz))) bb[i,] <- bz
      }
      bb <- bb[stats::complete.cases(bb),,drop=FALSE]
      if (nrow(bb)<max(5,ceiling(.75*boot)))next
      ses <- apply(bb,2,stats::sd)
      if (any(ses<=0|!is.finite(ses)))next
      st <- apply(abs(sweep(sweep(bb,2,point,"-"),2,ses,"/")),1,max)
      crit <- as.numeric(stats::quantile(st,.95,names=FALSE))
      ridx <- ridx+1L
      rows[[ridx]] <- data.frame(n=n,scenario=scenario,replicate=rr,
        used_bootstrap=nrow(bb),critical_value=crit,
        covered=all(abs(point-true)<=crit*ses))
    }
    cat("Local band:",n,scenario,"\n")
  }
  df <- if (length(rows))do.call(rbind,rows) else data.frame()
  save_csv(df,file.path(out_dir,"R_local_band_bootstrap.csv"))
  invisible(df)
}

# -----------------------------------------------------------------------------
# 6. OPTIONAL CLINICAL SENSITIVITY + MISSPECIFICATION: comments 39-46.
# Requires REAL de-identified patient-level data with columns age,D,T1,T2.
# All costs used below are HYPOTHETICAL; not verified clinical utilities.
# -----------------------------------------------------------------------------
read_clinical <- function(path) {
  if (is.null(path)||!file.exists(path)) stop("Clinical CSV not found; required: age,D,T1,T2")
  df <- read.csv(path,check.names=FALSE)
  if (!all(c("age","D","T1","T2")%in%names(df)))stop("Required CSV columns: age,D,T1,T2")
  d <- df[,c("age","D","T1","T2")]
  if (anyNA(d)||any(!is.finite(as.matrix(d))))stop("Missing/non-numeric clinical data")
  if (any(!d$D%in%0:1)||any(!d$T1%in%0:1)||any(!d$T2%in%0:1))
    stop("D,T1,T2 must be 0/1")
  d
}

run_coronary_policy <- function(data_file,out_dir="Reviewer49_results") {
  create_dir(out_dir);set.seed(20261104)
  df <- read_clinical(data_file)
  folds <- make_folds(nrow(df));nu <- fit_three(df$age,df$D,df$T1,df$T2,folds,"spline")
  policies <- list(equal=rep(.5,nrow(df)),
    reused_cervical_HYPOTHETICAL=expit(logit(.65)+.025*(df$age-35)),
    coronary_sensitivity_HYPOTHETICAL=expit(logit(.80)+.03*(df$age-55)))
  rows <- lapply(names(policies),function(label) {
    z <- estimate_pair(df$D,df$T1,df$T2,nu$p,nu$q1,nu$q2,policies[[label]])
    data.frame(policy=label,n=nrow(df),valid=isTRUE(z$valid),
      delta=if (isTRUE(z$valid)) z$delta else NA_real_,
      se=if (isTRUE(z$valid))z$se else NA_real_,
      lower=if (isTRUE(z$valid))z$delta-qnorm(.975)*z$se else NA_real_,
      upper=if (isTRUE(z$valid))z$delta+qnorm(.975)*z$se else NA_real_)
  })
  tab <- do.call(rbind,rows)
  save_csv(tab,file.path(out_dir,"R_coronary_policy_HYPOTHETICAL.csv"))
  invisible(tab)
}

# Empirical coronary-calibrated law, with an added nonlinear perturbation.
# This is a NEW illustrative sensitivity test, not original study replication.
run_coronary_misspec <- function(data_file,reps=200,out_dir="Reviewer49_results",smoke=FALSE) {
  create_dir(out_dir); set.seed(20261104)
  df <- read_clinical(data_file); age0 <- df$age
  fit0 <- function(y,ix=rep(TRUE,nrow(df))) {
    fit <- suppressWarnings(glm(y ~ age, data=data.frame(y=y[ix],age=age0[ix]),family=binomial(),method=brglm2::brglmFit,type="AS_mean",control=glm.control(maxit=200)))
    if(!isTRUE(fit$converged)||any(!is.finite(coef(fit))))stop("Coronary calibration fit failed")
    fit
  }
  models <- list(p=fit0(df$D),se1=fit0(df$T1,df$D==1),
    fp1=fit0(df$T1,df$D==0),se2=fit0(df$T2,df$D==1),
    fp2=fit0(df$T2,df$D==0))
  predict_law <- function(age) {
    predict_one <- function(m)clamp01(suppressWarnings(predict(m,data.frame(age=age),type="response")))
    z <- (age-47.5)/27.5
    p <- expit(logit(predict_one(models$p))+.85*sin(3*z))
    se1 <- expit(logit(predict_one(models$se1))+.55*sin(2*z))
    se2 <- expit(logit(predict_one(models$se2))-.50*sin(2*z))
    sp1 <- 1-predict_one(models$fp1);sp2 <- 1-predict_one(models$fp2)
    list(p=p,se1=se1,sp1=sp1,se2=se2,sp2=sp2)
  }
  ag <- age0 # exact empirical age distribution used in sampling
  truthlaw <- predict_law(as.numeric(ag))
  truek <- function(se,sp) {
    q <- truthlaw$p*se+(1-truthlaw$p)*(1-sp)
    mean(truthlaw$p*(1-truthlaw$p)*(se+sp-1))/
      mean(.75*truthlaw$p*(1-q)+.25*(1-truthlaw$p)*q)
  }
  truth <- truek(truthlaw$se1,truthlaw$sp1)-truek(truthlaw$se2,truthlaw$sp2)
  ns <- if (smoke) 250 else c(250,500,1000)
  if (smoke)reps<-2L
  rows <- list();i<-0L
  for (n in ns) {
    rec <- list(linear=vector("list",reps),spline=vector("list",reps))
    for (rr in seq_len(reps)) {
      xx <- sample(age0,n,replace=TRUE);law <- predict_law(xx)
      d <- as.integer(runif(n)<law$p)
      a <- ifelse(d==1,law$se1,1-law$sp1)
      b <- ifelse(d==1,law$se2,1-law$sp2)
      zz <- paired_shared(a,b,.25);fold <- make_folds(n)
      for (learner in c("linear","spline")) {
        nu <- fit_three(xx,d,zz$t1,zz$t2,fold,learner)
        rec[[learner]][[rr]] <- estimate_pair(d,zz$t1,zz$t2,nu$p,nu$q1,nu$q2,.75)
      }
    }
    for (learner in c("linear","spline")) {
      i <- i+1L;rows[[i]] <- data.frame(n=n,learner=learner,true_delta=truth,
        replications=reps,summarize_repetitions(rec[[learner]],truth))
    }
    cat("Coronary misspec n:",n,"\n")
  }
  save_csv(do.call(rbind,rows),file.path(out_dir,"R_coronary_misspec.csv"))
  invisible(rows)
}

# AUDIT submitted tables and replicate-level method failures when actual files
# are available. Cannot reconstruct absent historical replication logs.
run_benchmark_audit <- function(data_file,out_dir="Reviewer49_results") {
  create_dir(out_dir);df <- read.csv(data_file)
  needed <- c("replicate","method","converged")
  if (!all(needed%in%names(df)))stop("Columns required: replicate,method,converged")
  good <- !is.na(df$converged) & as.logical(df$converged)
  per_method <- data.frame(method=unique(df$method))
  per_method$n <- vapply(per_method$method,function(x)sum(df$method==x),0L)
  per_method$failures <- vapply(per_method$method,function(x)
    sum(df$method==x & !good),0L)
  tab <- table(df$replicate,df$method)
  per_method$all_methods_matched_by_replicate <- all(tab>0)
  save_csv(per_method,file.path(out_dir,"R_benchmark_audit.csv"))
  invisible(per_method)
}

run_archive_audit <- function(data_file,out_dir="Reviewer49_results") {
  create_dir(out_dir);df <- read.csv(data_file,check.names=FALSE)
  info <- data.frame(source=basename(data_file),rows=nrow(df),columns=ncol(df),
    duplicates=sum(duplicated(df)),missing_cells=sum(is.na(df)),
    expected_324_rows=(nrow(df)==324))
  save_csv(info,file.path(out_dir,"R_archive_audit.csv"))
  invisible(info)
}

# -----------------------------------------------------------------------------
# Entry point. Full experiments may run for a long time on a standard laptop.
# Never use smoke-run results to make publishable calibration/coverage claims.
# -----------------------------------------------------------------------------
run_all <- function(mode="smoke",reps=NULL,boot=2000,
                    out_dir="Reviewer49_results",data_file=NULL) {
  create_dir(out_dir)
  if (mode=="smoke") {
    run_math_checks(out_dir)
    run_boundary_exact(out_dir)
    run_grid324(reps=3,out_dir=out_dir,smoke=TRUE)
    run_continuous(reps=2,out_dir=out_dir,smoke=TRUE)
    run_boundary_mc(reps=2,out_dir=out_dir,smoke=TRUE)
    run_local_band(reps=1,boot=8,out_dir=out_dir,smoke=TRUE)
  } else if (mode=="math")run_math_checks(out_dir)
  else if (mode=="grid324")run_grid324(if (is.null(reps))400 else reps,out_dir)
  else if (mode=="continuous")run_continuous(if (is.null(reps))300 else reps,out_dir)
  else if (mode=="boundary_exact")run_boundary_exact(out_dir)
  else if (mode=="boundary")run_boundary_mc(if (is.null(reps))300 else reps,out_dir)
  else if (mode=="local_band")run_local_band(if (is.null(reps))200 else reps,boot,out_dir)
  else if (mode=="coronary_policy")run_coronary_policy(data_file,out_dir)
  else if (mode=="coronary_misspec")run_coronary_misspec(data_file,
    if (is.null(reps))200 else reps,out_dir)
  else if (mode=="benchmark_audit")run_benchmark_audit(data_file,out_dir)
  else if (mode=="archive_audit")run_archive_audit(data_file,out_dir)
  else stop("Unknown mode: ",mode)
  invisible(TRUE)
}


# ============================================================================
# One-click review additions. 2026-12-03. Independent extension, not proof of
# publication readiness. All figures and policies are hypothetical unless noted.
# ============================================================================

# Verify clinical input without confusing categorical X with numerical age.
validate_data <- function(d,n,columns=c('age','D','T1','T2')) {
  stopifnot(nrow(d)==n, all(columns %in% names(d)))
  a <- d[,columns,drop=FALSE]
  stopifnot(all(vapply(a,is.numeric,logical(1))), !anyNA(a),all(is.finite(as.matrix(a))))
  stopifnot(all(as.matrix(a[,c('D','T1','T2')]) %in% 0:1))
  invisible(a)
}
read_clinical <- function(path) {
  a <- read.csv(path,check.names=FALSE)
  validate_data(a,301)
  stopifnot(length(unique(a$age))>=8)
  a[,c('age','D','T1','T2')]
}

# Historical benchmark: methods share each raw row (cell_id, replication).
# Conditional MSE is NOT defined for failed estimates; no invented penalty.
audit_benchmark_full <- function(path,out_dir) {
  d <- read.csv(path,check.names=FALSE,na.strings=c('','NA','NaN'))
  stopifnot(nrow(d)==120000, length(unique(d$cell_id))==120,
            all(table(d$cell_id)==1000), !anyDuplicated(d[,c('cell_id','replication')]),
            all(is.finite(d$truth_delta)))
  rows <- list(); i <- 0L
  for (x in split(d,d$cell_id)) {
    ok1 <- !is.na(x$primary_ok) & as.logical(x$primary_ok) & is.finite(x$cf_delta) &
      is.finite(x$cf_se) & x$cf_se>0 & is.finite(x$cf_ci_low) & is.finite(x$cf_ci_high)
    ok2 <- !is.na(x$regression_ok) & as.logical(x$regression_ok) & is.finite(x$reg_delta) &
      is.finite(x$reg_se) & x$reg_se>0 & is.finite(x$reg_low) & is.finite(x$reg_high)
    for (m in c('crossfit','benchmark')) {
      good <- if(m=='crossfit') ok1 else ok2
      for (subset in c('method_valid','matched_valid')) {
        ix <- if(subset=='method_valid') good else ok1 & ok2
        est <- if(m=='crossfit') x$cf_delta[ix] else x$reg_delta[ix]
        se <- if(m=='crossfit') x$cf_se[ix] else x$reg_se[ix]
        lo <- if(m=='crossfit') x$cf_ci_low[ix] else x$reg_low[ix]
        hi <- if(m=='crossfit') x$cf_ci_high[ix] else x$reg_high[ix]
        truth <- x$truth_delta[ix]; err <- est-truth; cover <- lo<=truth & hi>=truth
        i <- i+1L; rows[[i]] <- data.frame(cell_id=x$cell_id[1],method=m,subset=subset,
          n=x$n[1],scenario=x$scenario[1],truth=x$truth_delta[1],attempted=nrow(x),
          valid=sum(ix),method_failures=sum(!good),bias=mean(err),mse=mean(err^2),
          coverage_conditional=mean(cover),coverage_and_included=sum(cover)/nrow(x),
          mean_se=mean(se),emp_sd=sd(est),se_sd_ratio=mean(se)/sd(est))
      }
    }
  }
  tab <- do.call(rbind,rows); save_csv(tab,file.path(out_dir,'R30_matched_and_conditional.csv'))
  cf <- subset(tab,method=='crossfit' & subset=='method_valid')
  worst <- rbind(transform(head(cf[order(cf$coverage_conditional),],10),criterion='coverage'),
    transform(head(cf[order(-abs(cf$bias)),],10),criterion='abs_bias'),
    transform(head(cf[order(-abs(cf$se_sd_ratio-1)),],10),criterion='SE_SD_deviation'))
  save_csv(worst,file.path(out_dir,'R28_worst_original_cells.csv'))
  summary <- do.call(rbind,lapply(split(tab,list(tab$method,tab$subset),drop=TRUE),function(z)
    data.frame(method=z$method[1],subset=z$subset[1],attempted=sum(z$attempted),included=sum(z$valid),
      failures=sum(z$method_failures),mean_cell_bias=mean(z$bias),mean_cell_mse=mean(z$mse),
      mean_cell_coverage=mean(z$coverage_conditional),coverage_and_included=mean(z$coverage_and_included))))
  save_csv(summary,file.path(out_dir,'R30_summary.csv'))
  invisible(tab)
}

# Validate the archived 324-cell design, truth, exact nulls, and the verified
# Python rerun included in the input ZIP. R's new simulation is NOT a rerun.
audit_grid_full <- function(root,out_dir) {
  a <- read.csv(file.path(root,'V19_Grid_324_Cells.csv'))
  v <- read.csv(file.path(root,'V19_Python_Rerun_324_Cells.csv'))
  stopifnot(nrow(a)==324,ncol(a)==16, !anyDuplicated(a[,c('n','p','c')]),
    setequal(a$n,c(100,250,500,1000)),setequal(round(a$p,8),round(seq(.1,.9,.1),8)),
    setequal(round(a$c,8),round(seq(.1,.9,.1),8)),all(a$total_reps==400),
    all(a$valid_reps+a$invalid_reps==400))
  truth <- mapply(function(p,c) grid_truth(p,c)$delta,a$p,a$c)
  stopifnot(max(abs(a$truth_delta-truth))<1e-10)
  null <- abs(a$p+a$c-1)<1e-10; stopifnot(sum(null)==36)
  identical_bytes <- identical(unname(tools::md5sum(file.path(root,'V19_Grid_324_Cells.csv'))),
    unname(tools::md5sum(file.path(root,'V19_Python_Rerun_324_Cells.csv'))))
  stopifnot(identical_bytes,isTRUE(all.equal(a,v,tolerance=0)))
  save_csv(data.frame(rows=nrow(a),columns=ncol(a),exact_null_cells=sum(null),
    max_truth_error=max(abs(a$truth_delta-truth)),provided_verified_python_rerun_matches=identical_bytes,
    runtime_python_executed_here=FALSE),file.path(out_dir,'R38_archive_verification.csv'))
  save_csv(a[order(a$coverage95),],file.path(out_dir,'R37_original_grid_ranked_coverage.csv'))
  save_csv(a[null,],file.path(out_dir,'R37_original_grid_exact_nulls.csv'))
  for (key in c('n','p','c')) {
    s <- do.call(rbind,lapply(split(a,a[[key]]),function(x) data.frame(level=x[[key]][1],
      cells=nrow(x),mean_coverage=mean(x$coverage95),min_coverage=min(x$coverage95),
      max_abs_bias=max(abs(x$bias)),invalid=sum(x$invalid_reps))))
    save_csv(s,file.path(out_dir,paste0('R37_original_grid_by_',key,'.csv')))
  }
}

# Optional runtime verification of exact historical Python script. No silent
# installation or substitution; the already verified output is supplied.
rerun_python_here <- function(root,out_dir) {
  exe <- Sys.which(c('python','python3')); exe <- unname(exe[nzchar(exe)])
  if (!length(exe)) stop('Python not available on this computer; included verified rerun remains available')
  script <- file.path(root,'v19_prevalence_weight_grid.py')
  res <- system2(exe[1],c(shQuote(script),'--out',shQuote(out_dir),'--reps','400','--seed','20261019'),
    stdout=TRUE,stderr=TRUE)
  writeLines(res,file.path(out_dir,'Python_console.txt'))
  if (!is.null(attr(res,'status')) && attr(res,'status')!=0L) stop('Python failed; inspect Python_console.txt')
  stopifnot(file.exists(file.path(out_dir,'V19_Grid_324_Cells.csv')))
  a<-read.csv(file.path(root,'V19_Grid_324_Cells.csv')); b<-read.csv(file.path(out_dir,'V19_Grid_324_Cells.csv'))
  same<-isTRUE(all.equal(a,b,tolerance=1e-10))
  save_csv(data.frame(numeric_match=same,byte_match=identical(unname(tools::md5sum(file.path(root,'V19_Grid_324_Cells.csv'))),unname(tools::md5sum(file.path(out_dir,'V19_Grid_324_Cells.csv'))))),file.path(out_dir,'Python_comparison.csv'))
  if(!same) stop('Historical Python rerun did not match within tolerance; inspect version differences')
}

# R12/R39-R46: actual datasets, paired contrasts, denominators and endpoint IUT.
# Alternative learners and folds are sensitivity analyses, not selected to certify.
clinical_full <- function(root,out_dir) {
  cerv <- read.csv(file.path(root,'cervical_858_age_biopsy_hinselmann_schiller.csv'))
  names(cerv)[names(cerv)=='X'] <- 'age'; validate_data(cerv,858)
  heart <- read_clinical(file.path(root,'prepared_coronary_301.csv'))
  ext <- read.csv(file.path(root,'heart_cleveland_301_extended.csv'))
  stopifnot(nrow(ext)==301,all(ext$T1_flat_down %in% 0:1),all(ext$X==heart$age),all(ext$D==heart$D),all(ext$T1==heart$T1),all(ext$T2==heart$T2))
  alt <- heart; alt$T1 <- ext$T1_flat_down
  clinical <- list(cervical=cerv,coronary=heart,coronary_strict_ECG=alt)
  rows<-ends<-bounds<-desc<-list();i<-j<-k<-l<-0L
  for (nm in names(clinical)) {
    d<-clinical[[nm]]; n<-nrow(d); age<-d$age
    groups<-list(all=rep(TRUE,n),age_under35=age<35,age_35_to54=age>=35&age<55,age_55plus=age>=55)
    for (g in names(groups)) {ix<-groups[[g]];l<-l+1L;desc[[l]]<-data.frame(dataset=nm,group=g,n=sum(ix),D_positive=sum(d$D[ix]),T1_positive=sum(d$T1[ix]),T2_positive=sum(d$T2[ix]),discordant=sum(d$T1[ix]!=d$T2[ix]))}
    pol <- list(equal=rep(.5,n),constant_FN75=rep(.75,n),cervical_hypothetical=plogis(qlogis(.65)+.025*(age-35)))
    if(nm!='cervical') pol$coronary_hypothetical<-plogis(qlogis(.80)+.03*(age-55))
    for(seed in c(20261017L,20261104L,20261202L)) {
      set.seed(seed); folds<-make_folds(n)
      for (learner in c('linear','spline','marginal')) {
        if(learner=='marginal') nu<-list(p=rep(mean(d$D),n),q1=rep(mean(d$T1),n),q2=rep(mean(d$T2),n),fallback_folds=0L)
        else nu<-fit_three(age,d$D,d$T1,d$T2,folds,learner)
        est<-function(c) estimate_pair(d$D,d$T1,d$T2,nu$p,nu$q1,nu$q2,c)
        get<-function(z,nm) if(isTRUE(z$valid)) z[[nm]] else NA_real_
        for (label in names(pol)) {
          z<-est(pol[[label]]); i<-i+1L
          # uncertainty of chance-reference loss (orthogonal scores)
          ref<-function(t,q,c) {v<-c*nu$p*(1-q)+(1-c)*(1-nu$p)*q+(c-q)*(d$D-nu$p)+(1-c-nu$p)*(t-q);c(mean(v),sd(v)/sqrt(n))}
          a<-ref(d$T1,nu$q1,pol[[label]]); b<-ref(d$T2,nu$q2,pol[[label]])
          rows[[i]]<-data.frame(dataset=nm,seed=seed,learner=learner,policy=label,n=n,valid=isTRUE(z$valid),fallback_folds=nu$fallback_folds,
            kappa1=get(z,'kappa1'),kappa2=get(z,'kappa2'),delta=get(z,'delta'),se=get(z,'se'),lower=get(z,'delta')-qnorm(.975)*get(z,'se'),upper=get(z,'delta')+qnorm(.975)*get(z,'se'),R1=a[1],R2=b[1],R1_se=a[2],R2_se=b[2],R1_lower=a[1]-qnorm(.975)*a[2],R2_lower=b[1]-qnorm(.975)*b[2])
        }
        # Constant interval and function box are distinct inferential targets.
        for (interval in list(c(.1,.9),c(.4,.9))) {
          a<-est(interval[1]);b<-est(interval[2]);valid<-isTRUE(a$valid)&&isTRUE(b$valid)
          za<-get(a,'delta')/get(a,'se');zb<-get(b,'delta')/get(b,'se');j<-j+1L
          ends[[j]]<-data.frame(dataset=nm,seed=seed,learner=learner,L=interval[1],U=interval[2],valid=valid,delta_L=get(a,'delta'),delta_U=get(b,'delta'),p_T1=max(pnorm(za,lower.tail=FALSE),pnorm(zb,lower.tail=FALSE)),p_T2=max(pnorm(za),pnorm(zb)),two_direction_alpha=.025)
        }
        # Sharp minimum conditional reference over box as a plug-in diagnostic.
        minref<-function(q) mean(pmin(.4*nu$p*(1-q)+.6*(1-nu$p)*q,.9*nu$p*(1-q)+.1*(1-nu$p)*q))
        for(tau in c(.0001,.0005,.002)) for(direction in c('lower','upper')) {
          z<-one_step_bound(d$D,d$T1,d$T2,nu$p,nu$q1,nu$q2,tau,direction); crit<-qnorm(1-.05/6)
          k<-k+1L;bounds[[k]]<-data.frame(dataset=nm,seed=seed,learner=learner,tau=tau,direction=direction,target=z$target,se=z$se,valid=z$valid,
            min_ref1_plugin=minref(nu$q1),min_ref2_plugin=minref(nu$q2),component_alpha=.05/6,
            certified=isTRUE(z$valid)&&if(direction=='lower') z$target-crit*z$se>0 else z$target+crit*z$se<0)
        }
      }
    }
  }
  mcrows<-list();mi<-0L
  for(nm in names(clinical)) {
    dd<-clinical[[nm]]
    for(gr in c('all','D_positive','D_negative')) {
      ix<-if(gr=='all')rep(TRUE,nrow(dd))else if(gr=='D_positive')dd$D==1 else dd$D==0
      tab<-table(factor(dd$T1[ix],levels=0:1),factor(dd$T2[ix],levels=0:1))
      discord<-tab[1,2]+tab[2,1];mi<-mi+1L
      mcrows[[mi]]<-data.frame(dataset=nm,group=gr,n=sum(ix),T1_only=tab[2,1],T2_only=tab[1,2],
        exact_McNemar_p=if(discord>0)binom.test(tab[2,1],discord,p=.5)$p.value else 1,
        estimand='Paired positivity difference, not kappa contrast')
    }
  }
  save_csv(do.call(rbind,mcrows),file.path(out_dir,'R44_McNemar_paired_positivity.csv'))
  save_csv(do.call(rbind,rows),file.path(out_dir,'R12_R39_R43_R45_clinical_policies.csv'))
  save_csv(do.call(rbind,ends),file.path(out_dir,'R41_R45_constant_IUT.csv'))
  save_csv(do.call(rbind,bounds),file.path(out_dir,'R41_R45_policy_box_components.csv'))
  save_csv(do.call(rbind,desc),file.path(out_dir,'R42_clinical_sparse_strata.csv'))
  save_csv(data.frame(age=c(20,35,50),FN_weight=plogis(qlogis(.65)+.025*(c(20,35,50)-35))),file.path(out_dir,'R40_cervical_policy_ages.csv'))
  # Categorical example: exact stratified empirical reference; descriptive only.
  crc<-read.csv(file.path(root,'crc_diabetes_168_fit_fobt_biopsy.csv')); stopifnot(nrow(crc)==168,all(as.matrix(crc)%in%0:1))
  d<-crc$D; p<-ave(d,crc$X,FUN=mean);q1<-ave(crc$T1,crc$X,FUN=mean);q2<-ave(crc$T2,crc$X,FUN=mean)
  catrows<-lapply(c(.1,.5,.75,.9),function(c0){z<-estimate_pair(d,crc$T1,crc$T2,p,q1,q2,c0);data.frame(c=c0,kappa1=if(z$valid)z$kappa1 else NA,kappa2=if(z$valid)z$kappa2 else NA,delta=if(z$valid)z$delta else NA)})
  save_csv(do.call(rbind,catrows),file.path(out_dir,'R47_categorical_descriptive.csv'))
}

# R31/R33/R34: separate exact/near-boundary experiments with true sharp and
# smoothed bounds. Calibrate each geometry separately instead of reusing zstar.
# A crossing geometry is constructed by varying sensitivity across t; all
# probabilities are checked, and the root is computed on a dense quadrature.
review_law <- function(t,z,geometry) {
  if(geometry=='atom') return(boundary_law(t,z))
  # T2 sensitivity shift gives tunable dominance; slope creates crossing.
  list(p=.30-.10*t,se1=.78+.08*t,sp1=.90-.06*t,
       se2=.78+.08*(1-t)+z,sp2=.90-.06*(1-t))
}
review_truth <- function(z,tie,geometry,taus=c(.0001,.0005,.002)) {
  t<-c(0,(seq_len(10001)-.5)/10001); w<-c(tie,rep((1-tie)/10001,10001));a<-review_law(t,z,geometry)
  stopifnot(all(unlist(a)>=0 & unlist(a)<=1))
  q1<-a$p*a$se1+(1-a$p)*(1-a$sp1);q2<-a$p*a$se2+(1-a$p)*(1-a$sp2)
  C1<-sum(w*a$p*(1-a$p)*(a$se1+a$sp1-1));C2<-sum(w*a$p*(1-a$p)*(a$se2+a$sp2-1))
  V1<-sum(w*(1-a$p)*q1);V2<-sum(w*(1-a$p)*q2);b<-C1*V2-C2*V1
  h<-C1*(a$p-q2)-C2*(a$p-q1); L<-.4;U<-.9
  sm<-unlist(lapply(taus,function(tau)c(b+sum(w*soft_element(h,L,U,tau,'lower')$g),b+sum(w*soft_element(h,L,U,tau,'upper')$g))))
  list(lower=b+sum(w*pmin(L*h,U*h)),upper=b+sum(w*pmax(L*h,U*h)),smooth=sm,hmin=min(h[w>0]),hmax=max(h[w>0]))
}
run_calibrated_boundaries <- function(reps=500,out_dir) {
  set.seed(20261203); taus<-c(.0001,.0005,.002);crit<-qnorm(1-.05/6);rows<-list(); geomrows<-list();i<-g<-0L
  geom<-data.frame(geometry=c(rep('atom',4),'crossing'),tie=c(.35,.20,.50,0,0))
  for (ig in seq_len(nrow(geom))) {
    typ<-geom$geometry[ig];tie<-geom$tie[ig];interval<-if(typ=='atom') c(.65,.98) else c(-.14,.10)
    root<-uniroot(function(z) review_truth(z,tie,typ)$lower,interval,tol=1e-12)$root
    if(typ=='crossing'){chk<-review_truth(root,tie,typ);stopifnot(chk$hmin<0,chk$hmax>0)}
    # Offsets are illustrative, not clinically validated. Report true bounds.
    for(offset in c(-.01,-.003,0,.003,.01)) {
      zstar<-root+offset;truth<-review_truth(zstar,tie,typ);g<-g+1L
      geomrows[[g]]<-data.frame(geometry=typ,tie=tie,offset=offset,z=zstar,true_lower=truth$lower,true_upper=truth$upper,h_min=truth$hmin,h_max=truth$hmax,crosses_zero=truth$hmin<0&&truth$hmax>0)
      for(n in c(250,858,1500)) for(rho in c(0,.25,.55)) for(learner in c('oracle','spline')) {
        # Use both orientations from the SAME generated paired datasets.
        est<-ses<-array(NA_real_,c(reps,6,2)); cert<-array(FALSE,c(reps,6,2));fallback<-0L
        for(rr in seq_len(reps)) {
          t<-ifelse(runif(n)<tie,0,runif(n));law<-review_law(t,zstar,typ);d<-as.integer(runif(n)<law$p)
          tt<-paired_frechet(ifelse(d==1,law$se1,1-law$sp1),ifelse(d==1,law$se2,1-law$sp2),rho)
          if(learner=='oracle') nu<-list(p=law$p,q1=law$p*law$se1+(1-law$p)*(1-law$sp1),q2=law$p*law$se2+(1-law$p)*(1-law$sp2),fallback_folds=0L)
          else nu<-fit_three(30+45*t,d,tt$t1,tt$t2,make_folds(n),'spline')
          fallback<-fallback+nu$fallback_folds
          for(sw in 1:2) {
            a<-if(sw==1) tt$t1 else tt$t2;b<-if(sw==1) tt$t2 else tt$t1;q1<-if(sw==1)nu$q1 else nu$q2;q2<-if(sw==1)nu$q2 else nu$q1
            for(jj in seq_along(taus)) for(dr in 1:2) {
              k<-2*(jj-1)+dr;direction<-if(dr==1)'lower' else 'upper';zz<-one_step_bound(d,a,b,nu$p,q1,q2,taus[jj],direction)
              if(isTRUE(zz$valid)&&is.finite(zz$target)){est[rr,k,sw]<-zz$target;ses[rr,k,sw]<-zz$se;cert[rr,k,sw]<-if(dr==1)zz$target-crit*zz$se>0 else zz$target+crit*zz$se<0}
            }
          }
        }
        for(sw in 1:2) {
          lower<-if(sw==1)truth$lower else -truth$upper;upper<-if(sw==1)truth$upper else -truth$lower
          null<-rep(c(lower<=1e-9,upper>=-1e-9),3); ts<-if(sw==1)truth$smooth else -truth$smooth[c(2,1,4,3,6,5)]
          false_any<-if(any(null))mean(rowSums(cert[,null,sw,drop=FALSE],dims=1)>0) else 0
          true_any<-if(any(!null))mean(rowSums(cert[,!null,sw,drop=FALSE],dims=1)>0) else NA_real_
          for(k in 1:6){ok<-is.finite(est[,k,sw]) & is.finite(ses[,k,sw]);r<-mean(cert[,k,sw]);i<-i+1L
            rows[[i]]<-data.frame(geometry=typ,tie=tie,zstar=zstar,offset=offset,n=n,coupling=rho,learner=learner,orientation=sw,tau=taus[ceiling(k/2)],direction=if(k%%2==1)'lower' else 'upper',true_lower=lower,true_upper=upper,true_smooth=ts[k],null_component=null[k],reps=reps,valid=sum(ok),invalid=sum(!ok),cert_rate_all=r,cert_rate_valid=if(any(ok))mean(cert[ok,k,sw]) else NA_real_,rate_mcse=sqrt(r*(1-r)/reps),bias=mean(est[ok,k,sw]-ts[k]),mean_se=mean(ses[ok,k,sw]),emp_sd=sd(est[ok,k,sw]),false_any_certificate=false_any,true_any_certificate=true_any,fallback_folds=fallback)
          }
        }
      }
      save_csv(do.call(rbind,rows),file.path(out_dir,'R31_R33_R34_calibrated_components.csv'))
      save_csv(do.call(rbind,geomrows),file.path(out_dir,'R34_calibrated_truths.csv'))
      cat('Calibrated geometry complete:',typ,tie,offset,'\n')
    }
  }
}

# R36: report all attempted datasets and resamples, even failures. This is a
# separate exploratory case bootstrap, NOT the historic ridge-spline band.
run_local_review <- function(reps=200,boot=2000,out_dir) {
  set.seed(20261105);rows<-list();i<-0L;ages<-c(22,25,34,43,52,61,70,73);costs<-c(.2,.5,.8)
  for(n in c(250,858)) for(sc in c('equal','crossing','t2adv')) for(prev in c(.05,.20)) {
    truth<-local_truth(ages,costs,prev,sc)
    for(rr in seq_len(reps)) {
      ds<-continuous_dataset(n,prev,sc,.25);point<-local_curve(ds$age,ds$d,ds$t1,ds$t2,ages,costs)
      good<-0L;crit<-NA_real_;covered<-NA;reason<-'point_failed'
      if(!is.null(point)&&all(is.finite(point))) {
        bb<-matrix(NA_real_,boot,length(point));reason<-'bootstrap_success_below_95pct'
        for(b in seq_len(boot)){idx<-sample.int(n,n,replace=TRUE);z<-local_curve(ds$age[idx],ds$d[idx],ds$t1[idx],ds$t2[idx],ages,costs);if(!is.null(z)&&all(is.finite(z)))bb[b,]<-z}
        bb<-bb[complete.cases(bb),,drop=FALSE];good<-nrow(bb)
        if(good>=ceiling(.95*boot)) {se<-apply(bb,2,sd);reason<-'degenerate_bootstrap_se';if(all(is.finite(se)&se>0)){st<-apply(abs(sweep(sweep(bb,2,point,'-'),2,se,'/')),1,max);crit<-as.numeric(quantile(st,.95,names=FALSE));covered<-all(abs(point-truth)<=crit*se);reason<-'ok'}}
      }
      i<-i+1L;rows[[i]]<-data.frame(n=n,scenario=sc,prevalence=prev,replicate=rr,requested_boot=boot,used_boot=good,failed_or_not_attempted=boot-good,critical_value=crit,covered=covered,status=reason)
      if(rr%%10==0L || rr==reps){save_csv(do.call(rbind,rows),file.path(out_dir,'R36_local_band_all_attempts.csv'));cat('Local replicate:',rr,'of',reps,'\n')}
    }
    tab<-do.call(rbind,rows);save_csv(tab,file.path(out_dir,'R36_local_band_all_attempts.csv'))
    summary<-do.call(rbind,lapply(split(tab,list(tab$n,tab$scenario,tab$prevalence),drop=TRUE),function(x){ok<-x$status=='ok';data.frame(n=x$n[1],scenario=x$scenario[1],prevalence=x$prevalence[1],attempts=nrow(x),valid=sum(ok),failure=sum(!ok),conditional_coverage=if(any(ok))mean(x$covered[ok])else NA_real_,coverage_and_success=sum(x$covered[ok])/nrow(x))}))
    save_csv(summary,file.path(out_dir,'R36_local_band_summary.csv'));cat('Local band completed:',n,sc,prev,'\n')
  }
}


# Focused continuation V2. Frozen design; separate from previous results.
# Only these four tasks are executed; no calls to earlier full stages.
input_zip <- normalizePath(file.choose(), mustWork=TRUE)
stopifnot(grepl('\\.zip$', input_zip, ignore.case=TRUE))
entries <- unzip(input_zip,list=TRUE)$Name
if(any(grepl('(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\)', entries))) stop('Unsafe ZIP paths')
root <- tempfile('r49_followup_'); dir.create(root); unzip(input_zip,exdir=root)
needed <- c('prepared_coronary_301.csv','cervical_858_age_biopsy_hinselmann_schiller.csv','JBS_V13_3_original_source.R','R01_R49_verified_status.csv','previous_results/RUN_STATUS.csv','input_md5.csv')
stopifnot(all(file.exists(file.path(root,needed))))
manifest <- read.csv(file.path(root,'input_md5.csv'),stringsAsFactors=FALSE)
stopifnot(all(file.exists(file.path(root,manifest$file))),identical(unname(tools::md5sum(file.path(root,manifest$file))),manifest$md5))
out <- file.path(dirname(input_zip),'Reviewer49_FOLLOWUP_V2_RESULTS'); dir.create(out,showWarnings=FALSE)
stopifnot(dir.exists(out))
# Do not merge or overwrite previous results. Keep their evidence as a separate copy.
if(!dir.exists(file.path(out,'previous_results'))) stopifnot(file.copy(file.path(root,'previous_results'),out,recursive=TRUE))
file.copy(file.path(root,'R01_R49_verified_status.csv'),out,overwrite=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'session_before.txt'))
if(!requireNamespace('brglm2',quietly=TRUE)) install.packages('brglm2',repos='https://cloud.r-project.org')
stopifnot(requireNamespace('brglm2',quietly=TRUE))
# Detect changed input bytes or package/R version before reusing checkpoints.
signature <- list(version='focused_v2_20261204',input=manifest,R=R.version.string,brglm2=as.character(packageVersion('brglm2')),rng=RNGkind())
sigpath <- file.path(out,'RUN_SIGNATURE.rds')
if(file.exists(sigpath)) stopifnot(identical(readRDS(sigpath),signature)) else saveRDS(signature,sigpath)
# Load ONLY named definitions from original historical R source, never its driver.
orig <- new.env(parent=globalenv())
want <- c('CFG','clip01','logline','make_local_recipe','local_design','fit_ridge_binomial','ridge_local_predict','fit_marginal_spline','predict_local_components','local_surface','bootstrap_joint_local','mc_truth_functions_v11','mc_generate_v11','mc_true_local_delta_v11','regression_delta_v11','relative_fn_loss','loss_scale')
exprs <- parse(file.path(root,'JBS_V13_3_original_source.R'),encoding='UTF-8')
for(ex in exprs) if(is.call(ex)&&identical(ex[[1]],as.name('<-'))&&is.symbol(ex[[2]])&&as.character(ex[[2]]) %in% want) eval(ex,orig)
stopifnot(all(vapply(want,exists,logical(1),envir=orig,inherits=FALSE)))
stopifnot(orig$CFG$local_ridge_lambda==.8,orig$CFG$ridge_gradient_tol==.001,orig$CFG$bootstrap_min_success==.95)
# Immutable, deterministic per-block checkpoints. Interrupted blocks rerun; completed blocks do not.
checkpoint <- function(path,fun) {
  if(file.exists(path)) return(readRDS(path))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  z <- fun(); tmp <- tempfile('writing_',tmpdir=dirname(path)); saveRDS(z,tmp)
  if(!file.rename(tmp,path)) stop('Could not commit checkpoint: ',path)
  z
}
write_table <- function(x,name) {write.csv(x,file.path(out,name),row.names=FALSE,na=''); invisible(x)}
statuspath <- file.path(out,'FOLLOWUP_STATUS.csv')
status <- if(file.exists(statuspath)) read.csv(statuspath,stringsAsFactors=FALSE) else data.frame(stage=character(),state=character(),started=character(),finished=character(),detail=character())
run_task <- function(name,fn) {
  status <<- status[status$stage!=name,,drop=FALSE]
  start <- format(Sys.time(),'%Y-%m-%d %H:%M:%S')
  status <<- rbind(status,data.frame(stage=name,state='RUNNING',started=start,finished='',detail=''))
  write.csv(status,statuspath,row.names=FALSE); cat('\n=== ',name,' ===\n',sep='')
  err <- tryCatch({fn();NULL},error=function(e)conditionMessage(e))
  i <- nrow(status); status$state[i] <<- if(is.null(err)) 'EXECUTED_REVIEW_REQUIRED' else 'ERROR'
  status$finished[i] <<- format(Sys.time(),'%Y-%m-%d %H:%M:%S'); status$detail[i] <<- if(is.null(err)) '' else err
  write.csv(status,statuspath,row.names=FALSE); if(!is.null(err)) cat('ERROR: ',err,'\n')
}
# R21: exact finite-support law, all six gradients checked against contamination derivatives.
# Test the actual implementation on expanded integer counts, not merely a duplicate formula.
check_R21 <- function() {
  st <- expand.grid(x=1:3,d=0:1,t1=0:1,t2=0:1); w <- seq_len(nrow(st))+2L; w <- w/sum(w)
  law <- function(w,tau,dir) {
    p <- q1 <- q2 <- numeric(nrow(st))
    for(x in 1:3) {ix<-st$x==x; ww<-w[ix]/sum(w[ix]);p[ix]<-sum(ww*st$d[ix]);q1[ix]<-sum(ww*st$t1[ix]);q2[ix]<-sum(ww*st$t2[ix])}
    C1<-sum(w*(st$d-p)*(st$t1-q1));C2<-sum(w*(st$d-p)*(st$t2-q2));V1<-sum(w*(1-p)*q1);V2<-sum(w*(1-p)*q2)
    h<-C1*(p-q2)-C2*(p-q1);g<-soft_element(h,.4,.9,tau,dir)$g
    list(value=C1*V2-C2*V1+sum(w*g),p=p,q1=q1,q2=q2)
  }
  rows<-list(); j<-0L; idx<-rep(seq_len(nrow(st)),seq_len(nrow(st))+2L)
  for(tau in c(.0001,.0005,.002)) for(dir in c('lower','upper')) {
    a<-law(w,tau,dir); z<-one_step_bound(st$d[idx],st$t1[idx],st$t2[idx],a$p[idx],a$q1[idx],a$q2[idx],tau,dir)
    first<-match(seq_len(nrow(st)),idx); eps<-1e-6
    nd<-vapply(seq_len(nrow(st)),function(k){v<- -w;v[k]<-v[k]+1;(law(w+eps*v,tau,dir)$value-law(w-eps*v,tau,dir)$value)/(2*eps)},0.0)
    swapped<-one_step_bound(st$d[idx],st$t2[idx],st$t1[idx],a$p[idx],a$q2[idx],a$q1[idx],tau,if(dir=='lower')'upper' else 'lower')
    j<-j+1L;rows[[j]]<-data.frame(tau=tau,direction=dir,target_error=abs(z$target-a$value),gradient_error=max(abs(z$IF[first]-nd)),IF_mean=mean(z$IF),swap_target_error=abs(z$target+swapped$target),swap_se_error=abs(z$se-swapped$se))
  }
  a<-do.call(rbind,rows);a$pass<-with(a,target_error<1e-10 & gradient_error<1e-7 & abs(IF_mean)<1e-10 & swap_target_error<1e-10 & swap_se_error<1e-10)
  write_table(a,'R21_gradient_checks.csv');stopifnot(all(a$pass))
}
# R31/R33/R34: re-calibrate each geometry; use same datasets for oracle and fitted.
# Predefined 12 cells (not 192+450). B=500 independent datasets per cell.
# 500 gives only modest precision at alpha=.05/6; report Monte Carlo uncertainty.
truth_full <- function(z,tie,geometry,m=20001L) {
  t<-c(0,(seq_len(m)-.5)/m); w<-c(tie,rep((1-tie)/m,m));a<-review_law(t,z,geometry)
  stopifnot(all(unlist(a)>=0 & unlist(a)<=1))
  p<-a$p;q1<-p*a$se1+(1-p)*(1-a$sp1);q2<-p*a$se2+(1-p)*(1-a$sp2)
  C1<-sum(w*p*(1-p)*(a$se1+a$sp1-1));C2<-sum(w*p*(1-p)*(a$se2+a$sp2-1));V1<-sum(w*(1-p)*q1);V2<-sum(w*(1-p)*q2)
  b<-C1*V2-C2*V1;h<-C1*(p-q2)-C2*(p-q1); minR<-function(q)sum(w*pmin(.4*p*(1-q)+.6*(1-p)*q,.9*p*(1-q)+.1*(1-p)*q))
  sm<-unlist(lapply(c(.0001,.0005,.002),function(tau)c(b+sum(w*soft_element(h,.4,.9,tau,'lower')$g),b+sum(w*soft_element(h,.4,.9,tau,'upper')$g))))
  list(lower=b+sum(w*pmin(.4*h,.9*h)),upper=b+sum(w*pmax(.4*h,.9*h)),smooth=sm,hmin=min(h[w>0]),hmax=max(h[w>0]),minR1=minR(q1),minR2=minR(q2))
}
rate_ci <- function(k,n) {if(n==0)return(c(NA_real_,NA_real_));unname(binom.test(k,n)$conf.int)}
run_boundary_focus <- function() {
  design<-rbind(data.frame(geometry='atom',tie=.35,n=250,margin=c(0,.00015,.0006)),data.frame(geometry='atom',tie=.35,n=858,margin=c(0,-.00015,.00015,.0006)),data.frame(geometry='atom',tie=c(.20,.50),n=858,margin=0),data.frame(geometry='crossing',tie=0,n=858,margin=c(0,.00015,.0006)))
  design$id<-sprintf('B%02d',seq_len(nrow(design)));design$reps<-500L;design$shared_uniform_mix<-.25
  truths<-lapply(seq_len(nrow(design)),function(i){a<-design[i,]; interval<-if(a$geometry=='atom')c(.65,.98)else c(-.14,.10);z<-uniroot(function(z)truth_full(z,a$tie,a$geometry)$lower-a$margin,interval,tol=1e-12)$root;t<-truth_full(z,a$tie,a$geometry);fine<-truth_full(z,a$tie,a$geometry,m=80001L);stopifnot(abs(fine$lower-a$margin)<1e-8,abs(fine$lower-t$lower)<1e-8,abs(fine$upper-t$upper)<1e-8,max(abs(fine$smooth-t$smooth))<1e-8,min(fine$minR1,fine$minR2)>1e-8);if(a$geometry=='crossing')stopifnot(fine$hmin<0,fine$hmax>0);c(list(z=z),fine)})
  truth_df<-do.call(rbind,lapply(seq_along(truths),function(i){t<-truths[[i]];cbind(design[i,],data.frame(z=t$z,lower=t$lower,upper=t$upper,hmin=t$hmin,hmax=t$hmax,minR1=t$minR1,minR2=t$minR2),as.data.frame(as.list(setNames(t$smooth,paste0('theta',1:6)))))}));write_table(truth_df,'R34_focused_truths.csv')
  raw<-list();zidx<-0L;taus<-c(.0001,.0005,.002);crit<-qnorm(1-.05/6)
  for(i in seq_len(nrow(design))) {a<-design[i,];tr<-truths[[i]];n<-a$n
    for(start in seq(1,500,by=25)) {end<-min(start+24,500);pfile<-file.path(out,'checkpoints','boundary',paste0(a$id,'_',start,'.rds'))
      block<-checkpoint(pfile,function(){ rrout<-list();k<-0L
        for(rr in start:end) {set.seed(4100000L+1000L*i+rr);t<-ifelse(runif(n)<a$tie,0,runif(n));law<-review_law(t,tr$z,a$geometry);d<-as.integer(runif(n)<law$p);tt<-paired_shared(ifelse(d==1,law$se1,1-law$sp1),ifelse(d==1,law$se2,1-law$sp2),.25);fold<-make_folds(n)
          for(learner in c('oracle','spline')) {nu<-if(learner=='oracle')list(p=law$p,q1=law$p*law$se1+(1-law$p)*(1-law$sp1),q2=law$p*law$se2+(1-law$p)*(1-law$sp2),fallback_folds=0L) else tryCatch(fit_three(30+45*t,d,tt$t1,tt$t2,fold,'spline'),error=function(e)e)
            eligible<-FALSE;if(!inherits(nu,'error')){minref<-function(q)mean(pmin(.4*nu$p*(1-q)+.6*(1-nu$p)*q,.9*nu$p*(1-q)+.1*(1-nu$p)*q));eligible<-min(minref(nu$q1),minref(nu$q2))>1e-8}
            for(j in seq_along(taus)) for(dr in 1:2) {col<-2*(j-1)+dr;direction<-if(dr==1)'lower'else'upper';fit<-if(inherits(nu,'error'))nu else tryCatch(one_step_bound(d,tt$t1,tt$t2,nu$p,nu$q1,nu$q2,taus[j],direction),error=function(e)e);ok<-!inherits(fit,'error')&&isTRUE(fit$valid)&&is.finite(fit$target)&&eligible;k<-k+1L;rrout[[k]]<-data.frame(id=a$id,replicate=rr,learner=learner,component=col,tau=taus[j],direction=direction,truth_smooth=tr$smooth[col],sharp_null=if(dr==1)tr$lower<=1e-8 else tr$upper>=-1e-8,estimate=if(ok)fit$target else NA_real_,se=if(ok)fit$se else NA_real_,valid=ok,certified=if(ok)if(dr==1)fit$target-crit*fit$se>0 else fit$target+crit*fit$se<0 else FALSE,fallback=if(inherits(nu,'error'))NA_integer_ else nu$fallback_folds,reason=if(ok)'' else if(inherits(fit,'error'))conditionMessage(fit) else 'invalid SE or reference')}
          }
        };do.call(rbind,rrout)})
      zidx<-zidx+1L;raw[[zidx]]<-block;cat('Boundary ',a$id,': ',end,'/500\n',sep='')
    }
  }
  dat<-do.call(rbind,raw);write_table(dat,'R31_R33_R34_raw.csv')
  sm<-lapply(split(dat,list(dat$id,dat$learner,dat$component),drop=TRUE),function(x){ok<-x$valid;k<-sum(x$certified);N<-nrow(x);ci<-rate_ci(k,N);data.frame(id=x$id[1],learner=x$learner[1],component=x$component[1],tau=x$tau[1],direction=x$direction[1],sharp_null=x$sharp_null[1],truth_smooth=x$truth_smooth[1],N=N,valid=sum(ok),invalid=sum(!ok),rate=k/N,mcse=sqrt((k/N)*(1-k/N)/N),MC_low=ci[1],MC_high=ci[2],rate_valid=if(any(ok))mean(x$certified[ok])else NA_real_,bias=if(any(ok))mean(x$estimate[ok]-x$truth_smooth[ok])else NA_real_,mean_se=if(any(ok))mean(x$se[ok])else NA_real_,emp_sd=sd(x$estimate[ok]),fallback_total=sum(x$fallback,na.rm=TRUE))})
  write_table(do.call(rbind,sm),'R31_R33_R34_components.csv')
  fam<-lapply(split(dat,list(dat$id,dat$learner),drop=TRUE),function(x){rr<-split(x,x$replicate);f<-vapply(rr,function(y)any(y$certified&y$sharp_null),FALSE);p<-vapply(rr,function(y)any(y$certified&!y$sharp_null),FALSE);ci<-rate_ci(sum(f),length(f));pc<-rate_ci(sum(p),length(p));data.frame(id=x$id[1],learner=x$learner[1],reps=length(f),false_any=mean(f),false_low=ci[1],false_high=ci[2],power_any=if(any(!x$sharp_null))mean(p)else NA_real_,power_low=if(any(!x$sharp_null))pc[1]else NA_real_,power_high=if(any(!x$sharp_null))pc[2]else NA_real_,all_six_valid=sum(vapply(rr,function(y)all(y$valid),FALSE)))})
  write_table(do.call(rbind,fam),'R31_R33_R34_family.csv')
}
# R46: new nonlinear coronary-calibrated law; original stacked sandwich comparator.
# True delta integrated exactly over the empirical age distribution used for sampling.
run_coronary_focus <- function() {
  df<-read.csv(file.path(root,'prepared_coronary_301.csv'));validate_data(df,301)
  fit0<-function(y,ix=rep(TRUE,nrow(df))){fit<-glm(y~age,data=data.frame(y=y[ix],age=df$age[ix]),family=binomial(),method=brglm2::brglmFit,type='AS_mean',control=glm.control(maxit=200));stopifnot(isTRUE(fit$converged),all(is.finite(coef(fit))));fit}
  models<-list(p=fit0(df$D),se1=fit0(df$T1,df$D==1),fp1=fit0(df$T1,df$D==0),se2=fit0(df$T2,df$D==1),fp2=fit0(df$T2,df$D==0))
  law<-function(age){pr<-function(m)clamp01(predict(m,newdata=data.frame(age=age),type='response'));x<-(age-47.5)/27.5;list(p=expit(logit(pr(models$p))+.85*sin(3*x)),se1=expit(logit(pr(models$se1))+.55*sin(2*x)),se2=expit(logit(pr(models$se2))-.50*sin(2*x)),sp1=1-pr(models$fp1),sp2=1-pr(models$fp2))}
  a<-law(df$age);kfun<-function(se,sp){q<-a$p*se+(1-a$p)*(1-sp);mean(a$p*(1-a$p)*(se+sp-1))/mean(.75*a$p*(1-q)+.25*(1-a$p)*q)};truth<-kfun(a$se1,a$sp1)-kfun(a$se2,a$sp2)
  write_table(data.frame(age=df$age,a),'R46_DGM_age_law.csv');write_table(data.frame(true_delta=truth,c=.75,age_distribution='empirical with replacement',mix=.25),'R46_truth.csv')
  raw<-list();ii<-0L
  for(n in c(301,1000)) for(start in seq(1,500,by=25)) {end<-min(start+24,500);block<-checkpoint(file.path(out,'checkpoints','coronary',paste0(n,'_',start,'.rds')),function(){rows<-list();j<-0L;for(rr in start:end){set.seed(6200000L+1000L*n+rr);age<-sample(df$age,n,replace=TRUE);a<-law(age);d<-as.integer(runif(n)<a$p);tt<-paired_shared(ifelse(d==1,a$se1,1-a$sp1),ifelse(d==1,a$se2,1-a$sp2),.25);fold<-make_folds(n);dd<-data.frame(X=age,D=d,T1=tt$t1,T2=tt$t2)
    for(m in c('linear','spline','oracle','benchmark')) {fb<-NA_integer_;z<-tryCatch({if(m=='benchmark'){q<-orig$regression_delta_v11(dd,policies='fn_075');list(valid=TRUE,delta=q$delta[1],se=q$se_delta[1])}else{nu<-if(m=='oracle')list(p=a$p,q1=a$p*a$se1+(1-a$p)*(1-a$sp1),q2=a$p*a$se2+(1-a$p)*(1-a$sp2),fallback_folds=0L)else fit_three(age,d,tt$t1,tt$t2,fold,m);fb<-nu$fallback_folds;estimate_pair(d,tt$t1,tt$t2,nu$p,nu$q1,nu$q2,.75)}},error=function(e)e);ok<-!inherits(z,'error')&&isTRUE(z$valid)&&is.finite(z$delta)&&is.finite(z$se)&&z$se>0;j<-j+1L;rows[[j]]<-data.frame(n=n,replicate=rr,method=m,truth=truth,valid=ok,delta=if(ok)z$delta else NA_real_,se=if(ok)z$se else NA_real_,fallback=fb,reason=if(ok)''else if(inherits(z,'error'))conditionMessage(z)else if(is.null(z$reason))'invalid'else z$reason)}
  };do.call(rbind,rows)});ii<-ii+1L;raw[[ii]]<-block;cat('Coronary n=',n,': ',end,'/500\n',sep='')}
  dat<-do.call(rbind,raw);write_table(dat,'R46_raw.csv');res<-list();j<-0L
  for(n in unique(dat$n)){dn<-dat[dat$n==n,];matched<-as.integer(names(which(tapply(dn$valid,dn$replicate,all))));for(m in unique(dn$method))for(subset in c('method_valid','all_four_matched')){x<-dn[dn$method==m,];ok<-x$valid;if(subset=='all_four_matched')ok<-ok&x$replicate%in%matched;e<-x$delta[ok]-truth;cover<-abs(e)<=qnorm(.975)*x$se[ok];N<-sum(ok);j<-j+1L;res[[j]]<-data.frame(n=n,method=m,subset=subset,attempts=nrow(x),included=N,failed=sum(!x$valid),bias=if(N)mean(e)else NA_real_,mse=if(N)mean(e^2)else NA_real_,coverage=if(N)mean(cover)else NA_real_,coverage_mcse=if(N)sqrt(mean(cover)*(1-mean(cover))/N)else NA_real_,coverage_and_included=sum(cover)/nrow(x),mean_se=if(N)mean(x$se[ok])else NA_real_,emp_sd=sd(x$delta[ok]))}}
  write_table(do.call(rbind,res),'R46_summary.csv')
}
# R36: original ridge-spline recipe, original paired-subject bootstrap, B=2000.
# Three exploratory MC cells, 20 datasets each; NOT definitive calibration.
# Plus actual cervical dataset with original finite age/loss grid restricted to [20,50].
run_local_focus <- function() {
  cfg<-data.frame(n=c(250,858,858),scenario=c('null','t2_local','t2_strong'),shape=c('linear','nonlinear','nonlinear'),grid=c('central','central','upper_sparse'),reps=20L)
  write_table(cfg,'R36_design.csv');B<-2000L; costs<-c(.25,.5,.75);rows<-list();k<-0L
  attempt<-function(dat,xg,truth,seed){tryCatch({fit<-orig$fit_marginal_spline(dat);bt<-orig$bootstrap_joint_local(dat,fit,xg,costs,B=B,seed=seed);r<-bt$results;ok<-isTRUE(bt$status$accepted_for_finite_grid_CI)&&!is.null(r)&&all(is.finite(r$simultaneous_low))&&all(is.finite(r$simultaneous_high));cov<-NA;if(ok&&!is.null(truth)){loc<-match(paste(truth$X,truth$c),paste(r$X,r$c));stopifnot(!anyNA(loc));cov<-all(r$simultaneous_low[loc]<=truth$delta & r$simultaneous_high[loc]>=truth$delta)};list(ok=ok,covered=cov,success=bt$status$success[1],reason=if(ok)''else'band rejected or nonfinite',attempts=bt$attempts,band=r,status=bt$status)},error=function(e)list(ok=FALSE,covered=NA,success=0L,reason=conditionMessage(e),attempts=NULL,band=NULL,status=NULL))}
  cervical<-read.csv(file.path(root,'cervical_858_age_biopsy_hinselmann_schiller.csv'));validate_data(cervical,858,c('X','D','T1','T2'))
  # Actual data: fixed grid deliberately avoids extreme ages; no coverage claim without truth.
  actual<-checkpoint(file.path(out,'checkpoints','local','cervical_actual.rds'),function()attempt(cervical,seq(20,50,by=5),NULL,720001L));if(!is.null(actual$band))write_table(actual$band,'R36_cervical_original_ridge_band.csv');if(!is.null(actual$attempts))write_table(actual$attempts,'R36_cervical_bootstrap_attempts.csv');write_table(data.frame(accepted=actual$ok,requested=B,success=actual$success,reason=actual$reason),'R36_cervical_bootstrap_status.csv')
  for(i in seq_len(nrow(cfg))){a<-cfg[i,];xg<-if(a$grid=='central')c(20,25,30,35,40)else c(40,45,50,55,60);truth<-orig$mc_true_local_delta_v11(xg,costs,a$scenario,a$shape)
    for(rr in seq_len(a$reps)){z<-checkpoint(file.path(out,'checkpoints','local',sprintf('L%d_%03d.rds',i,rr)),function(){set.seed(730000L+1000L*i+rr);dat<-orig$mc_generate_v11(a$n,a$scenario,a$shape);attempt(dat,xg,truth,740000L+1000L*i+rr)});k<-k+1L;rows[[k]]<-data.frame(cell=i,n=a$n,scenario=a$scenario,shape=a$shape,grid=a$grid,replicate=rr,B=B,success=z$success,accepted=z$ok,covered=z$covered,reason=z$reason);write_table(do.call(rbind,rows),'R36_MC_attempts.csv');cat('Local cell ',i,': ',rr,'/',a$reps,'\n',sep='')}
  }
  dat<-do.call(rbind,rows);sm<-lapply(split(dat,dat$cell),function(x){ok<-x$accepted & !is.na(x$covered);N<-sum(ok);k<-sum(x$covered[ok]);ci<-rate_ci(k,N);data.frame(cell=x$cell[1],n=x$n[1],scenario=x$scenario[1],shape=x$shape[1],grid=x$grid[1],attempts=nrow(x),accepted=N,conditional_coverage=if(N)k/N else NA_real_,MC_low=ci[1],MC_high=ci[2],coverage_and_acceptance=k/nrow(x),B=B,note='Exploratory finite-grid; 20 datasets per cell, not definitive calibration')});write_table(do.call(rbind,sm),'R36_MC_summary.csv')
}
run_task('R21_gradient',check_R21)
if(!any(status$stage=='R21_gradient'&status$state=='EXECUTED_REVIEW_REQUIRED'))stop('Gradient verification failed; boundary inference must not proceed')
run_task('R31_R33_R34_boundary',run_boundary_focus)
run_task('R46_coronary',run_coronary_focus)
run_task('R36_original_ridge_bootstrap',run_local_focus)
writeLines(capture.output(sessionInfo()),file.path(out,'session_after.txt'))
cat('\nAll scheduled tasks attempted. Inspect FOLLOWUP_STATUS.csv, not just this message.\nResults: ',out,'\n',sep='')
})
