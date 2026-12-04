#===========================================================================
# Supplementary code: pairwise change score reliability and dependability
# with a simulated data set
#
# Companion code for the analyses in "Evaluating Change Score Reliability of 
# the Patient Health Questionnaire-9 and Generalized Anxiety Disorder-7 Across 
# Two Longitudinal Mental Health Studies" and the analytic method used in 
# "Multidimensional nonadditivity in one-facet G-theory designs: A profile analysis 
# approach" in Psychological Methods (Grochowalski et al., 2022)
#
# Layout:
#   section 1 - simulate item data (7 items x 5 waves, scored 0-3)
#   section 2 - estimation functions
#   section 3 - change score analysis for all pairs of waves
#   section 4 - tables and plots
#
# To run with real data, replace section 1 with read.csv(). Data need one
# row per person, one column per item x wave, and column names sharing a
# unique prefix per wave (b_g1...b_g7, t1_g1...t1_g7, etc.), then set
# the timepoints vector to the prefixes.
#
# Requires dplyr, tidyr, ggplot2, and foreach packages.
# Full run takes a few minutes - the parallel analysis resamples 5000
# times per call.
#===========================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(foreach)

#===========================================================================
# 1. Simulate data
#
# Generating model is the one-facet design with a systematic person x item
# interaction:  X_pi = mu_t + gamma_p + pi_i + f_p*v_i + e
# Persons keep a stable trait plus a wave-specific true deviation (the
# deviations are what make true change variance - without them all change
# is error). The f_p*v_i term is the profile dimension that classical
# reliability lumps into error.
#===========================================================================

set.seed(20260828) # reproduce the example exactly

n_persons <- 250
n_items   <- 7     # GAD-7 style, items scored 0-3
timepoints <- c("b_g", "t1_g", "t2_g", "t3_g", "t4_g")
n_time    <- length(timepoints)

# wave means - slight average symptom decline
mu_t <- seq(1.10, 0.85, length.out = n_time)

# variance components for the person side
var_trait       <- 0.20 # stable person trait
var_true_change <- 0.05 # wave-specific true deviation

# item severity effects, constant over waves, sum to zero
pi_i <- c(0.35, 0.15, 0.05, -0.05, -0.10, -0.15, -0.25)

# profile dimension: item contrast (two item clusters, e.g. cognitive vs
# somatic) times a person loading with stable + wave-specific parts
v_i <- c(1, 1, 1, -1, -1, -1, 0) / sqrt(6)
var_profile_stable <- 0.10
var_profile_change <- 0.03

sd_error <- 0.45

# person components
theta_p <- rnorm(n_persons, 0, sqrt(var_trait))
phi_p   <- rnorm(n_persons, 0, sqrt(var_profile_stable))
delta_pt <- matrix(rnorm(n_persons * n_time, 0, sqrt(var_true_change)),
                   nrow = n_persons, ncol = n_time)
fdev_pt  <- matrix(rnorm(n_persons * n_time, 0, sqrt(var_profile_change)),
                   nrow = n_persons, ncol = n_time)

# build item responses one wave at a time, round and clamp to 0-3
dat <- data.frame(id = seq_len(n_persons))

for (t in seq_len(n_time)) {
  lat <- outer(theta_p + delta_pt[, t], rep(1, n_items)) +
         outer(rep(1, n_persons), pi_i) +
         outer(phi_p + fdev_pt[, t], v_i) +
         mu_t[t] +
         matrix(rnorm(n_persons * n_items, 0, sd_error),
                nrow = n_persons, ncol = n_items)

  obs <- pmin(pmax(round(lat), 0), 3)

  colnames(obs) <- paste0(timepoints[t], seq_len(n_items)) # b_g1..b_g7 etc.
  dat <- cbind(dat, obs)
}

# monotone dropout, roughly 7% of remaining sample per follow-up wave.
# Analysis below uses complete cases per PAIR of waves, so pairwise n's
# differ, as in real longitudinal data.
dropout_wave <- rep(Inf, n_persons)
for (t in 2:n_time) {
  at_risk <- which(is.infinite(dropout_wave))
  drops   <- at_risk[runif(length(at_risk)) < 0.07]
  dropout_wave[drops] <- t
}
for (t in 2:n_time) {
  gone <- which(dropout_wave <= t)
  if (length(gone) > 0) {
    dat[gone, paste0(timepoints[t], seq_len(n_items))] <- NA
  }
}

cat("Simulated data: ", nrow(dat), "persons x", n_items, "items x",
    n_time, "occasions\n")
print(colSums(!is.na(dat[, paste0(timepoints, 1)])))  # n per wave

#===========================================================================
# 2. Estimation functions
#===========================================================================

# computes residual sum of squares cross prod matrix:
residsscp <- function(mydata) {
  sscpmatrix <- matrix(NA, nrow = ncol(mydata), ncol = ncol(mydata))
  for (i in 1:ncol(mydata)) {
    for (j in 1:ncol(mydata)) {
      sscpmatrix[i, j] <- sum(apply(cbind(mydata[, i], mydata[, j]), 1, prod))
    }
  }
  return(sscpmatrix)
}

# Parallel analysis random singular value generation:
# permutes the residual entries its times and keeps the myp quantile of the
# squared singular values under no structure. Observed values above these
# count as real dimensions.
getransings <- function(mymatrix,  # matrix of resids
                        its = 100, # num iterations
                        myp        # p val for selection
) {
  myvector <- as.vector(as.matrix(mymatrix))
  myresults <- vector()
  foreach(i = 1:its) %do% {
    myran <- sample(myvector, length(myvector), replace = F)
    myranmat <- matrix(myran, ncol = ncol(mymatrix), byrow = T)
    myresults <- c(myresults, svd(myranmat)$d^2)
  }
  myout <- matrix(myresults, ncol = ncol(mymatrix), byrow = T)
  return(apply(myout, 2, quantile, myp))
}

# Get singular values/profiles from residual matrix.
# Double-centers the data (removes person and item main effects), takes the
# svd of the residual sscp, uses parallel analysis to decide how many
# dimensions are systematic, then splits the residual MS into systematic
# (MSNA) and error (MSE) pieces.
calcsingular <- function(mydata) {  # input persons x items
  # double center: r_pi = x_pi - rowmean - colmean + grandmean
  yi. <- apply(mydata, 1, mean)
  yj. <- apply(mydata, 2, mean)
  y.. <- mean(apply(mydata, 2, mean))
  resid <- mydata
  for (i in 1:nrow(mydata)) {
    for (j in 1:ncol(mydata)) {
      resid[i, j] <- mydata[i, j] - yi.[i] - yj.[j] + y..
    }
  }
  mysvd <- svd(residsscp(resid))
  output <- list()
  output$v <- mysvd$v
  output$u <- mysvd$u
  myransings <- getransings(resid, its = 5000, .99) # Resample p-value
  diffs <- mysvd$d - myransings
  # keep dims up to the first non-significant singular value
  singkeep <- min(which((diffs > 0) == FALSE)) - 1
  if (length(myransings) < 5 & !is.infinite(singkeep)) { singkeep = 1 }
  if (is.infinite(singkeep)) { singkeep = ncol(resid) }
  output$singular <- mysvd$d
  output$resid    <- resid
  output$singkeep <- mysvd$d[1:singkeep]
  output$ransings <- myransings
  if (singkeep == 0) {
    # nothing systematic - all residual is error
    n.p <- nrow(mydata)
    n.i <- ncol(mydata)
    output$lambda <- 1.00
    output$corlam <- 1.00
    SSNA  <- 0
    SSA   <- sum(mysvd$d[1:n.i])
    MSPIE <- (sum(mysvd$d) / ((n.p - 1) * (n.i - 1)))
    MSE   <- MSPIE
    MSNA  <- 0
    output$MSE  = MSE
    output$MSNA = MSNA
  } else {
    # split residual SS: kept dims are systematic, the rest is error
    output$lambda <- 1 - (sum(mysvd$d[1:singkeep]) / sum(mysvd$d))
    n.p <- nrow(mydata)
    n.i <- ncol(mydata)
    output$corlam <- output$lambda * ((n.i * n.p) / ((n.i - 1) * (n.p - 1)))
    SSNA  <- sum(mysvd$d[1:singkeep])
    SSA   <- sum(mysvd$d[(singkeep + 1):n.i])
    MSE   <- SSA / ((n.p - singkeep - 1) * (n.i - singkeep - 1))
    MSPIE <- (sum(mysvd$d) / ((n.p - 1) * (n.i - 1)))
    MSNA  <- MSPIE - MSE
    output$MSE  = MSE
    output$MSNA = MSNA
  }
  return(output)
}

# Single-facet generalizability analysis (persons x items) plus the profile
# split of the residual from calcsingular. varp/vari/varpie are the usual
# EMS solutions; rel is the single-wave g coefficient.
gencoff <- function(data, showres = TRUE) {
  output <- list()
  xp. <- apply(data, 1, mean)
  x.i <- apply(data, 2, mean)
  x.. <- mean(xp.)
  ssp <- (sum((xp. - x..)^2)) * ncol(data) #ssp
  ssi <- (sum((x.i - x..)^2)) * nrow(data) #ssi
  msp <- ssp / (nrow(data) - 1) #msp
  msi <- ssi / (ncol(data) - 1) #msi
  res <- data - matrix(rep(as.matrix(xp.), ncol(data)),
                       ncol = ncol(data), byrow = F) -
    matrix(rep(t(as.matrix(x.i)), nrow(data)),
           ncol = ncol(data), byrow = T) + x..
  sspie <- sum(res^2) #sspie
  mspie <- sspie / ((nrow(data) - 1) * (ncol(data) - 1)) #mspie
  vari   <- (msi - mspie) / nrow(data) #vari
  varpie <- mspie #varpi,e
  varp   <- (msp - mspie) / ncol(data) #var p
  vard   <- varpie / ncol(data)
  output$sspie <- sspie
  if (showres == TRUE) {
    output$res <- res
  }
  mysing <- calcsingular(data)
  output$mspie      <- mspie
  output$msi        <- msi
  output$vari       <- vari
  output$varpie     <- varpie
  output$varp       <- varp
  output$rel        <- varp / (varp + (vard))
  output$MSNA       <- mysing$MSNA
  output$MSE        <- mysing$MSE
  output$cor.lambda <- mysing$corlam
  output$obs.sing   <- mysing$singular
  output$ran.sing   <- mysing$ransings
  return(output)
}

# Change score reliability analysis for one pair of waves (same persons,
# same items, complete cases only). Main outputs:
#   $class           classical change reliability (rho_D)
#   $profile.rel     profile reliability (rho_Lambda) - relative/ranking use
#   $profile.dep     profile dependability (Phi_Lambda) - absolute use
#   $profile.dep.cut cut score dependability (Psi_Lambda) at each observed
#                    change score in $difs
#   $sem.abs/.rel    change score SEMs
# Change scores are in item-mean units; multiply $difs by the number of
# items for the total score metric. Assumes at least one dimension is kept
# at time 1.
d.analysis <- function(indata.1, indata.2) {

  indata.1 <- apply(indata.1, 2, as.numeric)
  indata.2 <- apply(indata.2, 2, as.numeric)
  output <- list()
  output$p.obs.1 <- p.obs.1 <- apply(indata.1, 1, mean)
  output$p.obs.2 <- p.obs.2 <- apply(indata.2, 1, mean)
  output$i.obs.1 <- i.obs.1 <- apply(indata.1, 2, mean)
  output$i.obs.2 <- i.obs.2 <- apply(indata.2, 2, mean)
  g1 <- gencoff(indata.1)
  g2 <- gencoff(indata.2)
  output$varp  <- g1$varp
  output$varp2 <- g2$varp
  # G - theory no interaction
  num <- g1$varp + g2$varp - 2 * cov(p.obs.1, p.obs.2)
  den <- num + (g1$varpie / ncol(indata.1)) +
    (g2$varpie / ncol(indata.1)) -
    2 * cov(as.vector(as.matrix(g1$res)),
            as.vector(as.matrix((g2$res)))) / ncol(indata.1)
  output$err.cov <- cov(as.vector(as.matrix(g1$res)),
                        as.vector(as.matrix((g2$res))))
  output$change.gtheory <- num / den
  # get classical
  num <- g1$varp + g2$varp - 2 * cov(p.obs.1, p.obs.2)
  den <- var(p.obs.1) + var(p.obs.2) - 2 * cov(p.obs.1, p.obs.2)
  output$class <- num / den # classical

  u.obs <- svd(g1$res)$u
  v.obs <- svd(g1$res)$v
  s.obs <- svd(g1$res)$d

  u.obs.2 <- svd(g2$res)$u
  v.obs.2 <- svd(g2$res)$v
  s.obs.2 <- svd(g2$res)$d

  # dims kept by parallel analysis at time 1
  singkeep1 <- sum(g1$obs.sing > g1$ran.sing)

  # correct sign of the dims.
  for (i in 1:ncol(indata.1)) {
    if (cor(u.obs[, i], p.obs.1) < 0) {
      u.obs[, i] <- u.obs[, i] * (-1)
      v.obs[i, ] <- v.obs[i, ] * (-1)
    }
    if (cor(u.obs[, i], u.obs.2[, i]) < 0) {
      u.obs.2[, i] <- u.obs.2[, i] * (-1)
      v.obs.2[i, ] <- v.obs.2[i, ] * (-1)
    }
  }

  # person profile scores on the kept dims
  output$pre.pi.1 <- pre.pi <- u.obs[, 1:singkeep1] *
    s.obs[1:singkeep1] / sqrt(ncol(indata.1))
  output$pre.pi.2 <- pre.pi.2 <- u.obs.2[, 1:singkeep1] *
    s.obs.2[1:singkeep1] / sqrt(ncol(indata.1))

  #adjusted person variance
  # take the profile-predictable part out of the person means, then
  # re-estimate var p with the profile-based MSE instead of mspie.
  # as.numeric strips the 1-col matrix from scale() so cov() below returns
  # scalars - no change to the numbers.
  p.mod <- lm(p.obs.1 ~ u.obs[, 1:singkeep1])
  output$p.pre <- p.pre <- as.numeric(scale(p.obs.1, scale = F) -
    predict(p.mod, newdata =
              as.data.frame(cbind(u.obs[, 1:singkeep1]))))
  ssp <- sum((p.pre - mean(p.pre))^2) * ncol(indata.1)
  msp <- ssp / (nrow(indata.1) - 1 - singkeep1) # df lost per kept dim
  output$p.var.adj <- p.var.adj <- (msp - g1$MSE) / ncol(indata.1)

  #adjusted item variance
  i.mod <- lm(i.obs.1 ~ v.obs[, 1:singkeep1])
  output$i.pre <- i.pre <- as.numeric(scale(i.obs.1, scale = F) -
    predict(i.mod, newdata =
              as.data.frame(cbind(v.obs[, 1:singkeep1]))))
  ssi <- sum((i.pre - mean(i.pre))^2) * nrow(indata.1)
  msi <- ssi / (ncol(indata.1) - 1 - singkeep1)
  output$i.var.adj <- i.var.adj <- (msi - g1$MSE) / nrow(indata.1)

  # time 2
  #adjusted persons variance
  p.mod.2 <- lm(p.obs.2 ~ u.obs[, 1:singkeep1])
  output$p.pre.2 <- p.pre.2 <- as.numeric(scale(p.obs.2, scale = F) -
    predict(p.mod.2, newdata =
              as.data.frame(cbind(u.obs.2[, 1:singkeep1]))))
  ssp.2 <- sum((p.pre.2 - mean(p.pre.2))^2) * ncol(indata.1)
  msp.2 <- ssp.2 / (nrow(indata.1) - 1 - singkeep1)
  output$p.var.adj.2 <- p.var.adj.2 <- (msp.2 - g2$MSE) / ncol(indata.1)

  #adjusted item variance
  i.mod.2 <- lm(i.obs.2 ~ v.obs.2[, 1:singkeep1])
  output$i.pre.2 <- i.pre.2 <- as.numeric(scale(i.obs.2, scale = F) -
    predict(i.mod.2, newdata =
              as.data.frame(cbind(v.obs.2[, 1:singkeep1]))))
  ssi.2 <- sum((i.pre.2 - mean(i.pre.2))^2) * nrow(indata.1)
  msi.2 <- ssi.2 / (ncol(indata.2) - 1 - singkeep1)
  output$i.var.adj.2 <- i.var.adj.2 <- (msi.2 - g2$MSE) / nrow(indata.1)

  # of non-dimensional errors
  # rebuild each residual matrix from only the non-kept dims = pure error
  pre.res.1 <- u.obs[, (singkeep1 + 1):ncol(indata.1)] %*%
    diag(s.obs[(singkeep1 + 1):ncol(indata.1)]) %*%
    t(v.obs[, (singkeep1 + 1):ncol(indata.1)])
  pre.res.2 <- u.obs.2[, (singkeep1 + 1):ncol(indata.1)] %*%
    diag(s.obs.2[(singkeep1 + 1):ncol(indata.1)]) %*%
    t(v.obs.2[, (singkeep1 + 1):ncol(indata.1)])

  # adjusted true change variance over adjusted true change + random error
  # (error covariance across waves comes out of the denominator)
  num <- p.var.adj + p.var.adj.2 - 2 * cov(p.pre, p.pre.2)
  den <- num +
    g1$MSE / ncol(indata.1) +
    g2$MSE / ncol(indata.1) - 2 * cov(as.vector(pre.res.1),
                                      as.vector(pre.res.2)) / ncol(indata.1)
  output$errvar1 <- g1$MSE
  output$errvar2 <- g2$MSE

  output$profile.rel <- num / den # profile reliability

  difs <- sort(unique(p.obs.2 - p.obs.1))

  # cut score dependability: each observed change score D gets its own
  # coefficient by adding the squared distance of D from the mean change
  # (less sampling variance of the effects) to the numerator, per
  # Miller & Kane (2001)
  adj <- (difs - mean(p.obs.2 - p.obs.1))^2 -
    (p.var.adj / nrow(indata.1) +
       p.var.adj.2 / nrow(indata.1) -
       cov(p.pre, p.pre.2) / nrow(indata.1) +
       i.var.adj / ncol(indata.1) +
       i.var.adj.2 / ncol(indata.1) -
       2 * cov(i.pre, i.pre.2) / ncol(indata.1) +
       g1$MSE / (ncol(indata.1) * nrow(indata.1)) +
       g2$MSE / (ncol(indata.1) * nrow(indata.1)) -
       2 * cov(as.vector(pre.res.1),
               as.vector(pre.res.2)) / (ncol(indata.1) * nrow(indata.1)))

  num.dep <- num + adj

  # absolute error adds the adjusted item variance and its covariance
  den.dep <- num.dep +
    i.var.adj / ncol(indata.1) +
    i.var.adj.2 / ncol(indata.1) -
    2 * cov(i.pre, i.pre.2) / ncol(indata.1) +
    g1$MSE / ncol(indata.1) +
    g2$MSE / ncol(indata.1) - 2 * cov(as.vector(pre.res.1),
                                      as.vector(pre.res.2)) / ncol(indata.1)

  output$difs <- difs

  output$profile.dep.cut <- num.dep / den.dep # change score dependency

  output$profile.dep <- num / (num + i.var.adj / ncol(indata.1) +
                                 i.var.adj.2 / ncol(indata.1) -
                                 2 * cov(i.pre, i.pre.2) / ncol(indata.1) +
                                 g1$MSE / ncol(indata.1) +
                                 g2$MSE / ncol(indata.1) -
                                 2 * cov(as.vector(pre.res.1),
                                         as.vector(pre.res.2)) / ncol(indata.1))
  output$n <- nrow(indata.1)

  # change score SEMs, absolute (with item effects) and relative
  output$sem.abs <- sqrt(i.var.adj / ncol(indata.1) +
                           i.var.adj.2 / ncol(indata.1) -
                           2 * cov(i.pre, i.pre.2) / ncol(indata.1) +
                           g1$MSE / ncol(indata.1) +
                           g2$MSE / ncol(indata.1) -
                           2 * cov(as.vector(pre.res.1),
                                   as.vector(pre.res.2)) / ncol(indata.1))

  output$sem.rel <- sqrt(g1$MSE / ncol(indata.1) +
                           g2$MSE / ncol(indata.1) -
                           2 * cov(as.vector(pre.res.1),
                                   as.vector(pre.res.2)) / ncol(indata.1))

  output$mean.diff <- mean(p.obs.2 - p.obs.1)
  output$sd.diff   <- sd(p.obs.2 - p.obs.1)

  return(output)
}

#===========================================================================
# 3. Pairwise change score analysis
#
# For every pair of waves (i < j): classical reliability, profile
# reliability, profile dependability, the cut score dependability curve,
# and the change in the first singular vector (item profile).
#===========================================================================

n <- length(timepoints)

# empty upper-triangular matrices for the results
classical_mat   <- matrix(NA, nrow = n, ncol = n,
                          dimnames = list(timepoints, timepoints))
profile_rel_mat <- classical_mat
profile_dep_mat <- classical_mat
n_mat           <- classical_mat # sample size per pair

# baseline first singular vector - reference direction for aligning the
# profiles from later waves
baseline_mat <- dat %>% select(starts_with("b_g")) %>% na.omit()
v_baseline   <- calcsingular(baseline_mat)$v[, 1]

dep_curves     <- list()
singular_lines <- list()
pair_labels    <- vector()

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {

    t1 <- dat %>% select(starts_with(timepoints[i]))
    t2 <- dat %>% select(starts_with(timepoints[j]))

    # complete cases across BOTH waves
    complete_rows <- complete.cases(t1, t2)
    t1_use <- t1[complete_rows, ]
    t2_use <- t2[complete_rows, ]

    # store sample size
    n_mat[i, j] <- nrow(t1_use)

    # run analysis
    myd <- d.analysis(t1_use, t2_use)

    # dependability curve for this pair; difs * n_items puts the change
    # scores on the total score metric
    dep_curve <- data.frame(
      dif   = myd$difs * n_items,
      dep   = myd$profile.dep.cut,
      label = paste(timepoints[i], "→", timepoints[j]))
    dep_curves[[length(dep_curves) + 1]] <- dep_curve

    # store reliability metrics
    classical_mat[i, j]   <- myd$class
    profile_rel_mat[i, j] <- myd$profile.rel
    profile_dep_mat[i, j] <- myd$profile.dep

    # first singular vectors for this pair
    mys1 <- calcsingular(t1_use)
    mys2 <- calcsingular(t2_use)
    v1 <- as.vector(mys1$v[, 1])
    v2 <- as.vector(mys2$v[, 1])

    # svd sign is arbitrary - align both with baseline before differencing
    if (cor(v1, v_baseline) < 0) v1 <- -1 * v1
    if (cor(v2, v_baseline) < 0) v2 <- -1 * v2

    singular_lines[[length(singular_lines) + 1]] <- v2 - v1
    pair_labels <- c(pair_labels, paste(timepoints[i], "→", timepoints[j]))
  }
}

#===========================================================================
# 4. Results
#===========================================================================

cat("\nPairwise complete-case sample sizes:\n")
print(n_mat)

cat("\nClassical change score reliability (rho_D):\n")
print(round(as.data.frame(classical_mat), 3))

cat("\nProfile change score reliability (rho_Lambda; relative/ranking use):\n")
print(round(as.data.frame(profile_rel_mat), 3))

cat("\nProfile change score dependability (Phi_Lambda; absolute use):\n")
print(round(as.data.frame(profile_dep_mat), 3))

# change in the first singular vector for each pair of waves
plot(1:n_items, singular_lines[[1]], type = "l", col = 1, lty = 1,
     ylim = range(unlist(singular_lines)),
     xlab = "Item", ylab = expression(Delta ~ "Profile"),
     main = "Change in First Singular Vector Between Occasions")
for (k in 2:length(singular_lines)) {
  lines(1:n_items, singular_lines[[k]], col = k, lty = 1)
}
legend("topright", legend = pair_labels,
       col = 1:length(singular_lines), lty = 1, cex = 0.6)

# first singular vector at each wave, aligned to baseline
sv_curves <- list()
for (tp in timepoints) {
  mat <- dat %>% select(starts_with(tp)) %>% na.omit()
  if (nrow(mat) > 0) {
    mys <- calcsingular(mat)
    if (!is.null(mys$v)) {
      v_current <- as.vector(mys$v[, 1])
      if (length(v_current) == length(v_baseline)) {
        cval <- suppressWarnings(cor(v_current, v_baseline))
        if (!is.na(cval) && cval < 0) {
          v_current <- -1 * v_current
        }
        sv_curves[[tp]] <- v_current
      } else {
        warning(paste("Skipping", tp, "- mismatched vector length."))
      }
    }
  }
}

sv_df <- do.call(rbind, lapply(names(sv_curves), function(tp) {
  data.frame(
    Timepoint = tp,
    Item      = seq_along(sv_curves[[tp]]),
    V1        = sv_curves[[tp]]
  )
}))

print(
  ggplot(sv_df, aes(x = Item, y = V1, color = Timepoint)) +
    geom_line(linewidth = 1) +
    labs(
      title = "First Singular Vectors (Aligned to Baseline)",
      x = "Item",
      y = expression(paste("Aligned ", v[1])),
      color = "Timepoint"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
)

# cut score dependability curves. Dependability is lowest near the mean
# change and rises toward the tails - bigger observed changes are measured
# with more confidence.
all_dep_df <- bind_rows(dep_curves)

print(
  ggplot(all_dep_df, aes(x = dif, y = dep, color = label)) +
    geom_line() +
    labs(x = "Change Score (total-score units)",
         y = "Dependability") +
    theme_minimal() +
    theme(legend.position = "bottom", legend.title = element_blank()) +
    scale_color_discrete(name = "Timepoint Pairs") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray")
)
