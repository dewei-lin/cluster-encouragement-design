# ==============================================================================================================
# sim3_functions.R | Base model and Wald estimator shared by every simulation in the report
# ==============================================================================================================
# Role in the report
#   Parameters of the data generating process (Section 2.2), the outcome model (equation 1), the clusterings
#   and Louvain communities (Sections 2.1 and 3.3), informative users (Section 2.1) and the Wald estimator with
#   its clustered standard error (Section 3.3). Sourced by sim4_functions.R; never run on its own.
# Tags
#   Every function carries a tag: [REPORT] with the part of the report the function serves, or [UNUSED] when
#   only the project's earlier studies call the function (their scripts are not in this repository).
#   [REPORT]  P, size_pmf, cstar_grid, outcome(), clustering(), louvain_labels(), informative(),
#             complete_rand(), na_fit, wald_pool()
#   [UNUSED]  r_grid, m_grid, make_pop() (replaced by make_pop4() in sim4_functions.R), tsls_fit(), ols_fit(),
#             run_rep(), run_task(), truth_task()
# History
#   Written for the project's third simulation study (no encouragement, or an encouragement randomized over
#   users or clusters, analyzed by the Wald estimator and by two-stage least squares). The outcome model is
#   equation (6) of Liu, Zhou, Li and Hu (2024) with uptake in place of treatment, plus a cluster confounder nu
#   and a user confounder U. The caller defines out_dir before sourcing this file.
# ==============================================================================================================

# ---------------------------------------------------------------- [REPORT] parameters, Section 2.2
P <- list(size_min = 12, size_exp = 4, size_max = 1000,          # pr(n_j = k) proportional to k^-4, 12 <= k <= 1000
          d_lo = 3, d_hi = 9,                                     # d_j ~ Uniform(3, 9): mean inside degree of cluster j
          p = 5, s2_b = 0.3,                                      # covariates X_i1..X_i5: variance 1, intraclass corr 0.3
          p_always = 0.20,                                        # share of always-takers (20%)
          mu0 = 1, delta = 1, alpha0 = 1, alpha = 1,              # equation (1): mu_0, delta (direct), alpha_0,
                                                                  # alpha (spillover), as in Liu et al.
          beta_cl = c(1, 0.8), beta_in = c(1, 0.5, 0.5),          # equation (1): beta_CL and beta_IN (Liu)
          g_nu = 0.7, g_U = 0.7,                                  # 0.7 nu and 0.7 U in the uptake index s_i
          g_nu_y = -0.7, g_U_y = -0.7,                            # -0.7 nu and -0.7 U in the outcome: negative selection
          sigma = 0.7)                                            # sd of epsilon_i (Liu: 2)
r_grid <- c(0.2, 1, 2)                                            # [UNUSED] the report's r comes from sim5_peer.R
cstar_grid <- c(0.15, 0.35, 0.60)                                 # [REPORT] complier shares c*
m_grid <- c(800, 1500, 3000)                                      # [UNUSED] the report's m comes from sim5_peer.R

size_pmf <- local({
  k <- P$size_min:P$size_max
  w <- k^(-P$size_exp)
  list(k = k, p = w / sum(w), mean = sum(k * w) / sum(w))
})

# ---------------------------------------------------------------- [UNUSED] population of the earlier study
# make_pop4() in sim4_functions.R makes the same random draws in the same order and builds the uptake types
# of the peer-influence model instead; the report uses make_pop4(). The description below applies to both.
# One draw of m clusters. Inside cluster j, pairs are linked with probability d_j / (n_j - 1), d_j uniform
# on (d_lo, d_hi); r * n candidate cut edges join two users drawn uniformly (Liu). Uptake types come from
# one latent index s_i, which depends on three covariates, the cluster effect nu and the user effect U; the
# complier scenarios use the same index (common random numbers). The confounders raise uptake and lower the
# outcome (negative selection), so the bias of the naive comparison has the sign of the spillover it misses
# and the two cannot offset. The baseline holds every part of the outcome that does not respond to uptake:
# Liu's covariates, alpha0 for users with neighbors, the two confounders and the network-correlated error
# eps_i + sum_k A_ik eps_k.
make_pop <- function(m, r) {
  size <- size_pmf$k[sample.int(length(size_pmf$k), m, replace = TRUE, prob = size_pmf$p)]
  n <- sum(size)
  cl <- rep(seq_len(m), size)
  start <- cumsum(c(0, size[-m]))
  d_j <- runif(m, P$d_lo, P$d_hi)
  e_in <- do.call(rbind, lapply(seq_len(m), function(j) {
    pr <- which(upper.tri(matrix(FALSE, size[j], size[j])), arr.ind = TRUE)
    pr[runif(nrow(pr)) < min(1, d_j[j] / (size[j] - 1)), , drop = FALSE] + start[j]
  }))
  n_cross <- round(r * n)
  a <- sample.int(n, n_cross, replace = TRUE)
  b <- sample.int(n, n_cross, replace = TRUE)
  e_cross <- unique(cbind(pmin(a, b), pmax(a, b))[cl[a] != cl[b], , drop = FALSE])
  e <- rbind(e_in, e_cross)
  A <- Matrix::sparseMatrix(i = c(e[, 1], e[, 2]), j = c(e[, 2], e[, 1]), x = 1, dims = c(n, n))
  deg <- tabulate(c(e), n)
  cutdeg <- tabulate(c(e_cross), n)
  X <- matrix(rnorm(m * P$p, 0, sqrt(P$s2_b)), m, P$p)[cl, , drop = FALSE] +
    matrix(rnorm(n * P$p, 0, sqrt(1 - P$s2_b)), n, P$p)
  nu <- rnorm(m)
  U <- rnorm(n)
  s <- -0.3 * X[, 1] + 0.6 * X[, 2] + 0.4 * X[, 3] + P$g_nu * nu[cl] + P$g_U * U + rnorm(n)
  sd_s <- sqrt(0.09 + 0.36 + 0.16 + P$g_nu^2 + P$g_U^2 + 1)
  always <- s > qnorm(1 - P$p_always) * sd_s
  complier <- vapply(cstar_grid, function(cs) !always & s > qnorm(1 - P$p_always - cs) * sd_s, logical(n))
  x_in <- cbind(outer = as.numeric(cutdeg > 0), cutdeg = cutdeg, indeg = deg - cutdeg)
  x_cl <- cbind(size = size / size_pmf$mean, density = tabulate(cl[e_in[, 1]], m) / choose(size, 2))
  eps <- rnorm(n, 0, P$sigma)
  base <- P$mu0 + P$alpha0 * (deg > 0) + as.numeric(x_cl[cl, ] %*% P$beta_cl) +
    as.numeric(x_in %*% P$beta_in) + P$g_nu_y * nu[cl] + P$g_U_y * U + eps + as.numeric(A %*% eps)
  list(m = m, n = n, cl = cl, size = size, e = e, A = A, deg = deg,
       An = Matrix::Diagonal(x = ifelse(deg > 0, 1 / deg, 0)) %*% A,
       X = X, always = always, complier = complier, base = base)
}

# [REPORT] equation (1), Section 2.2: the outcome under an uptake vector D is the baseline plus the direct
# effect delta plus alpha times the share of adopting neighbors
outcome <- function(pop, D) pop$base + P$delta * D + P$alpha * as.numeric(pop$An %*% D)

# ---------------------------------------------------------------- clusterings and informative users
# [REPORT] clustering(): the units of design C (Section 3.3), either the true clusters or the Louvain
# communities. The report uses the number of units K and the labels lab. A clustering is a label per user.
# The adjustment set W (used only by the earlier two-stage least squares analysis) holds, for the clustering
# in use, the scaled size and density of the cluster and the means over all its members of the three network
# covariates (outer indicator, cut edges, inside degree) and of the five covariates, all fixed before
# assignment.
clustering <- function(pop, lab) {
  K <- max(lab)
  size <- tabulate(lab, K)
  inside <- lab[pop$e[, 1]] == lab[pop$e[, 2]]
  cutdeg <- tabulate(c(pop$e[!inside, ]), pop$n)
  density <- ifelse(size > 1, tabulate(lab[pop$e[inside, 1]], K) / pmax(choose(size, 2), 1), 0)
  outer <- as.numeric(cutdeg > 0)
  indeg <- pop$deg - cutdeg
  W <- cbind(size = size / size_pmf$mean, density = density,
             rowsum(cbind(outer, cutdeg, indeg), lab) / size, rowsum(pop$X, lab) / size)
  list(K = K, lab = lab, size = size, purity = mean(inside), W = W)
}

# [REPORT] Louvain communities at resolution 1 on the full graph (Section 3.3; panel B of Tables 2 and 3)
louvain_labels <- function(pop) {
  g <- igraph::make_graph(as.vector(t(pop$e)), n = pop$n, directed = FALSE)
  as.integer(factor(as.integer(igraph::membership(igraph::cluster_louvain(g, resolution = 1)))))
}

# [REPORT] the informative users I of Section 3.3: users whose neighbors all share their encouragement
# (Liu et al., Section 3.2)
informative <- function(pop, Zi) {
  nz <- as.numeric(pop$A %*% Zi)
  ifelse(Zi == 1, nz == pop$deg, nz == 0)
}

# [REPORT] complete randomization of k units, floor(k / 2) encouraged (assumption A5; designs U and C)
complete_rand <- function(k) {
  z <- integer(k)
  z[sample.int(k, floor(k / 2))] <- 1L
  z
}

# ---------------------------------------------------------------- estimators
# [REPORT] na_fit, the empty result. The report uses est, se and df; F and the Anderson-Rubin pieces are
# returned for the earlier study only.
# Every fit returns the estimate, its standard error, the degrees of freedom of the t interval, the
# first-stage F and the pieces of the Anderson-Rubin statistic: the contrasts pY and pD (in Y and in D) and
# their variances and covariance vYY, vYD, vDD, so that tau0 lies in the AR set when
# (pY - tau0 pD)^2 <= t^2 (vYY - 2 tau0 vYD + tau0^2 vDD).
na_fit <- c(est = NA, se = NA, df = NA, F = NA, pY = NA, pD = NA, vYY = NA, vYD = NA, vDD = NA)

# [REPORT] the Wald estimator and its standard error, Section 3.3 ("Standard errors and measures"); every
# Wald row of Tables 2, 3 and 4. The groups g are the randomized clusters under design C and the Louvain
# communities under design U; the interval uses t with df = (number of groups - 1).
# Wald estimator over a sample: the ratio of the differences in arm means of Y and D. Delta-method standard
# error with the clusters g as the units of the outer sum: with a_i = Z_i / n_1 - (1 - Z_i) / n_0 and
# u_i = Y_i - est * D_i, se^2 = sum_g {sum_{i in g} a_i (u_i - ubar_{Z_i})}^2 / (Dbar_1 - Dbar_0)^2.
wald_pool <- function(Y, D, Z, g) {
  a1 <- Z == 1
  n1 <- sum(a1)
  n0 <- sum(!a1)
  if (n1 < 2 || n0 < 2) return(na_fit)
  lin <- function(v) ifelse(a1, (v - mean(v[a1])) / n1, -(v - mean(v[!a1])) / n0)
  pY <- mean(Y[a1]) - mean(Y[!a1])
  pD <- mean(D[a1]) - mean(D[!a1])
  est <- pY / pD
  sY <- as.numeric(rowsum(lin(Y), g))
  sD <- as.numeric(rowsum(lin(D), g))
  vYY <- sum(sY^2)
  vYD <- sum(sY * sD)
  vDD <- sum(sD^2)
  c(est = est, se = sqrt(vYY - 2 * est * vYD + est^2 * vDD) / abs(pD), df = length(sY) - 1,
    F = pD^2 / vDD, pY = pY, pD = pD, vYY = vYY, vYD = vYD, vDD = vDD)
}

# [UNUSED] earlier study only. Limitation (v) of the report quotes that study's two-stage least squares
# results, which this repository does not reproduce.
# Just-identified two-stage least squares of y on (1, d, W) with instruments (1, z, W), cluster-robust by g
# with the CR1 factor kappa = {G / (G - 1)} {(N - 1) / (N - k)}. Residuals use the observed d. The first-stage
# F is the squared robust t statistic of z in the least squares fit of d on (1, z, W); the AR pieces come
# from the least squares fits of y and d on (1, z, W) with the same variance formula.
tsls_fit <- function(y, d, z, W, g) {
  X <- cbind(1, d, W)
  Q <- cbind(1, z, W)
  Bi <- tryCatch(solve(crossprod(Q, X)), error = function(e) NULL)
  Ai <- tryCatch(solve(crossprod(Q)), error = function(e) NULL)
  if (is.null(Bi) || is.null(Ai)) return(na_fit)
  G <- length(unique(g))
  N <- length(y)
  k <- ncol(X)
  fac <- G / (G - 1) * (N - 1) / (N - k)
  b <- Bi %*% crossprod(Q, y)
  S <- rowsum(Q * as.numeric(y - X %*% b), g)
  V <- fac * Bi %*% crossprod(S) %*% t(Bi)
  piY <- Ai %*% crossprod(Q, y)
  piD <- Ai %*% crossprod(Q, d)
  SY <- rowsum(Q * as.numeric(y - Q %*% piY), g) %*% Ai
  SD <- rowsum(Q * as.numeric(d - Q %*% piD), g) %*% Ai
  vYY <- fac * sum(SY[, 2]^2)
  vYD <- fac * sum(SY[, 2] * SD[, 2])
  vDD <- fac * sum(SD[, 2]^2)
  c(est = b[2], se = sqrt(V[2, 2]), df = G - 1, F = piD[2]^2 / vDD,
    pY = piY[2], pD = piD[2], vYY = vYY, vYD = vYD, vDD = vDD)
}

# [UNUSED] earlier study only.
# Least squares of y on (1, d, W), cluster-robust by g with the CR1 factor (the naive estimators).
ols_fit <- function(y, d, W, g) {
  X <- cbind(1, d, W)
  Ai <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
  if (is.null(Ai)) return(na_fit)
  G <- length(unique(g))
  N <- length(y)
  k <- ncol(X)
  b <- Ai %*% crossprod(X, y)
  S <- rowsum(X * as.numeric(y - X %*% b), g)
  V <- G / (G - 1) * (N - 1) / (N - k) * Ai %*% crossprod(S) %*% Ai
  out <- na_fit
  out[c("est", "se", "df")] <- c(b[2], sqrt(V[2, 2]), G - 1)
  out
}

# ---------------------------------------------------------------- [UNUSED] one replication of the earlier study
# The report's replication is run_rep5() in sim5_peer.R.
# Draw one sample of m clusters and run every class of design on it with common random numbers: the same
# population, uptake types and errors enter every design and every complier share. The classes that ignore
# the clusters use user-level covariates (five covariates and the degree) and standard errors clustered on
# the Louvain communities of the observed graph.
run_rep <- function(m, r) {
  pop <- make_pop(m, r)
  lab_lv <- louvain_labels(pop)
  cls_all <- list(true = clustering(pop, pop$cl), louvain = clustering(pop, lab_lv))
  meta <- list(n = pop$n, K_louvain = cls_all$louvain$K, purity_true = cls_all$true$purity,
               purity_louvain = cls_all$louvain$purity, share_always = mean(pop$always))
  rows <- list()
  push <- function(class, network, estimator, cs, v, share_inf = 1, K = NA_real_)
    rows[[length(rows) + 1]] <<- c(list(class = class, network = network, estimator = estimator,
                                        cstar = as.numeric(cs), share_inf = share_inf, K = as.numeric(K)),
                                   as.list(v), meta)
  Wu <- cbind(pop$X, deg = pop$deg)
  K_lv <- cls_all$louvain$K

  # class "none": no prompt, so only always-takers adopt; the same for every complier share
  D <- as.numeric(pop$always)
  Y <- outcome(pop, D)
  push("none", "none", "naive", NA, ols_fit(Y, D, NULL, lab_lv), K = K_lv)
  push("none", "none", "naive_adj", NA, ols_fit(Y, D, Wu, lab_lv), K = K_lv)

  # class "user": encouragement randomized over users
  Zi <- complete_rand(pop$n)
  for (k in seq_along(cstar_grid)) {
    D <- as.numeric(pop$always | (pop$complier[, k] & Zi == 1))
    Y <- outcome(pop, D)
    push("user", "none", "wald", cstar_grid[k], wald_pool(Y, D, Zi, lab_lv), K = K_lv)
    push("user", "none", "tsls", cstar_grid[k], tsls_fit(Y, D, Zi, Wu, lab_lv), K = K_lv)
  }

  # class "cluster": encouragement randomized over the true clusters or the Louvain communities
  for (network in names(cls_all)) {
    cls <- cls_all[[network]]
    lab <- cls$lab
    Zi <- complete_rand(cls$K)[lab]
    inf <- informative(pop, Zi)
    W <- cls$W[lab, , drop = FALSE]
    for (k in seq_along(cstar_grid)) {
      D <- as.numeric(pop$always | (pop$complier[, k] & Zi == 1))
      Y <- outcome(pop, D)
      cs <- cstar_grid[k]
      push("cluster", network, "wald_all", cs, wald_pool(Y, D, Zi, lab), K = cls$K)
      push("cluster", network, "tsls_all", cs, tsls_fit(Y, D, Zi, W, lab), K = cls$K)
      push("cluster", network, "wald_inf", cs, wald_pool(Y[inf], D[inf], Zi[inf], lab[inf]), mean(inf), cls$K)
      push("cluster", network, "tsls_inf", cs,
           tsls_fit(Y[inf], D[inf], Zi[inf], W[inf, , drop = FALSE], lab[inf]), mean(inf), cls$K)
    }
  }
  data.table::rbindlist(rows)
}

# [UNUSED] one task: R replications at one (r, m), written to its own file so that a rerun skips it
run_task <- function(task, R, dir) {
  f <- file.path(dir, sprintf("est_r%s_m%d_b%02d.csv", task$r, task$m, task$block))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  reps <- lapply(seq_len(R), function(i)
    cbind(data.table::data.table(r = task$r, m = task$m, block = task$block, rep = i), run_rep(task$m, task$r)))
  data.table::fwrite(data.table::rbindlist(reps), f)
  f
}

# ---------------------------------------------------------------- [UNUSED] the estimand of the earlier study
# The report's estimand draws come from truth_task4() in sim4_functions.R (uptake with peer influence).
# tau = E{sum_i (Y_i(1) - Y_i(0))} / E{sum_i (D_i(1) - D_i(0))}, the user-level global Wald ratio. Under the
# global rollout uptake changes by C_i, the complier indicator, so Y_i(1) - Y_i(0) = delta C_i + alpha S_i
# with S_i the share of complier neighbors, and tau = delta + alpha sum S_i / sum C_i.
truth_task <- function(task, dir) {
  f <- file.path(dir, sprintf("truth_r%s_c%02d.csv", task$r, task$chunk))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  pop <- make_pop(task$m_chunk, task$r)
  out <- do.call(rbind, lapply(seq_along(cstar_grid), function(k) {
    C <- as.numeric(pop$complier[, k])
    data.frame(r = task$r, chunk = task$chunk, cstar = cstar_grid[k], n = pop$n, m = pop$m,
               sumC = sum(C), sumS = sum(as.numeric(pop$An %*% C)))
  }))
  write.csv(out, f, row.names = FALSE)
  f
}
