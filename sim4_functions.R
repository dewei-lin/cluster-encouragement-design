# ==============================================================================================================
# sim4_functions.R | Population, peer influence in uptake, two-hop informative users and the estimand draws
# ==============================================================================================================
# Role in the report
#   The simulated population of Section 2.2 (network, covariates, confounders, compliance types), the final
#   uptake with one round of peer influence ("Peer influence in uptake", Section 2.2; assumption A1), the
#   two-hop informative users I_2 (Section 3.3), the rule of at least 20 clusters per arm for a subsample
#   estimate (Section 3.3) and the estimand draws behind tau = 2.00 (equation 2, Section 3.1).
#   Sources sim3_functions.R; sourced by sim5_peer.R and sim7_stress.R; never run on its own.
# Tags ([REPORT] or [UNUSED], as in sim3_functions.R)
#   [REPORT]  P$lambda_B (overwritten to 2 by the calling script), min_groups, make_pop4(), uptake() with
#             scenario "B", clustering4() (called by truth_task4()), informative2(), enough(), truth_task4()
#   [UNUSED]  P$gamma_A, scenario "A", pi_arm(), wald_w(), tsls_w(), run_rep4(), run_task4()
# History
#   Written for the project's fourth simulation study, two stress tests in which the network affects
#   noncompliance. Everything is shared with sim3_functions.R except the uptake model:
#   A  [UNUSED] compliance depends on network position: the uptake index gains gamma_A times the standardized
#      number of cut edges of the true clusters; uptake still depends only on the user's own encouragement.
#      Limitation (iii) of the report quotes results of scenario A that this repository does not reproduce.
#   B  [REPORT] peer influence in uptake: after the first-round uptake of sim3, a user adopts when
#      s_i + lambda_B * sd(s) * a_i(z) passes the threshold of the user's arm, a_i the share of neighbors who
#      adopted in the first round; uptake then depends on the encouragement of the neighbors (A1 of the report)
#   The caller defines out_dir.
# ==============================================================================================================

source(file.path(out_dir, "sim3_functions.R"))
P$gamma_A <- 0.7                                                  # [UNUSED] cut edges in the index (scenario A)
P$lambda_B <- 1                                                   # [REPORT] lambda of Section 2.2: index shift (in sd
                                                                  # of s_i) when all neighbors adopt; set to 2 by
                                                                  # sim5_peer.R and sim7_stress.R
min_groups <- 20                                                  # [REPORT] subsample estimate needs >= 20 clusters
                                                                  # with a user in each arm (Section 3.3)
scen_grid <- c("A", "B")                                          # uptake scenarios; the report uses "B" only

# ---------------------------------------------------------------- [REPORT] population, Section 2.2
# As make_pop of sim3 (same random draws in the same order), with the base index s0 kept and the uptake types
# built for both scenarios. Network ("Network" paragraph): power-law cluster sizes, inside links with
# probability d_j / (n_j - 1), r * n candidate cut edges. Covariates, confounders nu and U, and the index s_i
# ("Covariates and first-round uptake"). The baseline holds every part of equation (1) that does not respond
# to uptake.
make_pop4 <- function(m, r) {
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
  s0 <- -0.3 * X[, 1] + 0.6 * X[, 2] + 0.4 * X[, 3] + P$g_nu * nu[cl] + P$g_U * U + rnorm(n)
  v0 <- 0.09 + 0.36 + 0.16 + P$g_nu^2 + P$g_U^2 + 1
  x_in <- cbind(outer = as.numeric(cutdeg > 0), cutdeg = cutdeg, indeg = deg - cutdeg)
  x_cl <- cbind(size = size / size_pmf$mean, density = tabulate(cl[e_in[, 1]], m) / choose(size, 2))
  eps <- rnorm(n, 0, P$sigma)
  base <- P$mu0 + P$alpha0 * (deg > 0) + as.numeric(x_cl[cl, ] %*% P$beta_cl) +
    as.numeric(x_in %*% P$beta_in) + P$g_nu_y * nu[cl] + P$g_U_y * U + eps + as.numeric(A %*% eps)
  types <- function(s, sd_s) {
    tA <- qnorm(1 - P$p_always) * sd_s
    tC <- qnorm(1 - P$p_always - cstar_grid) * sd_s
    always <- s > tA
    list(s = s, sd = sd_s, tA = tA, tC = tC, always = always,
         complier = vapply(tC, function(t) !always & s > t, logical(n)))
  }
  zc <- (cutdeg - mean(cutdeg)) / sd(cutdeg)
  list(m = m, n = n, cl = cl, size = size, e = e, A = A, deg = deg, cutdeg = cutdeg,
       An = Matrix::Diagonal(x = ifelse(deg > 0, 1 / deg, 0)) %*% A, X = X, base = base,
       type = list(A = types(s0 + P$gamma_A * zc, sqrt(v0 + P$gamma_A^2)), B = types(s0, sqrt(v0))))
}

# [REPORT] uptake under an encouragement vector Z for complier share cstar_grid[k]. With sc = "B" (the only
# scenario the report uses): first-round uptake D0 = always-taker + Z * complier, then the final uptake
# D_i = 1{s_i + lambda * sd(s) * a_i > t(Z_i)}, a_i the share of neighbors with D0 = 1 (Section 2.2)
uptake <- function(pop, sc, Z, k) {
  ty <- pop$type[[sc]]
  D0 <- as.numeric(ty$always | (ty$complier[, k] & Z == 1))
  if (sc == "A") return(D0)
  a <- as.numeric(pop$An %*% D0)
  as.numeric(ty$s + P$lambda_B * ty$sd * a > ifelse(Z == 1, ty$tC[k], ty$tA))
}

# ---------------------------------------------------------------- clusterings and informative users
# [REPORT] called by truth_task4() only. sim3's clustering plus h_i, the number of clusters other than the
# user's own that hold a neighbor
clustering4 <- function(pop, lab) {
  cls <- clustering(pop, lab)
  M <- Matrix::sparseMatrix(i = seq_len(pop$n), j = lab, x = 1, dims = c(pop$n, cls$K))
  B <- pop$A %*% M
  own <- as.numeric(B[cbind(seq_len(pop$n), lab)] > 0)
  cls$h <- as.numeric(Matrix::rowSums(B > 0)) - own
  cls
}

# [UNUSED] pr(user and its h other neighboring clusters all in an arm of Kz clusters), complete randomization
# of K clusters (weights of scenario A)
pi_arm <- function(h, Kz, K) {
  u <- sort(unique(h))
  v <- vapply(u, function(hh) prod(pmax(Kz - 0:hh, 0) / (K - 0:hh)), 0)
  v[match(h, u)]
}

# [REPORT] the two-hop informative users I_2 of Section 3.3: informative, and every neighbor informative
informative2 <- function(pop, inf1) inf1 & as.numeric(pop$A %*% as.numeric(!inf1)) == 0

# [REPORT] TRUE when the groups g hold at least min_groups = 20 clusters with a user in each arm (Section 3.3);
# otherwise the subsample estimate is NA and the table shows "--" when more than 10% of replications are NA
enough <- function(g, Z) min(length(unique(g[Z == 1])), length(unique(g[Z == 0]))) >= min_groups

# ---------------------------------------------------------------- [UNUSED] weighted estimators (scenario A)
# Weighted Wald: arm means sum w Y / sum w; linearization w_i (v_i - vbar_z) / sum_{arm z} w, outer sum
# over the clusters g. Reduces to wald_pool when w = 1.
wald_w <- function(Y, D, Z, g, w) {
  a1 <- Z == 1
  if (sum(a1) < 2 || sum(!a1) < 2) return(na_fit)
  W1 <- sum(w[a1])
  W0 <- sum(w[!a1])
  mw <- function(v, s) sum(w[s] * v[s]) / sum(w[s])
  lin <- function(v) ifelse(a1, w * (v - mw(v, a1)) / W1, -w * (v - mw(v, !a1)) / W0)
  pY <- mw(Y, a1) - mw(Y, !a1)
  pD <- mw(D, a1) - mw(D, !a1)
  est <- pY / pD
  sY <- as.numeric(rowsum(lin(Y), g))
  sD <- as.numeric(rowsum(lin(D), g))
  vYY <- sum(sY^2)
  vYD <- sum(sY * sD)
  vDD <- sum(sD^2)
  c(est = est, se = sqrt(vYY - 2 * est * vYD + est^2 * vDD) / abs(pD), df = length(sY) - 1,
    F = pD^2 / vDD, pY = pY, pD = pD, vYY = vYY, vYD = vYD, vDD = vDD)
}

# Weighted just-identified 2SLS of y on (1, d, W) with instruments (1, z, W): beta = (Q'wX)^{-1} Q'wy,
# cluster-robust with s_g = sum_{i in g} w_i Q_i (y_i - X_i'beta) and the CR1 factor; weights known.
tsls_w <- function(y, d, z, W, g, w) {
  X <- cbind(1, d, W)
  Q <- cbind(1, z, W)
  Bi <- tryCatch(solve(crossprod(Q * w, X)), error = function(e) NULL)
  if (is.null(Bi)) return(na_fit)
  G <- length(unique(g))
  N <- length(y)
  k <- ncol(X)
  b <- Bi %*% crossprod(Q * w, y)
  S <- rowsum(Q * (w * as.numeric(y - X %*% b)), g)
  V <- G / (G - 1) * (N - 1) / (N - k) * Bi %*% crossprod(S) %*% t(Bi)
  out <- na_fit
  out[c("est", "se", "df")] <- c(b[2], sqrt(V[2, 2]), G - 1)
  out
}

# ---------------------------------------------------------------- [UNUSED] one replication of the earlier study
# The report's replication is run_rep5() in sim5_peer.R.
run_rep4 <- function(m, r, scens = scen_grid) {
  pop <- make_pop4(m, r)
  lab_lv <- louvain_labels(pop)
  cls_all <- list(true = clustering4(pop, pop$cl), louvain = clustering4(pop, lab_lv))
  meta <- list(n = pop$n, K_louvain = cls_all$louvain$K)
  rows <- list()
  push <- function(sc, class, network, estimator, cs, v, share_inf = 1, K = NA_real_)
    rows[[length(rows) + 1]] <<- c(list(scenario = sc, class = class, network = network,
                                        estimator = estimator, cstar = as.numeric(cs),
                                        share_inf = share_inf, K = as.numeric(K)), as.list(v), meta)
  Wu <- cbind(pop$X, deg = pop$deg)
  K_lv <- cls_all$louvain$K
  Z_user <- complete_rand(pop$n)
  Z_cl <- lapply(cls_all, function(cls) complete_rand(cls$K)[cls$lab])
  sub_fit <- function(f, keep, Zi, lab, ...) if (enough(lab[keep], Zi[keep])) f(...) else na_fit

  for (sc in scens) {
    D <- uptake(pop, sc, numeric(pop$n), 1)
    Y <- outcome(pop, D)
    push(sc, "none", "none", "naive", NA, ols_fit(Y, D, NULL, lab_lv), K = K_lv)
    for (k in seq_along(cstar_grid)) {
      D <- uptake(pop, sc, Z_user, k)
      Y <- outcome(pop, D)
      push(sc, "user", "none", "wald", cstar_grid[k], wald_pool(Y, D, Z_user, lab_lv), K = K_lv)
      push(sc, "user", "none", "tsls", cstar_grid[k], tsls_fit(Y, D, Z_user, Wu, lab_lv), K = K_lv)
    }
    for (network in names(cls_all)) {
      cls <- cls_all[[network]]
      lab <- cls$lab
      K <- cls$K
      Zi <- Z_cl[[network]]
      inf <- informative(pop, Zi)
      W <- cls$W[lab, , drop = FALSE]
      if (sc == "A") {
        w <- 1 / ifelse(Zi == 1, pi_arm(cls$h, floor(K / 2), K), pi_arm(cls$h, K - floor(K / 2), K))
      } else {
        inf2 <- informative2(pop, inf)
      }
      for (k in seq_along(cstar_grid)) {
        D <- uptake(pop, sc, Zi, k)
        Y <- outcome(pop, D)
        cs <- cstar_grid[k]
        push(sc, "cluster", network, "wald_all", cs, wald_pool(Y, D, Zi, lab), K = K)
        push(sc, "cluster", network, "tsls_all", cs, tsls_fit(Y, D, Zi, W, lab), K = K)
        push(sc, "cluster", network, "wald_inf", cs,
             sub_fit(wald_pool, inf, Zi, lab, Y[inf], D[inf], Zi[inf], lab[inf]), mean(inf), K)
        push(sc, "cluster", network, "tsls_inf", cs,
             sub_fit(tsls_fit, inf, Zi, lab, Y[inf], D[inf], Zi[inf], W[inf, , drop = FALSE], lab[inf]),
             mean(inf), K)
        if (sc == "A") {
          push(sc, "cluster", network, "wald_ipw", cs,
               sub_fit(wald_w, inf, Zi, lab, Y[inf], D[inf], Zi[inf], lab[inf], w[inf]), mean(inf), K)
          push(sc, "cluster", network, "tsls_ipw", cs,
               sub_fit(tsls_w, inf, Zi, lab, Y[inf], D[inf], Zi[inf], W[inf, , drop = FALSE], lab[inf],
                       w[inf]), mean(inf), K)
        } else {
          push(sc, "cluster", network, "wald_inf2", cs,
               sub_fit(wald_pool, inf2, Zi, lab, Y[inf2], D[inf2], Zi[inf2], lab[inf2]), mean(inf2), K)
          push(sc, "cluster", network, "tsls_inf2", cs,
               sub_fit(tsls_fit, inf2, Zi, lab, Y[inf2], D[inf2], Zi[inf2], W[inf2, , drop = FALSE],
                       lab[inf2]), mean(inf2), K)
        }
      }
    }
  }
  data.table::rbindlist(rows)
}

# [UNUSED] one task: R replications at one (r, m) for the scenarios in scens, written to its own file
run_task4 <- function(task, R, dir, scens = scen_grid) {
  f <- file.path(dir, sprintf("est_r%s_m%d_b%02d.csv", task$r, task$m, task$block))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  reps <- lapply(seq_len(R), function(i)
    cbind(data.table::data.table(r = task$r, m = task$m, block = task$block, rep = i),
          run_rep4(task$m, task$r, scens)))
  data.table::fwrite(data.table::rbindlist(reps), f)
  f
}

# ---------------------------------------------------------------- [REPORT] the estimand from a large draw
# Called by the truth step of sim5_peer.R: one file per chunk of m_chunk = 20,000 clusters; the summary step
# pools the sums of scenario B over 10 chunks (200,000 clusters per r) into tau = 2.00 (equation 2, Section
# 3.1; caption of Table 2). The pi-weighted sums and the rows of scenario A are not used by the report.
# tau = delta + alpha sum_i (A_n dD)_i / sum_i dD_i with dD = D(1) - D(0) under the global rollout. The
# sums weighted by pi_i = 2^{-h_i}, the probability of being informative on the true clusters as the
# number of clusters grows, give the target of the unweighted informative-user Wald ratio under A1
# (our derivation): tau_I = delta + alpha sum pi_i (A_n dD)_i / sum pi_i dD_i.
truth_task4 <- function(task, dir) {
  f <- file.path(dir, sprintf("truth_r%s_c%02d.csv", task$r, task$chunk))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  pop <- make_pop4(task$m_chunk, task$r)
  p_inf <- 2^(-clustering4(pop, pop$cl)$h)
  one <- rep(1, pop$n)
  out <- do.call(rbind, lapply(scen_grid, function(sc) do.call(rbind, lapply(seq_along(cstar_grid), function(k) {
    dD <- uptake(pop, sc, one, k) - uptake(pop, sc, 0 * one, k)
    S <- as.numeric(pop$An %*% dD)
    data.frame(scenario = sc, r = task$r, chunk = task$chunk, cstar = cstar_grid[k], n = pop$n, m = pop$m,
               sumC = sum(pop$type[[sc]]$complier[, k]), sumdD = sum(dD), sumS = sum(S),
               sum_pi_dD = sum(p_inf * dD), sum_pi_S = sum(p_inf * S),
               comp_outer = mean(dD[pop$cutdeg > 0]), comp_inner = mean(dD[pop$cutdeg == 0]))
  }))))
  write.csv(out, f, row.names = FALSE)
  f
}
