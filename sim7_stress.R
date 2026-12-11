# ==============================================================================================================
# sim7_stress.R | STRESS TEST of detected communities: Appendix C of the report, Table 4
# ==============================================================================================================
# Role in the report
#   Table 4 (tab:stress, Appendix C), the paragraph "Detection" of Appendix C (users outside the main piece of
#   their cluster, cut edges, informative shares, informative users with a cluster member in the other arm),
#   the range of tau (2.00 to 2.01) and the number of Louvain communities (346 to 367) in the caption of
#   Table 4, and the last sentence of the Louvain RMSE bullet in Section 3.5.
#   The "circles" of the comments below are the clusters of the report.
# Reads     sim4_functions.R, which sources sim3_functions.R
# Writes    sim7_out/est_mu*_b*.csv   replications, one file per block of 50 (run step)
#           sim7_summary.csv          every measure per (mu, alpha_c, network, estimator) (summary step)
#           tab_sim7.tex              body of Table 4 (\tabinput in report.tex)
# Usage     Rscript sim7_stress.R run       about 4 minutes on all cores but one (2026-12-03)
#           Rscript sim7_stress.R summary   seconds; prints the network means of the "Detection" paragraph
#           Rscript sim7_stress.R probe     optional: network statistics of 3 populations per mu; not needed
# Seeds     71261203 + task, where task is the row number in the (block, mu) grid. The run step skips every
#           block whose file already exists.
# Note      sim7_se_probe.R reads the lines of this file from "source(" up to "run_task7 <- " and evaluates
#           them, so keep those two anchors and keep the code between them free of side effects.
# ==============================================================================================================
#
# Seventh simulation study: stress test of detected circles. Networks in the spirit of the benchmark of
# Lancichinetti, Fortunato and Radicchi (2008): heterogeneous degrees and a mixing parameter mu, the share of
# each user's expected degree that lies outside the user's circle. Part of the spillover runs through the
# circle itself (alpha_c), which the friendship graph does not show, so the true circles have a causal role.
#   network  circle sizes as in sim5 (m = 800); degrees k_i from a power law with exponent 2.5 on 3..50;
#            users i, l of circle j are friends with probability min(1, (1 - mu) k_i k_l / sum_{u in C_j} k_u);
#            mu sum_u k_u / 2 cross-circle candidate edges join two users drawn with probability
#            proportional to k_i (pairs inside one circle and duplicates dropped)
#   outcome  Y_i = b_i + delta D_i + alpha_f (A_n D)_i + alpha_c (C_n D)_i, (C_n D)_i the mean uptake of the
#            other members of the circle; delta = 1, alpha_f + alpha_c = 1; b_i and uptake (peer influence
#            among friends, lambda = 2) as in sim5
#   estimand per population: tau = delta + {alpha_f sum (A_n dD) + alpha_c sum (C_n dD)} / sum dD, with
#            dD = D(1) - D(0) under the global rollout
#   designs  complete randomization of the true circles or of the Louvain communities (resolution 1); the
#            Wald estimator over all, one-hop and two-hop informative users (friendship graph), SE clustered
#            on the units of the randomization (sim5)
# Grid: mu in {0.1, 0.3, 0.5}; (alpha_f, alpha_c) in {(1, 0), (0.5, 0.5), (0, 1)} on the same population,
# assignment and uptake; c* = 0.35; 1,000 replications per mu in blocks of 50.
# Usage: Rscript sim7_stress.R probe | run | summary; outputs in sim7_out/

# ---------------------------------------------------------------- setup and grid
# out_dir is the folder of this script: inputs are read from it and outputs written to it
out_dir <- if (interactive()) getwd() else {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
source(file.path(out_dir, "sim4_functions.R"))
library(data.table)
P$lambda_B <- 2                                                    # lambda = 2, as in the main study
mode <- commandArgs(TRUE)[1]
res_dir <- file.path(out_dir, "sim7_out")
dir.create(res_dir, showWarnings = FALSE)
mu7 <- c(0.1, 0.3, 0.5)                                            # mixing mu: blocks of Table 4
alpha7 <- list(c(af = 1, ac = 0), c(af = 0.5, ac = 0.5), c(af = 0, ac = 1))   # (alpha_f, alpha_c): columns
k7 <- 2                                                            # c* = cstar_grid[2] = 0.35
m7 <- 800
R_block <- 50
n_block <- 20                                                      # 1,000 replications per mu
deg_pmf <- local({ k <- 3:50; w <- k^(-2.5); list(k = k, p = w / sum(w)) })   # pr(k_i = k) prop. to k^-2.5

# [REPORT] Appendix C, paragraph "Design": the network of the stress test, then the rest of make_pop4
# (sim4_functions.R) unchanged; only the uptake scenario "B" (peer influence) is built
make_pop7 <- function(m, mu) {
  size <- size_pmf$k[sample.int(length(size_pmf$k), m, replace = TRUE, prob = size_pmf$p)]
  n <- sum(size)
  cl <- rep(seq_len(m), size)
  start <- cumsum(c(0, size[-m]))
  kk <- deg_pmf$k[sample.int(length(deg_pmf$k), n, replace = TRUE, prob = deg_pmf$p)]
  e_in <- do.call(rbind, lapply(seq_len(m), function(j) {
    idx <- start[j] + seq_len(size[j])
    pr <- which(upper.tri(matrix(FALSE, size[j], size[j])), arr.ind = TRUE)
    kj <- kk[idx]
    p <- pmin(1, (1 - mu) * kj[pr[, 1]] * kj[pr[, 2]] / sum(kj))
    pr[runif(nrow(pr)) < p, , drop = FALSE] + start[j]
  }))
  n_cross <- round(mu * sum(kk) / 2)
  a <- sample.int(n, n_cross, replace = TRUE, prob = kk)
  b <- sample.int(n, n_cross, replace = TRUE, prob = kk)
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
  tA <- qnorm(1 - P$p_always) * sqrt(v0)
  tC <- qnorm(1 - P$p_always - cstar_grid) * sqrt(v0)
  always <- s0 > tA
  typeB <- list(s = s0, sd = sqrt(v0), tA = tA, tC = tC, always = always,
                complier = vapply(tC, function(t) !always & s0 > t, logical(n)))
  list(m = m, n = n, cl = cl, size = size, e = e, A = A, deg = deg, cutdeg = cutdeg,
       An = Matrix::Diagonal(x = ifelse(deg > 0, 1 / deg, 0)) %*% A, X = X, base = base,
       type = list(B = typeB))
}

# [REPORT] mean uptake of the other members of the user's circle: the alpha_c term of the Appendix C outcome
circle_mean <- function(pop, D) (rowsum(D, pop$cl)[pop$cl] - D) / (pop$size[pop$cl] - 1)

# [REPORT] Appendix C, paragraph "Detection": recovery of the circles by a partition, and circle-mates in the
# other arm among informative users. users_outside_main = share of users outside the community that holds
# most of their circle; cut = share of edges cut by the partition; share_inf = informative share;
# inf_with_other_arm = share of informative users with a member of their circle in the other arm
recovery <- function(pop, lab, Z, inf) {
  tab <- data.table(cl = pop$cl, lv = lab)[, .N, by = .(cl, lv)]
  top <- tab[, .(top = max(N), size = sum(N)), by = cl]
  other <- circle_mean(pop, as.numeric(Z))
  other <- ifelse(Z == 1, 1 - other, other)
  list(K = max(lab), users_outside_main = 1 - sum(top$top) / pop$n,
       units_mixed = mean(tab[, uniqueN(cl), by = lv]$V1 > 1),
       nmi = igraph::compare(pop$cl, lab, method = "nmi"),
       cut = mean(lab[pop$e[, 1]] != lab[pop$e[, 2]]), share_inf = mean(inf),
       inf_with_other_arm = mean(other[inf] > 0), other_arm_share = mean(other[inf]))
}

# [REPORT] one replication: one population, both partitions randomized once, the three values of alpha_c on
# the same assignment and uptake; tau computed per population (Appendix C, display before "Detection")
run_rep7 <- function(m, mu) {
  pop <- make_pop7(m, mu)
  lab_lv <- louvain_labels(pop)
  labs <- list(true = pop$cl, louvain = lab_lv)
  one <- rep(1, pop$n)
  dD <- uptake(pop, "B", one, k7) - uptake(pop, "B", 0 * one, k7)
  sA <- sum(as.numeric(pop$An %*% dD)); sC <- sum(circle_mean(pop, dD)); sD <- sum(dD)
  rows <- list()
  for (nw in names(labs)) {
    lab <- labs[[nw]]
    Z <- complete_rand(max(lab))[lab]
    inf1 <- informative(pop, Z)
    inf2 <- informative2(pop, inf1)
    D <- uptake(pop, "B", Z, k7)
    AnD <- as.numeric(pop$An %*% D); CnD <- circle_mean(pop, D)
    rec <- recovery(pop, lab, Z, inf1)
    for (a in alpha7) {
      Y <- pop$base + P$delta * D + a[["af"]] * AnD + a[["ac"]] * CnD
      tau <- P$delta + (a[["af"]] * sA + a[["ac"]] * sC) / sD
      fits <- list(wald_all = wald_pool(Y, D, Z, lab), wald_inf = sub_wald(Y, D, Z, lab, inf1),
                   wald_inf2 = sub_wald(Y, D, Z, lab, inf2))
      for (est in names(fits)) {
        rows[[length(rows) + 1]] <- c(list(network = nw, alpha_c = a[["ac"]], estimator = est, tau = tau,
          share_sub = switch(est, wald_all = 1, wald_inf = mean(inf1), wald_inf2 = mean(inf2))),
          as.list(fits[[est]][c("est", "se", "df")]), rec, list(n = pop$n, mean_deg = mean(pop$deg),
          cut_true = mean(pop$cl[pop$e[, 1]] != pop$cl[pop$e[, 2]])))
      }
    }
  }
  rbindlist(rows)
}

# [REPORT] the Wald estimator over a subsample, NA with fewer than 20 clusters per arm (as in sim5_peer.R)
sub_wald <- function(Y, D, Z, g, keep)
  if (enough(g[keep], Z[keep])) wald_pool(Y[keep], D[keep], Z[keep], g[keep]) else na_fit

# [REPORT] one block: R replications at one mu with the block's seed, written to its own file
run_task7 <- function(task, R, dir) {
  f <- file.path(dir, sprintf("est_mu%s_b%02d.csv", task$mu, task$block))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  reps <- lapply(seq_len(R), function(i) cbind(data.table(mu = task$mu, block = task$block, rep = i),
                                               run_rep7(m7, task$mu)))
  fwrite(rbindlist(reps), f)
  f
}

# ---------------------------------------------------------------- modes
# probe: network statistics of 3 populations per mu; a check made while choosing the design, not in the report
if (identical(mode, "probe")) {                                    # network only, 3 populations per mu
  set.seed(7)
  out <- list()
  for (mu in mu7) for (b in 1:3) {
    t0 <- Sys.time()
    pop <- make_pop7(m7, mu)
    lab <- louvain_labels(pop)
    rows <- lapply(list(true = pop$cl, louvain = lab), function(l) {
      Z <- complete_rand(max(l))[l]
      as.data.table(recovery(pop, l, Z, informative(pop, Z)))
    })
    out[[length(out) + 1]] <- cbind(data.table(mu = mu, pop = b, network = c("true", "louvain"),
      n = pop$n, mean_deg = mean(pop$deg), sec = as.numeric(Sys.time() - t0, units = "secs")), rbindlist(rows))
  }
  out <- rbindlist(out)
  options(width = 220)
  print(out[, lapply(.SD, function(x) round(mean(x), 3)), by = .(mu, network), .SDcols = -c("pop")])
}

# run: 1,000 replications per mu in 20 blocks of 50 -> sim7_out/est_*.csv
if (identical(mode, "run")) {
  tasks <- expand.grid(block = seq_len(n_block), mu = mu7)
  tasks$seed <- 71261203 + seq_len(nrow(tasks))
  workers <- parallel::makeCluster(max(1, parallel::detectCores() - 1))
  parallel::clusterExport(workers, c("out_dir", "mu7", "alpha7", "k7", "m7", "deg_pmf", "make_pop7", "circle_mean",
                                     "recovery", "run_rep7", "sub_wald", "run_task7"))
  invisible(parallel::clusterEvalQ(workers, {
    source(file.path(out_dir, "sim4_functions.R")); library(data.table); P$lambda_B <- 2 }))
  t0 <- Sys.time()
  cat("start:", format(t0), "\n")
  invisible(parallel::parLapplyLB(workers, split(tasks, seq_len(nrow(tasks))), run_task7, R = R_block, dir = res_dir))
  parallel::stopCluster(workers)
  cat("all tasks done:", format(Sys.time() - t0), "\n")
}

# summary: measures and the table body from the stored outputs -> sim7_summary.csv, tab_sim7.tex (Table 4)
if (identical(mode, "summary")) {
  est <- rbindlist(lapply(list.files(res_dir, "^est_", full.names = TRUE), fread))
  est[, e := est - tau]
  est[, cover := abs(e) <= qt(0.975, df) * se]
  cat("replications per mu:\n")
  print(unique(est[, .(mu, block, rep)])[, .N, by = mu])
  # network means quoted in Appendix C, paragraph "Detection", and the K of Louvain in the caption of Table 4
  cat("\n== networks (means over replications)\n")
  print(unique(est[, .(mu, block, rep, network, n, mean_deg, cut_true, K, users_outside_main, units_mixed, nmi, cut,
                       share_inf, inf_with_other_arm, other_arm_share)])[
    , lapply(.SD, function(x) round(mean(x), 3)), by = .(mu, network), .SDcols = -c("block", "rep")])
  summ <- est[, {
    ok <- is.finite(e) & is.finite(se)
    .(n_rep = .N, na_share = mean(!ok), tau = mean(tau), med_bias = median(e[ok]), bias = mean(e[ok]),
      sd = sd(e[ok]), rmse = sqrt(mean(e[ok]^2)), mae = median(abs(e[ok])),
      rms_se_sd = sqrt(mean(se[ok]^2)) / sd(e[ok]), cover = mean(cover[ok]), share_sub = mean(share_sub))
  }, by = .(mu, alpha_c, network, estimator)]
  fwrite(summ, file.path(out_dir, "sim7_summary.csv"))
  options(width = 220)
  cat("\n== measures\n")
  print(summ[order(mu, network, estimator, alpha_c)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)],
        nrows = 200)

  # body of Table 4, in the format of Table 2: blocks by mu, rows network x estimator, columns alpha_c;
  # the header, rules and caption are in report.tex
  f2 <- function(x) ifelse(is.finite(x), formatC(round(x, 2) + 0, format = "f", digits = 2), "--")  # + 0: no "-0.00"
  pc <- function(x) ifelse(is.finite(x), formatC(100 * x, format = "f", digits = 0), "--")
  lab_est <- c(wald_all = "all users", wald_inf = "informative", wald_inf2 = "two-hop informative")
  lab_nw <- c(true = "True clusters", louvain = "Louvain")
  ac <- sapply(alpha7, `[[`, "ac")
  rows <- c()
  for (q in seq_along(mu7)) {
    mu <- mu7[q]
    for (nw in names(lab_nw)) for (es in names(lab_est)) {
      cells <- unlist(lapply(ac, function(a) {
        y <- summ[mu == get("mu", envir = parent.frame(3)) & alpha_c == a & network == nw & estimator == es]
        if (nrow(y) != 1 || y$na_share > 0.10) return(c("--", "--", "--"))
        c(f2(y$med_bias), f2(y$rmse), pc(y$cover))
      }))
      first <- if (nw == "true" && es == "wald_all") formatC(mu, format = "f", digits = 1) else ""
      rows <- c(rows, paste0(first, " & ", lab_nw[[nw]], ", ", lab_est[[es]], " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if (q < length(mu7)) rows <- c(rows, "\\addlinespace")
  }
  writeLines(rows, file.path(out_dir, "tab_sim7.tex"))
  cat("\nwritten: sim7_summary.csv, tab_sim7.tex\n")
}
