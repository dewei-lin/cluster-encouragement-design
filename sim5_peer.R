# ==============================================================================================================
# sim5_peer.R | MAIN SIMULATION of the report: Tables 2 and 3, Sections 3.1, 3.4 and 3.5
# ==============================================================================================================
# Role in the report
#   Table 2 (tab:main, m = 800, Section 3.4) and Table 3 (tab:main1500, Appendix A, m = 1,500); the estimand
#   tau = 2.00 (Section 3.1 and the caption of Table 2); the shares of informative and two-hop informative
#   users, the median numbers of Louvain communities and the ratios of standard error to spread quoted in
#   Sections 3.4, 3.5 and Appendix A (printed by the summary step and stored in sim5_summary_lam2.csv).
# Reads     sim4_functions.R, which sources sim3_functions.R
# Writes    sim5_out_lam2/truth_r*_c*.csv   estimand draws (truth step)
#           sim5_out_lam2/est_r*_m*_b*.csv  replications, one file per block of 50 (run step)
#           sim5_truth_lam2.csv             tau, adopter gain and complier share per (r, c*) (summary step)
#           sim5_summary_lam2.csv           every measure per (r, m, c*, design, network, estimator) (summary)
#           tab_sim5_lam2_m800.tex          body of Table 2  (\tabinput in report.tex)
#           tab_sim5_lam2_m1500.tex         body of Table 3  (\tabinput in report.tex)
# Usage     Rscript sim5_peer.R truth 2      estimand draws first
#           Rscript sim5_peer.R run 2        about 16 minutes on all cores but one (2026-11-28)
#           Rscript sim5_peer.R summary 2    seconds; rebuilds the tables from the stored outputs
#           Rscript sim5_peer.R time 2       optional: times one replication per (r, m); not needed
#           The second argument is lambda, the strength of peer influence in uptake (the report uses 2).
# Seeds     41261128 + task over the (chunk, r) grid for the estimand draws; 31261128 + task over the
#           (block, r, m) grid for the replications, where task is the row number in the grid. A step skips
#           every chunk or block whose output file already exists, so delete sim5_out_lam2/ to rerun from
#           scratch.
# ==============================================================================================================
#
# The study (report Sections 2.2 and 3.3). Encouragement for a network A/B test with noncompliance and peer
# influence in uptake (scenario B of sim4_functions.R, with the peer shift lambda given on the command line,
# default 2); the outcome model is equation (1) of the report (sim3_functions.R). Every replication draws one
# population and runs every design on it, so the designs share their random numbers:
#   user     Design U: complete randomization of floor(n/2) users; the Wald estimator over all users; SE
#            clustered on the Louvain communities (wald_pool of sim3). Table row "Wald, users"
#   laoe     Design H: Z_i ~ Bernoulli(1/2) over users, drawn separately; the LAOE estimator of Hoshino and
#            Yanagi (2024), latenetwork::overall() with K = 1: (Ybar+_1 - Ybar+_0) / (Dbar_1 - Dbar_0), with
#            Y+_i = Y_i + sum of the neighbors' outcomes; the package's network HAC SE with the bandwidth of
#            its rule of thumb, fixed per (r, m) (5 at r = 0.2; 3 and 4 at r = 0.53; see bw5() below).
#            Table row "LAOE (Hoshino and Yanagi)"
#   cluster  Design C: complete randomization of floor(K/2) true clusters (panel A) or Louvain communities
#            (panel B); the Wald estimator over all users (reference; row "Wald, all users"), over one-hop
#            (row "Wald, informative") and over two-hop informative users (row "Wald, two-hop informative");
#            SE clustered on the clusters of the randomization; a subsample estimate needs >= 20 clusters
#            with a user in each arm
# Grid: c* in {0.15, 0.35, 0.60}, r in {0.2, 0.53} (about 6% and 15% of edges cut), m in {800, 1500};
# 1,000 replications per (r, m) in blocks of 50. Estimand: 10 draws of 20,000 clusters per r.
# Usage: Rscript sim5_peer.R truth | time | run | summary [lambda] [set]; outputs in sim5_out_lam<lambda>/
# The optional replication set (default 1, the report) changes only the run seeds: set s > 1 uses the
# seeds 31261128 + 2e7 (s - 1) + task, writes to sim5_out_lam<lambda>_seed<s>/ and to summary files tagged
# _seed<s>, and reuses the estimand draws of set 1. The report uses set 1 only.

# ---------------------------------------------------------------- setup and grid
# out_dir is the folder of this script: inputs are read from it and outputs written to it
out_dir <- if (interactive()) getwd() else {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
source(file.path(out_dir, "sim4_functions.R"))
library(data.table)
mode <- commandArgs(TRUE)[1]
lam5 <- if (length(commandArgs(TRUE)) > 1) as.numeric(commandArgs(TRUE)[2]) else 2
P$lambda_B <- lam5                                                 # peer shift (in sd of the index)
set5 <- if (length(commandArgs(TRUE)) > 2) as.integer(commandArgs(TRUE)[3]) else 1L
tag5 <- if (set5 == 1L) "" else sprintf("_seed%d", set5)
truth_dir <- file.path(out_dir, sprintf("sim5_out_lam%g", lam5))   # estimand draws, shared by every set
res_dir <- file.path(out_dir, sprintf("sim5_out_lam%g%s", lam5, tag5))
seed_run <- 31261128 + 2e7 * (set5 - 1L)
dir.create(truth_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)
r5 <- c(0.2, 0.53)                                                 # cut edges r: about 6% and 15% of edges cut
m5 <- c(800, 1500)                                                 # true clusters m: Table 2 and Table 3
cut_lab <- c("0.2" = "6\\% cut", "0.53" = "15\\% cut")
R_block <- 50
n_block <- 20                                                      # 1,000 replications per (r, m)
n_chunk <- 10                                                      # estimand: 10 chunks of 20,000 clusters
m_chunk <- 20000
# Bandwidth of the network HAC SE of the LAOE estimator, from the package's rule of thumb. The bandwidths
# were chosen by a separate check (cutshare_check.R) that is not in this repository.
bw5 <- function(r, m) if (r < 0.3) 5L else if (m < 1000) 3L else 4L

# ---------------------------------------------------------------- [REPORT] design H: the LAOE estimator
# 1{path distance <= bw} as a sparse 0/1 matrix (the kernel of the network HAC SE)
reach <- function(A, bw) {
  M <- Matrix::Diagonal(nrow(A)) + A
  R <- M
  for (s in seq_len(bw - 1)) R <- (R %*% M) > 0
  Matrix::drop0(R * 1)
}

# the LAOE estimate and network HAC standard error of latenetwork::overall() with K = 1 (Section 3.3, design
# H). The code reproduces the package's computation; it was checked against the package in an earlier script
# (sim3_hy_pkgcheck.R, not in this repository), so the package itself is not needed.
hac_laoe <- function(Yplus, D, Z, R) {
  n <- length(Z); p1 <- mean(Z == 1); p0 <- mean(Z == 0)
  mult <- (Z == 1) / p1 - (Z == 0) / p0
  muY1 <- mean(Yplus * (Z == 1)) / p1; muY0 <- mean(Yplus * (Z == 0)) / p0
  muD1 <- mean(D * (Z == 1)) / p1;     muD0 <- mean(D * (Z == 0)) / p0
  aoey <- muY1 - muY0; aded <- muD1 - muD0
  VY <- Yplus * mult - (Z == 1) * muY1 / p1 + (Z == 0) * muY0 / p0
  VD <- D * mult - (Z == 1) * muD1 / p1 + (Z == 0) * muD0 / p0
  V <- VY / aded - VD * aoey / aded^2
  c(est = aoey / aded, se = sqrt(as.numeric(crossprod(V, R %*% V))) / n)
}

# [REPORT] the Wald estimator over the users in keep (informative or two-hop informative), or NA when fewer
# than 20 clusters hold a user of the subsample in each arm (Section 3.3)
sub_wald <- function(Y, D, Z, g, keep)
  if (enough(g[keep], Z[keep])) wald_pool(Y[keep], D[keep], Z[keep], g[keep]) else na_fit

# ---------------------------------------------------------------- [REPORT] one replication
# One population, three designs, three complier shares; returns one row per (design, network, estimator, c*)
run_rep5 <- function(m, r, timing = FALSE) {
  t0 <- Sys.time()
  pop <- make_pop4(m, r)                                           # population and network (Section 2.2)
  lab_lv <- louvain_labels(pop)                                    # Louvain communities (panel B)
  cls_all <- list(true = clustering(pop, pop$cl), louvain = clustering(pop, lab_lv))
  R <- reach(pop$A, bw5(r, m))
  Z_user <- complete_rand(pop$n)                                   # design U
  Z_bern <- rbinom(pop$n, 1, 0.5)                                  # design H
  Z_cl <- lapply(cls_all, function(cls) complete_rand(cls$K)[cls$lab])   # design C, true and Louvain
  inf1 <- lapply(Z_cl, function(Z) informative(pop, Z))           # informative users I
  inf2 <- lapply(inf1, function(i1) informative2(pop, i1))        # two-hop informative users I_2
  meta <- list(n = pop$n, K_louvain = cls_all$louvain$K)
  rows <- list()
  push <- function(design, network, estimator, cs, v, share = 1)
    rows[[length(rows) + 1]] <<- c(list(design = design, network = network, estimator = estimator,
                                        cstar = cs, share_inf = share), as.list(v), meta)
  for (k in seq_along(cstar_grid)) {
    cs <- cstar_grid[k]
    # design U, table row "Wald, users": SE clustered on the Louvain communities
    D <- uptake(pop, "B", Z_user, k)
    Y <- outcome(pop, D)
    push("user", "none", "wald_user", cs, wald_pool(Y, D, Z_user, lab_lv))
    # design H, table row "LAOE (Hoshino and Yanagi)": normal interval (df = Inf)
    D <- uptake(pop, "B", Z_bern, k)
    Y <- outcome(pop, D)
    h <- hac_laoe(Y + as.numeric(pop$A %*% Y), D, Z_bern, R)
    v <- na_fit
    v[c("est", "se", "df")] <- c(h[["est"]], h[["se"]], Inf)
    push("bernoulli", "none", "laoe", cs, v)
    # design C, panels A (true) and B (louvain): rows "Wald, all users", "Wald, informative" and
    # "Wald, two-hop informative"; SE clustered on the randomized clusters
    for (nw in names(cls_all)) {
      lab <- cls_all[[nw]]$lab
      Z <- Z_cl[[nw]]
      D <- uptake(pop, "B", Z, k)
      Y <- outcome(pop, D)
      push("cluster", nw, "wald_all", cs, wald_pool(Y, D, Z, lab))
      push("cluster", nw, "wald_inf", cs, sub_wald(Y, D, Z, lab, inf1[[nw]]), mean(inf1[[nw]]))
      push("cluster", nw, "wald_inf2", cs, sub_wald(Y, D, Z, lab, inf2[[nw]]), mean(inf2[[nw]]))
    }
  }
  if (timing) cat(sprintf("m %d r %.2f: n %d, %d Louvain, reach nnz/n %.0f, one-hop %.3f / %.3f, two-hop %.4f / %.4f (true / Louvain), %.1f s\n",
                          m, r, pop$n, cls_all$louvain$K, Matrix::nnzero(R) / pop$n, mean(inf1$true),
                          mean(inf1$louvain), mean(inf2$true), mean(inf2$louvain),
                          as.numeric(Sys.time() - t0, units = "secs")))
  rbindlist(rows)
}

# [REPORT] one block: R replications at one (r, m) with the block's seed, written to its own file
run_task5 <- function(task, R, dir) {
  f <- file.path(dir, sprintf("est_r%s_m%d_b%02d.csv", task$r, task$m, task$block))
  if (file.exists(f)) return(f)
  set.seed(task$seed)
  reps <- lapply(seq_len(R), function(i)
    cbind(data.table(r = task$r, m = task$m, block = task$block, rep = i), run_rep5(task$m, task$r)))
  fwrite(rbindlist(reps), f)
  f
}

# a parallel cluster on every core but one, each worker with the model functions loaded
pool <- function(fun_names) {
  workers <- parallel::makeCluster(max(1, parallel::detectCores() - 1))
  parallel::clusterExport(workers, c("out_dir", "lam5", fun_names))
  invisible(parallel::clusterEvalQ(workers, {
    source(file.path(out_dir, "sim4_functions.R")); library(data.table); P$lambda_B <- lam5 }))
  workers
}

# ---------------------------------------------------------------- modes
# truth: estimand draws, 10 chunks of 20,000 clusters per r -> sim5_out_lam2/truth_*.csv
if (identical(mode, "truth")) {
  tt <- expand.grid(chunk = seq_len(n_chunk), r = r5)
  tt$m_chunk <- m_chunk
  tt$seed <- 41261128 + seq_len(nrow(tt))
  w <- pool(character(0))
  invisible(parallel::parLapplyLB(w, split(tt, seq_len(nrow(tt))), truth_task4, dir = truth_dir))
  parallel::stopCluster(w)
  cat("estimand draws done\n")
}

# time: one replication per (r, m) with timings; a check only, not used by the report
if (identical(mode, "time")) {
  set.seed(3)
  for (m in m5) for (r in r5) invisible(run_rep5(m, r, timing = TRUE))
}

# run: 1,000 replications per (r, m) in 20 blocks of 50 -> sim5_out_lam2/est_*.csv
if (identical(mode, "run")) {
  tasks <- expand.grid(block = seq_len(n_block), r = r5, m = m5)
  tasks$seed <- seed_run + seq_len(nrow(tasks))
  tasks <- tasks[order(-tasks$m), ]                                # largest tasks first, for load balance
  w <- pool(c("r5", "m5", "bw5", "reach", "hac_laoe", "sub_wald", "run_rep5", "run_task5"))
  t0 <- Sys.time()
  cat("start:", format(t0), "\n")
  invisible(parallel::parLapplyLB(w, split(tasks, seq_len(nrow(tasks))), run_task5, R = R_block, dir = res_dir))
  parallel::stopCluster(w)
  cat("all tasks done:", format(Sys.time() - t0), "\n")
}

# summary: measures and table bodies from the stored outputs -> sim5_truth_lam2.csv, sim5_summary_lam2.csv,
# tab_sim5_lam2_m800.tex (Table 2), tab_sim5_lam2_m1500.tex (Table 3)
if (identical(mode, "summary")) {
  read_all <- function(dir, pattern) rbindlist(lapply(list.files(dir, pattern, full.names = TRUE), fread))
  # estimand tau per (r, c*): 2.00 in every cell (Section 3.1; caption of Table 2)
  tr <- read_all(truth_dir, "^truth_")[scenario == "B"]
  truth <- tr[, .(tau = P$delta + P$alpha * sum(sumS) / sum(sumdD), gain = sum(sumdD) / sum(n),
                  complier = sum(sumC) / sum(n), n_clusters = sum(m)), by = .(r, cstar)]
  if (set5 == 1L) fwrite(truth, file.path(out_dir, sprintf("sim5_truth_lam%g.csv", lam5)))
  cat("== estimand\n")
  print(truth, digits = 3)
  est <- read_all(res_dir, "^est_")
  cat("\nreplications per (r, m):\n")
  print(unique(est[, .(r, m, block, rep)])[, .N, by = .(r, m)])
  # measures of Section 3.3: median bias, RMSE and coverage of the nominal 95% t interval (in the tables);
  # also mean bias, SD, median absolute error (mae), RMS standard error over SD (rms_se_sd, the "standard
  # error ... times the spread of the estimates" of Sections 3.4 and 3.5), the share of informative users
  # (share_inf) and the median number of Louvain communities (K_louvain), quoted in the text
  est <- merge(est, truth[, .(r, cstar, tau)], by = c("r", "cstar"))
  est[, e := est - tau]
  est[, tq := qt(0.975, df)]
  est[, cover := abs(e) <= tq * se]
  summ <- est[, {
    ok <- is.finite(e) & is.finite(se)
    ee <- e[ok]
    .(n_rep = .N, na_share = mean(!ok), tau = tau[1], med_bias = median(ee), bias = mean(ee), sd = sd(ee),
      rmse = sqrt(mean(ee^2)), mae = median(abs(ee)), rms_se_sd = sqrt(mean(se[ok]^2)) / sd(ee),
      cover = mean(cover[ok]), share_inf = mean(share_inf), K_louvain = median(K_louvain))
  }, by = .(r, m, cstar, design, network, estimator)]
  fwrite(summ, file.path(out_dir, sprintf("sim5_summary_lam%g%s.csv", lam5, tag5)))
  print(summ[, .(m, r, cstar, design, network, estimator, med_bias = round(med_bias, 3), rmse = round(rmse, 3),
                 cover = round(cover, 3), se_sd = round(rms_se_sd, 2), share = round(share_inf, 4),
                 na = round(na_share, 3))][order(m, design, network, estimator, cstar, r)], nrows = 2000)

  # bodies of Tables 2 and 3: median bias, RMSE, coverage (%) for each r; "--" when more than 10% of the
  # replications give no estimate. The header, rules and caption are in report.tex.
  f2 <- function(x) ifelse(is.finite(x), formatC(x, format = "f", digits = 2), "--")
  pc <- function(x) ifelse(is.finite(x), formatC(100 * x, format = "f", digits = 0), "--")
  lab_est <- c(wald_user = "Wald, users", laoe = "LAOE (Hoshino and Yanagi)", wald_all = "Wald, all users",
               wald_inf = "Wald, informative", wald_inf2 = "Wald, two-hop informative")
  ncol_tab <- 2 + 3 * length(r5)
  cells <- function(x) unlist(lapply(r5, function(rr) {
    y <- x[r == rr]
    if (nrow(y) != 1 || y$na_share > 0.10) return(c("--", "--", "--"))
    c(f2(y$med_bias), f2(y$rmse), pc(y$cover))
  }))
  head_tex <- function(txt) sprintf("\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\", ncol_tab, txt)
  block_tex <- function(s, keys) {
    out <- c()
    for (k in seq_along(cstar_grid)) {
      cs <- cstar_grid[k]
      for (q in seq_along(keys)) {
        first <- if (q == 1) formatC(cs, format = "f", digits = 2) else ""
        out <- c(out, paste0(first, " & ", lab_est[[keys[q]]], " & ",
                             paste(cells(s[cstar == cs & estimator == keys[q]]), collapse = " & "), " \\\\"))
      }
      if (k < length(cstar_grid)) out <- c(out, "\\addlinespace")
    }
    out
  }
  ck <- c("wald_all", "wald_inf", "wald_inf2")
  for (mm in m5) {
    s <- summ[m == mm]
    rows <- c(head_tex("Encouragement randomized over users"),
              block_tex(s[design != "cluster"], c("wald_user", "laoe")),
              "\\midrule", head_tex("Encouragement randomized over clusters: (A) true clusters"),
              block_tex(s[network == "true"], ck),
              "\\midrule", head_tex("Encouragement randomized over clusters: (B) Louvain communities"),
              block_tex(s[network == "louvain"], ck))
    writeLines(rows, file.path(out_dir, sprintf("tab_sim5_lam%g%s_m%d.tex", lam5, tag5, mm)))
  }
  cat(sprintf("\nwritten: %ssim5_summary_lam%g%s.csv, tab_sim5_lam%g%s_m800.tex, tab_sim5_lam%g%s_m1500.tex\n",
              if (set5 == 1L) sprintf("sim5_truth_lam%g.csv, ", lam5) else "", lam5, tag5, lam5, tag5, lam5, tag5))
}
