# ==============================================================================================================
# sim7_se_probe.R | PROBE of the clustered standard error quoted in Appendix C of the report
# ==============================================================================================================
# Role in the report
#   Appendix C, second Results bullet: "In a probe at mu = 0.5 with six populations and 100 assignments each,
#   ... the standard error is 0.49 times the spread over assignments on the communities and 0.86 on the true
#   clusters, and 1.05 on the communities when the sample is fixed to the users whose neighbors all belong to
#   their own community." The three numbers are the column se_over_within of the "== decomposition" printout
#   for (full, louvain), (full, true) and (inner_users, louvain).
# Reads     sim7_stress.R (the model code between its "source(" and "run_task7 <- " lines), which sources
#           sim4_functions.R and sim3_functions.R
# Writes    sim7_se_probe_mu0.5.csv   one row per (outcome version, population, network, assignment)
# Usage     Rscript sim7_se_probe.R 0.5 6 100   (mu, populations, assignments per population); about 15 s
# Seed      7700 + round(10 * mu)
# ==============================================================================================================
#
# Why does the clustered SE of the informative-user Wald estimator understate on Louvain units at high mu?
# Read-only probe at mu = 0.5, alpha_c = 0: fix a population, redraw the assignment many times, and split the
# spread of the estimates into the spread over assignments within a population and the spread of the
# conditional mean error across populations. Also records how concentrated the informative users are in
# a few units (effective number of units). Three versions of the analysis:
#   full             the informative-user Wald estimator, as in Table 4
#   no_circle_terms  the same after removing the circle-level outcome terms (nu, size, density); rules out
#                    shared circle shocks as the cause (not quoted in the report)
#   inner_users      the Wald estimator over a fixed sample: users with no friend in another unit
proj <- if (interactive()) getwd() else {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
out_dir <- proj
src <- readLines(file.path(proj, "sim7_stress.R"))
src <- src[grep("^source\\(", src):(grep("^run_task7 <- ", src) - 1)]
src <- src[!grepl("^(mode|res_dir) <- |^dir\\.create", src)]
# also return the circle-level part of the outcome: nu_j and the size and density terms
src <- sub("list(m = m, n = n, cl = cl,", "list(circ = P$g_nu_y * nu[cl] + as.numeric(x_cl[cl, ] %*% P$beta_cl), m = m, n = n, cl = cl,",
           src, fixed = TRUE)
stopifnot(any(grepl("circ = P$g_nu_y", src, fixed = TRUE)))
eval(parse(text = src))
library(data.table)

args <- commandArgs(TRUE)
mu <- if (length(args) >= 1) as.numeric(args[1]) else 0.5
npop <- if (length(args) >= 2) as.integer(args[2]) else 6
nz <- if (length(args) >= 3) as.integer(args[3]) else 100
set.seed(7700 + round(10 * mu))
res <- list()
t0 <- Sys.time()
for (p in seq_len(npop)) {
  pop <- make_pop7(m7, mu)
  labs <- list(true = pop$cl, louvain = louvain_labels(pop))
  one <- rep(1, pop$n)
  dD <- uptake(pop, "B", one, k7) - uptake(pop, "B", 0 * one, k7)
  tau <- P$delta + sum(as.numeric(pop$An %*% dD)) / sum(dD)
  for (nw in names(labs)) {
    lab <- labs[[nw]]
    bad <- lab[pop$e[, 1]] != lab[pop$e[, 2]]
    inner <- !(seq_len(pop$n) %in% c(pop$e[bad, 1], pop$e[bad, 2]))   # fixed sample: no friend in another unit
    for (z in seq_len(nz)) {
      Z <- complete_rand(max(lab))[lab]
      inf1 <- informative(pop, Z)
      D <- uptake(pop, "B", Z, k7)
      Y <- pop$base + P$delta * D + as.numeric(pop$An %*% D)
      w <- tabulate(lab[inf1], max(lab)); w <- w / sum(w)
      for (oc in c("full", "no_circle_terms", "inner_users")) {
        f <- switch(oc, full = sub_wald(Y, D, Z, lab, inf1), no_circle_terms = sub_wald(Y - pop$circ, D, Z, lab, inf1),
                    inner_users = sub_wald(Y, D, Z, lab, inner))
        res[[length(res) + 1]] <- data.table(outcome = oc, pop = p, network = nw, z = z, tau = tau, est = f[["est"]],
          se = f[["se"]], df = f[["df"]], K = max(lab), eff_units = 1 / sum(w^2), top_share = max(w))
      }
    }
  }
  cat("population", p, "done:", format(Sys.time() - t0), "\n")
}
res <- rbindlist(res)
fwrite(res, file.path(proj, sprintf("sim7_se_probe_mu%s.csv", mu)))
res[, e := est - tau]
within <- res[is.finite(e) & is.finite(se), .(cond_err = mean(e), sd_z = sd(e), rms_se = sqrt(mean(se^2)),
  cover = mean(abs(e) <= qt(0.975, df) * se), eff_units = mean(eff_units), top_share = mean(top_share), K = K[1]),
  by = .(outcome, network, pop)]
options(width = 200)
cat("\n== per population (over assignments)\n")
print(within[order(outcome, network, pop)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
# se_over_within: RMS standard error over the SD across assignments within a population (Appendix C numbers)
cat("\n== decomposition\n")
print(within[, .(sd_within = sqrt(mean(sd_z^2)), sd_between = sd(cond_err), rms_se = sqrt(mean(rms_se^2)),
  se_over_within = sqrt(mean(rms_se^2)) / sqrt(mean(sd_z^2)),
  se_over_total = sqrt(mean(rms_se^2)) / sqrt(mean(sd_z^2) + var(cond_err)), cover = mean(cover),
  eff_units = mean(eff_units), top_share = mean(top_share)), by = .(outcome, network)])
