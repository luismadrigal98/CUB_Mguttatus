##' S_local: selection at each gene's own mutation bias (stage 06,
##' local_mutation_bias() in src/wright_msd_framework.R; per-bin predictions in
##' src/divergence_controls.R).
##'
##'   1. When mutation bias varies among genes and rises with S (as the rare
##'      variants show), S_Wright at the genome-wide bias is off by about the
##'      gene's bias log-odds, and S_local recovers the true S.
##'   2. The empirical-Bayes prior weight recovers the between-gene spread of the
##'      true bias, and shrinkage lowers the error of the per-gene bias.
##'   3. With every gene at the genome-wide bias, the per-bin Wright predictions
##'      of divergence_turnover_by_S() equal the genome-wide ones.
##'
##' Run from the repository root: Rscript tests/test_local_bias.R
##' ____________________________________________________________________________

suppressMessages(library(data.table))
for (f in c("wright_msd_framework.R", "sfs_by_preference_class.R", "divergence_controls.R"))
  source(file.path("src", f))
set.seed(27)
U <- 0.02873; V <- 0.00509; th <- U + V; Q0 <- V / th

## synthetic genes: true S, and a mutation bias that rises with S
G <- 3000
S_true <- runif(G, -0.3, 2)
tau <- 0.03
Q0_true <- pmin(pmax(Q0 + 0.02 * (S_true - 0.8) + rnorm(G, 0, tau), 0.05), 0.4)
Q4 <- vapply(seq_len(G), function(i) wright_Q(S_true[i], th * (1 - Q0_true[i]), th * Q0_true[i]), numeric(1))
n_intron <- sample(200:3000, G, replace = TRUE)
intron_two <- data.table(Gene = sprintf("g%04d", seq_len(G)), n_sites = n_intron,
                         q_pref_C = rbinom(G, n_intron, Q0_true) / n_intron)

S_wright <- vapply(Q4, wright_invert_Q, numeric(1), U = U, V = V)
lb <- local_mutation_bias(intron_two, intron_two$Gene, U, V)
S_local <- vapply(seq_len(G), function(i) wright_invert_Q(Q4[i], lb$U_local[i], lb$V_local[i]), numeric(1))

err <- function(s) c(mae = mean(abs(s - S_true)), slope_vs_true = unname(coef(lm(s ~ S_true))[2]))
e_w <- err(S_wright); e_l <- err(S_local)
cat(sprintf("(1) S_Wright: MAE %.3f, slope on true S %.3f | S_local: MAE %.3f, slope %.3f\n",
            e_w[1], e_w[2], e_l[1], e_l[2]))
offset <- (qlogis(Q0_true) - qlogis(Q0))
cat(sprintf("    S_Wright - S_true vs the bias log-odds offset: slope %.3f (1 in the weak-mutation limit)\n",
            coef(lm(I(S_wright - S_true) ~ offset))[2]))
ok1 <- e_l[1] < 0.5 * e_w[1] && abs(e_l[2] - 1) < abs(e_w[2] - 1)

raw_err <- mean(abs(intron_two$q_pref_C - Q0_true)); eb_err <- mean(abs(lb$Q0_local - Q0_true))
cat(sprintf("(2) prior weight k = %.0f sites, tau estimate %.4f (true spread %.4f incl. the S trend); ",
            attr(lb, "k"), attr(lb, "tau"), sd(Q0_true)))
cat(sprintf("bias error raw %.4f vs shrunk %.4f\n", raw_err, eb_err))
ok2 <- eb_err <= raw_err && abs(attr(lb, "tau") - sd(Q0_true)) < 0.01

## 3. per-bin predictions collapse to the genome-wide ones at a common bias
gd <- data.table(Gene = sprintf("g%04d", seq_len(G)), n4 = 200L)
gd[, `:=`(C4_ref = rbinom(G, n4, 0.2), C4_out = rbinom(G, n4, 0.2), d4C = rbinom(G, n4, 0.05),
          rA = 60, rG = 40, rT = 60, oA = 60, oG = 40, oT = 60, nN = 160L, dN = rbinom(G, 160, 0.1),
          nI = 500L, QI = 0.15, dIC = rbinom(G, 500, 0.04))]
meta_g <- data.table(Gene = gd$Gene, S = S_true)
a <- divergence_turnover_by_S(gd, meta_g, U, V, n_boot = 20L, t = 6.67)
b <- divergence_turnover_by_S(gd, meta_g[, Q0 := Q0], U, V, n_boot = 20L, t = 6.67)
d3 <- max(abs(a$Wright_turnover - b$Wright_turnover), abs(a$Wright_exact - b$Wright_exact),
          abs(a$ratio_nonC - b$ratio_nonC))
cat(sprintf("(3) common bias: max |difference| in Wright turnover, exact prediction and data: %.2g\n", d3))
ok3 <- d3 < 1e-9

if (!(ok1 && ok2 && ok3)) stop("local bias test FAILED")
cat("local bias test passed\n")
