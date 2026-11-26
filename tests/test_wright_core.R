##' Regression tests for the Wright two-allele model that every S in the paper
##' comes from (src/wright_msd_framework.R, src/divergence_controls.R).
##'
##'   1. wright_Q and wright_pi against direct numerical integration of the
##'      stationary density f(x) ~ x^(V-1) (1-x)^(U-1) exp(S x).
##'   2. wright_invert_Q returns the S it was given.
##'   3. The Kummer form used by the hump check (.wright_Q_kummer) equals wright_Q.
##'   4. The exact fixed-difference prediction reproduces the value checked
##'      against an independent Python implementation on 2026-11-19
##'      (turnover 0.738 at S = 1.2, JUNG1 divergence time).
##'
##' Run from the repository root: Rscript tests/test_wright_core.R
##' ____________________________________________________________________________

suppressMessages(library(data.table))
for (f in c("wright_msd_framework.R", "sfs_by_preference_class.R", "divergence_controls.R"))
  source(file.path("src", f))

U <- 0.02873; V <- 0.00509   # the paper's intronic calibration
num_Q_pi <- function(S, U, V) {
  ## substitute x = y^(1/V) near 0 and 1 - z^(1/U) near 1 to tame the singularities
  f <- function(x) exp(S * x)
  lo <- stats::integrate(function(y) (1 / V) * f(y^(1 / V)) * (1 - y^(1 / V))^(U - 1), 0, 0.5^V, rel.tol = 1e-10)$value
  hi <- stats::integrate(function(z) (1 / U) * f(1 - z^(1 / U)) * (1 - z^(1 / U))^(V - 1), 0, 0.5^U, rel.tol = 1e-10)$value
  Z <- lo + hi
  m1lo <- stats::integrate(function(y) (1 / V) * y^(1 / V) * f(y^(1 / V)) * (1 - y^(1 / V))^(U - 1), 0, 0.5^V, rel.tol = 1e-10)$value
  m1hi <- stats::integrate(function(z) (1 / U) * (1 - z^(1 / U)) * f(1 - z^(1 / U)) * (1 - z^(1 / U))^(V - 1), 0, 0.5^U, rel.tol = 1e-10)$value
  hlo <- stats::integrate(function(y) (1 / V) * 2 * y^(1 / V) * (1 - y^(1 / V)) * f(y^(1 / V)) * (1 - y^(1 / V))^(U - 1), 0, 0.5^V, rel.tol = 1e-10)$value
  hhi <- stats::integrate(function(z) (1 / U) * 2 * (1 - z^(1 / U)) * z^(1 / U) * f(1 - z^(1 / U)) * (1 - z^(1 / U))^(V - 1), 0, 0.5^U, rel.tol = 1e-10)$value
  c(Q = (m1lo + m1hi) / Z, pi = (hlo + hhi) / Z)
}

S_grid <- c(-1, 0, 0.5, 1, 1.5, 2, 3)
tab <- rbindlist(lapply(S_grid, function(S) {
  n <- num_Q_pi(S, U, V)
  data.table(S = S, Q = wright_Q(S, U, V), Q_num = n[["Q"]], pi = wright_pi(S, U, V), pi_num = n[["pi"]],
             Q_kummer = .wright_Q_kummer(S, U, V))
}))
tab[, `:=`(Q_rel_err = abs(Q - Q_num) / Q_num, pi_rel_err = abs(pi - pi_num) / pi_num,
           kummer_rel_err = abs(Q_kummer - Q) / Q)]
print(tab[, lapply(.SD, signif, 4)])
ok1 <- tab[, all(Q_rel_err < 1e-5 & pi_rel_err < 1e-4)]
ok3 <- tab[, all(kummer_rel_err < 1e-6)]

inv <- vapply(c(0, 0.3, 0.8, 1.2, 2), function(S) wright_invert_Q(wright_Q(S, U, V), U = U, V = V), numeric(1))
ok2 <- all(abs(inv - c(0, 0.3, 0.8, 1.2, 2)) < 1e-4)
cat(sprintf("(2) inversion round trip: %s\n", paste(round(inv, 5), collapse = " ")))

turn <- wright_fixed_per_opportunity_exact(1.2, 6.67, U, V) / wright_fixed_per_opportunity_exact(0, 6.67, U, V)
cat(sprintf("(4) exact fixed-difference turnover at S = 1.2, t = 6.67: %.4f (Python check 0.738)\n", turn))
ok4 <- abs(turn - 0.738) < 0.002

cat(sprintf("(1) Q, pi vs numerical integration: %s\n(3) Kummer form = wright_Q: %s\n", ok1, ok3))
if (!(ok1 && ok2 && ok3 && ok4)) stop("Wright core tests FAILED")
cat("Wright core tests passed\n")
