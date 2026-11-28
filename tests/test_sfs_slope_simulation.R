##' Does the SFS-direction slope recover S, whatever the mutation bias?
##'
##' The paper's mutation-independent selection statistic (sfs_direction_slopes,
##' src/selection_vs_mutation.R) is the logistic slope of P(derived allele is the
##' favored one | derived allele frequency). Under the Poisson random field the
##' density of derived alleles at frequency x is proportional to
##'   theta * (1 - exp(-S (1 - x))) / ((1 - exp(-S)) x (1 - x))
##' for a favored mutation (S = 4Ns) and the same with -S for an unfavored one,
##' so the log-odds is log(theta_f / theta_u) + S x: mutation bias moves only the
##' intercept. Here samples of n = 150 lines are drawn from the exact expected
##' sample spectrum, the pipeline's own function estimates the slope, and the
##' test checks (1) slope ~ S, (2) the slope does not move with mutation bias,
##' (3) misorientation biases it and sfs_slopes_misorientation() undoes that.
##'
##' Run from the repository root: Rscript tests/test_sfs_slope_simulation.R
##' ____________________________________________________________________________

suppressMessages(library(data.table))
source("src/selection_vs_mutation.R")
set.seed(2026)

expected_sfs <- function(S, n) {
  h <- if (abs(S) < 1e-10) function(x) 1 - x else function(x) (1 - exp(-S * (1 - x))) / (1 - exp(-S))
  vapply(seq_len(n - 1L), function(k)
    choose(n, k) * stats::integrate(function(x) x^(k - 1) * (1 - x)^(n - k - 1) * h(x),
                                    0, 1, rel.tol = 1e-8)$value, numeric(1))
}

simulate_pol <- function(S, log_bias, n = 150L, sites = 2e5, genes = 2000L, eps = 0) {
  f <- exp(log_bias) * expected_sfs(S, n); u <- expected_sfs(-S, n)
  p <- c(f, u) / sum(f, u)
  cell <- sample.int(length(p), sites, replace = TRUE, prob = p)
  fav <- cell <= (n - 1L); k <- ifelse(fav, cell, cell - (n - 1L))
  # misorientation: the ancestral and derived alleles swap
  flip <- stats::runif(sites) < eps
  fav_obs <- xor(fav, flip); daf <- ifelse(flip, (n - k) / n, k / n)
  data.table(Gene = sprintf("g%04d", sample.int(genes, sites, replace = TRUE)),
             anc = ifelse(fav_obs, "A", "C"), der = ifelse(fav_obs, "C", "A"), daf = daf)
}

meta <- data.table(Gene = sprintf("g%04d", seq_len(2000)), S = 0.6, Mean_Log10_Exp = 1)
slope_of <- function(pol) sfs_direction_slopes(pol, meta, "S", n_boot = 10L)[pair == "W->C"]$slope

res <- CJ(S = c(0, 0.5, 1, 2), log_bias = c(log(0.2), 0))
res[, slope := mapply(function(s, b) slope_of(simulate_pol(s, b)), S, log_bias)]
print(res[, .(S, mutation_bias = round(exp(log_bias), 2), slope = round(slope, 3))])

ok1 <- res[, all(abs(slope - S) < 0.12)]
ok2 <- res[, .(d = diff(range(slope))), by = S][, all(d < 0.1)]
cat(sprintf("(1) slope recovers S within 0.12: %s\n", ok1))
cat(sprintf("(2) slope independent of a 5-fold mutation bias (spread < 0.1): %s\n", ok2))

# (3) misorientation at 2%, with the AT-biased (5:1) mutation input of the data
pm <- simulate_pol(1, log(0.2), eps = 0.02)
raw <- slope_of(pm)
cor <- sfs_slopes_misorientation(pm, meta, "S", eps = c(0, 0.02), n_boot = 5L)[pair == "W->C"]
cat(sprintf("(3) S = 1, 2%% misoriented: uncorrected %.3f, binned %.3f, corrected at eps = 0.02: %.3f\n",
            raw, cor[eps == 0]$slope, cor[eps == 0.02]$slope))
ok3 <- abs(cor[eps == 0.02]$slope - 1) < abs(raw - 1) && abs(cor[eps == 0.02]$slope - 1) < 0.12
cat(sprintf("    correction moves the slope back to S: %s\n", ok3))

# (4) the intronic reader: the same simulated spectrum written in the layout of
# calculate_intronic_twostatepi.py --polarized-out, read back, same slope
p4 <- simulate_pol(1, log(0.2))
p4[, `:=`(n = 150L, k = as.integer(round(daf * 150)))]
agg <- p4[, .(count = .N), by = .(Gene, anc, der, n, k)]
tf <- tempfile(fileext = ".csv")
fwrite(rbind(data.table(Kind = "A", Gene = unique(p4$Gene), anc = "A", der = NA_character_,
                        n = NA_integer_, k = NA_integer_, count = 100L),
             agg[, .(Kind = "S", Gene, anc, der, n, k, count)]), tf)
ip <- intron_polarized_sites(tf)
ok4 <- nrow(ip) == nrow(p4) && abs(slope_of(ip) - slope_of(p4)) < 1e-8 &&
  nrow(attr(ip, "ancestral_sites")) == uniqueN(p4$Gene)
cat(sprintf("(4) intronic reader round trip: %d sites, slope %.3f (direct %.3f): %s\n",
            nrow(ip), slope_of(ip), slope_of(p4), ok4))

# (5) McDonald-Kreitman (Akashi) table: fixed differences drawn with the
# substitution odds (theta_f / theta_u) e^S, polymorphisms from the PRF. Expect a
# positive fixation excess L for S > 0, L ~ 0 at S = 0, and the fixed class on the
# polymorphism line at x = 1 (dev ~ 0) whatever the mutation bias.
ak <- rbindlist(lapply(c(0, 1), function(s0) rbindlist(lapply(c(log(0.2), 0), function(lb) {
  pp <- simulate_pol(s0, lb)
  nfix <- 60000L; pf <- exp(lb) * exp(s0) / (exp(lb) * exp(s0) + 1)
  fav <- runif(nfix) < pf
  fx <- data.table(Gene = sprintf("g%04d", sample.int(2000, nfix, TRUE)),
                   anc = ifelse(fav, "A", "C"), der = ifelse(fav, "C", "A"))
  r <- akashi_test(pp, fx, meta, "S", n_boot = 20L)[pair == "W->C"]
  data.table(S = s0, bias = round(exp(lb), 2), L = r$L, dev = r$dev)
}))))
print(ak[, lapply(.SD, function(z) round(z, 3))])
ok5 <- ak[S == 0, all(abs(L) < 0.1)] && ak[S == 1, all(L > 0.3)] && all(abs(ak$dev) < 0.12)
cat(sprintf("(5) Akashi table: L ~ 0 at S = 0, L > 0 at S = 1, fixed class on the line (|dev| < 0.12): %s\n", ok5))

if (!(ok1 && ok2 && ok3 && ok4 && ok5)) stop("SFS slope simulation test FAILED")
cat("SFS slope simulation test passed\n")
