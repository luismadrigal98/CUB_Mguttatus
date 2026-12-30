##' @title  Wright's mutation-selection-drift framework for CUS
##' @author Luis Javier Madrigal-Roca & John K. Kelly
##' @date   2026-04-25
##'
##' Theoretical machinery for predicting equilibrium preferred-codon
##' frequency Q and per-site nucleotide diversity pi as functions of the
##' scaled selection coefficient S under a two-allele Wright model with
##' biased mutation.
##'
##' The stationary density (Wright 1937, "Evolution and the genetics of
##' populations") is
##'
##'     phi(p) ∝ p^(V-1) * (1-p)^(U-1) * exp(S * p)
##'
##' where U and V are the Beta-distribution shape parameters of the
##' equilibrium stationary distribution under drift + mutation.  Under the
##' standard DIPLOID Wright-Fisher diffusion (Crow & Kimura 1970, §8.5)
##' these shape parameters equal
##'
##'     V = 4 * Ne * v   (scaled mutation rate TO   the preferred allele)
##'     U = 4 * Ne * u   (scaled mutation rate FROM the preferred allele)
##'     S = 4 * Ne * s   (scaled selection coefficient, additive)
##'
##' so the values passed to these functions are 4N-scaled (matching the
##' alpha/beta returned by `solve_alpha_and_beta_from_introns()` and stored
##' in `results/neutral_mutation_parameters.csv`).  Do NOT halve them when
##' calling these routines — the moment formulas below treat U and V
##' literally as the Beta shape parameters, so any other scaling produces
##' a biased pi (Q remains invariant under scaling because V/(U+V) is a
##' ratio).
##'
##' The normalization and moments are available in closed form via
##' Kummer's confluent hypergeometric function M(a, b, z) = 1F1(a; b; z),
##' so we avoid the numerical pitfalls of integrating across the boundary
##' singularities at p = 0 and p = 1.
##'
##' Identities used (gsl::hyperg_1F1):
##'   Z(S, U, V)         = B(V, U)         * M(V,   U+V,   S)
##'   E[p]               = (V/(U+V))       * M(V+1, U+V+1, S) / M(V, U+V, S)
##'   E[p (1-p)]         = (V*U / ((U+V)*(U+V+1))) *
##'                        M(V+1, U+V+2, S) / M(V, U+V, S)
##'
##' At S = 0 these reduce to the analytic neutral results
##'   Q_neutral  = V / (U + V)
##'   pi_neutral = 2 * V * U / ((U + V) * (U + V + 1))
##' which we use to solve for U and V given empirical Q and pi at putatively
##' neutral genes (lowest-L_ROC bin).

## ***************************************************************************
## Core moments of the Wright stationary distribution ----
## ___________________________________________________________________________

#' Q(S) = E[p] under Wright's stationary distribution
#'
#' @param S Numeric vector of scaled selection coefficients (diploid additive
#'   convention: S = 4*Ne*s). Q is computed as a ratio of 1F1 functions so
#'   the result is scale-invariant in (U, V) when S = 0.
#' @param U Beta-distribution shape parameter for the FROM-preferred allele;
#'   equals 4*Ne*u under diploid Wright-Fisher. Must be > 0.
#' @param V Beta-distribution shape parameter for the TO-preferred allele;
#'   equals 4*Ne*v under diploid Wright-Fisher. Must be > 0.
#' @return Numeric vector of equilibrium preferred-codon frequencies.
wright_Q <- function(S, U, V) {
  stopifnot(U > 0, V > 0, all(is.finite(S)))
  num <- vapply(S, function(s) gsl::hyperg_1F1(V + 1, U + V + 1, s), numeric(1))
  den <- vapply(S, function(s) gsl::hyperg_1F1(V,     U + V,     s), numeric(1))
  (V / (U + V)) * num / den
}

#' pi(S) = 2 * E[p (1 - p)] under Wright's stationary distribution
#'
#' Per-site heterozygosity in a two-allele model. At S = 0 this reduces to
#' the closed form pi = 2 * V * U / ((U + V) * (U + V + 1)) — the standard
#' moment formula for a Beta(V, U) random variable. U and V are passed
#' directly as the Beta-distribution shape parameters; under diploid
#' Wright-Fisher they equal 4*Ne*u and 4*Ne*v (do NOT divide by 2). Unlike
#' Q, pi is NOT scale-invariant in (U, V): halving both inputs halves pi.
wright_pi <- function(S, U, V) {
  stopifnot(U > 0, V > 0, all(is.finite(S)))
  num <- vapply(S, function(s) gsl::hyperg_1F1(V + 1, U + V + 2, s), numeric(1))
  den <- vapply(S, function(s) gsl::hyperg_1F1(V,     U + V,     s), numeric(1))
  prefactor <- 2 * V * U / ((U + V) * (U + V + 1))
  prefactor * num / den
}

## ***************************************************************************
## Closed-form neutral solver: recover (U, V) from observed Q and pi at S = 0
## ___________________________________________________________________________

#' Recover Beta-distribution shape parameters from observed neutral Q and pi
#'
#' Given Q_neutral = V/(U+V) and pi_neutral = 2*V*U/((U+V)*(U+V+1)),
#' the system has a unique solution in U, V > 0 whenever
#' 0 < Q_neutral < 1 and pi_neutral < 2 * Q_neutral * (1 - Q_neutral).
#' The returned U and V are the Beta shape parameters consumed by
#' wright_pi/wright_Q above (4*Ne*u, 4*Ne*v under diploid Wright-Fisher),
#' on the same scale as the alpha/beta produced by
#' `solve_alpha_and_beta_from_introns()`.
#'
#' @param Q_neutral Observed preferred-codon frequency in the (near-)neutral pool.
#' @param pi_neutral Observed nucleotide diversity in the same pool.
#' @return Named numeric vector with elements `U`, `V`, `W` (= U+V).
wright_solve_UV <- function(Q_neutral, pi_neutral) {
  stopifnot(Q_neutral > 0, Q_neutral < 1, pi_neutral > 0)
  hardy_max <- 2 * Q_neutral * (1 - Q_neutral)
  if (pi_neutral >= hardy_max) {
    stop(sprintf(
      "pi_neutral (%.5f) must be < 2*Q*(1-Q) = %.5f for a finite-mutation solution.",
      pi_neutral, hardy_max
    ))
  }
  r <- pi_neutral / hardy_max          # in (0, 1)
  W <- r / (1 - r)                     # W = U + V
  V <- Q_neutral * W
  U <- (1 - Q_neutral) * W
  c(U = U, V = V, W = W)
}

## ***************************************************************************
## Calibrate L_ROC -> S_Wright via a single proportional scale factor alpha
## ___________________________________________________________________________

#' Fit alpha such that Q(alpha * L_ROC; U, V) approximates observed Q
#'
#' Uses bin-aggregated empirical Q (more stable than per-gene fits, since
#' per-gene Q has high sampling noise from small 4-fold-site counts).
#'
#' @param ROC_eff_bin   Numeric vector of mean L_ROC per bin.
#' @param Q_obs_bin   Numeric vector of mean preferred-codon frequency per bin.
#' @param weights     Optional bin weights (e.g. site counts) for weighted LS.
#' @param U,V         Wright mutation parameters.
#' @param alpha_init  Starting value for alpha.
#' @return List with fitted `alpha`, residual sd, and the nls fit.
wright_calibrate_alpha <- function(ROC_eff_bin, Q_obs_bin,
                                   weights = NULL, U, V, alpha_init = 1) {
  stopifnot(length(ROC_eff_bin) == length(Q_obs_bin))
  if (is.null(weights)) weights <- rep(1, length(ROC_eff_bin))
  df <- data.frame(s = ROC_eff_bin, q = Q_obs_bin, w = weights)
  fit <- tryCatch(
    nls(q ~ wright_Q(alpha * s, U = U, V = V),
        data = df, start = list(alpha = alpha_init), weights = w,
        control = nls.control(warnOnly = TRUE, maxiter = 200)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(alpha = NA_real_, residual_sd = NA_real_, fit = NULL))
  }
  alpha_hat <- unname(coef(fit)["alpha"])
  resid_sd  <- sqrt(mean(residuals(fit)^2))
  list(alpha = alpha_hat, residual_sd = resid_sd, fit = fit)
}

## ***************************************************************************
## Threshold derivation on the Wright Q(S) curve
## ___________________________________________________________________________

#' Solve S such that Q(S; U, V) = Q_target
#'
#' Q(S; U, V) is strictly monotone-increasing on the whole real line:
#' Q(-Inf) = 0, Q(0) = V/(U+V) (the neutral mean), Q(+Inf) = 1.  So *any*
#' Q_target in (0, 1) has a unique S in R.  This solver searches a signed
#' bracket and adaptively expands it on either side, so genes with
#' Q_obs < Q_neutral correctly return a *negative* S_Wright (selection
#' against the preferred allele) instead of being floored to zero or NA.
#'
#' If `floor_at_zero = TRUE`, the solver reports S = 0 for any Q_target
#' below the neutral mean Q(0) = V/(U+V).  This is the operational
#' "drift cap" used in main.R §8.3.4: per-gene Q below Q_neutral is
#' interpreted as drift acting (no detectable selection FOR the preferred
#' allele) rather than as an inferred selection coefficient against it.
#' The signed value remains the right thing to compute when probing the
#' empirical (U, V) calibration (e.g. for `bin_eta$S_Wright_bin`).
#'
#' @param Q_target  Target preferred-base frequency, in (0, 1).
#' @param U,V       Wright mutation parameters (must be > 0).
#' @param S_lower,S_upper  Initial bracket; expanded outward as needed.
#' @param S_lower_min,S_upper_max  Hard limits on the expansion.
#' @param floor_at_zero  If TRUE, return 0 (not a negative S) when
#'        Q_target falls below the neutral mean V/(U+V).  Default FALSE.
#' @return Numeric S, or NA_real_ if Q_target falls outside (0, 1) or
#'         the expansion cannot bracket the root within the hard limits.
wright_invert_Q <- function(Q_target, U, V,
                            S_lower = -50, S_upper = 50,
                            S_lower_min = -400, S_upper_max = 400,
                            floor_at_zero = FALSE) {
  if (!is.finite(Q_target) || Q_target <= 0 || Q_target >= 1) return(NA_real_)
  if (floor_at_zero && Q_target <= V / (U + V)) return(0)
  # Expand the lower bracket outward until Q(S_lower) < Q_target
  q_low <- wright_Q(S_lower, U, V)
  while (Q_target <= q_low && S_lower > S_lower_min) {
    S_lower <- max(S_lower * 2, S_lower_min)
    q_low   <- wright_Q(S_lower, U, V)
  }
  if (Q_target <= q_low) return(NA_real_)
  # Expand the upper bracket outward until Q(S_upper) > Q_target
  q_high <- wright_Q(S_upper, U, V)
  while (Q_target >= q_high && S_upper < S_upper_max) {
    S_upper <- min(S_upper * 2, S_upper_max)
    q_high  <- wright_Q(S_upper, U, V)
  }
  if (Q_target >= q_high) return(NA_real_)
  uniroot(function(s) wright_Q(s, U, V) - Q_target,
          interval = c(S_lower, S_upper), tol = 1e-6)$root
}

#' Solve S such that pi(S; U, V) = pi_target
#'
#' pi(S; U, V) is non-monotone: it rises from pi(0) to a maximum (typically
#' near S ~ ln(U/V)) and then decays as selection drives the preferred
#' allele toward fixation and heterozygosity collapses. This solver finds
#' the *rising-flank* crossing (low S, selection-favoring regime), which
#' is appropriate for per-gene π values observed in the data.
#'
#' The solver uses a log-spaced grid to locate the first sign change on the
#' rising flank, then refines with uniroot. This is analogous to
#' derive_S_barrier() but inverts individual per-gene π values rather than
#' computing a population-level threshold.
#'
#' If `floor_at_zero = TRUE`, the solver reports S = 0 for any pi_target
#' below the neutral π(0) = 2*V*U/((U+V)*(U+V+1)), matching the operational
#' drift-cap logic of wright_invert_Q(). Otherwise, returns NA if pi_target
#' falls outside the feasible range or no rising-flank crossing is found.
#'
#' @param pi_target  Target nucleotide diversity, pi_target > 0.
#' @param U,V        Wright mutation parameters (must be > 0).
#' @param S_grid_max Upper end of the log-spaced search grid (default 50).
#' @param S_grid_n   Resolution of the search grid (default 1000).
#' @param floor_at_zero  If TRUE, return 0 (not NA) when pi_target falls
#'        below the neutral π(0). Default FALSE.
#' @param tol        uniroot tolerance.
#' @return Numeric S at which pi(S; U, V) first crosses pi_target on the
#'         rising flank, or NA_real_ if pi_target is outside the feasible
#'         range or no rising-flank crossing exists.
wright_invert_pi <- function(pi_target, U, V,
                             S_grid_max = 50, S_grid_n = 1000,
                             floor_at_zero = FALSE,
                             tol = 1e-6) {
  if (!is.finite(pi_target) || pi_target <= 0) return(NA_real_)
  pi_neutral <- wright_pi(0, U, V)
  if (floor_at_zero && pi_target <= pi_neutral) return(0)
  # Log-spaced grid to find rising-flank crossing
  s_grid    <- exp(seq(log(max(tol, 1e-5)), log(S_grid_max),
                       length.out = S_grid_n))
  pi_grid   <- wright_pi(s_grid, U, V)
  diff_grid <- pi_grid - pi_target
  # First grid index where pi_grid > pi_target -> rising-flank crossing
  first_pos <- which(diff_grid > 0)[1]
  if (is.na(first_pos)) return(NA_real_)
  s_lo <- if (first_pos == 1) 0 else s_grid[first_pos - 1]
  s_hi <- s_grid[first_pos]
  tryCatch(
    uniroot(function(s) wright_pi(s, U, V) - pi_target,
            interval = c(s_lo, s_hi), tol = tol)$root,
    error = function(e) NA_real_
  )
}

## ***************************************************************************
## Dynamic drift-barrier threshold on the Wright pi(S) curve
## ___________________________________________________________________________

#' Solve S such that pi(S; U, V) = (1 + fraction) * pi_neutral
#' on the rising flank of Wright's pi(S).
#'
#' pi(S) is non-monotone: it rises from pi(0) to a hump apex (typically
#' near S ~ ln(U/V)) and then collapses as selection drives the preferred
#' allele toward fixation.  We want the *first* (low-S, rising-flank)
#' crossing of (1 + fraction) * pi_neutral, NOT the descending-flank
#' crossing on the far side of the hump.  We locate the first sign change
#' on a log-spaced grid, then refine with uniroot inside that bracket.
#'
#' This replaces the hand-set S_BARRIER = 0.1 from JK's Mathematica
#' pi-rise simulation with a value derived directly from the empirical
#' (U, V).  For the M. guttatus calibration (U_emp = 0.0698, V_emp =
#' 0.0245), a 1% rise corresponds to S = 0.044, while JK's prior 0.10
#' value corresponds to roughly a 2.3% rise on the same curve.
#'
#' @param U,V         Wright mutation parameters (>0).
#' @param pi_neutral  Reference pi at S = 0 (typically wright_pi(0, U, V)).
#' @param fraction    Relative rise over pi_neutral defining the barrier.
#'                    Default 0.01 (1% rise).
#' @param S_grid_max  Upper end of the log-spaced search grid (default 50).
#' @param S_grid_n    Resolution of the search grid (default 1000).
#' @param tol         uniroot tolerance.
#' @return Numeric S at which pi crosses (1 + fraction) * pi_neutral on
#'         its rising flank, or NA_real_ if no rising-flank crossing
#'         exists within the grid.
derive_S_barrier <- function(U, V, pi_neutral,
                             fraction = 0.01,
                             S_grid_max = 50, S_grid_n = 1000,
                             tol = 1e-6) {
  stopifnot(U > 0, V > 0, pi_neutral > 0, fraction > 0)
  target <- (1 + fraction) * pi_neutral
  f <- function(s) wright_pi(s, U, V) - target
  if (f(0) >= 0) {
    stop(sprintf(
      "pi(0) = %.5g already at/above target (%.5g); check pi_neutral input.",
      wright_pi(0, U, V), target
    ))
  }
  # Log-spaced grid (rising flank is concentrated at small S; log-spacing
  # gives ~3-decade dynamic range without wasting points at large S).
  s_grid    <- exp(seq(log(max(tol, 1e-5)), log(S_grid_max),
                       length.out = S_grid_n))
  pi_grid   <- wright_pi(s_grid, U, V)
  diff_grid <- pi_grid - target
  # First grid index where pi_grid > target -> rising-flank crossing
  # lies between (s_grid[first_pos - 1] or 0, s_grid[first_pos]).
  first_pos <- which(diff_grid > 0)[1]
  if (is.na(first_pos)) return(NA_real_)
  s_lo <- if (first_pos == 1) 0 else s_grid[first_pos - 1]
  s_hi <- s_grid[first_pos]
  uniroot(f, interval = c(s_lo, s_hi), tol = tol)$root
}

#' Three candidate Wright-S thresholds with biological rationale
#'
#' @return data.frame with columns name, Q_target, S_Wright, rationale.
wright_threshold_candidates <- function(U, V) {
  Q_neutral <- V / (U + V)
  Q_mid     <- (Q_neutral + 1) / 2          # halfway from neutral to fixation
  Q_half    <- 0.5                           # majority-preferred crossover
  Q_2x      <- min(0.95, 2 * Q_neutral)      # twice neutral expectation, capped
  cands <- data.frame(
    name      = c("Q_midpoint", "Q_majority", "Q_2x_neutral"),
    Q_target  = c(Q_mid, Q_half, Q_2x),
    rationale = c(
      "Halfway from neutral to fixation; balances drift and selection regimes",
      "Q crosses 0.5 (preferred codon now wins more often than not)",
      "Q reaches twice the neutral expectation; departure clearly above mutation"
    ),
    stringsAsFactors = FALSE
  )
  cands$S_Wright <- vapply(cands$Q_target,
                           wright_invert_Q, numeric(1), U = U, V = V)
  cands
}


# ---------------------------------------------------------------------------
# S_Wright against expression (requested by J. Kelly, 2026-11-17)
# ---------------------------------------------------------------------------

S_wright_by_expression <- function(gene_tab, s_col = "S_Wright_signed",
                                   expression_var = "Mean_Log10_Exp", bin_width = 0.2,
                                   barrier = 1, min_genes = 40L, n_boot = 2000L, seed = 1L) {
  #' Per expression category: mean S_Wright with a gene-bootstrap interval, and
  #' the share of genes above the drift barrier with a Wilson interval.
  #' S is a monotone transform of 4-fold C content, so it inherits the two-regime
  #' shape of Q: it falls across the drift-dominated bulk and rises only in the
  #' most highly expressed genes. It is not linear in expression.
  set.seed(seed)
  g <- data.table::as.data.table(gene_tab)[, .(S = get(s_col), Exp = get(expression_var))]
  g <- g[is.finite(S) & is.finite(Exp)]
  g[, Exp_cat := round(round(Exp / bin_width) * bin_width, 1)]
  out <- g[, {
    bs <- replicate(n_boot, mean(S[sample.int(.N, .N, TRUE)]))
    k <- sum(S > barrier); n <- .N; p <- k / n; z <- 1.96
    centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    .(n_genes = n, mean_S = mean(S), mean_lo = stats::quantile(bs, 0.025),
      mean_hi = stats::quantile(bs, 0.975), median_S = stats::median(S),
      above = p, above_lo = centre - half, above_hi = centre + half)
  }, by = Exp_cat][n_genes >= min_genes][order(Exp_cat)]
  attr(out, "rho") <- stats::cor(g$S, g$Exp, method = "spearman")
  attr(out, "share_above") <- mean(g$S > barrier)
  attr(out, "genes") <- g
  out[]
}

plot_S_wright_by_expression <- function(tab, barrier = 1, title = NULL) {
  #' A: S_Wright of every gene against expression (grey), with the category means
  #' and gene-bootstrap 95% intervals (blue); dashed line = drift barrier.
  #' B: share of genes above the barrier per category, Wilson 95% intervals;
  #' dashed line = genome-wide share.
  suppressPackageStartupMessages({ require(ggplot2); require(patchwork) })
  g <- attr(tab, "genes")
  brk <- seq(0, ceiling(max(g$Exp) / 0.4) * 0.4, 0.4)
  pA <- ggplot() +
    geom_point(data = g, aes(Exp, S), colour = "grey55", alpha = 0.08, size = 0.4) +
    geom_hline(yintercept = barrier, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey55", linewidth = 0.4) +
    geom_errorbar(data = tab, aes(x = Exp_cat, ymin = mean_lo, ymax = mean_hi),
                  colour = "#3B7DD8", width = 0.05, linewidth = 0.6) +
    geom_line(data = tab, aes(Exp_cat, mean_S), colour = "#3B7DD8", linewidth = 0.7) +
    geom_point(data = tab, aes(Exp_cat, mean_S), colour = "#3B7DD8", size = 2) +
    scale_x_continuous(breaks = brk, labels = scales::number_format(accuracy = 0.1)) +
    coord_cartesian(ylim = c(-1.5, 3)) +
    labs(x = expression("Mean expression (log"[10] * " FPKM)"),
         y = expression(S[Wright]), title = title) +
    theme_custom()
  pB <- ggplot(tab, aes(Exp_cat, 100 * above)) +
    geom_hline(yintercept = 100 * attr(tab, "share_above"), linetype = "dashed",
               colour = "grey30", linewidth = 0.4) +
    geom_errorbar(aes(ymin = 100 * above_lo, ymax = 100 * above_hi),
                  colour = "#3B7DD8", width = 0.05, linewidth = 0.6) +
    geom_line(colour = "#3B7DD8", linewidth = 0.7) + geom_point(colour = "#3B7DD8", size = 2) +
    scale_x_continuous(breaks = brk, labels = scales::number_format(accuracy = 0.1)) +
    labs(x = expression("Expression level category (log"[10] * ")"),
         y = expression("Genes with " * S[Wright] > 1 * " (%)")) +
    theme_custom()
  (pA + labs(tag = "A")) / (pB + labs(tag = "B"))
}

# ---------------------------------------------------------------------------
# Gene-specific mutation bias: S_local (2026-11-27)
# ---------------------------------------------------------------------------

local_mutation_bias <- function(intron_two, genes, U, V, min_sites = 200L) {
  #' Each gene's neutral C content from its own introns, shrunk toward the
  #' genome-wide value by empirical Bayes, as the gene's own mutation bias.
  #'
  #' S_Wright uses one U, V for every gene, so a gene's estimate carries the
  #' difference between its own mutation bias and the genome's (in the weak-
  #' mutation limit exactly ln(V_g/U_g) - ln(V/U); formal/wright_checks,
  #' theorem shat_global_error). Here U + V stays the genome-wide value (the
  #' mutation RATE barely moves S) and the split comes from the gene:
  #'   V_g = (U + V) Q0_g,  U_g = (U + V) (1 - Q0_g).
  #' Q0_g = (n_g q_g + k Q0) / (n_g + k), with q_g the intronic C content over
  #' n_g sites, Q0 = V / (U + V), and k = Q0 (1 - Q0) / tau^2, where tau^2 is the
  #' between-gene variance of intronic C content left after subtracting the
  #' binomial sampling variance (method of moments over genes with >= min_sites
  #' sites). Genes with fewer sites, or none, get Q0 and so S_local = S_Wright.
  #' Caveat for interpretation: intronic composition carries whatever acts on
  #' introns too (GC-biased gene conversion, splice-signal constraint), so the S
  #' inverted at Q0_g measures the force on 4-fold sites beyond what the introns
  #' of the same gene carry.
  #' @param intron_two data/intron_2_allele.csv as a table (Gene, n_sites, q_pref_C).
  #' @param genes gene ids as in intron_two ("01G000100").
  #' @return data.table(Gene, n_intron, q_intron, Q0_local, U_local, V_local);
  #'   attributes "k" (prior weight in sites), "tau" and "Q0".
  it <- data.table::as.data.table(intron_two)[, .(Gene, n = n_sites, q = q_pref_C)]
  Q0 <- V / (U + V)
  use <- it[n >= min_sites & is.finite(q)]
  v_obs  <- stats::var(use$q)
  v_samp <- mean(use$q * (1 - use$q) / use$n)
  tau2 <- max(v_obs - v_samp, 0)
  k <- if (tau2 > 0) Q0 * (1 - Q0) / tau2 else Inf
  out <- merge(data.table::data.table(Gene = genes), it, by = "Gene", all.x = TRUE)
  out[, ok := !is.na(n) & n >= min_sites & is.finite(q)]
  out[, Q0_local := data.table::fifelse(ok, if (is.finite(k)) (n * q + k * Q0) / (n + k) else Q0, Q0)]
  out[, `:=`(n_intron = data.table::fifelse(ok, as.numeric(n), 0), q_intron = data.table::fifelse(ok, q, NA_real_),
             U_local = (U + V) * (1 - Q0_local), V_local = (U + V) * Q0_local)]
  out <- out[, .(Gene, n_intron, q_intron, Q0_local, U_local, V_local)]
  data.table::setattr(out, "k", k); data.table::setattr(out, "tau", sqrt(tau2)); data.table::setattr(out, "Q0", Q0)
  out[]
}
