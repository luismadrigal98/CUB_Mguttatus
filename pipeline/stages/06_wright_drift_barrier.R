## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## RESULTS 5 — Wright two-allele MSD framework, drift barrier, GO enrichment
##   Produces:
##     A) S_Wright distribution with drift threshold (S=1)
##                B) L_ROC density by drift / nearly neutral / selection group
##                C) S_eta density by group
##                (`Drift_barrier_overview.pdf`)
##     GO enrichment for genes with S>1
##                (`Go_enrichment_selection_S_Wright.csv`)
##     Top genes by S_Wright, supplementary table
##                (`Top_genes_strong_selection_S_Wright.csv`, top 50)
##     Full drift-barrier group as a data file
##                (`Selection_group_full_S_Wright.csv`)
##   The load-based GO and top-gene table are AnaCoDa-derived and live in
##   supplementary_anacoda.R.
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# 8.3.4) Wright's MSD framework ----
#
# Three metrics presented alongside each other:
#   L_ROC:         per-gene translational load (phi-scaled |Δη|); used for GO/BGS.
#   ROC_eff:         per-gene codon-usage efficacy (-mean η at 4-fold sites); no phi.
#   S_Wright:      per-gene selection coefficient from Wright Q inversion; population-genetic units.
#
# Drift barrier (S_BARRIER):
#   Defined as the median S_Wright of genes at/above the expression inflection
#   — the first expression level where the GAM lower CI of Q exceeds Q_neutral.
#   This anchors the threshold to the biological inflection.
#
# Branch A: empirical U, V from introns
# Branch B: empirical U, V from low-expression neutral pool.
# S_BARRIER derivation follows per-gene S_Wright computation below.

# Per-gene preferred-base frequency at 4-fold sites
# Wright is a per-site framework. For each 4-fold AA family, the preferred
# 3rd-position nucleotide is set by the preferred codon detected in Section 8.2
# (e.g. Ala -> GCC -> C, Val -> GTC -> C).  Q_pref_base is then the per-gene
# fraction of 4-fold sites carrying that per-AA preferred base, summed over
# the 8 four-fold families.
#
# Note this framework needs only the IDENTITY of the preferred base: S_Wright
# is inverted from each gene's observed Q at 4-fold sites, not from any ROC
# parameter.  That is why the drift barrier, the selection group and the GO
# enrichment survive the move off AnaCoDa unchanged.

fourfold_families_msd <- c("Ala", "Gly", "Pro", "Thr", "Val",
                           "Leu_4", "Ser_4", "Arg_4")
fourfold_codons_msd <- names(genetic_code_dna_long)[
  genetic_code_dna_long %in% fourfold_families_msd
]
# In preferred_codons_call, `Amino_Acid` holds the family label (e.g. "Ala",
# "Leu_4") from genetic_code_dna_long.
preferred_per_AA <- preferred_codons_call |>
  dplyr::filter(Amino_Acid %in% fourfold_families_msd) |>
  dplyr::transmute(AA = Amino_Acid,
                   Preferred_Codon = Preferred_Codons,
                   Preferred_Base  = substr(Preferred_Codons, 3, 3))

# Arg_4 used to be absent here: AnaCoDa's preferred Arg codon (AGG) belongs to
# Arg_2, so the 4-fold Arg family had no ROC call and CGC was substituted by
# hand as a "defensible default".  The expression-regime detector resolves
# Arg_4 directly and returns CGC (regime contrast +0.43, FDR 5e-04), so the
# hand-patch is no longer needed — the value is now estimated, not assumed.
# The check is kept as a guard rather than a fallback.

missing_fourfold_families <- setdiff(fourfold_families_msd, preferred_per_AA$AA)
if (length(missing_fourfold_families) > 0) {
  stop(sprintf(
    "Missing preferred-base mapping for 4-fold families: %s",
    paste(missing_fourfold_families, collapse = ", ")
  ))
}

cat("[Wright MSD] Per-AA preferred 3rd-position base:\n")
print(preferred_per_AA, row.names = FALSE)

# Map every 4-fold codon to its family and to whether its 3rd-position base
# matches the per-AA preferred base.
fourfold_codon_table <- data.frame(
  Codon = fourfold_codons_msd,
  AA    = unname(genetic_code_dna_long[fourfold_codons_msd]),
  Base3 = substr(fourfold_codons_msd, 3, 3),
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(preferred_per_AA |> dplyr::select(AA, Preferred_Base),
                   by = "AA") |>
  dplyr::mutate(is_preferred = Base3 == Preferred_Base)

if (anyNA(fourfold_codon_table$Preferred_Base)) {
  stop("Preferred-base mapping is incomplete for one or more fourfold codons.")
}

# Per-gene preferred-base count over 4-fold sites.
codon_4fold_counts <- as.data.frame(
  codon_usage[, c("Gene_name", fourfold_codons_msd), with = FALSE]
)
preferred_codon_set <- fourfold_codon_table$Codon[fourfold_codon_table$is_preferred]
N_4fold_sites    <- rowSums(codon_4fold_counts[, fourfold_codons_msd])
N_preferred_base <- rowSums(codon_4fold_counts[, preferred_codon_set, drop = FALSE])

gene_Q_4fold <- data.frame(
  Gene_name        = codon_4fold_counts$Gene_name,
  N_4fold_sites    = N_4fold_sites,
  N_preferred_base = N_preferred_base,
  Q_pref_base      = ifelse(N_4fold_sites > 0, N_preferred_base / N_4fold_sites, NA_real_)
)

# Merge codon-derived Q with integrated data for MSD analysis.
# 
# IMPORTANT: Two independent denominator sources:
#   1. N_4fold_sites:  Directly from codon counts (FASTA data)
#                      Transparent, authoritative for Q calculations.
#   2. Sites_4fold:    From polymorphism data (VCF) paired with Pi_sum_4fold
#                      Used ONLY for π calculations where available.
#
# These may differ due to:
#   - Different genomic regions (VCF may have missing data at some loci)
#   - Different site definitions (frame filters, quality thresholds)
#   - Different coverage (polymorphism data has inherent missingness)
#
# Strategy:
#   - Use N_4fold_sites (codon-derived) for Q and Q_bin calculations
#   - Use Sites_4fold (VCF-derived) with Pi_sum_4fold for π_bin
#   - For per-gene π (Pi_mean_4fold), use whichever denominator is available

n_pre_msd_join <- nrow(integrated_data)
n_gene_Q_4fold <- nrow(gene_Q_4fold)
msd_data <- integrated_data |>
  dplyr::select(Gene_name, Pi_mean_4fold, Mean_Log10_Exp,
                Max_Log10_Exp, Exp_breadth, CDS_length_nt, Sites_4fold,
                Pi_sum_4fold) |>
  dplyr::inner_join(gene_Q_4fold, by = "Gene_name") |>
  dplyr::filter(!is.na(Q_pref_base), !is.na(Pi_mean_4fold),
                !is.na(Mean_Log10_Exp), !is.na(Exp_breadth),
                N_4fold_sites >= 20)
cat(sprintf("msd_data: integrated_data %d x gene_Q_4fold %d -> %d genes after inner_join + NA/Site filters\n",
            n_pre_msd_join, n_gene_Q_4fold, nrow(msd_data)))
rm(n_pre_msd_join, n_gene_Q_4fold)

# Diagnostic: quantify discrepancies and document
n_4fold_match <- sum(msd_data$N_4fold_sites == msd_data$Sites_4fold, na.rm = TRUE)
n_4fold_total <- nrow(msd_data)
pct_match <- 100 * n_4fold_match / n_4fold_total

if (pct_match < 100) {
  cat(sprintf(
    "[Wright MSD] INFO: 4-fold site count discrepancy between codon and VCF data detected.\n"
  ))
  cat(sprintf(
    "  %d of %d genes (%.1f%%) have N_4fold_sites == Sites_4fold.\n",
    n_4fold_match, n_4fold_total, pct_match
  ))
  
  # Summarize differences
  msd_data$site_count_diff <- msd_data$N_4fold_sites - msd_data$Sites_4fold
  n_discrepant <- sum(msd_data$site_count_diff != 0, na.rm = TRUE)
  
  if (n_discrepant > 0) {
    disc_subset <- msd_data |>
      dplyr::filter(site_count_diff != 0)
    
    cat(sprintf(
      "  %d genes show differences (mean: %.1f sites, max: %.0f sites, median: %.0f sites).\n",
      n_discrepant,
      mean(abs(disc_subset$site_count_diff), na.rm = TRUE),
      max(abs(disc_subset$site_count_diff), na.rm = TRUE),
      median(abs(disc_subset$site_count_diff), na.rm = TRUE)
    ))
    cat(sprintf(
      "  Mean relative difference: %.1f%% of N_4fold_sites.\n\n",
      mean(abs(disc_subset$site_count_diff) / pmax(disc_subset$N_4fold_sites, 1) * 100, na.rm = TRUE)
    ))
  }
  
  cat(sprintf(
    "  RESOLUTION: Using N_4fold_sites (codon-derived) for Q and Q_bin.\n"
  ))
  cat(sprintf(
    "  Pi calculations use Sites_4fold (VCF-derived, paired with Pi_sum_4fold).\n\n"
  ))
}

cat(sprintf(
  "[Wright MSD] %d genes with usable 4-fold per-base Q and pi (>=20 4-fold sites).\n",
  nrow(msd_data)
))

# Generate neutral mutation parameters from intronic SFS ----
# Fits the two-allele Wright model to the intronic site-frequency spectrum to
# recover alpha (4N*u toward C/G) and beta (4N*v away from C/G) for each
# nucleotide system.  Output is written to results/ so Branch A can read it;
# if either SFS file is missing the write is skipped and Branch A falls back
# to whatever file already exists on disk (or NA if none).
#
# SFS GENERATION (when sfs_introns_{G,C}.csv are missing):
#   The intronic SFS files are produced from a population VCF + GFF3 by
#     miscellanea_code/filter_vcf_for_introns.py
#   wrapped for SLURM at
#     Bash_scripts/run_sfs_introns.sh <vcf.gz> <gff3> <out_dir>
#   Below, if both SFS CSVs are missing AND a local VCF is reachable (via
#   the SFS_INTRONS_VCF env var, e.g. `export SFS_INTRONS_VCF=...`), we
#   invoke the Python script directly so the rest of main.R can proceed
#   end-to-end on a fresh dataset. On the cluster, prefer the sbatch path.

sfs_G_file <- "./data/sfs_introns_G.csv"
sfs_C_file <- "./data/sfs_introns_C.csv"

if (!file.exists(sfs_G_file) || !file.exists(sfs_C_file)) {
  sfs_vcf_env <- Sys.getenv("SFS_INTRONS_VCF", unset = "")
  gff_path    <- "./data/Mguttatusvar_IM767_887_v2.1.gene.gff3"
  py_path     <- "./miscellanea_code/filter_vcf_for_introns.py"
  if (nzchar(sfs_vcf_env) && file.exists(sfs_vcf_env) &&
      file.exists(gff_path) && file.exists(py_path)) {
    cat(sprintf("[SFS gen] Building intronic SFS from %s ...\n", sfs_vcf_env))
    stream_cmd <- if (grepl("\\.gz$", sfs_vcf_env)) "zcat" else "cat"
    cmd <- sprintf("%s %s | python3 %s --stream --gff %s",
                   stream_cmd, shQuote(sfs_vcf_env),
                   shQuote(py_path), shQuote(gff_path))
    exit_code <- system(cmd)
    if (exit_code == 0) {
      # Python writes sfs_introns_{G,C}.csv to CWD; move them under ./data/.
      for (sfs_fname in c("sfs_introns_G.csv", "sfs_introns_C.csv")) {
        if (file.exists(sfs_fname)) {
          file.rename(sfs_fname, file.path("data", sfs_fname))
        }
      }
      cat("[SFS gen] sfs_introns_{G,C}.csv written to ./data/.\n")
    } else {
      cat(sprintf("[SFS gen] python3 invocation failed (exit %d).\n", exit_code))
    }
    rm(stream_cmd, cmd, exit_code)
  } else {
    cat("[SFS gen] SFS CSVs missing and no local VCF available.\n")
    cat("  To regenerate: sbatch Bash_scripts/run_sfs_introns.sh <vcf.gz> <gff3> data/\n")
    cat("  Or set env var SFS_INTRONS_VCF=/path/to/vcf.gz before sourcing main.R.\n")
  }
  rm(sfs_vcf_env, gff_path, py_path)
}

cub_require(file.exists(sfs_G_file) && file.exists(sfs_C_file),
            "data/sfs_introns_{G,C}.csv are required: they calibrate U and V (Branch A)")
if (file.exists(sfs_G_file) && file.exists(sfs_C_file)) {
  neutral_params_sfs <- load_and_estimate_neutral_params(sfs_G_file, sfs_C_file)

  neutral_params_df <- data.frame(
    Parameter = c("alpha_G", "beta_G", "alpha_C", "beta_C",
                  "pi_G_expected", "pi_C_expected"),
    Value = c(neutral_params_sfs$alpha_G, neutral_params_sfs$beta_G,
              neutral_params_sfs$alpha_C, neutral_params_sfs$beta_C,
              neutral_params_sfs$pi_G_expected, neutral_params_sfs$pi_C_expected),
    Description = c("4N*u for G (unpreferred->preferred)",
                    "4N*v for G (preferred->unpreferred)",
                    "4N*u for C (unpreferred->preferred)",
                    "4N*v for C (preferred->unpreferred)",
                    "Expected nucleotide diversity at G sites",
                    "Expected nucleotide diversity at C sites")
  )

  write.csv(neutral_params_df, "./results/neutral_mutation_parameters.csv",
            row.names = FALSE)
  cat("[SFS fit] neutral_mutation_parameters.csv written.\n")
  rm(neutral_params_sfs)
} else {
  cat("[SFS fit] One or both SFS files not found; skipping regeneration.\n")
  cat(sprintf("  G: %s\n  C: %s\n", sfs_G_file, sfs_C_file))
}
rm(sfs_G_file, sfs_C_file)

# Branch A: estimate U, V from SFS-derived intronic neutral mutation parameters ----
# U and V come from fitting Wright's two-allele model to the pooled intronic
# SFS (sfs_introns_C.csv, built from the ALL-SITES VCF). Its implied
# Q = V/(U+V) matches the observed intronic C content, and it is the calibration
# source. data/intron_2_allele.csv is used below only as an independent check of
# pi. Until November 2026 that file had been built from the variants-only VCF
# (*_ready*.vcf, invariant sites removed), so its "C frequency" (~0.32) was the
# composition of variable sites and its per-site values were not per site; the
# old validation rescaled it by a total intronic length taken from a different
# intron definition. Regenerated with Bash_scripts/run_intronic_twostate.sh on
# the all-sites VCF, it is per site over all intronic sites and is used as is.
#
# Convention in neutral_mutation_parameters.csv:
#   alpha_X = 4N*u for X  (unpreferred->preferred, i.e., rate TOWARD C/G)
#   beta_X  = 4N*v for X  (preferred->unpreferred, i.e., rate AWAY FROM C/G)
#
# These are the Beta-distribution shape parameters for the DIPLOID Wright
# stationary: f(x) ∝ x^(V-1) (1-x)^(U-1), with E[x] = V/(U+V) and
# E[2x(1-x)] = 2UV/((U+V)(U+V+1)). They must be passed to wright_pi/wright_Q
# DIRECTLY. An earlier version of this block divided by 2 (treating them as
# 2N-scaled), which left Q unchanged (V/(U+V) is scale-invariant) but halved
# pi_neutral_theory — producing a ~2x mismatch against observed intronic pi.
# Checked below against the observed intronic 2-allele pi (the earlier check,
# which rescaled the variants-only file, agreed within ~7%).

# The parameters fitted above, from memory. This used to read the CSV back from
# results/, so when the SFS inputs were missing it silently used whatever file
# an earlier run had left there.
neutral_params <- if (exists("neutral_params_df")) neutral_params_df else NULL
if (exists("neutral_params_df")) rm(neutral_params_df)

if (!is.null(neutral_params)) {
  get_np <- function(nm) {
    v <- neutral_params$Value[neutral_params$Parameter == nm]
    if (length(v)) v[1L] else NA_real_
  }

  alpha_C <- get_np("alpha_C"); beta_C <- get_np("beta_C")
  alpha_G <- get_np("alpha_G"); beta_G <- get_np("beta_G")

  V_intron <- alpha_C   # 4N*u toward preferred (C)
  U_intron <- beta_C    # 4N*v away from preferred (C)

  Q_implied_C <- V_intron / (U_intron + V_intron)
  Q_implied_G <- alpha_G / (alpha_G + beta_G)

  cat(sprintf("[Branch A] U_intron = %.6f, V_intron = %.6f, V/U = %.3f\n",
              U_intron, V_intron, V_intron / U_intron))
  cat(sprintf(
    "[Branch A] Implied Q_C = %.4f  (cross-check: observed intronic C content ~0.16)\n",
    Q_implied_C))
  cat(sprintf(
    "[Branch A - G approx check] Implied Q_G = %.4f  (C used for both systems)\n",
    Q_implied_G))

  # --- Validation: theoretical Q and pi at S=0 vs observed intronic values ----
  # Q is scale-invariant in (U, V); pi is not. The fix above (no /2) is verified
  # by comparing wright_pi(0, U, V) to the observed unconditional intronic
  # 2-allele pi (sum of polymorphic pi over total intron bp).
  intron_two_path <- "data/intron_2_allele.csv"
  two_a <- if (file.exists(intron_two_path)) data.table::fread(intron_two_path) else NULL
  if (!is.null(two_a) && check_intron_two_allele(two_a, Q_implied_C)) {
    # Per site over all intronic sites: the corrected file counts monomorphic
    # sites in n_sites, so no outside denominator is needed.
    q_C_obs  <- two_a[, sum(q_pref_C * n_sites) / sum(n_sites)]
    q_G_obs  <- two_a[, sum(q_pref_G * n_sites) / sum(n_sites)]
    pi_C_obs <- two_a[, sum(pi_2allele_C * n_sites) / sum(n_sites)]
    pi_G_obs <- two_a[, sum(pi_2allele_G * n_sites) / sum(n_sites)]
    pi_theory_C <- wright_pi(0, U = U_intron, V = V_intron)
    pi_theory_G <- wright_pi(0, U = beta_G,   V = alpha_G)

    cat("\n[Branch A - validation] expectation vs observation at S = 0 (",
        format(two_a[, sum(n_sites)], big.mark = ","), " intronic sites):\n", sep = "")
    cat(sprintf("  Q_C : theory = %.4f  | observed = %.4f\n", Q_implied_C, q_C_obs))
    cat(sprintf("  Q_G : theory = %.4f  | observed = %.4f\n", Q_implied_G, q_G_obs))
    cat(sprintf("  pi_C: theory = %.6f | observed = %.6f  (ratio %.2fx)\n",
                pi_theory_C, pi_C_obs, pi_C_obs / pi_theory_C))
    cat(sprintf("  pi_G: theory = %.6f | observed = %.6f  (ratio %.2fx)\n",
                pi_theory_G, pi_G_obs, pi_G_obs / pi_theory_G))
    rm(q_C_obs, q_G_obs, pi_C_obs, pi_G_obs, pi_theory_C, pi_theory_G)
  } else {
    cat("[Branch A - validation] skipped: needs data/intron_2_allele.csv from the all-sites VCF.\n")
  }
  rm(two_a, intron_two_path)

  rm(neutral_params, get_np, alpha_C, beta_C, alpha_G, beta_G,
     Q_implied_C, Q_implied_G)
} else {
  U_intron <- NA_real_; V_intron <- NA_real_
  cat("[Branch A] no intronic SFS fit; intron calibration skipped.\n")
}
cub_require(is.finite(U_intron) && is.finite(V_intron),
            "the intronic (Branch A) calibration of U and V is required; every S in the paper uses it")
# Branch B: estimate U, V from a low-expression near-neutral pool ----
# Use the bottom expression decile (rather than bottom L_ROC quartile) so
# the "neutral" sample is selected on a covariate independent of the L_ROC
# scale. Site-weight Q for noise reduction; weight pi by 4-fold site counts.

exp_q10 <- quantile(msd_data$Mean_Log10_Exp, 0.10, na.rm = TRUE)
neutral_pool <- msd_data |> dplyr::filter(Mean_Log10_Exp <= exp_q10)

Q_neutral_obs  <- with(neutral_pool,
                       sum(N_preferred_base) / sum(N_4fold_sites))
pi_neutral_obs <- with(neutral_pool,
                       sum(Pi_sum_4fold,   na.rm = TRUE) /
                       sum(Sites_4fold,    na.rm = TRUE))

cat(sprintf(
  "[Branch B] Near-neutral pool (Mean_Log10_Exp <= %.3f, n = %d): Q_obs = %.3f, pi_obs = %.4f\n",
  exp_q10, nrow(neutral_pool), Q_neutral_obs, pi_neutral_obs
))

UV_emp <- wright_solve_UV(Q_neutral_obs, pi_neutral_obs)
U_emp  <- UV_emp["U"]; V_emp <- UV_emp["V"]
cat(sprintf("[Branch B] Empirical U = %.4f, V = %.4f, V/U = %.3f\n",
            U_emp, V_emp, V_emp / U_emp))

S_grid_emp <- seq(0, 8, length.out = 200)
wright_emp <- data.frame(
  S       = S_grid_emp,
  Q       = wright_Q(S_grid_emp,  U = U_emp, V = V_emp),
  pi_site = wright_pi(S_grid_emp, U = U_emp, V = V_emp)
)

# Two-state π calibration (preferred vs unpreferred sites) ----
# Use the same neutral_pool (low-expression decile) but pull the
# two-state per-gene heterozygosity `pi_2allele` from the precomputed
# `data/Two_allele_pi.csv`.  Solve (U, V) from Q_neutral_obs and the
# site-weighted `pi_neutral_two` when feasible and keep as a fallback
# reference alongside the original empirical (U_emp, V_emp).
# File has 5 columns: Gene, n_pref_notpref, q_pref, p_notpref, pi_2allele.
# Properly select and rename — old 2-name colnames() assignment silently
# mapped column 2 (site counts) to pi_2allele, discarding q_pref entirely.
pi_data_operational <- tryCatch({
  d <- read.csv("data/pi_operational.csv")
  dplyr::mutate(d,
    Gene_name = paste0("MgIM767.", Gene)
  )
}, error = function(e) NULL)

if (!is.null(pi_data_operational))
  pi_data_operational <- pi_data_operational |>
    dplyr::filter(MeanLog10_exp != 0)

if (!is.null(pi_data_operational)) {
  # Drop any columns from neutral_pool that pi_data_operational is about to
  # contribute. Otherwise, on a rerun within the same R session, msd_data
  # already carries pi_2allele (joined in below at the "Join two-allele pi"
  # block) and the inner_join here would produce pi_2allele.x / pi_2allele.y,
  # breaking the bare `pi_2allele` reference in the filter.
  op_cols <- setdiff(names(pi_data_operational), "Gene_name")
  neutral_pool_pi <- neutral_pool |>
    dplyr::select(-tidyselect::any_of(op_cols)) |>
    dplyr::inner_join(pi_data_operational, by = "Gene_name") |>
    dplyr::filter(!is.na(pi_2allele), !is.na(q_pref))
  if (nrow(neutral_pool_pi) > 0) {
    # Q_neutral from two-allele preferred frequency, weighted by two-allele site count.
    Q_neutral_two  <- with(neutral_pool_pi,
                           weighted.mean(q_pref, n_pref_notpref, na.rm = TRUE))
    # pi from two-allele heterozygosity, weighted by two-allele site count.
    pi_neutral_two <- with(neutral_pool_pi,
                           weighted.mean(pi_2allele, n_pref_notpref, na.rm = TRUE))
  } else {
    Q_neutral_two  <- NA_real_
    pi_neutral_two <- NA_real_
  }
} else {
  Q_neutral_two  <- NA_real_
  pi_neutral_two <- NA_real_
}

# Diagnostic output for two-state calibration
if (is.null(pi_data_operational)) {
  cat("[Branch B - two-state] data/Two_allele_pi.csv not found or unreadable.\n")
} else {
  n_pi <- if (exists("neutral_pool_pi")) nrow(neutral_pool_pi) else 0
  cat(sprintf("[Branch B - two-state] matched genes in neutral pool: %d\n", n_pi))
  cat(sprintf("[Branch B - two-state] Q_neutral_two = %s, pi_neutral_two = %s\n",
              ifelse(is.na(Q_neutral_two),  "NA", format(Q_neutral_two,  digits = 6)),
              ifelse(is.na(pi_neutral_two), "NA", format(pi_neutral_two, digits = 6))))
}

# Validate and solve for (U, V) using the two-state Q and π.
if (is.finite(Q_neutral_two) && is.finite(pi_neutral_two) && pi_neutral_two > 0) {
  hardy_max_two <- 2 * Q_neutral_two * (1 - Q_neutral_two)
  cat(sprintf("[Branch B - two-state] Q_neutral_two = %.6f, Hardy_max = %.6f\n",
              Q_neutral_two, hardy_max_two))
  if (pi_neutral_two < hardy_max_two) {
    UV_emp_two <- wright_solve_UV(Q_neutral_two, pi_neutral_two)
    U_emp_two <- UV_emp_two["U"]; V_emp_two <- UV_emp_two["V"]
    cat(sprintf("[Branch B - two-state π] Empirical U2 = %.6f, V2 = %.6f\n", U_emp_two, V_emp_two))
    cat("[Branch B - two-state] two-state UV calibration SUCCESS; using U_emp_two/V_emp_two for π→S inversions.\n")
  } else {
    U_emp_two <- NA_real_; V_emp_two <- NA_real_
    warning("two-state pi_neutral is outside Hardy bound; skipping two-state UV solve")
    cat(sprintf("[Branch B - two-state] pi_neutral_two = %.6f >= Hardy_max = %.6f; skipping solve.\n",
                pi_neutral_two, hardy_max_two))
  }
} else {
  U_emp_two <- NA_real_; V_emp_two <- NA_real_
}
# S_BARRIER: median S_Wright of genes at/above the Q-vs-expression inflection.
#   Genes with S_Wright_signed >= S_BARRIER are in the "selection group".
# thr_sel: L_ROC of the 50th-highest gene (top-50 load group for GO/BGS).
#
# Per-gene S_Wright: inverted from each gene's Q at 4-fold sites via
#   wright_invert_Q(Q; U_emp, V_emp).  Sign-aware version kept as
#   S_Wright_signed; genes below neutral Q are flagged is_drift = TRUE.

# Theoretical neutral-pi reference ----
# S_BARRIER: fixed at the 4N_e*s = 1 threshold (selection dominates drift) ----
# The GAM-inflection derived value (~0.54) classified genes where drift is still
# the dominant force as being under selection. S = 1 is the canonical boundary
# where selection overcomes drift. The inflection-based derivation is archived.

S_BARRIER        <- 1
S_BARRIER_source <- "fixed_4Ns_gt_1"

pi_neutral_theory <- wright_pi(0,
  U = if (is.finite(U_intron)) U_intron else U_emp,
  V = if (is.finite(V_intron)) V_intron else V_emp
)
S_BARRIER_advisor <- 0.1   # JK's Mathematica reference; kept for comparison.

cat(sprintf(
  "\n[Wright MSD] pi_neutral_theory = %.5f, pi_neutral_obs = %.5f\n",
  pi_neutral_theory, pi_neutral_obs
))

# Per-gene S_Wright ----
# Compute the SIGNED inversion first (full-information diagnostic), then
# floor at zero for the operational column used downstream.
# Use two-state calibration if available, otherwise fall back to original calibration.

# This is the entry point of the U and V parameters. Several options are available
# to explore. For compatibility, we are going to adopt intron-based if present. 
# The second source in hierarchy are the parameters derived from the two-allele
# system. And finally, the approximated parameters based on the regular pi.

U_gene_calib <- if (is.finite(U_intron) && is.finite(V_intron)) U_intron else
                if (exists("U_emp_two") && is.finite(U_emp_two) && is.finite(V_emp_two)) U_emp_two else U_emp
V_gene_calib <- if (is.finite(U_intron) && is.finite(V_intron)) V_intron else
                if (exists("U_emp_two") && is.finite(U_emp_two) && is.finite(V_emp_two)) V_emp_two else V_emp
cat(sprintf("[UV calib] U_gene_calib = %.6f, V_gene_calib = %.6f  [source: %s]\n",
            U_gene_calib, V_gene_calib,
            if (is.finite(U_intron) && is.finite(V_intron)) "Branch A (intron)" else
            if (exists("U_emp_two") && is.finite(U_emp_two)) "Branch B (two-state)" else
            "Branch B (raw empirical)"))

msd_data$S_Wright_signed <- vapply(msd_data$Q_pref_base, function(q) {
  tryCatch(wright_invert_Q(q, U = U_gene_calib, V = V_gene_calib),
           error = function(e) NA_real_)
}, numeric(1))
msd_data$is_drift     <- !is.na(msd_data$S_Wright_signed) &
                          msd_data$S_Wright_signed < S_BARRIER
msd_data$S_Wright_raw <- pmax(msd_data$S_Wright_signed, 0)   # operational

cat(sprintf(
  "\n[Wright MSD] Per-gene S_Wright_signed: min = %.3f, q05 = %.3f, median = %.3f, q95 = %.3f, max = %.3f, NA = %d / %d\n",
  min(msd_data$S_Wright_signed, na.rm = TRUE),
  quantile(msd_data$S_Wright_signed, 0.05, na.rm = TRUE),
  median(msd_data$S_Wright_signed, na.rm = TRUE),
  quantile(msd_data$S_Wright_signed, 0.95, na.rm = TRUE),
  max(msd_data$S_Wright_signed, na.rm = TRUE),
  sum(is.na(msd_data$S_Wright_signed)), nrow(msd_data)
))
cat(sprintf(
  "[Wright MSD] %d / %d genes (%.1f%%) flagged is_drift (Q < Q_neutral; floored to S_Wright_raw = 0).\n",
  sum(msd_data$is_drift, na.rm = TRUE), nrow(msd_data),
  100 * mean(msd_data$is_drift, na.rm = TRUE)
))

# S_local: the same inversion at each gene's own mutation bias ----
# S_Wright reads every gene at the genome-wide U, V, so it carries the gene's
# departure from the genome-wide mutation bias (exactly, in the weak-mutation
# limit; formal/wright_checks, theorem shat_global_error). Rare variants show
# that bias rising with S (v/u 0.21 to 0.29), so binning on S_Wright partly
# sorts genes by mutation bias. S_local keeps U + V and takes the split from the
# gene's own introns, shrunk by empirical Bayes (src/wright_msd_framework.R,
# local_mutation_bias()). It is reported next to S_Wright and every S-binned
# selection test is repeated on it (stages 14-15, suffix _S_local).
local_bias <- local_mutation_bias(
  data.table::fread("data/intron_2_allele.csv"),
  genes = sub("^MgIM767\\.", "", msd_data$Gene_name), U = U_gene_calib, V = V_gene_calib)
local_bias[, Gene_name := paste0("MgIM767.", Gene)]
msd_data <- msd_data |>
  dplyr::select(-tidyselect::any_of(c("Q0_local", "n_intron_local", "S_local"))) |>
  dplyr::left_join(as.data.frame(local_bias)[, c("Gene_name", "Q0_local", "n_intron")], by = "Gene_name") |>
  dplyr::rename(n_intron_local = n_intron)
msd_data$S_local <- vapply(seq_len(nrow(msd_data)), function(i) {
  q0 <- msd_data$Q0_local[i]
  tryCatch(wright_invert_Q(msd_data$Q_pref_base[i], U = (U_gene_calib + V_gene_calib) * (1 - q0),
                           V = (U_gene_calib + V_gene_calib) * q0),
           error = function(e) NA_real_)
}, numeric(1))
local_summary <- data.frame(
  quantity = c("genes", "genes with intronic bias (>= 200 sites)", "prior weight k (sites)",
               "between-gene SD of intronic C (tau)", "Q0 genome (V / (U + V))",
               "Spearman S_Wright vs S_local", "genes S_Wright >= 1", "genes S_local >= 1",
               "median S_Wright", "median S_local",
               "Spearman S_Wright vs expression", "Spearman S_local vs expression"),
  value = c(nrow(msd_data), sum(msd_data$n_intron_local > 0, na.rm = TRUE), attr(local_bias, "k"),
            attr(local_bias, "tau"), attr(local_bias, "Q0"),
            stats::cor(msd_data$S_Wright_signed, msd_data$S_local, method = "spearman", use = "complete.obs"),
            sum(msd_data$S_Wright_signed >= 1, na.rm = TRUE), sum(msd_data$S_local >= 1, na.rm = TRUE),
            stats::median(msd_data$S_Wright_signed, na.rm = TRUE), stats::median(msd_data$S_local, na.rm = TRUE),
            stats::cor(msd_data$S_Wright_signed, msd_data$Mean_Log10_Exp, method = "spearman", use = "complete.obs"),
            stats::cor(msd_data$S_local, msd_data$Mean_Log10_Exp, method = "spearman", use = "complete.obs")))
write.csv(local_summary, "./results/S_local_summary.csv", row.names = FALSE)
print(local_summary)
for (i in seq_len(nrow(local_summary))) cub_report(paste("S_local:", local_summary$quantity[i]), local_summary$value[i])
p_local <- ggplot(msd_data[is.finite(msd_data$S_local) & msd_data$n_intron_local > 0, ],
                  aes(S_Wright_signed, S_local)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, colour = "grey30", linewidth = 0.5) +
  geom_point(alpha = 0.12, size = 0.5, colour = "#3B7DD8") +
  labs(x = expression(S[Wright] * " (genome-wide mutation bias)"),
       y = expression(S[local] * " (each gene's intronic mutation bias)")) +
  theme_custom() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
save_figure_panel(p_local, "FigS_S_local_vs_S_Wright", width = 5.5, height = 5)
rm(local_bias, local_summary, p_local)

# Join two-allele pi into msd_data ----
# pi_2allele (per-gene heterozygosity under the two-allele model) was read
# during the two-state UV calibration above (Branch B). Join here so it is
# available for downstream Wright comparisons alongside S_Wright_signed.
if (!is.null(pi_data_operational)) {
  # Defensive: drop any pre-existing pi_2allele on msd_data so reruns in the
  # same R session do not produce .x/.y suffixes from the left_join below.
  msd_data <- msd_data |>
    dplyr::select(-tidyselect::any_of("pi_2allele")) |>
    dplyr::left_join(pi_data_operational |> dplyr::select(Gene_name, pi_2allele),
                     by = "Gene_name")
}

# Binned S_Wright table ----
# 30 site-weighted ntile bins used for the pi-consistency validation and the
# diversity-hump figure (bin_sw). Use two-state calibration if available.
# The former ROC_eff-binned companion table (bin_roc) moved to
# supplementary_anacoda.R along with the rest of the AnaCoDa material; the
# pi-consistency check now runs on the S_Wright bins, which is the more apt
# test anyway — it validates Wright predictions against Wright-binned data.

U_bin_calib <- if (is.finite(U_intron) && is.finite(V_intron)) U_intron else
               if (exists("U_emp_two") && is.finite(U_emp_two) && is.finite(V_emp_two)) U_emp_two else U_emp
V_bin_calib <- if (is.finite(U_intron) && is.finite(V_intron)) V_intron else
               if (exists("U_emp_two") && is.finite(U_emp_two) && is.finite(V_emp_two)) V_emp_two else V_emp


# Also build S_Wright-binned table for the two-panel diversity hump
# Use the SIGNED S_Wright here so negative values (mutation-dominated
# genes) are preserved in the binning for the diversity-hump diagnostic.
bin_sw <- msd_data |>
  dplyr::filter(!is.na(S_Wright_signed), !is.na(Q_pref_base)) |>
  dplyr::arrange(S_Wright_signed) |>
  dplyr::mutate(Ssw_bin = ntile(S_Wright_signed, 30)) |>
  dplyr::group_by(Ssw_bin) |>
  dplyr::summarize(
    n_genes       = dplyr::n(),
    mean_S_Wright = mean(S_Wright_signed),
    sites_total   = sum(N_4fold_sites),
    Q_bin         = sum(N_preferred_base) / sum(N_4fold_sites),
    pi_bin        = sum(Pi_sum_4fold, na.rm = TRUE) /
                    sum(Sites_4fold,  na.rm = TRUE),
    pi_se = sd(sum(Pi_sum_4fold, na.rm = TRUE) /
               sum(Sites_4fold,  na.rm = TRUE)) / sqrt(n()),
    .groups = "drop"
  )
bin_sw$pi_se <- sqrt(bin_sw$pi_bin * (1 - bin_sw$pi_bin / 2) /
                     pmax(bin_sw$sites_total, 1))

# S_Wright inverted from each bin's pooled Q, for the pi-consistency check
# below. (mean_S_Wright above is the mean of per-gene values; S_Wright_bin is
# the bin-level inversion, which is what wright_pi() must be evaluated at.)
bin_sw$S_Wright_bin <- vapply(bin_sw$Q_bin, function(q) {
  tryCatch(wright_invert_Q(q, U = U_bin_calib, V = V_bin_calib),
           error = function(e) NA_real_)
}, numeric(1))

cat(sprintf(
  "    S_BARRIER = %.4f; genes with S_Wright_raw >= S_BARRIER: %d\n",
  S_BARRIER,
  sum(msd_data$S_Wright_raw >= S_BARRIER, na.rm = TRUE)
))

# Bin-level pi consistency: parameter-free Wright validation ----
# pi_pred_wright is wright_pi evaluated at S_Wright_bin (already inverted from
# Q_bin). chi^2 = sum((pi_bin - pi_pred_wright)^2 / pi_se^2). No fitted
# parameter, so df = number of bins. The selection-regime subset isolates the
# regime where the Wright model is identifiable.
bin_sw$pi_pred_wright <- wright_pi(bin_sw$S_Wright_bin,
                                   U = U_bin_calib, V = V_bin_calib)
bin_sw$pi_residual    <- bin_sw$pi_bin - bin_sw$pi_pred_wright

chi2_pi_terms <- (bin_sw$pi_residual)^2 /
                 pmax(bin_sw$pi_se, .Machine$double.eps)^2
chi2_pi_stat  <- sum(chi2_pi_terms, na.rm = TRUE)
chi2_pi_df    <- sum(!is.na(chi2_pi_terms))
chi2_pi_p     <- pchisq(chi2_pi_stat, df = chi2_pi_df, lower.tail = FALSE)
cat(sprintf(
  "[Validation] Bin-level pi consistency (S_Wright bins): chi^2 = %.2f / df = %d -> p = %.3g\n",
  chi2_pi_stat, chi2_pi_df, chi2_pi_p
))

sel_bins <- bin_sw |>
  dplyr::filter(!is.na(S_Wright_bin), S_Wright_bin >= S_BARRIER)
chi2_pi_sel_stat <- if (nrow(sel_bins) > 0) {
  sum((sel_bins$pi_residual)^2 /
      pmax(sel_bins$pi_se, .Machine$double.eps)^2, na.rm = TRUE)
} else NA_real_
chi2_pi_sel_df <- nrow(sel_bins)
chi2_pi_sel_p  <- if (chi2_pi_sel_df > 0 && is.finite(chi2_pi_sel_stat)) {
  pchisq(chi2_pi_sel_stat, df = chi2_pi_sel_df, lower.tail = FALSE)
} else NA_real_
cat(sprintf(
  "[Validation] Selection-regime subset (S_Wright_bin >= %.4f): chi^2 = %s / df = %d -> p = %s\n",
  S_BARRIER,
  if (is.finite(chi2_pi_sel_stat)) sprintf("%.2f", chi2_pi_sel_stat) else "NA",
  chi2_pi_sel_df,
  if (is.finite(chi2_pi_sel_p))    sprintf("%.3g", chi2_pi_sel_p)    else "NA"
))

# 8.3.5) Drift-barrier overview ----
#
# S_Wright_signed histogram, filled by selection / nearly-neutral / drift group.
# The vertical dashed line marks S_BARRIER.
#
# Logic: the barrier is derived from Q-inflection (expression level where
# selection becomes detectable). Genes at/above inflection are classified as
# "selection" if S_Wright_raw >= S_BARRIER.
#
# The former Panels B and C — L_ROC and S_ROC densities split by this same
# S_Wright classification — are the AnaCoDa cross-metric validation and now
# live in supplementary_anacoda.R, which reads the handoff object written at
# the end of this section and reproduces the full three-panel figure.
# `SW_group` is exported there so the classification is identical.

plot_barrier <- msd_data |>
  dplyr::filter(is.finite(S_Wright_signed)) |>
  dplyr::mutate(
    SW_group = dplyr::if_else(S_Wright_signed >= S_BARRIER, 
                              "Selection", 
                              ifelse(S_Wright_signed < S_BARRIER & S_Wright_signed >= 0,
                                     "Nearly neutral", "Drift"))
  )

n_sel_barrier <- sum(plot_barrier$SW_group == "Selection")
n_nearly_neutral <- sum(plot_barrier$SW_group == "Nearly neutral")
n_drift_barrier <- sum(plot_barrier$SW_group == "Drift")
# Formerly the figure's subtitle; the counts belong in the Fig 5A legend.
cat(sprintf("[Drift barrier] drift %d genes | nearly neutral %d | selection %d\n",
            n_drift_barrier, n_nearly_neutral, n_sel_barrier))
cub_report("U (intronic calibration, 4N u away from C)", U_gene_calib)
cub_report("V (intronic calibration, 4N v toward C)", V_gene_calib)
cub_report("genes with S_Wright", nrow(plot_barrier))
cub_report("genes S_Wright >= 1 (selection)", n_sel_barrier)
cub_report("genes 0 <= S_Wright < 1 (nearly neutral)", n_nearly_neutral)
cub_report("genes S_Wright < 0 (drift)", n_drift_barrier)
cub_report("median S_Wright", stats::median(plot_barrier$S_Wright_signed))

barrier_colors <- c("Selection" = "#E41A1C", "Nearly neutral" = "gray", 
                    "Drift" = "#377EB8")

# S_Wright histogram coloured by selection/drift group
p_sw_dist <- ggplot(plot_barrier, aes(x = S_Wright_signed, fill = SW_group)) +
  # Removed position="dodge" and color="white" to create a continuous histogram
  geom_histogram(
    binwidth = 0.05, 
    boundary = 0, 
    position = "stack"
  ) + 
  geom_vline(xintercept = S_BARRIER,
             linetype = "dashed", color = "black", linewidth = 0.8) +
  scale_fill_manual(values = barrier_colors, name = NULL) +
  scale_y_continuous(trans  = "log1p",
                     breaks = c(0, 10, 100, 1000, 10000),
                     labels = scales::comma_format(accuracy = 1),
                     expand = c(0, 0)) +
  labs(
    x        = expression(S[Wright] ~ "(per-gene, non-negative)"),
    y        = "Gene count (log1p)"
  ) +
  theme_custom() +
  theme(legend.position = "top")

# cairo_pdf is not always available on headless compute nodes, and this call
# sits BEFORE the handoff write below — a missing device would otherwise kill
# the run before supplementary_anacoda.R has anything to read. Fall back to the
# default pdf device, which changes the backend only, not the figure.
.dev_pdf <- if (capabilities("cairo")) cairo_pdf else pdf
ggsave("./results/Drift_barrier_distribution.pdf",
       p_sw_dist, width = 8, height = 5, device = .dev_pdf)

write.csv(wright_emp,
          "./results/Wright_curve_empirical.csv",        row.names = FALSE)
write.csv(
  msd_data |> dplyr::select(Gene_name, Q_pref_base,
                            S_Wright_signed, S_Wright_raw, is_drift,
                            pi_2allele,
                            Mean_Log10_Exp, Max_Log10_Exp, N_4fold_sites,
                            Q0_local, n_intron_local, S_local),
  "./results/Wright_per_gene_S_Wright.csv", row.names = FALSE
)

# SIZE MATCHING MATTERS HERE. The quantity this replaces, `thr_sel`, was the
# L_ROC of the 50th-highest gene -- an OUTLIER group of exactly 50 genes,
# appended as a final bin alongside expression-ranked bins of ~1000. The
# drift-barrier group (S_Wright >= 1) is a different object: roughly 4,000
# genes, the set the paper's GO claim rests on. Substituting one for the other
# would change Section 12's final bin ~80-fold.
#
# So Section 12 gets the size-matched AnaCoDa-free equivalent -- the top 50
# genes by S_Wright -- and the drift-barrier group is kept separately for GO.
n_outlier_genes <- 50L
selection_gene_set <- msd_data |>
  dplyr::filter(!is.na(S_Wright_signed)) |>
  dplyr::arrange(dplyr::desc(S_Wright_signed)) |>
  dplyr::slice_head(n = n_outlier_genes) |>
  dplyr::pull(Gene_name)

# Full drift-barrier group (S_Wright >= S_BARRIER); ~4,000 genes. Used by GO.
drift_barrier_gene_set <- msd_data |>
  dplyr::filter(!is.na(S_Wright_signed), S_Wright_signed >= S_BARRIER) |>
  dplyr::pull(Gene_name)

cat(sprintf("[Selection groups] outlier set = top %d by S_Wright | drift-barrier set (S_Wright >= %.2f) = %d genes\n",
            n_outlier_genes, S_BARRIER, length(drift_barrier_gene_set)))

# --- Handoff for supplementary_anacoda.R -------------------------------------
# The AnaCoDa cross-metric validation (S_ROC / L_ROC densities against this
# S_Wright classification, and their per-gene correlation) needs exactly the
# objects below.  Written here so the supplementary script never has to re-run
# any part of the CUB pipeline.
saveRDS(
  list(
    msd_data        = msd_data,
    plot_barrier    = plot_barrier,   # carries SW_group, the shared classification
    bin_sw          = bin_sw,
    S_BARRIER       = S_BARRIER,
    U_bin_calib     = U_bin_calib,
    V_bin_calib     = V_bin_calib,
    custom_bag      = integrated_data |> dplyr::pull(Gene_name),
    integrated_data = integrated_data,
    codon_usage     = codon_usage,
    exp_complete    = exp_complete,
    genetic_code    = genetic_code_dna_long,
    preferred       = preferred_detection$preferred,
    barrier_colors  = c("Selection" = "#E41A1C", "Nearly neutral" = "gray",
                        "Drift" = "#377EB8")
  ),
  "./results/cub_handoff_for_anacoda.rds"
)

rm(plot_barrier, n_sel_barrier, n_drift_barrier,
   barrier_colors, p_sw_dist)
write.csv(
  data.frame(
    criterion                    = "fixed_4Ns_gt_1",
    S_BARRIER                    = S_BARRIER,
    S_BARRIER_advisor            = S_BARRIER_advisor,
    U_empirical                  = U_emp,
    V_empirical                  = V_emp,
    Q_neutral_obs                = Q_neutral_obs,
    pi_neutral_obs               = pi_neutral_obs,
    pi_neutral_theory            = pi_neutral_theory,
    n_above_S_BARRIER            = sum(msd_data$S_Wright_signed >= S_BARRIER,
                                       na.rm = TRUE),
    n_drift_genes                = sum(msd_data$is_drift, na.rm = TRUE),
    frac_drift_genes             = mean(msd_data$is_drift, na.rm = TRUE),
    chi2_pi_stat                 = chi2_pi_stat,
    chi2_pi_df                   = chi2_pi_df,
    chi2_pi_p                    = chi2_pi_p,
    chi2_pi_sel_stat             = if (is.finite(chi2_pi_sel_stat)) chi2_pi_sel_stat else NA_real_,
    chi2_pi_sel_df               = chi2_pi_sel_df,
    chi2_pi_sel_p                = if (is.finite(chi2_pi_sel_p))    chi2_pi_sel_p    else NA_real_
  ),
  "./results/Wright_threshold_adopted.csv", row.names = FALSE
)

# Memory cleanup -- keep: U_emp, V_emp, Q_neutral_obs,
# pi_neutral_obs, pi_neutral_theory, S_BARRIER, S_BARRIER_advisor,
# msd_data, bin_sw, integrated_data.
rm(codon_4fold_counts, N_4fold_sites, N_preferred_base, gene_Q_4fold,
   preferred_codon_set, fourfold_codon_table, preferred_per_AA,
   S_grid_emp,
   neutral_pool, neutral_pool_pi, pi_data_operational,
   Q_neutral_two, pi_neutral_two,
   chi2_pi_terms, sel_bins)
gc()

