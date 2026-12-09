##' Does the joint SFS model (src/sfs_joint_model.R) recover b, c and eps?
##'
##' Counts are drawn (Poisson) from the model itself with a strongly non-flat
##' demographic distortion r_i (an excess of rare variants, as after expansion),
##' unequal mutation inputs per class, and 1% misorientation. Checks:
##' (1) b and c recovered within 0.1 under the additive model;
##' (2) b = c = 0 recovered when there is no selection (the intronic case);
##' (3) the free-pairs model returns gWC ~ gWG + gGC (fitness additivity);
##' (4) projection: sites sampled at n = 150 and projected to m = 100 give the
##'     same estimates as sites drawn at m directly.
##' Run from the repository root: Rscript tests/test_sfs_joint_model.R
##' ____________________________________________________________________________

suppressMessages(library(data.table))
source("src/sfs_joint_model.R")
set.seed(11)
m <- 100L
ker <- sfs_kernel(m)
i <- seq_len(m - 1L)
r_true <- 1 + 2 * exp(-i / 8)                       # demographic excess of rare variants
theta <- c(WC = 3e4, CW = 6e4, WG = 3.2e4, GW = 6.5e4, GC = 1.5e4, CG = 1.4e4, AT = 1.2e4, TA = 1.3e4)

simulate_counts <- function(b, c, eps, scale = 1) {
  g <- .gammas(c(b, c), "additive")[names(theta)]
  Tm <- t(vapply(names(theta), function(k) theta[[k]] * scale * r_true * sfs_F(g[[k]], ker) / r_true[1],
                 numeric(m - 1L)))
  rv <- match(.sfs_rev[rownames(Tm)], rownames(Tm))
  E <- (1 - eps) * Tm + eps * Tm[rv, (m - 1L):1]
  matrix(rpois(length(E), E), nrow(E), dimnames = list(rownames(Tm), NULL))
}

N1 <- simulate_counts(0.8, 0.3, 0.01)
f1 <- sfs_fit(N1, ker, "additive")
cat(sprintf("(1) true b = 0.80, c = 0.30, eps = 0.010; fitted b = %.3f, c = %.3f, eps = %.4f\n",
            f1$par["b"], f1$par["c"], f1$eps))
ok1 <- abs(f1$par["b"] - 0.8) < 0.1 && abs(f1$par["c"] - 0.3) < 0.1 && abs(f1$eps - 0.01) < 0.005

N0 <- simulate_counts(0, 0, 0.01)
f0 <- sfs_fit(N0, ker, "additive")
cat(sprintf("(2) true b = c = 0; fitted b = %.3f, c = %.3f\n", f0$par["b"], f0$par["c"]))
ok2 <- all(abs(f0$par) < 0.1)

fp <- sfs_fit(N1, ker, "pairs")
cat(sprintf("(3) free pairs: gWC = %.3f, gWG = %.3f, gGC = %.3f (gWG + gGC = %.3f); LRT additive vs pairs = %.2f\n",
            fp$par[1], fp$par[2], fp$par[3], fp$par[2] + fp$par[3], 2 * (fp$ll - f1$ll)))
ok3 <- abs(fp$par[1] - (fp$par[2] + fp$par[3])) < 0.15 && 2 * (fp$ll - f1$ll) < 6.63

# (4) per-site simulation at n = 150 from the expected spectrum, projected to m = 100
n_big <- 150L
ker150 <- sfs_kernel(n_big)
sim_sites <- function(b, c, eps, n_sites = 4e5) {
  g <- .gammas(c(b, c), "additive")[names(theta)]
  p <- unlist(lapply(names(theta), function(k) theta[[k]] * sfs_F(g[[k]], ker150)))
  cls <- rep(names(theta), each = n_big - 1L); kk <- rep(seq_len(n_big - 1L), length(theta))
  draw <- sample.int(length(p), n_sites, replace = TRUE, prob = p)
  d <- data.table(class = cls[draw], k = kk[draw], n = n_big, count = 1L, grp = "all")
  flip <- runif(n_sites) < eps
  d[flip, `:=`(class = .sfs_rev[class], k = n - k)]
  d
}
d4 <- sim_sites(0.8, 0.3, 0.01)
N4 <- sfs_project(d4, m = m)[["all"]]
f4 <- sfs_fit(N4, ker, "additive")
cat(sprintf("(4) n = 150 projected to 100: fitted b = %.3f, c = %.3f, eps = %.4f\n", f4$par["b"], f4$par["c"], f4$eps))
ok4 <- abs(f4$par["b"] - 0.8) < 0.1 && abs(f4$par["c"] - 0.3) < 0.1

# (5) per-gene spectra summed over a group equal the group's direct projection, and the
# fit table's bootstrap draw weights genes as multiplicities
d4[, Gene := sprintf("g%03d", sample.int(300, .N, replace = TRUE))]
gs <- sfs_gene_spectra(d4, m = m)
w <- setNames(rep(1, 150), sprintf("g%03d", 1:150))
direct <- sfs_project(d4[Gene %chin% names(w)], m = m)[["all"]]
via <- sfs_group_counts(gs, w)
ok5 <- max(abs(direct[rownames(via), ] - via)) < 1e-8
draw <- setNames(rep(2, 300), sprintf("g%03d", 1:300))
ok5 <- ok5 && max(abs(sfs_group_counts(gs, draw) - 2 * sfs_group_counts(gs, setNames(rep(1, 300), names(draw))))) < 1e-8
cat(sprintf("(5) per-gene spectra sum to the group projection: %s\n", ok5))

# (6) bootstrap replicates carry their own index (a data.table scoping bug once wrote the
# fitted b into rep), and differences between site classes can be paired by it
bt <- sfs_bootstrap(list(A = gs, B = gs), list(pooled = data.table(Gene = gs$genes, group = "all")),
                    ker, universe = gs$genes, B = 2L, cores = 1L, seed = 5L)
ok6 <- setequal(unique(bt$rep), 1:2) && nrow(sfs_summarise(sfs_fit_table(list(A = gs, B = gs),
         list(pooled = data.table(Gene = gs$genes, group = "all")), ker), bt, ref = "A")) == 2
cat(sprintf("(6) bootstrap replicate index and paired summary: %s\n", ok6))

if (!(ok1 && ok2 && ok3 && ok4 && ok5 && ok6)) stop("joint SFS model test FAILED")
cat("joint SFS model test passed\n")
