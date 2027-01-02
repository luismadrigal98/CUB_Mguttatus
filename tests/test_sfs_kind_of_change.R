##' Does the joint SFS model by kind of change (src/sfs_kind_of_change.R) tag changes
##' correctly and recover a separate force for each kind?
##'
##' (1) the CpG tag of every change in every context, against the dinucleotides
##'     themselves (does the site hold a CpG with each allele?), and strand symmetry;
##' (2) genomic_neighbors() on a small genome, both strands and at the ends;
##' (3) counts drawn from the model with eight different forces, a non-flat demographic
##'     distortion and 1% misorientation: every force within 0.1;
##' (4) no force: every estimate within 0.1 of 0;
##' (5) with one force for all strong-over-weak changes the general fit has the same
##'     likelihood and estimates as sfs_fit();
##' (6) bootstrap: the same replicates on 1 and 2 cores; contrasts and paired differences
##'     equal what they are defined to be.
##' Run from the repository root: Rscript tests/test_sfs_kind_of_change.R
##' ____________________________________________________________________________

suppressMessages(library(data.table))
source("src/sfs_joint_model.R"); source("src/sfs_kind_of_change.R")
ok <- TRUE
check <- function(cond, msg) { cat(if (isTRUE(cond)) "ok    " else "FAIL  ", msg, "\n", sep = ""); ok <<- ok && isTRUE(cond) }
b4 <- c("A", "C", "G", "T"); comp <- c(A = "T", C = "G", G = "C", T = "A")

## (1) tags
g <- as.data.table(expand.grid(anc = b4, der = b4, prev = b4, nxt = b4, stringsAsFactors = FALSE))[anc != der]
g[, cls := sfs_kind_class(anc, der, prev, nxt)]
has <- function(x) grepl("CG", paste0(g$prev, x, g$nxt), fixed = TRUE)   # CpG in the 3-base window
g[, `:=`(cpg_a = has(anc), cpg_d = has(der))]
g[, tag := sub(".*[|]", "", cls)]
ws <- g[, (anc %in% c("A", "T")) != (der %in% c("A", "T"))]
check(all(g[ws, (tag == "CpG") == (cpg_a != cpg_d)]), "A/T against G/C: tagged CpG exactly when one allele holds a CpG and the other does not")
cg <- g[anc %in% c("C", "G") & der %in% c("C", "G")]
cg[, `:=`(c_holds = fifelse(anc == "C", cpg_a, cpg_d), g_holds = fifelse(anc == "G", cpg_a, cpg_d))]
check(all(cg[, tag == fcase(c_holds & g_holds, "both", c_holds, "C", g_holds, "G", default = "neither")]), "C<->G: tag names the allele that holds the CpG")
des <- sfs_kind_design(sfs_kind_classes())
g[, `:=`(rc = sfs_kind_class(comp[anc], comp[der], comp[nxt], comp[prev]))]
swap <- c(CG_C = "CG_G", CG_G = "CG_C")
sym <- vapply(seq_len(nrow(g)), function(i) {
  x <- des$A[g$cls[i], ]; y <- des$A[g$rc[i], ]
  if (!any(x != 0)) return(!any(y != 0))
  k <- names(x)[x != 0]; k2 <- names(y)[y != 0]
  if (k %in% c("CG_both", "CG_neither")) k == k2 && x[k] == -y[k2]      # C over G is G over C on the other strand
  else k2 == (if (k %in% names(swap)) swap[[k]] else k) && x[k] == y[k2]
}, logical(1))
check(all(sym), "the same change read on the other strand has the same kind and direction")
check(is.na(sfs_kind_class("C", "T", "A", NA_character_)) && sfs_kind_class("C", "T", NA_character_, "G") == "C>T|CpG",
      "an unknown neighbor matters only when the change depends on it")
check(all(is.na(sfs_kind_class(c("C", "G", "C", "G"), c("G", "C", "G", "C"), c("C", "A", NA, NA), c(NA, NA, "G", "T")))),
      "C<->G changes need both neighbors")

## (2) neighbors: chr1 = ACGTNc (soft-masked last base)
nb <- genomic_neighbors(c("chr1", "chr1", "chr1", "chr1", "chr2"), c(1L, 2L, 2L, 6L, 1L), c("+", "+", "-", "+", "+"),
                        c("chr1 a description" = "ACGTNc"))
check(identical(nb$ref, c("A", "C", "G", "C", NA)) && identical(nb$prev, c(NA, "A", "C", NA, NA)) &&
      identical(nb$nxt, c("C", "G", "T", NA, NA)), "genomic neighbors on both strands, at the ends, next to N, on a missing chromosome")

## (3) and (4) recovery
set.seed(5)
m <- 100L; ker <- sfs_kernel(m); i <- seq_len(m - 1L); r_true <- 1 + 2 * exp(-i / 8)
cls <- rownames(des$A)
theta <- setNames(runif(length(cls), 1.2e4, 5e4), cls)
draw_counts <- function(g_par, eps, A = des$A, rv = des$rev, th = theta) {
  gam <- as.vector(A %*% g_par)
  Tm <- t(vapply(seq_along(gam), function(j) th[[j]] * r_true * sfs_F(gam[j], ker) / r_true[1], numeric(m - 1L)))
  E <- (1 - eps) * Tm + eps * Tm[rv, (m - 1L):1]
  matrix(rpois(length(E), E), nrow(E), dimnames = list(rownames(A), NULL))
}
truth <- c(ts_CpG = 1.1, ts_other = 0.45, tv_CpG = 0.6, tv_other = -0.15, CG_C = 0.5, CG_G = 0.3, CG_both = 0, CG_neither = 0.1)
f <- sfs_fit_design(draw_counts(truth, 0.01), ker, des$A, des$rev)
print(round(rbind(truth = truth, fitted = f$par[names(truth)]), 3))
check(max(abs(f$par[names(truth)] - truth)) < 0.1 && abs(f$eps - 0.01) < 0.005, sprintf("eight forces recovered within 0.1; misorientation 0.010 fitted as %.4f", f$eps))
f0 <- sfs_fit_design(draw_counts(0 * truth, 0.01), ker, des$A, des$rev)
check(max(abs(f0$par)) < 0.1, sprintf("no force: largest estimate %.3f", max(abs(f0$par))))

## (5) the additive model as a special case
A8 <- .gamma_map("additive"); colnames(A8) <- c("b", "c")
N8 <- draw_counts(c(0.7, 0.2), 0.01, A8, match(.sfs_rev[.sfs_classes], .sfs_classes), setNames(runif(8, 2e4, 6e4), .sfs_classes))
a <- sfs_fit(N8, ker, "additive"); b <- sfs_fit_design(N8, ker, A8, match(.sfs_rev[.sfs_classes], .sfs_classes))
check(max(abs(a$par - b$par)) < 2e-3 && abs(a$ll - b$ll) < 0.01, sprintf("additive design = sfs_fit(): b %.4f / %.4f, log-likelihoods differ by %.1e", a$par[1], b$par[1], abs(a$ll - b$ll)))

## (6) tables, bootstrap, summary
genes <- sprintf("g%03d", 1:60)
mk <- function(par) {
  E <- draw_counts(par, 0)
  s <- as.data.table(which(E > 0, arr.ind = TRUE)); setnames(s, c("c", "k"))
  s[, count := E[cbind(c, k)]][, class := rownames(E)[c]]
  s <- s[rep(seq_len(.N), pmin(count, 5L))][, .(Gene = sample(genes, .N, TRUE), class, n = 100L, k = as.integer(k), count = 1)]
  # flanking bases that give back the class, so the spectra are built from sites as in stage 19
  key <- g[, .(anc = anc[1], der = der[1], prev = prev[1], nxt = nxt[1]), by = cls]
  s <- merge(s, key, by.x = "class", by.y = "cls")
  list(gs = sfs_kind_spectra(s, m), full = sfs_gene_spectra(s, m, classes = sfs_kind_classes()))
}
gs <- list("4-fold sites" = mk(truth), "Introns" = mk(0 * truth))
full <- gs[["4-fold sites"]]$full; gs <- lapply(gs, `[[`, "gs")
grp <- list(pooled = data.table(Gene = genes, group = "all genes"), half = data.table(Gene = genes, group = rep(c("a", "b"), 30)))
wa <- setNames(rep(c(2, 0, 1), length.out = 60), genes); wb <- setNames(rep(1, 60), genes)
two <- sfs_kind_counts(gs[["4-fold sites"]], cbind(a = wa, b = wb))
check(isTRUE(all.equal(two$a, sfs_group_counts(full, wa))) && isTRUE(all.equal(two$b, sfs_group_counts(full, wb))),
      "spectra of several weighted gene groups = one at a time from the full matrices")
pt <- sfs_kind_table(gs, grp, ker, min_snps = 100, min_kind_snps = 50)
b1 <- sfs_kind_bootstrap(gs, grp, ker, genes, attr(pt, "starts"), B = 4L, cores = 1L, seed = 90L)
b2 <- sfs_kind_bootstrap(gs, grp, ker, genes, attr(pt, "starts"), B = 4L, cores = 2L, seed = 90L)
check(isTRUE(all.equal(b1, b2)) && identical(sort(unique(b1$rep_id)), 1:4), "bootstrap replicates do not depend on the number of cores")
cold <- sfs_kind_bootstrap(gs, grp, ker, genes, NULL, B = 2L, cores = 1L, seed = 90L)
check(max(abs(cold$gamma - b1[rep_id <= 2]$gamma), na.rm = TRUE) < 0.01, "warm and cold starts reach the same optimum")
w <- dcast(pt[grouping == "pooled"], site_class ~ kind, value.var = "gamma")
check(all(abs(w$CpG_effect_CG - (w$CG_C + w$CG_G) / 2) < 1e-12 & abs(w$CpG_effect_ts - (w$ts_CpG - w$ts_other)) < 1e-12), "contrasts")
s <- sfs_kind_summarize(pt, b1)
x <- s[grouping == "pooled" & kind == "ts_CpG"]
check(abs(x[site_class == "Introns", diff] - (x[site_class == "4-fold sites", gamma] - x[site_class == "Introns", gamma])) < 1e-12 &&
      nrow(s) == nrow(pt) && all(is.na(s[site_class == "4-fold sites", diff])), "paired difference = 4-fold minus the other class")
## (7) sites whose needed neighbor is N leave the spectra; nothing else changes
f7 <- tempfile(fileext = ".csv"); set.seed(7)
x7 <- g[sample(.N, 4000, TRUE), .(Kind = "S", Gene = sample(genes, 4000, TRUE), anc, der, n = 100L, k = sample(99L, 4000, TRUE), count = 1L, prev, `next` = nxt)]
x7n <- copy(x7); x7n[1:300, prev := "N"][201:600, `next` := "N"]
fwrite(x7, f7); full7 <- sfs_sites_context_file(f7); fwrite(x7n, f7); part7 <- sfs_sites_context_file(f7)
total <- function(z, by) sum(vapply(sfs_kind_spectra(z, m, by = by)$M, function(v) sum(v$M), numeric(1)))
for (by in c("cpg", "neighbor")) {
  lost <- part7[, is.na(sfs_kind_class(anc, der, prev, nxt, by = by))]
  same <- identical(part7[!lost, sfs_kind_class(anc, der, prev, nxt, by = by)], full7[!lost, sfs_kind_class(anc, der, prev, nxt, by = by)])
  gap <- total(full7, by) - total(part7, by); want <- total(full7[lost], by)
  check(any(lost) && !any(lost[601:4000]) && same && abs(gap - want) < 1e-6, sprintf("N neighbors (%s): %d of 600 sites with an N are untaggable and dropped, the rest unchanged", by, sum(lost)))
}
n7 <- sfs_kind_table(list(a = sfs_kind_spectra(part7, m)), list(p = data.table(Gene = genes, group = "all")), ker, min_snps = 100, min_kind_snps = 10)
check(nrow(n7) == 12 && all(is.finite(n7$gamma)), "a table fitted from a file with N neighbors")
## (7) ancestors misread more often at transitions, no force anywhere
Af <- des$A; rv <- des$rev; lab <- sfs_misorientation_groups(rownames(Af)); e_true <- c(ts_CpG = 0.06, ts_other = 0.03, tv_CpG = 0.005, tv_other = 0.005, CG = 0.005, AT = 0.005)
T0 <- outer(theta[rownames(Af)], sfs_F(0, ker)[1:(m - 1)] * r_true); ep <- e_true[lab]
E0 <- (1 - ep) * T0 + ep[rv] * T0[rv, (m - 1):1]; set.seed(11); N0 <- matrix(rpois(length(E0), E0), nrow(E0), dimnames = dimnames(T0))
f1 <- sfs_fit_design(N0, ker, Af, rv); fk <- sfs_fit_design(N0, ker, Af, rv, eps_group = lab)
cat("misread transitions, no force: one rate ", sprintf("%.2f", f1$par[1:4]), "| one per kind", sprintf("%.2f", fk$par[1:4]), "\n")
check(max(abs(fk$par)) < 0.1 && max(abs(fk$eps[c("ts_CpG", "ts_other")] - c(0.06, 0.03))) < 0.01, "one misorientation rate per kind: no force, rates recovered")
check(fk$ll >= f1$ll - 1e-6 && abs(sfs_fit_design(N0, ker, Af, rv, eps = rep(0.01, nrow(Af)))$ll - sfs_fit_design(N0, ker, Af, rv, eps = 0.01)$ll) < 1e-3, "nested likelihoods; one fixed rate per class = one fixed rate")
## (8) C over G as its own force
d2 <- sfs_allele_design(rownames(Af)); g2 <- c(C_over_G = 0.3, ts = 0.5, tv = -0.1, CpG_ts = 0.6, CpG_tv = 0.5, CpG_CG = 0.4); gam <- as.vector(d2$A[, names(g2)] %*% g2)
T2 <- t(vapply(seq_along(gam), function(i) theta[rownames(Af)][i] * sfs_F(gam[i], ker)[1:(m - 1)] * r_true, numeric(m - 1))); dimnames(T2) <- dimnames(T0)
set.seed(12); N2 <- matrix(rpois(length(T2), T2), nrow(T2), dimnames = dimnames(T0)); f2 <- sfs_fit_design(N2, ker, d2$A, d2$rev)
check(max(abs(f2$par[names(g2)] - g2)) < 0.1, sprintf("allele design: six forces recovered, largest error %.3f", max(abs(f2$par[names(g2)] - g2))))

if (!ok) quit(status = 1L)
cat("SFS by kind of change test passed\n")
