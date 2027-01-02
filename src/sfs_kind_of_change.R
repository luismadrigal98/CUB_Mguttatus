##' Joint site-frequency-spectrum model by kind of change (stage 19, 2026-12-24).
##'
##' The model of src/sfs_joint_model.R gives every strong-over-weak change the same
##' force b. At 4-fold sites that is not so: the force depends on whether the change
##' gains or loses a CpG and on whether it is a transition. Here each kind of change
##' has its own scaled selection coefficient (gamma = 4 Ne s for the derived allele,
##' the reverse change -gamma), fitted jointly with the same nuisance parameters: a
##' free mutation input per class, r_i shared by all classes, one misorientation rate.
##'
##' Every change is tagged by its own effect on CpG, from the two flanking bases
##' (transcript orientation; the definition does not depend on the strand):
##'   the C allele makes a CpG when the next base is G,
##'   the G allele makes a CpG when the previous base is C, A and T alleles never do.
##' Kinds (positive gamma favors the allele named):
##'   ts_CpG, ts_other   G or C over A or T, transitions that do / do not change a CpG
##'   tv_CpG, tv_other   the same for transversions
##'   CG_C               C over G where only C makes the CpG
##'   CG_G               G over C where only G makes the CpG
##'   CG_both, CG_neither  C over G where both or neither allele makes one (controls)
##'   A<->T changes are the reference (gamma 0).
##' What each force predicts: selection on G+C content or codon identity acts alike on
##' transitions, transversions, CpG and other changes; GC-biased gene conversion cannot
##' act on C<->G; a recent change in the C>T mutation rate can mimic a force at
##' transitions but not at transversions or C<->G. A force on CpG itself shows in all
##' three CpG rows and in no other. Not excluded by the pattern alone: a recent rise in
##' every kind of mutation at CpG would look like a preference for CpG.
##' ____________________________________________________________________________

.kind_levels <- c("ts_CpG", "ts_other", "tv_CpG", "tv_other", "CG_C", "CG_G", "CG_both", "CG_neither")
.kind_labels <- c(ts_CpG = "Transition, CpG", ts_other = "Transition, other",
                  tv_CpG = "Transversion, CpG", tv_other = "Transversion, other",
                  CG_C = "C over G, C makes CpG", CG_G = "G over C, G makes CpG",
                  CG_both = "C over G, both make CpG", CG_neither = "C over G, neither")
.kind_contrasts <- c(CpG_effect_ts = "CpG minus other, transitions",
                     CpG_effect_tv = "CpG minus other, transversions",
                     CpG_effect_CG = "CpG allele, C<->G changes",
                     ts_minus_tv_other = "Transition minus transversion, no CpG")

# ---- sites with their flanking bases ------------------------------------------

genomic_neighbors <- function(chrom, pos, strand, genome) {
  #' Bases at and around 1-based genomic positions, in transcript orientation.
  #' genome: named character vector or DNAStringSet (names up to the first space).
  #' Returns data.table(ref, prev, nxt); NA off the sequence or not A/C/G/T.
  up <- c("A", "C", "G", "T")
  code <- rep(NA_character_, 256)
  code[utf8ToInt("ACGTacgt") + 1L] <- c(up, up)
  comp <- c(A = "T", C = "G", G = "C", T = "A")
  nm <- sub("[[:space:]].*$", "", names(genome))
  out <- data.table::data.table(ref = rep(NA_character_, length(pos)), prev = NA_character_, nxt = NA_character_)
  for (ch in unique(chrom)) {
    k <- match(ch, nm)
    if (is.na(k)) next
    s <- charToRaw(as.character(genome[[k]]))
    i <- which(chrom == ch)
    at <- function(p) { p[p < 1L | p > length(s)] <- NA_integer_; code[as.integer(s[p]) + 1L] }
    p <- as.integer(pos[i])
    b <- at(p); l <- at(p - 1L); r <- at(p + 1L)
    minus <- strand[i] == "-"
    data.table::set(out, i, "ref",  ifelse(minus, comp[b], b))
    data.table::set(out, i, "prev", ifelse(minus, comp[r], l))
    data.table::set(out, i, "nxt",  ifelse(minus, comp[l], r))
  }
  out[]
}

sfs_kind_class <- function(anc, der, prev, nxt, by = c("cpg", "neighbor")) {
  #' Class label "X>Y|tag". by = "cpg": the tag is the change's effect on CpG (see
  #' the header). by = "neighbor": C<->T changes are tagged by the next base and
  #' G<->A changes by the previous one. NA when a needed flanking base is unknown.
  by <- match.arg(by)
  pr <- paste0(pmin(anc, der), pmax(anc, der))
  c_makes <- nxt == "G"; g_makes <- prev == "C"
  tag <- data.table::fcase(
    pr == "AT", "ref",
    pr == "CG" & (is.na(c_makes) | is.na(g_makes)), NA_character_,   # one side alone cannot tell "C" or "G" from "both"
    pr %chin% c("CT", "AC"), data.table::fifelse(c_makes, "CpG", "other"),
    pr %chin% c("AG", "GT"), data.table::fifelse(g_makes, "CpG", "other"),
    pr == "CG" & c_makes & g_makes, "both", pr == "CG" & c_makes, "C",
    pr == "CG" & g_makes, "G", pr == "CG" & !c_makes & !g_makes, "neither",
    default = NA_character_)
  if (by == "neighbor") {
    i <- which(pr == "CT"); tag[i] <- paste0("next", nxt[i]); tag[i][is.na(nxt[i])] <- NA
    i <- which(pr == "AG"); tag[i] <- paste0("prev", prev[i]); tag[i][is.na(prev[i])] <- NA
  }
  data.table::fifelse(is.na(tag), NA_character_, paste0(anc, ">", der, "|", tag))
}

sfs_kind_classes <- function(by = c("cpg", "neighbor")) {
  #' Every class label sfs_kind_class() can return.
  by <- match.arg(by); b <- c("A", "C", "G", "T")
  g <- expand.grid(anc = b, der = b, prev = b, nxt = b, stringsAsFactors = FALSE)
  g <- g[g$anc != g$der, ]
  sort(unique(sfs_kind_class(g$anc, g$der, g$prev, g$nxt, by)))
}

sfs_kind_design <- function(cls) {
  #' gamma = A %*% parameters for class labels cls, and the index of each class's reverse.
  a <- substr(cls, 1, 1); d <- substr(cls, 3, 3); tag <- sub("^[^|]*[|]", "", cls)
  strong <- function(x) x %in% c("C", "G")
  sg <- strong(d) - strong(a)                                   # +1 toward G/C, -1 toward A/T
  ts <- paste0(pmin(a, d), pmax(a, d)) %in% c("AG", "CT")
  cg <- strong(a) & strong(d)
  par <- ifelse(tag == "ref", NA, ifelse(cg, paste0("CG_", tag), paste0(ifelse(ts, "ts_", "tv_"), tag)))
  sgn <- ifelse(cg, ifelse(d == ifelse(tag == "G", "G", "C"), 1, -1), sg)
  u <- unique(par[!is.na(par)])
  u <- c(intersect(.kind_levels, u), sort(setdiff(u, .kind_levels)))
  A <- vapply(u, function(k) ifelse(!is.na(par) & par == k, sgn, 0), numeric(length(cls)))
  A <- matrix(A, nrow = length(cls), dimnames = list(cls, u))
  list(A = A, rev = match(paste0(d, ">", a, "|", tag), cls))
}

sfs_misorientation_groups <- function(cls) {
  #' One label per class for eps_group: the kind of change (as in .kind_levels, all C<->G
  #' changes together, A<->T apart), the same for a class and its reverse.
  a <- substr(cls, 1, 1); d <- substr(cls, 3, 3); tag <- sub("^[^|]*[|]", "", cls); s <- function(x) x %in% c("C", "G")
  ts <- paste0(pmin(a, d), pmax(a, d)) %in% c("AG", "CT")
  ifelse(tag == "ref", "AT", ifelse(s(a) & s(d), "CG", paste0(ifelse(ts, "ts_", "tv_"), tag)))
}

sfs_allele_design <- function(cls) {
  #' Another reading of the same classes: what favors an allele instead of a change.
  #'   C_over_G   C over G, whatever the change (gene conversion treats them alike);
  #'   ts, tv     G or C over A or T, transitions and transversions;
  #'   CpG_ts, CpG_tv, CpG_CG   the allele that makes a CpG, by kind of change.
  #' gamma(W>C) = ts or tv + C_over_G + CpG term; gamma(W>G) = ts or tv + CpG term.
  d0 <- sfs_kind_design(cls)
  a <- substr(cls, 1, 1); d <- substr(cls, 3, 3); tag <- sub("^[^|]*[|]", "", cls); s <- function(x) x %in% c("C", "G")
  ws <- s(d) - s(a); ts <- paste0(pmin(a, d), pmax(a, d)) %in% c("AG", "CT"); cg <- s(a) & s(d); toC <- (d == "C") - (a == "C")
  A <- cbind(C_over_G = toC, ts = ws * ts, tv = ws * (!ts & !cg), CpG_ts = ws * ts * (tag == "CpG"),
             CpG_tv = ws * (!ts & !cg) * (tag == "CpG"), CpG_CG = ifelse(cg & tag == "C", toC, ifelse(cg & tag == "G", -toC, 0)))
  rownames(A) <- cls
  list(A = A, rev = d0$rev)
}

sfs_sites_context_file <- function(path, by = "cpg") {
  #' Segregating sites (Kind S) of a polarized output made with --context-fasta.
  h <- names(data.table::fread(path, nrows = 0L))
  if (!all(c("prev", "next") %in% h))
    stop(path, " has no flanking bases: rerun run_intronic_twostate.sh with CONTEXT_FASTA", call. = FALSE)
  x <- data.table::fread(path, colClasses = list(character = c("Kind", "Gene", "anc", "der", "prev", "next")))[Kind == "S"]
  data.table::setnames(x, "next", "nxt")
  x[!nxt %chin% c("A", "C", "G", "T"), nxt := NA_character_]
  x[!prev %chin% c("A", "C", "G", "T"), prev := NA_character_]
  x[, .(Gene, anc, der, prev, nxt, n = as.integer(n), k = as.integer(k), count = as.numeric(count))]
}

sfs_sites_fourfold_context <- function(pop_sites, div_sites, genome) {
  #' Polarized segregating 4-fold sites with their genomic neighbors (not the next
  #' codon of the CDS, which lies across an intron at exon ends), so 4-fold sites and
  #' introns are tagged by one definition. Stops if the genome is not the assembly
  #' the sites were called on.
  pol <- polarise_fourfold(pop_sites, div_sites)[!is.na(der)]
  dv <- unique(data.table::as.data.table(div_sites)[, .(Gene, pos3 = Pos, Chrom, Strand)], by = c("Gene", "pos3"))
  pol <- merge(pol, dv, by = c("Gene", "pos3"))
  nb <- genomic_neighbors(pol$Chrom, pol$pos3, pol$Strand, genome)
  bad <- mean(is.na(nb$ref) | nb$ref != pol$ref3)
  if (bad > 0.001) stop(sprintf("genome and 4-fold reference bases disagree at %.2f%% of sites", 100 * bad), call. = FALSE)
  pol[, `:=`(prev = nb$prev, nxt = nb$nxt)]
  pol[, .(Gene, anc, der, prev, nxt, n, k = n - ac, count = 1, next_codon_base = next_base)]
}

# ---- fit ------------------------------------------------------------------------

sfs_fit_design <- function(N, ker, A, rev, eps = NULL, start = NULL, min_count = 1L, eps_group = NULL) {
  #' Maximum-likelihood fit with gamma_class = A %*% g for any set of classes.
  #' N: classes x (m-1) counts; rev: index of each class's reverse class. Same
  #' likelihood as sfs_fit() (which it reproduces for the additive design). start: a
  #' full parameter vector from an earlier fit with the same classes (warm start).
  #' Misorientation: one free rate by default; eps fixes it (one number, or one per class
  #' = the share of that class's sites read as the reverse class); eps_group (one label
  #' per class, the same for a class and its reverse) fits one free rate per label.
  if (anyNA(rev)) stop("every class needs its reverse class")
  keep <- rowSums(N) > 0 | rowSums(N)[rev] > 0
  idx <- which(keep); rv <- match(rev[idx], idx)
  fix_eps <- !is.null(eps)
  if (fix_eps && length(eps) > 1L) { stopifnot(length(eps) == nrow(N)); eps <- eps[idx] }
  eg <- if (is.null(eps_group)) rep(1L, length(idx)) else { stopifnot(length(eps_group) == nrow(N), !fix_eps)
    lab <- unique(eps_group[idx]); match(eps_group[idx], lab) }
  if (any(eg != eg[rv])) stop("eps_group must be the same for a class and its reverse")
  ne <- if (fix_eps) 0L else max(eg)
  N <- N[idx, , drop = FALSE]; A <- A[idx, , drop = FALSE]
  used <- colSums(abs(A)) > 0
  all_par <- colnames(A); A <- A[, used, drop = FALSE]
  m <- ker$m; K <- nrow(N); ng <- ncol(A); flip <- (m - 1L):1
  W <- matrix(as.numeric(rep(seq_len(m - 1L) >= min_count & seq_len(m - 1L) <= m - min_count, each = K)), K)
  n_par <- ng + K + m - 2L + ne; i_ep <- n_par - ne + seq_len(ne)
  if (is.null(start) || length(start) != n_par) {
    r0 <- pmax(colSums(N), 0.5) * seq_len(m - 1L); r0 <- r0 / r0[1]
    start <- c(rep(0.05, ng), log(pmax(rowSums(N), 0.5) / sum(r0 / seq_len(m - 1L))), log(r0[-1]),
               rep(stats::qlogis(0.005), ne))
  }
  x <- ker$x
  shape <- function(g, deriv) {                        # classes x (m-1): F_i(g) or dF_i/dg
    u <- unique(g)
    H <- vapply(u, function(z) {
      if (!deriv) { if (abs(z) < 1e-8) 1 - x else expm1(-z * (1 - x)) / expm1(-z) }
      else if (abs(z) < 1e-6) (1 - x) * x / 2
      else { a <- expm1(-z * (1 - x)); b <- expm1(-z); (-(1 - x) * exp(-z * (1 - x)) * b + a * exp(-z)) / b^2 }
    }, numeric(length(x)))
    t(ker$K %*% H)[match(g, u), , drop = FALSE]
  }
  core <- function(p) {
    th <- exp(p[ng + seq_len(K)]); r <- c(1, exp(p[ng + K + seq_len(m - 2L)]))
    ep <- if (fix_eps) rep_len(eps, K) else stats::plogis(p[i_ep])[eg]
    g <- as.vector(A %*% p[seq_len(ng)])
    Tm <- th * shape(g, FALSE) * rep(r, each = K)
    list(th = th, r = r, ep = ep, g = g, Tm = Tm,
         E = pmax((1 - ep) * Tm + ep[rv] * Tm[rv, flip, drop = FALSE], 1e-300))
  }
  cache <- new.env()
  fn <- function(p) {
    z <- core(p); cache$p <- p; cache$z <- z
    v <- -sum(W * (N * log(z$E) - z$E))
    if (is.finite(v)) v else 1e300
  }
  gr <- function(p) {
    z <- if (identical(cache$p, p)) cache$z else core(p)
    D <- W * (N / z$E - 1)
    G <- (1 - z$ep) * D + z$ep * D[rv, flip, drop = FALSE]
    GT <- G * z$Tm
    d_g <- as.vector(crossprod(A, rowSums(G * z$th * shape(z$g, TRUE) * rep(z$r, each = K))))
    -c(d_g, rowSums(GT), colSums(GT)[-1],
       if (!fix_eps) as.vector(rowsum(rowSums(D[rv, flip, drop = FALSE] * z$Tm - D * z$Tm) * z$ep * (1 - z$ep), eg)))
  }
  lo <- c(rep(-8, ng), rep(-40, K + m - 2L), rep(-12, ne)); hi <- c(rep(8, ng), rep(40, K + m - 2L), rep(-1, ne))
  opt <- stats::optim(pmin(pmax(start, lo), hi), fn, gr, method = "L-BFGS-B", lower = lo, upper = hi,
                      control = list(maxit = 5000, factr = 1e4))
  g <- stats::setNames(rep(NA_real_, length(all_par)), all_par)
  g[colnames(A)] <- opt$par[seq_len(ng)]
  fitted_eps <- if (fix_eps) eps else stats::plogis(opt$par[i_ep])
  if (ne > 1L) names(fitted_eps) <- lab
  list(par = g, eps = fitted_eps, ll = -opt$value, p = opt$par,
       convergence = opt$convergence, message = opt$message)
}

sfs_kind_spectra <- function(sites, m = 100L, by = "cpg") {
  #' Projected per-gene spectra by class (sfs_gene_spectra() with finer classes), keeping
  #' only the genes that have a site in each class: with 26 to 34 classes most
  #' gene x class rows are empty, and a bootstrap reads every row kept.
  s <- sites[, .(Gene, class = sfs_kind_class(anc, der, prev, nxt, by = by), n, k, count)]
  gs <- sfs_gene_spectra(s, m, classes = sfs_kind_classes(by))
  gs$M <- lapply(gs$M, function(M) { i <- which(rowSums(M) > 0); list(i = i, M = M[i, , drop = FALSE]) })
  gs
}

sfs_kind_counts <- function(gs, W) {
  #' Spectra of several gene groups at once: W is genes x groups (rows named by gene,
  #' genes absent from it weigh 0). Returns one classes x (m-1) matrix per group.
  w <- W[match(gs$genes, rownames(W)), , drop = FALSE]
  w[is.na(w)] <- 0
  X <- lapply(gs$M, function(z) crossprod(w[z$i, , drop = FALSE], z$M))       # groups x (m-1)
  lapply(stats::setNames(seq_len(ncol(W)), colnames(W)),
         function(j) t(vapply(X, function(x) x[j, ], numeric(gs$m - 1L))))
}

sfs_kind_contrasts <- function(tab) {
  #' Adds the contrasts of .kind_contrasts to a long table (columns kind, gamma and
  #' the id columns). With gamma = c + q where C makes the CpG and -c + q where G does,
  #' the CpG preference at C<->G changes is q = (CG_C + CG_G) / 2, free of any
  #' preference c for C over G.
  id <- setdiff(names(tab), c("kind", "gamma", "kind_snps"))
  add <- tab[, {
    v <- stats::setNames(gamma, kind)
    list(kind = names(.kind_contrasts),
         gamma = unname(c(v["ts_CpG"] - v["ts_other"], v["tv_CpG"] - v["tv_other"],
                          (v["CG_C"] + v["CG_G"]) / 2, v["ts_other"] - v["tv_other"])),
         kind_snps = NA_real_)
  }, by = id]
  data.table::rbindlist(list(tab, add), use.names = TRUE)
}

sfs_kind_table <- function(gs_list, groups, ker, draw = NULL, starts = NULL, eps = NULL, min_count = 1L,
                           min_snps = 3000, min_kind_snps = 300, contrasts = TRUE, design = sfs_kind_design,
                           eps_per_kind = FALSE) {
  #' Fit every site class (gs_list: named list of sfs_kind_spectra()) in every group of
  #' every grouping. Long table, one row per kind; a kind with fewer than min_kind_snps
  #' SNPs is NA. draw: gene multiplicities (a bootstrap replicate), named by gene. attr
  #' "starts": the fitted parameter vectors, to warm-start replicates (argument starts).
  #' eps may be a function of the class labels (one fixed rate per class); eps_per_kind
  #' fits one free misorientation rate per kind of change (column eps is then NA).
  G <- data.table::rbindlist(lapply(names(groups), function(gn)
    data.table::data.table(grouping = gn, group = as.character(groups[[gn]]$group), Gene = groups[[gn]]$Gene)))
  ids <- unique(G[, .(grouping, group)])[order(match(grouping, names(groups)), group)]
  ids[, id := paste(grouping, group, sep = "\r")]
  genes <- unique(G$Gene)
  W <- matrix(0, length(genes), nrow(ids), dimnames = list(genes, ids$id))
  W[cbind(match(G$Gene, genes), match(paste(G$grouping, G$group, sep = "\r"), ids$id))] <-
    if (is.null(draw)) 1 else { w <- draw[G$Gene]; data.table::fifelse(is.na(w), 0, as.numeric(w)) }
  out <- list(); st <- list()
  for (sc in names(gs_list)) {
    Ns <- sfs_kind_counts(gs_list[[sc]], W)
    cls <- names(gs_list[[sc]]$M)
    des <- design(cls); ep <- if (is.function(eps)) eps(cls) else eps
    eg <- if (eps_per_kind) sfs_misorientation_groups(cls) else NULL
    for (j in seq_len(nrow(ids))) {
      N <- Ns[[j]]
      if (sum(N) == 0 || sum(N) < min_snps) next
      key <- paste(ids$id[j], sc, sep = "\r")
      if (!is.null(draw) && length(starts) && is.null(starts[[key]])) next   # not in the point table either
      f <- tryCatch(sfs_fit_design(N, ker, des$A, des$rev, eps = ep, start = starts[[key]], min_count = min_count, eps_group = eg),
                    error = function(e) NULL)
      if (is.null(f)) next
      st[[key]] <- f$p
      ks <- as.vector(crossprod(abs(des$A), rowSums(N)))
      out[[length(out) + 1L]] <- data.table::data.table(
        grouping = ids$grouping[j], group = ids$group[j], site_class = sc, snps = round(sum(N)), eps = if (length(f$eps) == 1L) f$eps else NA_real_,
        kind = colnames(des$A), gamma = ifelse(ks < min_kind_snps, NA_real_, unname(f$par)), kind_snps = round(ks))
    }
  }
  res <- data.table::rbindlist(out)
  if (contrasts && nrow(res)) res <- sfs_kind_contrasts(res)
  data.table::setattr(res, "starts", st)
  res[]
}

sfs_kind_bootstrap <- function(gs_list, groups, ker, universe, starts, B = 200L, cores = 1L, seed = 1L, ...) {
  #' Gene bootstrap, paired across site classes; replicate b uses set.seed(seed + b)
  #' whatever the number of cores. A replicate that fails is reported, not replaced.
  one <- function(rep_i) {
    set.seed(seed + rep_i)
    draw <- tabulate(sample.int(length(universe), replace = TRUE), length(universe))
    names(draw) <- universe
    r <- sfs_kind_table(gs_list, groups, ker, draw = draw, starts = starts, min_snps = 0, min_kind_snps = 0, ...)
    data.table::setattr(r, "starts", NULL)
    r[, c("snps", "kind_snps", "eps") := NULL][, rep_id := rep_i]
    r
  }
  res <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = TRUE)
         else lapply(seq_len(B), one)
  bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), logical(1))
  if (any(bad)) warning(sprintf("%d bootstrap replicates failed", sum(bad)))
  data.table::rbindlist(res[!bad])
}

sfs_kind_summarize <- function(point, boot, ref = "4-fold sites") {
  #' Point estimates with 95% bootstrap intervals and, for every other site class, the
  #' paired difference ref minus that class (estimate and interval).
  key <- c("grouping", "group", "site_class", "kind")
  q <- function(x, p) as.numeric(stats::quantile(x, p, na.rm = TRUE))
  ci <- boot[, .(lo = q(gamma, 0.025), hi = q(gamma, 0.975), reps = sum(!is.na(gamma))), by = key]
  est <- merge(point, ci, by = key, all.x = TRUE)
  est[is.na(gamma), c("lo", "hi") := NA_real_]
  k2 <- c("grouping", "group", "kind")
  d <- merge(boot[site_class != ref], boot[site_class == ref, c(k2, "rep_id", "gamma"), with = FALSE],
             by = c(k2, "rep_id"), suffixes = c("", "_ref"))
  dd <- d[, .(diff_lo = q(gamma_ref - gamma, 0.025), diff_hi = q(gamma_ref - gamma, 0.975)), by = key]
  pr <- point[site_class == ref, c(k2, "gamma"), with = FALSE]; data.table::setnames(pr, "gamma", "gamma_ref")
  est <- merge(merge(est, dd, by = key, all.x = TRUE), pr, by = k2, all.x = TRUE)
  est[, diff := data.table::fifelse(site_class == ref, NA_real_, gamma_ref - gamma)][, gamma_ref := NULL]
  est[is.na(diff), c("diff_lo", "diff_hi") := NA_real_]
  data.table::setcolorder(est, c("grouping", "group", "site_class", "kind", "gamma", "lo", "hi", "diff", "diff_lo", "diff_hi"))
  est[]
}
