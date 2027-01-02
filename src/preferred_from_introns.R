##' Preferred codons without expression: codon usage against the introns of the same genes
##' (stage 20, 2027-01-02).
##'
##' Stage 05 reads the preferred codon off the most highly expressed genes. de Oliveira et
##' al. (2021, MBE 38:3247) show that this shortcut can pick the wrong codon and compare
##' codon usage with a mutational expectation instead. Here the expectation for a third
##' codon position is the base composition of introns of the same genes at sites with the
##' same two neighboring bases, renormalized over the bases the family allows. Mutation,
##' its dependence on neighbors (CpG included), GC-biased gene conversion and regional
##' composition act on both, so they are in the expectation; expression is not used.
##'
##' At mutation-selection-drift balance the frequency of codon b is proportional to
##' (mutational share of b) * exp(S_b), so S_b = log(observed / expected), up to a constant
##' within the family, is a scaled selection coefficient (4 Ne s). It measures whatever
##' separates third codon positions from introns: selection on codons, but also any
##' mutation process specific to exons, so it is not by itself proof of selection.
##' ____________________________________________________________________________

.b4 <- c("A", "C", "G", "T")                                   # code 1..4; complement = 5 - code
.codons64 <- as.vector(outer(.b4, as.vector(outer(.b4, .b4, function(y, x) paste0(x, y))), function(z, xy) paste0(xy, z)))
.trip64 <- .codons64                                           # prev, base, next in the same order

codon_families <- function() {
  #' The 21 synonymous families of stage 05 (six-fold amino acids split), by codon.
  code <- Biostrings::GENETIC_CODE
  d <- data.table::data.table(Codon = names(code), aa = unname(code))[!aa %chin% c("*", "M", "W")]
  d[, box := substr(Codon, 1, 2)]
  long <- c(A = "Ala", R = "Arg", N = "Asn", D = "Asp", C = "Cys", Q = "Gln", E = "Glu", G = "Gly", H = "His",
            I = "Ile", L = "Leu", K = "Lys", F = "Phe", P = "Pro", S = "Ser", T = "Thr", Y = "Tyr", V = "Val")
  d[, n_box := .N, by = .(aa, box)]
  d[, split := data.table::uniqueN(box) > 1, by = aa]
  d[, Family := ifelse(split, paste0(long[aa], "_", n_box), long[aa])]
  d[, .(Codon, Family, Degeneracy = n_box, prev = substr(Codon, 2, 2), base = substr(Codon, 3, 3))][order(Family, Codon)]
}

third_position_contexts <- function(gff, genome, trim_bp = 30L, min_width = 86L, verbose = TRUE) {
  #' Codons by the base after them, and trimmed introns and UTRs by neighboring bases.
  #'
  #' Primary (longest=1) transcripts. Bases are read from the genome in transcript
  #' orientation. Codons whose third position touches a splice junction are left out:
  #' their neighbors are not exonic and splice signals constrain them. Introns follow the
  #' rule of calculate_intronic_twostatepi.py (trim_bp at both ends, at least min_width
  #' left); intronic and UTR positions inside an exon (introns) or a CDS (UTRs) of any
  #' transcript are dropped.
  #' @param genome DNAStringSet, names up to the first space = chromosome.
  #' @return list of gene x context count matrices: cds (codon.next, 256 columns), and
  #'   intron, utr5, utr3 (prev base next, 64 columns); row names are genes; attribute
  #'   "codons" of cds: all codon counts of the gene, junction codons included.
  #' ___________________________________________________________________________
  g <- data.table::fread(gff, sep = "\t", header = FALSE, skip = "#", select = c(1, 3, 4, 5, 7, 9),
                         col.names = c("chrom", "type", "start", "end", "strand", "attr"), showProgress = FALSE)
  prim <- g[type == "mRNA" & grepl("longest=1", attr, fixed = TRUE)]
  prim[, `:=`(tx = sub(".*ID=([^;]+).*", "\\1", attr), Gene = sub(".*Parent=([^;]+).*", "\\1", attr))]
  prim[, Gene := sub("^MgIM767\\.", "", sub("\\.v2\\.1$", "", Gene))]
  ex <- g[type %chin% c("CDS", "five_prime_UTR", "three_prime_UTR")]
  ex[, tx := sub(".*Parent=([^;]+).*", "\\1", attr)][, attr := NULL]
  px <- merge(ex, prim[, .(tx, Gene)], by = "tx")
  genes <- sort(unique(px[type == "CDS", Gene]))
  px[, gi := match(Gene, genes)]
  px <- px[!is.na(gi)]
  nm <- sub("[[:space:]].*$", "", names(genome))
  code <- integer(256); code[utf8ToInt("ACGTacgt") + 1L] <- rep(1:4, 2)
  empty <- function(k) matrix(0L, length(genes), k)
  out <- list(cds = empty(256L), intron = empty(64L), utr5 = empty(64L), utr3 = empty(64L)); all_codons <- empty(64L)

  for (ch in unique(px$chrom)) {
    k <- match(ch, nm)
    if (is.na(k)) { warning("no sequence for ", ch); next }
    s <- code[as.integer(charToRaw(as.character(genome[[k]]))) + 1L]; L <- length(s)
    at <- function(p, minus) { b <- integer(length(p)); ok <- p >= 1L & p <= L; b[ok] <- s[p[ok]]
                               ifelse(b == 0L, NA_integer_, ifelse(minus, 5L - b, b)) }
    here <- px[chrom == ch]
    add <- function(m, gi, ctx, ncol) {                         # gene x context counts
      i <- !is.na(ctx)
      m + matrix(tabulate((ctx[i] - 1) * length(genes) + gi[i], length(genes) * ncol), length(genes))
    }
    expand <- function(d) {                                     # one row per base, in transcript order
      n <- d$end - d$start + 1L; minus <- d$strand == "-"
      list(pos = sequence(n, ifelse(minus, d$end, d$start), ifelse(minus, -1L, 1L)), gi = rep(d$gi, n),
           minus = rep(minus, n), at_edge = sequence(n) == 1L | sequence(n) == rep(n, n))
    }
    # codons -------------------------------------------------------------------
    d <- here[type == "CDS"]
    d[, o := ifelse(strand == "-", -start, start)]
    data.table::setorder(d, gi, o)
    e <- expand(d)
    b <- at(e$pos, e$minus)
    i3 <- which(sequence(rle(e$gi)$lengths) %% 3L == 0L)
    cod <- (b[i3 - 2L] - 1L) * 16L + (b[i3 - 1L] - 1L) * 4L + b[i3]
    all_codons <- add(all_codons, e$gi[i3], cod, 64L)
    step <- ifelse(e$minus[i3], -1L, 1L)
    nxt <- at(e$pos[i3] + step, e$minus[i3])
    nxt[e$at_edge[i3]] <- NA_integer_
    out$cds <- add(out$cds, e$gi[i3], (cod - 1L) * 4L + nxt, 256L)
    # introns and UTRs -----------------------------------------------------------
    cov <- function(types) { z <- ex[chrom == ch & type %chin% types]   # positions inside any such feature
      cumsum(tabulate(z$start, L + 1L) - tabulate(z$end + 1L, L + 1L))[seq_len(L)] > 0L }
    count3 <- function(d, mask) {
      e <- expand(d); keep <- !mask[e$pos]
      p <- e$pos[keep]; mi <- e$minus[keep]; st <- ifelse(mi, -1L, 1L)
      list(gi = e$gi[keep], ctx = (at(p - st, mi) - 1L) * 16L + (at(p, mi) - 1L) * 4L + at(p + st, mi))
    }
    x <- data.table::copy(here); data.table::setorder(x, gi, start)
    x[, prev_end := data.table::shift(cummax(end)), by = gi]
    iv <- x[!is.na(prev_end) & start - prev_end - 1L >= 2L * trim_bp + min_width,
            .(gi, strand, start = prev_end + 1L + trim_bp, end = start - 1L - trim_bp)]
    exonic <- cov(c("CDS", "five_prime_UTR", "three_prime_UTR")); coding <- cov("CDS")
    if (nrow(iv)) { z <- count3(iv, exonic); out$intron <- add(out$intron, z$gi, z$ctx, 64L) }
    for (u in c("utr5", "utr3")) {
      d <- here[type == c(utr5 = "five_prime_UTR", utr3 = "three_prime_UTR")[[u]]]
      if (nrow(d)) { z <- count3(d, coding); out[[u]] <- add(out[[u]], z$gi, z$ctx, 64L) }
    }
    if (verbose) cat(sprintf("  %s: %d genes\n", ch, data.table::uniqueN(here$gi)))
  }
  dimnames(all_codons) <- list(genes, .codons64)
  dimnames(out$cds) <- list(genes, paste0(rep(.codons64, each = 4), ".", .b4))
  for (u in c("intron", "utr5", "utr3")) dimnames(out[[u]]) <- list(genes, .trip64)
  attr(out$cds, "codons") <- all_codons
  out
}

.family_index <- function(fam = codon_families()) {
  #' For every codon and next base: column of cds, column of the matching intron triplet
  #' (codon base 2, codon base 3, next base), and the group (family, next base) it is
  #' renormalized in.
  f <- fam[rep(seq_len(nrow(fam)), each = 4)][, nxt := rep(.b4, nrow(fam))]
  f[, `:=`(i_cds = match(paste0(Codon, ".", nxt), paste0(rep(.codons64, each = 4), ".", .b4)),
           i_int = match(paste0(prev, base, nxt), .trip64), grp = .GRP), by = .(Family, nxt)]
  f[]
}

expected_codon_counts <- function(C, I, strata, w = rep(1, nrow(C)), fam = codon_families(), idx = .family_index(fam),
                                  contexts = c("all", "no_CpG")) {
  #' Observed codon counts and the counts expected from introns, summed over strata.
  #' C, I: gene x context matrices (third_position_contexts). strata: integer or factor;
  #' codons of a stratum are compared with the introns of that stratum. w: gene weights
  #' (bootstrap counts). contexts = "no_CpG": next base not G and codon base 2 not C, so
  #' neither base at the third position can make a CpG.
  contexts <- match.arg(contexts)
  strata <- as.integer(factor(strata))
  if (contexts == "no_CpG") idx <- idx[nxt != "G" & prev != "C"]
  agg <- function(M) rowsum(M * w, strata, reorder = TRUE)
  Cs <- agg(C)[, idx$i_cds, drop = FALSE]; Is <- agg(I)[, idx$i_int, drop = FALSE]
  tot <- function(M) t(rowsum(t(M), idx$grp, reorder = FALSE))[, match(idx$grp, unique(idx$grp)), drop = FALSE]
  E <- tot(Cs) * Is / tot(Is)
  E[!is.finite(E)] <- 0
  o <- data.table::data.table(Family = idx$Family, Codon = idx$Codon, obs = colSums(Cs), exp = colSums(E))
  o[, .(obs = sum(obs), exp = sum(exp)), by = .(Family, Codon)]
}

intron_preference <- function(oe) {
  #' S = log(observed / expected) per codon, centered on the family mean.
  oe <- data.table::copy(oe)
  oe[, S := log(obs / exp)]
  oe[, S := S - mean(S), by = Family]
  oe[, `:=`(obs_share = obs / sum(obs), exp_share = exp / sum(exp)), by = Family]
  oe[]
}

intron_preferred_codons <- function(C, I, strata, B = 500L, seed = 20000L, fam = codon_families(), ...) {
  #' Codon table and, per family, the codon with the largest S, its margin over the
  #' runner-up and over the best codon of the other base class (C/G against A/T), with
  #' percentile intervals from B bootstrap samples of genes.
  idx <- .family_index(fam)
  pt <- intron_preference(expected_codon_counts(C, I, strata, fam = fam, idx = idx, ...))
  set.seed(seed)
  bs <- vapply(seq_len(B), function(b)
    intron_preference(expected_codon_counts(C, I, strata, w = tabulate(sample.int(nrow(C), replace = TRUE), nrow(C)),
                                            fam = fam, idx = idx, ...))$S, numeric(nrow(pt)))
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  pt[, `:=`(S_lo = apply(bs, 1, q, 0.025), S_hi = apply(bs, 1, q, 0.975))]
  strong <- substr(pt$Codon, 3, 3) %chin% c("C", "G")
  by_family <- data.table::rbindlist(lapply(unique(pt$Family), function(f) {
    i <- which(pt$Family == f); S <- pt$S[i]; o <- order(-S)
    top <- i[o[1]]; second <- i[o[2]]
    d2 <- bs[top, ] - bs[second, ]
    gc <- i[strong[i]]; at <- i[!strong[i]]
    best <- function(m, j) if (length(j) == 1L) m[j, ] else apply(m[j, , drop = FALSE], 2, max)
    dc <- best(bs, gc) - best(bs, at)
    cod <- pt$Codon[i]; c_end <- i[substr(cod, 3, 3) == "C"]; g_end <- i[substr(cod, 3, 3) == "G"]
    cg <- if (length(c_end) && length(g_end)) bs[c_end, ] - bs[g_end, ] else NA_real_
    data.table::data.table(Family = f, Degeneracy = length(i), Intron_Codon = pt$Codon[top], S_top = S[o[1]],
      Runner_up = pt$Codon[second], Margin = S[o[1]] - S[o[2]], Margin_lo = q(d2, 0.025), Margin_hi = q(d2, 0.975),
      Boot_share_top = mean(apply(bs[i, , drop = FALSE], 2, which.max) == o[1]),
      GC_over_AT = max(pt$S[gc]) - max(pt$S[at]), GC_over_AT_lo = q(dc, 0.025), GC_over_AT_hi = q(dc, 0.975),
      C_over_G = if (length(c_end) && length(g_end)) pt$S[c_end] - pt$S[g_end] else NA_real_,
      C_over_G_lo = q(cg, 0.025), C_over_G_hi = q(cg, 0.975))
  }))
  list(codons = pt, families = by_family, boot = bs)
}

mutation_only_expectation <- function(path, max_freq = 0.10) {
  #' Triplet composition at mutational equilibrium, from young intron polymorphisms.
  #'
  #' For each pair of neighbors, the rate of every change is the number of derived
  #' alleles at frequency <= max_freq per ancestral site (rare alleles are little
  #' affected by selection or gene conversion); the expected shares are the stationary
  #' distribution of that four-base chain. path: polarized intron table with flanking
  #' bases (data/context/intron_polarized_sfs.csv). Returns a 1 x 64 matrix usable as I.
  h <- data.table::fread(path, colClasses = list(character = c("Kind", "anc", "der", "prev", "next")))
  data.table::setnames(h, "next", "nxt")
  h <- h[prev %chin% .b4 & nxt %chin% .b4]
  L <- h[Kind == "A", .(L = sum(count)), by = .(prev, nxt, anc)]
  X <- h[Kind == "S" & k / n <= max_freq, .(s = sum(count)), by = .(prev, nxt, anc, der)]
  X <- merge(X, L, by = c("prev", "nxt", "anc"))[, rate := s / L]
  out <- matrix(0, 1, 64, dimnames = list("mutation", .trip64))
  for (p in .b4) for (q in .b4) {
    z <- X[prev == p & nxt == q]
    Q <- matrix(0, 4, 4, dimnames = list(.b4, .b4)); Q[cbind(z$anc, z$der)] <- z$rate; diag(Q) <- -rowSums(Q)
    v <- qr.solve(rbind(t(Q), 1), c(0, 0, 0, 0, 1))
    out[1, paste0(p, .b4, q)] <- v
  }
  out
}

# ---- preference by group of genes ------------------------------------------------

.site_log_odds <- function(Cs, Is, idx, contexts = c("all", "no_CpG")) {
  #' Cs: rows = groups or bootstrap replicates, 256 codon.next columns; Is: the same rows,
  #' 64 triplet columns. Per row, averaged over families, log odds against the introns:
  #' C over G in four-fold families, C over T and G over A in two-fold families, C/G over
  #' A/T in four-fold families; log C over G in four-fold families as observed and as expected
  #' (their difference is the first measure: a shift can come from either); and the C/G share
  #' observed and expected over all families.
  contexts <- match.arg(contexts)
  if (contexts == "no_CpG") idx <- idx[nxt != "G" & prev != "C"]
  O <- Cs[, idx$i_cds, drop = FALSE]; M <- Is[, idx$i_int, drop = FALSE]
  tot <- function(X) t(rowsum(t(X), idx$grp, reorder = FALSE))[, match(idx$grp, unique(idx$grp)), drop = FALSE]
  E <- tot(O) * M / tot(M); E[!is.finite(E)] <- 0
  type <- idx[, .(type = paste(sort(unique(base)), collapse = "")), by = Family]
  lo <- function(f, num, den, part) {
    i <- which(idx$Family == f & idx$base %chin% num); j <- which(idx$Family == f & idx$base %chin% den)
    lr <- function(X) log(rowSums(X[, i, drop = FALSE]) / rowSums(X[, j, drop = FALSE]))
    switch(part, both = lr(O) - lr(E), observed = lr(O), expected = lr(E))
  }
  avg <- function(fams, num, den, part = "both") Reduce(`+`, lapply(fams, lo, num, den, part)) / length(fams)
  four <- type[type == "ACGT", Family]; y <- type[type == "CT", Family]; r <- type[type == "AG", Family]
  s <- idx$base %chin% c("C", "G")
  cbind(C_over_G_4fold = avg(four, "C", "G"), C_over_T_2fold = avg(y, "C", "T"), G_over_A_2fold = avg(r, "G", "A"),
        GC_over_AT_4fold = avg(four, c("C", "G"), c("A", "T")),
        C_over_G_observed = avg(four, "C", "G", "observed"), C_over_G_expected = avg(four, "C", "G", "expected"),
        GC3_observed = rowSums(O[, s, drop = FALSE]) / rowSums(O), GC3_expected = rowSums(E[, s, drop = FALSE]) / rowSums(E))
}

.ci_table <- function(est, boot, id) {
  q <- apply(boot, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  data.table::as.data.table(c(id, list(measure = names(est), estimate = unname(est), lo = q[1, ], hi = q[2, ])))
}

preference_by_group <- function(C, I, group, B = 500L, seed = 20100L, contexts = "all", idx = .family_index()) {
  #' .site_log_odds() for each group of genes against the introns of the same genes.
  group <- droplevels(factor(group))
  data.table::rbindlist(lapply(levels(group), function(l) {
    i <- which(group == l); set.seed(seed)
    W <- stats::rmultinom(B, length(i), rep(1, length(i)))
    f <- function(W) .site_log_odds(crossprod(W, C[i, , drop = FALSE]), crossprod(W, I[i, , drop = FALSE]), idx, contexts)
    .ci_table(f(matrix(1, length(i), 1))[1, ], f(W), list(group = l, genes = length(i)))
  }))
}

.matched_weights <- function(Wa, Wb, key_a, key_b) {
  #' Reweight the genes of set b (columns = replicates) to the class shares of set a.
  #' Classes of a without genes in b are lost: attr "covered" is the share of a kept.
  lev <- unique(c(key_a, key_b))
  fa <- rowsum(Wa, factor(key_a, lev)); fb <- rowsum(Wb, factor(key_b, lev))
  full <- function(m) { z <- matrix(0, length(lev), ncol(m), dimnames = list(lev, NULL)); z[rownames(m), ] <- m; z }
  fa <- full(fa); fb <- full(fb)
  ratio <- ifelse(fb > 0, fa / fb, 0)
  W <- Wb * ratio[key_b, , drop = FALSE]
  attr(W, "covered") <- mean(colSums(fa * (fb > 0)) / colSums(fa))
  W
}

preference_shift <- function(C, I, a, b, key = NULL, B = 500L, seed = 20200L, contexts = "all", idx = .family_index()) {
  #' Change of .site_log_odds() from gene set b to gene set a (row indices), each against
  #' its own introns; key: one class per gene (exon number, length); b is reweighted to
  #' the class shares of a.
  one <- function(Wa, Wb) {
    if (!is.null(key)) Wb <- .matched_weights(Wa, Wb, key[a], key[b])
    f <- function(W, i) .site_log_odds(crossprod(W, C[i, , drop = FALSE]), crossprod(W, I[i, , drop = FALSE]), idx, contexts)
    d <- f(Wa, a) - f(Wb, b)
    attr(d, "covered") <- if (is.null(key)) 1 else attr(Wb, "covered")
    d
  }
  set.seed(seed)
  est <- one(matrix(1, length(a), 1), matrix(1, length(b), 1))
  bs <- one(stats::rmultinom(B, length(a), rep(1, length(a))), stats::rmultinom(B, length(b), rep(1, length(b))))
  .ci_table(est[1, ], bs, list(genes_a = length(a), genes_b = length(b), matched_share = attr(est, "covered")))
}

same_neighbor_shift <- function(C, a, b, key = NULL, B = 500L, seed = 20300L, idx = .family_index()) {
  #' The same base change next to the same bases, in two-fold against four-fold families.
  #'
  #' For G against A and C against T at third positions, after codon base 2 = T or G: the
  #' change of log(count ratio) from gene set b to set a, for each family, averaged over
  #' the four next bases. Selection on codons can favor a base in one family and not in
  #' another with the same neighbors. This is NOT a test against mutation by itself: a
  #' two-fold site changes by transitions only, a four-fold site by transversions too, so
  #' a change of transition rates moves them differently, and rates can differ between
  #' codons for other reasons. usage_shift_vs_mutation() measures what mutation predicts.
  sets <- data.table::rbindlist(list(
    data.table::data.table(pair = "G over A", b1 = "G", b2 = "A", prev = c("T", "T", "T", "G", "G", "G"),
                           Family = c("Leu_2", "Leu_4", "Val", "Arg_2", "Gly", "Arg_4"), fold = c(2, 4, 4, 2, 4, 4)),
    data.table::data.table(pair = "C over T", b1 = "C", b2 = "T", prev = c("T", "T", "T", "G", "G", "G", "G"),
                           Family = c("Phe", "Leu_4", "Val", "Cys", "Ser_2", "Gly", "Arg_4"), fold = c(2, 4, 4, 2, 2, 4, 4))))
  ratio <- function(S) vapply(seq_len(nrow(sets)), function(i) {
    z <- idx[Family == sets$Family[i]]
    col <- function(base_i) z[base == base_i][match(.b4, nxt), i_cds]
    rowMeans(log((S[, col(sets$b1[i]), drop = FALSE] + 0.5) / (S[, col(sets$b2[i]), drop = FALSE] + 0.5)))
  }, numeric(nrow(S)))
  one <- function(Wa, Wb) {
    if (!is.null(key)) Wb <- .matched_weights(Wa, Wb, key[a], key[b])
    d <- matrix(ratio(crossprod(Wa, C[a, , drop = FALSE])), ncol(Wa)) - matrix(ratio(crossprod(Wb, C[b, , drop = FALSE])), ncol(Wb))
    con <- lapply(c("G over A", "C over T"), function(p) vapply(c("T", "G"), function(v) {
      i <- sets$pair == p & sets$prev == v
      rowMeans(d[, i & sets$fold == 2, drop = FALSE]) - rowMeans(d[, i & sets$fold == 4, drop = FALSE])
    }, numeric(nrow(d))))
    cbind(d, matrix(unlist(con), nrow(d)))
  }
  lab <- rbind(sets[, .(pair, prev, Family, fold)],
               data.table::data.table(pair = rep(c("G over A", "C over T"), each = 2), prev = c("T", "G", "T", "G"),
                                      Family = "two-fold minus four-fold", fold = NA_real_))
  set.seed(seed)
  est <- one(matrix(1, length(a), 1), matrix(1, length(b), 1))
  bs <- one(stats::rmultinom(B, length(a), rep(1, length(a))), stats::rmultinom(B, length(b), rep(1, length(b))))
  q <- apply(bs, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  cbind(lab, shift = est[1, ], lo = q[1, ], hi = q[2, ])
}

noncoding_as_fourfold <- function(M, fam = codon_families()) {
  #' Triplet counts of UTRs (or any sites) arranged as if they were third positions of
  #' the four-fold boxes, so that .site_log_odds() treats them like codons: the control
  #' for what separates exons, and not codons, from introns. Each box gets the sites
  #' with its second base as the previous base.
  idx <- .family_index(fam)
  out <- matrix(0, nrow(M), 256, dimnames = list(rownames(M), paste0(rep(.codons64, each = 4), ".", .b4)))
  i <- idx[Degeneracy == 4]
  out[, i$i_cds] <- M[, i$i_int]
  out
}

# ---- how much of a change of codon usage do mutation rates predict? ---------------------

.stationary <- function(q) {
  #' Stationary shares of a square matrix of rates from row to column.
  diag(q) <- 0; diag(q) <- -rowSums(q)
  stats::setNames(qr.solve(rbind(t(q), 1), c(rep(0, nrow(q)), 1)), rownames(q))
}

rare_third_position_variants <- function(path, genes, max_freq = 0.10, min_called = 50L, fam = codon_families()) {
  #' Genes x codon changes: third positions where the lines carry two synonymous codons and
  #' the rarer one is at frequency <= max_freq. The common codon is taken as the ancestral
  #' one (for neutral variants this is wrong in about 3% of cases at 10%, 1% at 3%), so no
  #' outgroup is needed. Rare variants follow the mutation rate: a force of 4Nes = 1 changes
  #' their number by about 3%. path: all_chromosomes.codon_frequencies.txt. max_freq can be
  #' a vector; the result is a list with one matrix per value.
  d <- data.table::fread(cmd = paste("grep -F ';'", shQuote(path), "| cut -f1,7"), header = FALSE, col.names = c("Gene", "v"))
  d <- d[Gene %chin% genes]
  d[, v := sub(";$", "", sub("^;", "", sub(";?NNN:[0-9]+", "", v)))]
  d <- d[nchar(v) - nchar(gsub(";", "", v, fixed = TRUE)) == 1L]
  d[, c("a", "b") := data.table::tstrsplit(v, ";", fixed = TRUE)]
  d[, `:=`(ca = substr(a, 1, 3), cb = substr(b, 1, 3), na = as.integer(substring(a, 5)), nb = as.integer(substring(b, 5)))]
  d <- d[na > 0L & nb > 0L & na + nb >= min_called & substr(ca, 1, 2) == substr(cb, 1, 2)]
  f1 <- fam$Family[match(d$ca, fam$Codon)]
  d <- d[!is.na(f1) & f1 == fam$Family[match(d$cb, fam$Codon)]]          # F or NA is dropped
  d[, `:=`(change = data.table::fifelse(na >= nb, paste0(ca, cb), paste0(cb, ca)), f = pmin(na, nb) / (na + nb))]
  ch <- .codon_changes(fam)$change
  out <- lapply(max_freq, function(mx) {
    z <- d[f <= mx, .N, by = .(Gene, change)]
    m <- matrix(0, length(genes), length(ch), dimnames = list(genes, ch))
    m[cbind(match(z$Gene, genes), match(z$change, ch))] <- z$N
    m
  })
  if (length(out) == 1L) out[[1]] else stats::setNames(out, max_freq)
}

.codon_changes <- function(fam = codon_families()) {
  x <- data.table::as.data.table(fam)[, data.table::CJ(from = Codon, to = Codon)[from != to], by = Family]
  x[, change := paste0(from, to)][]
}

.usage_measures <- function(fam = codon_families()) {
  #' Measures x codons: each row is a contrast of log codon shares. Averages over families,
  #' and the same change next to the same base in two-fold minus four-fold families.
  f4 <- unique(fam$Family[fam$Degeneracy == 4]); f2 <- unique(fam$Family[fam$Degeneracy == 2])
  con <- function(fs, x, y) {
    v <- stats::setNames(numeric(nrow(fam)), fam$Codon)
    for (f in fs) { i <- fam$Family == f; b <- substr(fam$Codon, 3, 3); v[i & b == x] <- 1 / length(fs); v[i & b == y] <- -1 / length(fs) }
    v
  }
  end <- function(x) f2[vapply(f2, function(f) any(fam$Family == f & substr(fam$Codon, 3, 3) == x), logical(1))]
  nb <- rbind("G over A after T, two-fold minus four-fold" = con("Leu_2", "G", "A") - con(c("Leu_4", "Val"), "G", "A"),
              "G over A after G, two-fold minus four-fold" = con("Arg_2", "G", "A") - con(c("Gly", "Arg_4"), "G", "A"),
              "C over T after T, two-fold minus four-fold" = con("Phe", "C", "T") - con(c("Leu_4", "Val"), "C", "T"),
              "C over T after G, two-fold minus four-fold" = con(c("Cys", "Ser_2"), "C", "T") - con(c("Gly", "Arg_4"), "C", "T"))
  rbind("C over G, four-fold families" = con(f4, "C", "G"),
        "C and G over A and T, four-fold families" = (con(f4, "C", "A") + con(f4, "G", "T")) / 2, "C over T, two-fold families" = con(end("C"), "C", "T"),
        "G over A, two-fold families" = con(end("G"), "G", "A"), nb, "Same neighbors, mean of the four" = colMeans(nb))
}

usage_shift_vs_mutation <- function(C, X, a, b, B = 500L, seed = 20400L, fam = codon_families()) {
  #' Change of codon usage between two gene sets, and the change expected if usage were at
  #' the equilibrium of the mutation rates measured at the same codons of the same genes.
  #'
  #' C: genes x codon.nextbase counts (third_position_contexts()$cds); X: genes x codon changes
  #' (rare_third_position_variants()); a, b: row indices. Rate of a change = rare variants per
  #' codon of origin; each family is its own chain, two-fold families with one pair of rates,
  #' four-fold with twelve. excess = observed - predicted: what the mutation rates of these
  #' genes leave unexplained. Intervals resample genes, with the same genes in both parts.
  fam <- data.table::as.data.table(fam); ch <- .codon_changes(fam); M <- .usage_measures(fam)
  cod <- substr(colnames(C), 1, 3)
  K <- vapply(fam$Codon, function(k) rowSums(C[, cod == k, drop = FALSE]), numeric(nrow(C)))
  X <- X[, ch$change, drop = FALSE]
  fams <- split(seq_len(nrow(fam)), fam$Family); cells <- lapply(fams, function(i) {
    j <- which(ch$from %chin% fam$Codon[i]); list(i = i, j = j, at = cbind(match(ch$from[j], fam$Codon[i]), match(ch$to[j], fam$Codon[i]))) })
  shares <- function(k, x) {
    v <- numeric(nrow(fam))
    for (z in cells) {
      q <- matrix(0, length(z$i), length(z$i)); q[z$at] <- (x[z$j] + 0.5) / k[z$i][z$at[, 1]]
      v[z$i] <- log(.stationary(q))
    }
    v
  }
  one <- function(W, g) { k <- crossprod(W, K[g, , drop = FALSE]); x <- crossprod(W, X[g, , drop = FALSE])
    list(obs = log(k + 0.5) %*% t(M), pred = t(vapply(seq_len(nrow(k)), function(i) shares(k[i, ], x[i, ]), numeric(nrow(fam)))) %*% t(M)) }
  both <- function(Wa, Wb) { A <- one(Wa, a); Z <- one(Wb, b); o <- A$obs - Z$obs; p <- A$pred - Z$pred; list(observed = o, predicted = p, excess = o - p) }
  est <- both(matrix(1, length(a), 1), matrix(1, length(b), 1)); set.seed(seed)
  bs <- both(stats::rmultinom(B, length(a), rep(1, length(a))), stats::rmultinom(B, length(b), rep(1, length(b))))
  out <- data.table::data.table(measure = rownames(M))
  for (n in names(est)) { q <- apply(bs[[n]], 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
    out[, (paste0(n, c("", "_lo", "_hi"))) := list(est[[n]][1, ], q[1, ], q[2, ])] }
  out[]
}

# ---- explicit mutation-selection model ---------------------------------------------------

.fixation_ratio <- function(S) {
  #' Fixation probability of a mutation with scaled coefficient S over that of a neutral one:
  #' h(S) = S / (1 - exp(-S)), h(0) = 1 (Yang & Nielsen 2008, eq. 1).
  ifelse(abs(S) < 1e-8, 1 + S / 2, S / (-expm1(-S)))
}

.codon_fitness <- function(q, share, tol = 1e-8, max_iter = 100L) {
  #' Scaled fitness F of the codons of one family, mean 0, such that the chain with rates
  #' q[i, j] h(F[j] - F[i]) has the observed shares as its equilibrium. For reversible
  #' mutation this is log(share) - log(mutation equilibrium) (their eq. 4); measured rates
  #' are not exactly reversible, so it is solved.
  Fj <- numeric(length(share)); target <- log(share / sum(share))
  for (k in seq_len(max_iter)) {
    step <- target - log(.stationary(q * .fixation_ratio(outer(Fj, Fj, function(i, j) j - i))))
    Fj <- Fj + step
    if (max(abs(step - mean(step))) < tol) break
  }
  Fj - mean(Fj)
}

mutation_selection_by_group <- function(C, X, group, B = 200L, seed = 20500L, fam = codon_families()) {
  #' The mutation-selection model of codon usage (FMutSel, Yang & Nielsen 2008) fitted to
  #' one species, by group of genes. They estimate mutation and fitness together from
  #' substitutions between species, with one set of mutation rates for all sites. Here each
  #' codon change has its own rate, read from the rare variants at those codons (X, see
  #' rare_third_position_variants()), and fitness is what the codon shares (C) need on top.
  #' F is in units of 4Nes for a diploid (their 2N counts chromosomes).
  #' Returns codons (group, Family, Codon, F, lo, hi) and measures (group, measure, and for
  #' "usage", "mutation" and "fitness" the value with 95% intervals over genes).
  fam <- data.table::as.data.table(fam); ch <- .codon_changes(fam); M <- .usage_measures(fam)
  cod <- substr(colnames(C), 1, 3)
  K <- vapply(fam$Codon, function(k) rowSums(C[, cod == k, drop = FALSE]), numeric(nrow(C))); X <- X[, ch$change, drop = FALSE]
  cells <- lapply(split(seq_len(nrow(fam)), fam$Family), function(i) { j <- which(ch$from %chin% fam$Codon[i])
    list(i = i, j = j, at = cbind(match(ch$from[j], fam$Codon[i]), match(ch$to[j], fam$Codon[i]))) })
  solve_all <- function(k, x) {
    v <- matrix(0, 3, nrow(fam))
    for (z in cells) {
      n <- k[z$i] + 0.5; q <- matrix(0, length(z$i), length(z$i)); q[z$at] <- (x[z$j] + 0.5) / n[z$at[, 1]]
      v[1, z$i] <- log(n / sum(n)); v[2, z$i] <- log(.stationary(q)); v[3, z$i] <- .codon_fitness(q, n)
    }
    v
  }
  set.seed(seed); group <- as.factor(group)
  res <- lapply(levels(group), function(g) {
    i <- which(group == g); W <- cbind(1, stats::rmultinom(B, length(i), rep(1, length(i))))
    k <- crossprod(W, K[i, , drop = FALSE]); x <- crossprod(W, X[i, , drop = FALSE])
    A <- vapply(seq_len(ncol(W)), function(b) solve_all(k[b, ], x[b, ]), matrix(0, 3, nrow(fam)))
    ci <- function(Z) { q <- apply(Z[, -1, drop = FALSE], 1, stats::quantile, c(0.025, 0.975)); list(Z[, 1], q[1, ], q[2, ]) }
    f <- ci(A[3, , ]); cd <- data.table::data.table(group = g, genes = length(i), fam[, .(Family, Codon)], F = f[[1]], lo = f[[2]], hi = f[[3]])
    ms <- data.table::data.table(group = g, genes = length(i), measure = rownames(M))
    for (n in 1:3) { m <- ci(M %*% A[n, , ]); nm <- c("usage", "mutation", "fitness")[n]; ms[, (paste0(nm, c("", "_lo", "_hi"))) := m] }
    list(cd, ms)
  })
  list(codons = data.table::rbindlist(lapply(res, `[[`, 1)), measures = data.table::rbindlist(lapply(res, `[[`, 2)))
}
