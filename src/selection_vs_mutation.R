# ---------------------------------------------------------------------------
# Selection vs mutation at 4-fold sites (adversarial review, 2026-11-18/19)
# ---------------------------------------------------------------------------
# The C-vs-rest two-allele model treats G like A and T. The review showed that
# G is favoured too, that part of the C-content gradient is mutational, and that
# the divergence turnover test cannot exclude a mutation-bias mixture. These
# functions separate the pieces with statistics that do not depend on the
# preferred-codon call:
#   polarise_fourfold()          ancestral base = M. jungermannioides = M. glabratus
#   sfs_direction_slopes()       selection from the unfolded spectrum: logistic
#                                slope of P(derived allele is the strong one | DAF);
#                                mutation moves only the intercept (the slope is
#                                ~ S = 4Ns under PRF), shape changes cancel
#   decompose_composition()      log-odds of C and of G against W (A+T) at 4-fold
#                                sites, split into mutational log-odds (rare
#                                variants, DAF <= 5%) and selection (the rest);
#                                weak-mutation equilibrium: ln(X/W) = m_X + S_X
#   turnover_by_context()        Fig 7D split by CpG context, A/G/T and A<->T
#                                yardsticks, exact Wright predictions
#   pi_d_by_site_class()         pi/d for C, C/W, G/W, A/T, A/G/T and introns
#                                (fixed differences), the controls for pi/d
# Grouping: S_Wright bins or expression categories (0.4 wide, top pooled at 2.4).

.acgt <- c("A", "C", "G", "T")

.groups <- function(meta, by) {
  m <- data.table::as.data.table(meta)
  if (by == "S") {
    m[, grp := cut(S, c(-Inf, 0.25, 0.5, 0.75, 1, 1.5, Inf), right = FALSE)]
  } else {
    m[, grp := cut(Mean_Log10_Exp, c(-Inf, 0.2, 0.6, 1.0, 1.4, 1.8, 2.2, Inf),
                   labels = c("0.0", "0.4", "0.8", "1.2", "1.6", "2.0", "2.4+"))]
  }
  m[!is.na(grp), .(Gene, grp)]
}

polarise_fourfold <- function(pop_sites, div_sites) {
  #' Per 4-fold site: line counts, ancestral base (both outgroups agree) and, for
  #' biallelic sites carrying the ancestral base, the derived base and its frequency.
  x <- merge(data.table::as.data.table(pop_sites)[, .(Gene, pos3, ref3, n, A, C, G, T, n_alleles, next_base)],
             data.table::as.data.table(div_sites)[, .(Gene, Pos, r = Ref, J = JUNG1_base, K = KONZA_base)],
             by.x = c("Gene", "pos3"), by.y = c("Gene", "Pos"))[ref3 == r]
  x[, anc := data.table::fifelse(J %chin% .acgt & J == K, J, NA_character_)]
  x[, ac := data.table::fcase(anc == "A", A, anc == "C", C, anc == "G", G, anc == "T", T)]
  x[, der := NA_character_]
  b2 <- x[, !is.na(anc) & n_alleles == 2L & ac > 0L & ac < n]
  x[b2, der := data.table::fcase(anc != "A" & A > 0L, "A", anc != "C" & C > 0L, "C",
                                 anc != "G" & G > 0L, "G", default = "T")]
  x[, daf := data.table::fifelse(is.na(der), NA_real_, (n - ac) / n)]
  x[, c("r", "J", "K") := NULL]
  x[]
}

# ---- selection from the unfolded spectrum -----------------------------------

.slope_pairs <- list(`W->C` = list(fav = c("A>C", "T>C"), unf = c("C>A", "C>T")),
                     `W->G` = list(fav = c("A>G", "T>G"), unf = c("G>A", "G>T")),
                     `G->C` = list(fav = "G>C", unf = "C>G"),
                     `T->A (control)` = list(fav = "T>A", unf = "A>T"))

sfs_direction_slopes <- function(pol, meta, by = c("S", "expression"), n_boot = 200L, seed = 1L) {
  #' Logistic slope of P(derived allele is the favoured one | DAF), per direction
  #' pair and group, with 95% intervals from resampling genes.
  by <- match.arg(by); set.seed(seed)
  s <- merge(pol[!is.na(der), .(Gene, dir = paste0(anc, ">", der), daf)], .groups(meta, by), by = "Gene")
  fit <- function(d) {
    if (nrow(d) < 200 || length(unique(d$y)) < 2) return(NA_real_)
    stats::glm.fit(cbind(1, d$daf), d$y, family = stats::binomial())$coefficients[2]
  }
  out <- list()
  for (k in names(.slope_pairs)) {
    pr <- .slope_pairs[[k]]
    d <- s[dir %chin% c(pr$fav, pr$unf)]
    d[, y := as.integer(dir %chin% pr$fav)]
    for (gname in levels(droplevels(d$grp))) {
      dg <- d[grp == gname]
      gi <- split(seq_len(nrow(dg)), dg$Gene)
      bt <- replicate(n_boot, fit(dg[unlist(gi[sample.int(length(gi), length(gi), TRUE)], use.names = FALSE)]))
      out[[length(out) + 1]] <- data.table::data.table(
        grouping = by, group = gname, pair = k, sites = nrow(dg), slope = fit(dg),
        lo = stats::quantile(bt, 0.025, na.rm = TRUE), hi = stats::quantile(bt, 0.975, na.rm = TRUE))
    }
  }
  r <- data.table::rbindlist(out)
  r[, group := factor(group, levels = levels(.groups(meta, by)$grp))]
  r[order(pair, group)]
}

# ---- composition split into mutation and selection -----------------------------

decompose_composition <- function(pol, meta, intron_comp, by = c("S", "expression"),
                                  rare_max = 0.05, n_boot = 500L, seed = 1L) {
  #' Per group: composition log-odds L_X = ln(X/W) (X = C or G; W = A+T; mean line
  #' frequencies), the intronic baseline ln(X0/W0), the mutational log-odds
  #' m_X = ln(rate W->X / rate X->W) from rare polarised variants (DAF <= rare_max,
  #' per ancestral site), and the selection component S_X = L_X - m_X. Also the
  #' C-over-G versions and the coding-strand asymmetries A->T/T->A and C->T/G->A.
  by <- match.arg(by); set.seed(seed)
  ic <- data.table::fread(intron_comp)
  c0 <- ic[, sum(q_pref_C * n_sites) / sum(n_sites)]; g0 <- ic[, sum(q_pref_G * n_sites) / sum(n_sites)]
  w0 <- 1 - c0 - g0
  x <- merge(pol, .groups(meta, by), by = "Gene")
  x[, rare := !is.na(der) & daf <= rare_max]
  g <- x[, .(grp = grp[1], fC = sum(C / n), fG = sum(G / n), fW = sum((A + T) / n),
             aA = sum(anc == "A", na.rm = TRUE), aC = sum(anc == "C", na.rm = TRUE),
             aG = sum(anc == "G", na.rm = TRUE), aT = sum(anc == "T", na.rm = TRUE),
             WC = sum(rare & anc %chin% c("A", "T") & der == "C"), CW = sum(rare & anc == "C" & der %chin% c("A", "T")),
             WG = sum(rare & anc %chin% c("A", "T") & der == "G"), GW = sum(rare & anc == "G" & der %chin% c("A", "T")),
             GC = sum(rare & anc == "G" & der == "C"), CG = sum(rare & anc == "C" & der == "G"),
             AT = sum(rare & anc == "A" & der == "T"), TA = sum(rare & anc == "T" & der == "A"),
             CT = sum(rare & anc == "C" & der == "T"), GA = sum(rare & anc == "G" & der == "A")), by = Gene]
  st <- function(s) {
    S <- function(v) sum(s[[v]])
    L_C <- log(S("fC") / S("fW")); L_G <- log(S("fG") / S("fW"))
    m_C <- log((S("WC") / (S("aA") + S("aT"))) / (S("CW") / S("aC")))
    m_G <- log((S("WG") / (S("aA") + S("aT"))) / (S("GW") / S("aG")))
    m_CG <- log((S("GC") / S("aG")) / (S("CG") / S("aC")))
    c(L_C = L_C, L_G = L_G, base_C = L_C - log(c0 / w0), base_G = L_G - log(g0 / w0),
      m_C = m_C, m_G = m_G, sel_C = L_C - m_C, sel_G = L_G - m_G,
      L_CG = L_C - L_G, m_CG = m_CG, sel_CG = (L_C - L_G) - m_CG,
      AT_over_TA = (S("AT") / S("aA")) / (S("TA") / S("aT")),
      CT_over_GA = (S("CT") / S("aC")) / (S("GA") / S("aG")))
  }
  lv <- levels(droplevels(g$grp))
  out <- list()
  for (k in lv) {
    s <- g[grp == k]
    e <- st(s)
    b <- replicate(n_boot, st(s[sample.int(nrow(s), nrow(s), TRUE)]))
    out[[k]] <- data.table::data.table(grouping = by, group = k, genes = nrow(s), stat = names(e), est = e,
                                       lo = apply(b, 1, stats::quantile, 0.025, na.rm = TRUE),
                                       hi = apply(b, 1, stats::quantile, 0.975, na.rm = TRUE))
  }
  r <- data.table::rbindlist(out)
  r[, group := factor(group, levels = lv)]
  attr(r, "intron_baseline") <- c(C = c0, G = g0, W = w0)
  r[]
}

# ---- Fig 7D by CpG context -----------------------------------------------------

turnover_by_context <- function(pop_sites, div_sites, meta, U, V, taxon, t = NULL,
                                S_breaks = c(-Inf, 0, 0.25, 0.5, 0.75, 1, 1.5, 2, Inf),
                                min_sites = 20L, n_boot = 500L, seed = 1L) {
  #' The turnover test for all 4-fold sites, for those whose next base is G (C there
  #' forms a CpG) and for the rest, against the A/G/T and A<->T yardsticks. Wright
  #' (exact, fixed differences) is read at the S implied by each context's own
  #' measured C content, scaled to the same S = 0 reference as the data.
  set.seed(seed)
  grid <- seq(-6, 9, by = 0.002); qg <- .wright_Q_kummer(grid, U, V)
  invS <- function(q) stats::approx(qg, grid, xout = q, ties = mean)$y
  x <- merge(data.table::as.data.table(pop_sites)[, .(Gene, pos3, ref3, n, A, C, G, T, next_base)],
             data.table::as.data.table(div_sites)[, .(Gene, Pos, r = Ref, o = get(paste0(taxon, "_base")))],
             by.x = c("Gene", "pos3"), by.y = c("Gene", "Pos"))[ref3 == r & o %chin% .acgt]
  x[, `:=`(oc = data.table::fcase(o == "A", A, o == "C", C, o == "G", G, o == "T", T), noC = C == 0L,
           W = C == 0L & G == 0L)]
  m <- data.table::as.data.table(meta)[, .(Gene, S)]
  res <- list()
  for (ctx in c("all", "CpG (next base G)", "non-CpG")) {
    y <- if (ctx == "all") x else if (startsWith(ctx, "CpG")) x[next_base == "G"] else x[next_base != "G"]
    g <- y[, .(n4 = .N, QIM = sum(C / n), Qo = sum(o == "C"),
               dC = sum((o == "C" & C == 0L) | (o != "C" & C == n)),
               nN = sum(noC & o != "C"), dN = sum(noC & o != "C" & oc == 0L),
               fA = sum((A / n)[noC & o != "C"]), fG = sum((G / n)[noC & o != "C"]), fT = sum((T / n)[noC & o != "C"]),
               oA = sum(noC & o == "A"), oG = sum(noC & o == "G"), oT = sum(noC & o == "T"),
               nW = sum(W & o %chin% c("A", "T")), dW = sum(W & o %chin% c("A", "T") & oc == 0L),
               wA = sum((A / n)[W & o %chin% c("A", "T")]), wT = sum((T / n)[W & o %chin% c("A", "T")]),
               owA = sum(W & o == "A"), owT = sum(W & o == "T")), by = Gene]
    g <- merge(g, m, by = "Gene")[is.finite(S) & n4 >= min_sites %/% 2]
    g[, Sbin := cut(S, S_breaks, right = FALSE)]
    bins <- levels(droplevels(g$Sbin)); idx <- lapply(bins, function(b) which(g$Sbin == b))
    mS <- vapply(idx, function(i) mean(g$S[i]), 0); w0 <- -mS[1] / (mS[2] - mS[1])
    xS <- vapply(idx, function(i) invS(sum(g$QIM[i]) / sum(g$n4[i])), 0)
    for (yard in c("A/G/T", "A<->T")) {
      st <- function(i) {
        s <- function(v) sum(g[[v]][i])
        QI <- s("QIM") / s("n4"); Qo <- s("Qo") / s("n4")
        tC <- (s("dC") / s("n4")) / (QI * (1 - Qo) + Qo * (1 - QI))
        nr <- if (yard == "A/G/T") {
          fr <- c(s("fA"), s("fG"), s("fT")) / s("nN"); fo <- c(s("oA"), s("oG"), s("oT")) / s("nN")
          (s("dN") / s("nN")) / (1 - sum(fr * fo))
        } else {
          fr <- c(s("wA"), s("wT")) / s("nW"); fo <- c(s("owA"), s("owT")) / s("nW")
          (s("dW") / s("nW")) / (1 - sum(fr * fo))
        }
        tC / nr
      }
      rel <- function(v) v / ((1 - w0) * v[1] + w0 * v[2])
      est <- rel(vapply(idx, st, 0))
      bt <- replicate(n_boot, rel(vapply(idx, function(i) st(i[sample.int(length(i), length(i), TRUE)]), 0)))
      ex <- if (is.null(t)) NA_real_ else rel(vapply(xS, function(s) wright_fixed_per_opportunity_exact(s, t, U, V), 0))
      res[[length(res) + 1]] <- data.table::data.table(
        Outgroup = taxon, context = ctx, yardstick = yard, Sbin = bins, n_genes = lengths(idx),
        S = mS, S_measured = xS, turnover = est, lo = apply(bt, 1, stats::quantile, 0.025),
        hi = apply(bt, 1, stats::quantile, 0.975), Wright_exact = ex)
    }
  }
  data.table::rbindlist(res)
}

# ---- pi/d by site class, the controls -------------------------------------------

pi_d_by_site_class <- function(pop_sites, div_sites, intron_comp, meta, taxon,
                               S_breaks = c(-Inf, 0, 0.25, 0.5, 0.75, 1, 1.5, 2, Inf),
                               min_intron = 200L, n_boot = 500L, seed = 1L) {
  #' pi/d (fixed differences) by S bin, relative to S = 0, for the C system, the
  #' allele classes C/W, G/W and A/T (sites carrying only those bases), A/G/T, and
  #' the introns of the same genes (genes with >= min_intron aligned intronic
  #' sites). Under the C-only model only C-involving classes should rise; under
  #' strong-vs-weak selection C/W and G/W rise and A/T does not; a gene-level
  #' process (Ne, depth) moves introns with them.
  set.seed(seed)
  h <- function(k, n) 2 * k * (n - k) / (n * (n - 1))
  x <- merge(data.table::as.data.table(pop_sites)[, .(Gene, pos3, ref3, n, A, C, G, T)],
             data.table::as.data.table(div_sites)[, .(Gene, Pos, r = Ref, o = get(paste0(taxon, "_base")))],
             by.x = c("Gene", "pos3"), by.y = c("Gene", "Pos"))[ref3 == r & o %chin% .acgt]
  x[, oc := data.table::fcase(o == "A", A, o == "C", C, o == "G", G, o == "T", T)]
  x[, `:=`(cw = G == 0L & o != "G", gw = C == 0L & o != "C", at = C == 0L & G == 0L & o %chin% c("A", "T"))]
  g <- x[, .(n4 = .N, piC = sum(h(C, n)), dC = sum((o == "C" & C == 0L) | (o != "C" & C == n)),
             nCW = sum(cw), piCW = sum(h(C, n)[cw]), dCW = sum(cw & ((o == "C" & C == 0L) | (o != "C" & C == n))),
             nGW = sum(gw), piGW = sum(h(G, n)[gw]), dGW = sum(gw & ((o == "G" & G == 0L) | (o != "G" & G == n))),
             nAT = sum(at), piAT = sum(h(A, n)[at]), dAT = sum(at & oc == 0L),
             piAGT = sum((n / (n - 1) * (1 - ((A / n)^2 + (G / n)^2 + (T / n)^2)))[gw]),
             dAGT = sum(gw & oc == 0L)), by = Gene]
  im <- data.table::fread(intron_comp)
  if (!all(c("n_out", "fixed_sub") %in% names(im)))
    stop("[pi_d_by_site_class] ", intron_comp, " lacks fixed-difference columns")
  im <- im[, .(Gene, nI = n_out, nIp = n_sites, piI = pi_total * n_sites, dI = fixed_sub)]
  g <- merge(merge(g, im, by = "Gene"), data.table::as.data.table(meta)[, .(Gene, S)], by = "Gene")
  g <- g[is.finite(S) & n4 >= 20 & nAT >= 5 & nI >= min_intron]
  g[, Sbin := cut(S, S_breaks, right = FALSE)]
  st <- function(s) {
    r <- function(p, np, d, nd) (sum(s[[p]]) / sum(s[[np]])) / (sum(s[[d]]) / sum(s[[nd]]))
    c(`C system` = r("piC", "n4", "dC", "n4"), `C/W` = r("piCW", "nCW", "dCW", "nCW"),
      `G/W` = r("piGW", "nGW", "dGW", "nGW"), `A/T` = r("piAT", "nAT", "dAT", "nAT"),
      `A/G/T` = r("piAGT", "nGW", "dAGT", "nGW"), Introns = r("piI", "nIp", "dI", "nI"))
  }
  bins <- levels(droplevels(g$Sbin)); idx <- lapply(bins, function(b) which(g$Sbin == b))
  mS <- vapply(idx, function(i) mean(g$S[i]), 0); w0 <- -mS[1] / (mS[2] - mS[1])
  rel <- function(m) m / ((1 - w0) * m[, 1] + w0 * m[, 2])
  est <- rel(sapply(idx, function(i) st(g[i])))
  bt <- replicate(n_boot, rel(sapply(idx, function(i) st(g[i[sample.int(length(i), length(i), TRUE)]]))))
  data.table::rbindlist(lapply(rownames(est), function(k) data.table::data.table(
    Outgroup = taxon, class = k, Sbin = bins, n_genes = lengths(idx), S = mS, pi_over_d = est[k, ],
    lo = apply(bt[k, , ], 1, stats::quantile, 0.025, na.rm = TRUE),
    hi = apply(bt[k, , ], 1, stats::quantile, 0.975, na.rm = TRUE))))
}

# ---- plots -----------------------------------------------------------------

plot_sfs_slopes <- function(tab) {
  #' Selection from the unfolded spectrum by group; one line per direction pair.
  suppressPackageStartupMessages(require(ggplot2))
  d <- data.table::as.data.table(tab)
  d[, x := as.numeric(group) + (as.numeric(factor(pair)) - 2.5) * 0.08]
  ggplot(d, aes(x, slope, colour = pair)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.06, linewidth = 0.45) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.8) +
    scale_x_continuous(breaks = seq_along(levels(d$group)), labels = levels(d$group)) +
    scale_colour_brewer(palette = "Dark2", name = NULL) +
    labs(x = if (d$grouping[1] == "S") expression(S[Wright] * " bin") else
           expression("Expression level category (log"[10] * ")"),
         y = "Selection from the unfolded spectrum (slope)") +
    theme_custom() + theme(legend.position = "top", axis.text.x = element_text(angle = 0, hjust = 0.5))
}

plot_decomposition <- function(tab) {
  #' Composition log-odds against W split into mutation (rare variants) and
  #' selection, for C, G and C over G, by group.
  suppressPackageStartupMessages(require(ggplot2))
  d <- data.table::as.data.table(tab)[stat %chin% c("L_C", "m_C", "sel_C", "L_G", "m_G", "sel_G", "L_CG", "m_CG", "sel_CG")]
  d[, base := data.table::fcase(stat %chin% c("L_C", "m_C", "sel_C"), "C vs A/T",
                                stat %chin% c("L_G", "m_G", "sel_G"), "G vs A/T", default = "C vs G")]
  d[, part := data.table::fcase(startsWith(stat, "L_"), "Composition (log-odds)",
                                startsWith(stat, "m_"), "Mutation (rare variants)", default = "Selection (difference)")]
  d[, base := factor(base, levels = c("C vs A/T", "G vs A/T", "C vs G"))]
  ggplot(d, aes(as.numeric(group), est, colour = part)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08, linewidth = 0.45) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.8) +
    facet_wrap(~ base, scales = "free_y") +
    scale_x_continuous(breaks = seq_along(levels(d$group)), labels = levels(d$group)) +
    scale_colour_brewer(palette = "Set1", name = NULL) +
    labs(x = if (d$grouping[1] == "S") expression(S[Wright] * " bin") else
           expression("Expression level category (log"[10] * ")"), y = "Log-odds") +
    theme_custom() + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
}

# ---------------------------------------------------------------------------
# The reframe analyses (ground truth of 2026-11-19, pipeline functions since
# 2026-11-26). Scripts and reference outputs of the first run:
# miscellanea_code/ground_truth_2026-11-19/.
# ---------------------------------------------------------------------------

.join_sites <- function(pop_sites, div_sites) {
  # 4-fold sites with the lines' counts and both outgroup bases, reference agreeing.
  x <- merge(data.table::as.data.table(pop_sites)[, .(Gene, pos3, ref3, n, A, C, G, T, n_alleles)],
             data.table::as.data.table(div_sites)[, .(Gene, Pos, r = Ref, J = JUNG1_base, K = KONZA_base)],
             by.x = c("Gene", "pos3"), by.y = c("Gene", "Pos"))[ref3 == r]
  x[, r := NULL]
  x[]
}

two_force_composition <- function(pol, meta, intron_comp, n_boot = 500L, seed = 7L,
                                  trough = c(1.4, 2.0), top_min = 2.4,
                                  baseline = c("genome", "gene"), min_intron_sites = 200L) {
  #' Selection for C and for G separately: log-odds of C and of G against W
  #' (A+T) at 4-fold sites (mean line frequencies), minus the intronic log-odds
  #' (genome-wide intron baseline). S_C is C over W, S_G is G over W, C_over_G
  #' the difference. C over G is GC-conservative, so GC-biased gene conversion
  #' cannot produce it (Galtier et al. 2018, MBE 35:1092); the strong-over-weak
  #' components can. By S_Wright bin and by 0.2-wide expression category (top
  #' pooled at 2.6), genes with >= 20 4-fold sites, intervals from resampling
  #' genes within the group.
  #' Attribute "top_minus_trough": each quantity at expression >= top_min minus
  #' its value through the trough (expression in `trough`), gene bootstrap.
  #' baseline = "gene": each group's baseline is the intronic composition of its
  #' own genes (genes with >= min_intron_sites intronic sites only), so a
  #' mutation bias that differs between groups of genes cancels group by group
  #' instead of being read as selection.
  baseline <- match.arg(baseline)
  set.seed(seed)
  ic <- data.table::fread(intron_comp)
  c0 <- ic[, sum(q_pref_C * n_sites) / sum(n_sites)]; g0 <- ic[, sum(q_pref_G * n_sites) / sum(n_sites)]
  w0 <- 1 - c0 - g0
  g <- data.table::as.data.table(pol)[, .(C = sum(C / n), G = sum(G / n), n4 = .N), by = Gene]
  g <- merge(g, data.table::as.data.table(meta)[, .(Gene, S, E = Mean_Log10_Exp)], by = "Gene")[
    n4 >= 20 & is.finite(S) & is.finite(E)]
  g[, W := n4 - C - G]
  if (baseline == "gene") {
    g <- merge(g, ic[n_sites >= min_intron_sites, .(Gene, nI = n_sites, cI = q_pref_C * n_sites,
                                                     gI = q_pref_G * n_sites)], by = "Gene")
  }
  agg <- function(s) { C <- sum(s$C); G <- sum(s$G); W <- sum(s$W)
    if (baseline == "gene") { c0 <- sum(s$cI) / sum(s$nI); g0 <- sum(s$gI) / sum(s$nI); w0 <- 1 - c0 - g0 }
    c(S_C = log(C / W) - log(c0 / w0), S_G = log(G / W) - log(g0 / w0), C_over_G = log(C / G) - log(c0 / g0)) }
  g[, `:=`(Sbin = cut(S, c(-Inf, 0, 0.25, 0.5, 0.75, 1, 1.5, 2, Inf), right = FALSE),
           Ecat = pmin(round(round(E / 0.2) * 0.2, 1), 2.6))]
  one <- function(grouping, grp_col) {
    lv <- if (is.factor(g[[grp_col]])) levels(droplevels(g[[grp_col]])) else sort(unique(g[[grp_col]]))
    data.table::rbindlist(lapply(lv, function(k) {
      s <- g[get(grp_col) == k]
      e <- agg(s); b <- replicate(n_boot, agg(s[sample.int(nrow(s), nrow(s), TRUE)]))
      data.table::data.table(grouping = grouping, baseline = baseline, group = as.character(k), genes = nrow(s),
                             stat = names(e), est = e,
                             lo = apply(b, 1, stats::quantile, 0.025), hi = apply(b, 1, stats::quantile, 0.975))
    }))
  }
  out <- rbind(one("S", "Sbin"), one("expression", "Ecat"))
  tr <- g[Ecat >= trough[1] & Ecat <= trough[2]]; tp <- g[Ecat >= top_min]
  d <- function(a, b) agg(a) - agg(b)
  bt <- replicate(n_boot * 2L, d(tp[sample.int(nrow(tp), nrow(tp), TRUE)], tr[sample.int(nrow(tr), nrow(tr), TRUE)]))
  e <- d(tp, tr)
  attr(out, "top_minus_trough") <- data.table::data.table(
    stat = names(e), est = e, lo = apply(bt, 1, stats::quantile, 0.025), hi = apply(bt, 1, stats::quantile, 0.975),
    top_genes = nrow(tp), trough_genes = nrow(tr))
  attr(out, "intron_baseline") <- c(C = c0, G = g0, W = w0)
  out[]
}

diversity_hump_check <- function(pop_sites, div_sites, intron_comp, theta_C, theta_SW = 0.05,
                                 n_bins = 8L, n_boot = 400L, seed = 23L, rare_max = 0.05) {
  #' Does selection on codon usage raise synonymous diversity (McVean &
  #' Charlesworth 1999), once mutation bias is allowed to vary among genes?
  #' Genes are binned on the composition of one half of their 4-fold sites
  #' (alternating positions) and everything else is measured on the other half,
  #' so the binning variable and the measured diversity share no sampling error.
  #' Per bin: mutation bias m from rare polarized variants (DAF <= rare_max), the
  #' selection S_sel that gives the observed composition at that bias (full
  #' Wright inversion), Wright's pi at (S_sel, m) and the no-selection
  #' counterfactual pi(0, m), against observed pi raw and per unit of three
  #' gene-level neutral yardsticks (A<->T pi, intronic pi, A<->T divergence).
  #' Systems: "C" (C vs not-C, the paper's) and "SW" (C+G vs A+T). theta is the
  #' total scaled mutation rate (U + V); m sets its split.
  set.seed(seed)
  x <- .join_sites(pop_sites, div_sites)
  data.table::setorder(x, Gene, pos3)
  x[, half := ifelse(seq_len(.N) %% 2L == 1L, "A", "B"), by = Gene]
  x[, anc := data.table::fifelse(J %chin% .acgt & J == K, J, NA_character_)]
  x[, ac := data.table::fcase(anc == "A", A, anc == "C", C, anc == "G", G, anc == "T", T)]
  x[, der := NA_character_]
  b2 <- x[, !is.na(anc) & n_alleles == 2L & ac > 0L & ac < n]
  x[b2, der := data.table::fcase(anc != "A" & A > 0L, "A", anc != "C" & C > 0L, "C",
                                 anc != "G" & G > 0L, "G", default = "T")]
  x[, rare := !is.na(der) & (n - ac) <= floor(rare_max * n)]
  h <- function(k, n) 2 * k * (n - k) / (n * (n - 1))
  x[, `:=`(Sb = C + G, wat = C == 0L & G == 0L)]
  x[, oc := data.table::fcase(J == "A", A, J == "C", C, J == "G", G, J == "T", T)]
  g <- x[, .(n = .N, fC = sum(C / n), fS = sum(Sb / n), piC = sum(h(C, n)), piSW = sum(h(Sb, n)),
             nAT = sum(wat), piAT = sum(h(A, n)[wat]),
             nATd = sum(wat & J %chin% c("A", "T")), dAT = sum(wat & J %chin% c("A", "T") & oc == 0L),
             wA = sum((A / n)[wat & J %chin% c("A", "T")]), wT = sum((T / n)[wat & J %chin% c("A", "T")]),
             owA = sum(wat & J == "A"), owT = sum(wat & J == "T"),
             a_notC = sum(!is.na(anc) & anc != "C"), a_C = sum(!is.na(anc) & anc == "C"),
             a_W = sum(anc %chin% c("A", "T")), a_S = sum(anc %chin% c("C", "G")),
             toC = sum(rare & anc != "C" & der == "C"), fromC = sum(rare & anc == "C"),
             toS = sum(rare & anc %chin% c("A", "T") & der %chin% c("C", "G")),
             fromS = sum(rare & anc %chin% c("C", "G") & der %chin% c("A", "T"))), by = .(Gene, half)]
  oth <- g[, .(Gene, half = ifelse(half == "A", "B", "A"), m_n = n, oC = fC / n, oS = fS / n)]
  g <- merge(g, oth[m_n >= 10], by = c("Gene", "half"))[n >= 10]
  ip <- data.table::fread(intron_comp)[n_sites >= 100, .(Gene, piI = pi_total * n_sites / 2, nI = n_sites / 2)]
  g <- merge(g, ip, by = "Gene", all.x = TRUE)
  grid <- seq(-6, 9, by = 0.005)
  analyse <- function(sys, theta, nb) {
    if (sys == "C") { g[, bv := oC]; tot <- "fC"; pin <- "piC"; to <- "toC"; fr <- "fromC"; ato <- "a_notC"; afr <- "a_C" }
    else            { g[, bv := oS]; tot <- "fS"; pin <- "piSW"; to <- "toS"; fr <- "fromS"; ato <- "a_W"; afr <- "a_S" }
    br <- unique(stats::quantile(g$bv, seq(0, 1, length.out = n_bins + 1L)))
    g[, bin := cut(bv, br, include.lowest = TRUE, labels = FALSE)]
    st <- function(s) {
      q  <- sum(s[[tot]]) / sum(s$n)
      m  <- log((sum(s[[to]]) / sum(s[[ato]])) / (sum(s[[fr]]) / sum(s[[afr]])))
      V  <- theta * exp(m) / (1 + exp(m)); U <- theta - V
      qg <- .wright_Q_kummer(grid, U, V)
      Ssel <- stats::approx(qg, grid, xout = q, ties = mean)$y
      atd <- (sum(s$dAT) / sum(s$nATd)) / (1 - (sum(s$wA) / sum(s$nATd)) * (sum(s$owA) / sum(s$nATd)) -
                                           (sum(s$wT) / sum(s$nATd)) * (sum(s$owT) / sum(s$nATd)))
      si <- s[is.finite(piI)]
      c(Q = q, m = m, S_sel = Ssel, pi = sum(s[[pin]]) / sum(s$n),
        W = wright_pi_2allele(Ssel, U, V), M0 = wright_pi_2allele(0, U, V),
        piAT = sum(s$piAT) / sum(s$nAT), piI = sum(si$piI) / sum(si$nI), dAT = atd)
    }
    bins <- sort(unique(g$bin)); gi <- split(seq_len(nrow(g)), g$Gene)
    fullst <- function(rows) sapply(bins, function(b) st(g[rows[g$bin[rows] == b]]))
    rel <- function(e) {
      r1 <- function(k) e[k, ] / e[k, 1]
      rbind(obs_raw = r1("pi"), obs_per_piAT = r1("pi") / r1("piAT"), obs_per_piIntron = r1("pi") / r1("piI"),
            obs_per_dAT = r1("pi") / r1("dAT"), Wright = r1("W"), no_selection = r1("M0"))
    }
    e <- fullst(seq_len(nrow(g)))
    bt <- replicate(nb, rel(fullst(unlist(gi[sample.int(length(gi), length(gi), TRUE)], use.names = FALSE))))
    r <- rel(e)
    q <- function(k, p) apply(bt[k, , , drop = FALSE], 2, stats::quantile, p, na.rm = TRUE)
    data.table::rbindlist(lapply(rownames(r), function(k) data.table::data.table(
      system = sys, theta = theta, bin = bins, genes_halves = as.integer(table(factor(g$bin, levels = bins))),
      Q = e["Q", ], mut_logodds = e["m", ], S_sel = e["S_sel", ],
      quantity = k, rel_to_bin1 = r[k, ], lo = q(k, 0.025), hi = q(k, 0.975))))
  }
  out <- rbind(analyse("C", theta_C, n_boot), analyse("SW", theta_SW, n_boot))
  # Sensitivity of the two predictions to theta (estimates only).
  sens <- data.table::rbindlist(lapply(c(0.5, 2), function(f) rbind(
    analyse("C", theta_C * f, 2L)[quantity %in% c("Wright", "no_selection")][, theta_factor := f],
    analyse("SW", theta_SW * f, 2L)[quantity %in% c("Wright", "no_selection")][, theta_factor := f])))
  attr(out, "theta_sensitivity") <- sens[, .(system, theta_factor, theta, bin, S_sel, quantity, rel_to_bin1)]
  out[]
}

single_copy_check <- function(pop_sites, div_sites, meta, annotation_file, taxon = "JUNG1",
                              n_boot = 400L, seed = 6L) {
  #' Paralogs as an explanation for the rise of the neutral rate and of pi/d
  #' with S: repeat the comparison S in [1, 1.5) vs S < 0.25 on single-copy
  #' genes (PANTHER subfamily shared by no other gene, one primary transcript per
  #' locus; genes without a PANTHER hit excluded), next to all genes with a hit.
  #' Neutral rate: fixed A/G/T changes per opportunity at the same 4-fold sites.
  set.seed(seed)
  an <- data.table::fread(annotation_file, sep = "\t", quote = "")
  data.table::setnames(an, 1, "pacId")
  an <- unique(an[, .(Gene = sub("^MgIM767\\.", "", locusName), sf = sub("^.* ", "", Panther))][sf != ""], by = "Gene")
  an[, fam_size := .N, by = sf]
  x <- .join_sites(pop_sites, div_sites)
  x[, o := if (taxon == "JUNG1") J else K]
  x <- x[o %chin% .acgt]
  x[, `:=`(oc = data.table::fcase(o == "A", A, o == "C", C, o == "G", G, o == "T", T),
           pi_tot = n / (n - 1) * (1 - ((A / n)^2 + (C / n)^2 + (G / n)^2 + (T / n)^2)))]
  x[, agt := C == 0L & o != "C"]
  y <- merge(merge(x, data.table::as.data.table(meta)[, .(Gene, S)], by = "Gene"), an[, .(Gene, fam_size)], by = "Gene")
  g <- y[, .(fam = fam_size[1], S = S[1], n4 = .N, QI = sum(C / n), Qo = sum(o == "C"),
             dC = sum((o == "C" & C == 0L) | (o != "C" & C == n)), piC = sum(2 * C * (n - C) / (n * (n - 1))),
             nN = sum(agt), dN = sum(agt & oc == 0L), piN = sum(pi_tot[agt]),
             fA = sum((A / n)[agt]), fG = sum((G / n)[agt]), fT = sum((T / n)[agt]),
             oA = sum(agt & o == "A"), oG = sum(agt & o == "G"), oT = sum(agt & o == "T")), by = Gene][n4 >= 20]
  st <- function(s) {
    nr <- (sum(s$dN) / sum(s$nN)) / (1 - sum(c(sum(s$fA), sum(s$fG), sum(s$fT)) / sum(s$nN) *
                                             c(sum(s$oA), sum(s$oG), sum(s$oT)) / sum(s$nN)))
    QI <- sum(s$QI) / sum(s$n4); Qo <- sum(s$Qo) / sum(s$n4)
    c(neutral_rate = nr, turnover = (sum(s$dC) / sum(s$n4)) / (QI * (1 - Qo) + Qo * (1 - QI)) / nr,
      pi_d_C = (sum(s$piC) / sum(s$n4)) / (sum(s$dC) / sum(s$n4)),
      pi_d_AGT = (sum(s$piN) / sum(s$nN)) / (sum(s$dN) / sum(s$nN)))
  }
  cmp <- function(s) { lo <- s[S < 0.25]; hi <- s[S >= 1 & S < 1.5]; st(hi) / st(lo) }
  data.table::rbindlist(lapply(c("all genes with a PANTHER hit", "single-copy (subfamily of one)"), function(lab) {
    s <- if (startsWith(lab, "all")) g else g[fam == 1]
    e <- cmp(s); b <- replicate(n_boot, cmp(s[sample.int(nrow(s), nrow(s), TRUE)]))
    data.table::data.table(Outgroup = taxon, gene_set = lab, genes = nrow(s),
                           genes_low_S = sum(s$S < 0.25, na.rm = TRUE),
                           genes_high_S = sum(s$S >= 1 & s$S < 1.5, na.rm = TRUE),
                           quantity = names(e), high_over_low = e,
                           lo = apply(b, 1, stats::quantile, 0.025), hi = apply(b, 1, stats::quantile, 0.975))
  }))
}

sfs_slopes_misorientation <- function(pol, meta, by = c("S", "expression"), eps = c(0, 0.01, 0.02, 0.05),
                                      n_bins = 20L, n_boot = 200L, seed = 11L) {
  #' Sensitivity of the SFS-direction slopes to misidentified ancestral alleles.
  #' A misoriented site of the favored direction at derived frequency x is seen
  #' as the unfavored direction at 1 - x, and vice versa. With a misorientation
  #' rate eps, observed counts in mirrored DAF bins (b, b') are
  #'   F_b = (1 - eps) F*_b + eps U*_b',   U_b' = (1 - eps) U*_b' + eps F*_b,
  #' which is inverted for the true counts; the logistic slope is then fitted to
  #' the corrected binned counts (eps = 0 gives the binned, uncorrected slope).
  #' The bias can go either way. When the unfavored direction is the more common
  #' one (AT-biased mutation), misoriented unfavored variants at low frequency
  #' reappear as favored ones at high frequency and INFLATE the slope, so the
  #' correction lowers it; the size of the effect grows with that asymmetry.
  #' outgroup_disagreement() estimates eps per group.
  by <- match.arg(by); set.seed(seed)
  s <- merge(pol[!is.na(der), .(Gene, dir = paste0(anc, ">", der), daf)], .groups(meta, by), by = "Gene")
  brk <- seq(0, 1, length.out = n_bins + 1L); mid <- (brk[-1] + brk[-length(brk)]) / 2
  s[, bin := findInterval(daf, brk, rightmost.closed = TRUE, all.inside = TRUE)]
  fit_counts <- function(Fc, Uc, e) {
    mir <- rev(seq_len(n_bins))
    Ft <- ((1 - e) * Fc - e * Uc[mir]) / (1 - 2 * e); Ut <- ((1 - e) * Uc - e * Fc[mir]) / (1 - 2 * e)
    Ft <- pmax(Ft, 0); Ut <- pmax(Ut, 0); ok <- (Ft + Ut) > 0
    if (sum(ok) < 3) return(NA_real_)
    suppressWarnings(stats::glm.fit(cbind(1, mid[ok]), Ft[ok] / (Ft[ok] + Ut[ok]),
                                    weights = (Ft + Ut)[ok], family = stats::binomial())$coefficients[2])
  }
  counts <- function(d) {
    Fc <- tabulate(d$bin[d$y == 1L], n_bins); Uc <- tabulate(d$bin[d$y == 0L], n_bins)
    list(F = Fc, U = Uc)
  }
  out <- list()
  for (k in names(.slope_pairs)) {
    pr <- .slope_pairs[[k]]
    d <- s[dir %chin% c(pr$fav, pr$unf)]
    d[, y := as.integer(dir %chin% pr$fav)]
    for (gname in levels(droplevels(d$grp))) {
      dg <- d[grp == gname]; gi <- split(seq_len(nrow(dg)), dg$Gene)
      cc <- counts(dg)
      bt <- replicate(n_boot, { ii <- unlist(gi[sample.int(length(gi), length(gi), TRUE)], use.names = FALSE)
                                counts(dg[ii]) }, simplify = FALSE)
      for (e in eps) {
        b <- vapply(bt, function(z) fit_counts(z$F, z$U, e), numeric(1))
        out[[length(out) + 1L]] <- data.table::data.table(
          grouping = by, group = gname, pair = k, eps = e, sites = nrow(dg), slope = fit_counts(cc$F, cc$U, e),
          lo = stats::quantile(b, 0.025, na.rm = TRUE), hi = stats::quantile(b, 0.975, na.rm = TRUE))
      }
    }
  }
  r <- data.table::rbindlist(out)
  r[, group := factor(group, levels = levels(.groups(meta, by)$grp))]
  r[order(pair, eps, group)]
}

outgroup_disagreement <- function(pop_sites, div_sites, meta, by = c("S", "expression")) {
  #' How often the two outgroups disagree at segregating biallelic 4-fold sites,
  #' and how often they agree on a third base, by group. Polarization uses only
  #' sites where they agree on one of the two segregating bases; a trend in
  #' disagreement with S or expression would flag a trend in misorientation.
  #' eps_est: misorientation rate among polarized sites from the sites where
  #' both outgroups carry a third base. A substitution on the outgroup side
  #' lands on the other segregating base (a misorientation) in about one case
  #' of three and on a third base in two of three, so eps ~ third-base rate / 2
  #' (shared ancestral polymorphism that both outgroups sorted to the derived
  #' allele is not counted; with M. jungermannioides required to agree it needs a
  #' polymorphism older than that split).
  by <- match.arg(by)
  x <- .join_sites(pop_sites, div_sites)[n_alleles == 2L & J %chin% .acgt & K %chin% .acgt]
  x[, seg2 := (A > 0L) + (C > 0L) + (G > 0L) + (T > 0L) == 2L]
  x <- x[seg2 == TRUE]
  x[, J_in := data.table::fcase(J == "A", A, J == "C", C, J == "G", G, J == "T", T) > 0L]
  x[, K_in := data.table::fcase(K == "A", A, K == "C", C, K == "G", G, K == "T", T) > 0L]
  x <- merge(x, .groups(meta, by), by = "Gene")
  r <- x[, .(sites = .N, disagree = mean(J != K), agree_polarizable = mean(J == K & J_in),
             agree_third_base = mean(J == K & !J_in)), by = .(group = grp)]
  r[, eps_est := (agree_third_base / 2) / agree_polarizable]
  r[, grouping := by]
  data.table::setcolorder(r, "grouping")
  r[order(group)]
}

plot_two_force <- function(tab) {
  #' S_C, S_G and C over G (log-odds against W, minus the intronic baseline) by
  #' expression category, with 95% gene-bootstrap intervals.
  d <- data.table::as.data.table(tab)[grouping == "expression"]
  d[, x := as.numeric(group)]
  d[, stat := factor(stat, levels = c("S_C", "S_G", "C_over_G"),
                     labels = c("C over A+T", "G over A+T", "C over G"))]
  ggplot2::ggplot(d, ggplot2::aes(x, est, colour = stat)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.05,
                           position = ggplot2::position_dodge(width = 0.08)) +
    ggplot2::geom_point(size = 2.2, position = ggplot2::position_dodge(width = 0.08)) +
    ggplot2::scale_colour_manual(values = c("C over A+T" = "#1F78B4", "G over A+T" = "#FF7F00",
                                            "C over G" = "#6A3D9A"), name = NULL) +
    ggplot2::labs(x = expression("Expression level category (log"[10] * ")"),
                  y = "Log-odds minus the intronic log-odds") +
    theme_custom() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
}

plot_hump_check <- function(tab, system = "C") {
  #' Diversity relative to the lowest composition bin: observed (raw and per
  #' unit of each neutral yardstick) against Wright's prediction and the
  #' no-selection counterfactual at each bin's own mutation bias.
  d <- data.table::as.data.table(tab)[system == (system)]
  d[, kind := data.table::fifelse(quantity %chin% c("Wright", "no_selection"), "prediction", "observed")]
  d[, quantity := factor(quantity, levels = c("obs_raw", "obs_per_piAT", "obs_per_piIntron", "obs_per_dAT",
                                              "Wright", "no_selection"),
                         labels = c("Observed", "Observed / A<->T pi", "Observed / intronic pi",
                                    "Observed / A<->T d", "Wright (S_sel, m)", "No selection (0, m)"))]
  ggplot2::ggplot(d, ggplot2::aes(S_sel, rel_to_bin1, colour = quantity, linetype = kind)) +
    ggplot2::geom_hline(yintercept = 1, colour = "grey60") +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1.8) +
    ggplot2::geom_errorbar(data = d[kind == "observed"], ggplot2::aes(ymin = lo, ymax = hi), width = 0.01) +
    ggplot2::scale_linetype_manual(values = c(observed = "solid", prediction = "dashed"), guide = "none") +
    ggplot2::labs(x = expression(S[sel] * " (bin, mutation bias from rare variants)"),
                  y = "4-fold diversity relative to the lowest bin", colour = NULL) +
    theme_custom() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
                                    legend.box = "vertical")
}

intron_polarized_sites <- function(polarized_file, genes = NULL) {
  #' The intronic spectrum polarized by both outgroups
  #' (calculate_intronic_twostatepi.py --polarized-out), in the shape
  #' polarise_fourfold() returns, so sfs_direction_slopes() and
  #' sfs_slopes_misorientation() apply unchanged: one row per segregating site
  #' (Gene, anc, der, daf). Attribute "ancestral_sites": polarizable sites per
  #' gene and ancestral base, monomorphic ones included.
  x <- data.table::fread(polarized_file, colClasses = list(character = c("Kind", "Gene", "anc", "der")))
  if (!is.null(genes)) x <- x[Gene %chin% genes]
  s <- x[Kind == "S"]
  pol <- s[rep(seq_len(nrow(s)), count), .(Gene, anc, der, daf = k / n, n, k)]
  data.table::setattr(pol, "ancestral_sites", x[Kind == "A", .(Gene, anc, sites = count)])
  # Since 2026-11-27 (McDonald-Kreitman table): substitutions on the IM lineage
  # (Kind D) and polymorphisms whose derived allele the sister carries (Kind K).
  dd <- x[Kind == "D"]
  data.table::setattr(pol, "fixed", dd[rep(seq_len(nrow(dd)), count), .(Gene, anc, der)])
  kk <- x[Kind == "K"]
  data.table::setattr(pol, "shared_with_sister", kk[rep(seq_len(nrow(kk)), count), .(Gene, anc, der, daf = k / n)])
  pol[]
}

intron_rare_mutation_bias <- function(ipol, meta, by = c("S", "expression"), rare_max = 0.05,
                                      n_boot = 500L, seed = 13L) {
  #' Rare-variant mutation log-odds in introns, per group: m_C = ln(rate W->C /
  #' rate C->W) and m_G, the same quantities decompose_composition() computes at
  #' 4-fold sites, per ancestral site. If the gene-level rise of the 4-fold m
  #' with S is a property of the genes' mutational input it appears here too.
  #' Denominators: polarizable intronic sites whose lines carry the ancestral
  #' base (the 4-fold version also counts sites fixed for another base, which
  #' shifts the level of m slightly but not its trend).
  by <- match.arg(by); set.seed(seed)
  anc <- merge(attr(ipol, "ancestral_sites"), .groups(meta, by), by = "Gene")
  a <- data.table::dcast(anc, Gene + grp ~ anc, value.var = "sites", fun.aggregate = sum, fill = 0)
  for (b in .acgt) if (!b %in% names(a)) a[, (b) := 0]
  r <- merge(ipol[daf <= rare_max], .groups(meta, by), by = "Gene")
  rc <- r[, .(WC = sum(anc %chin% c("A", "T") & der == "C"), CW = sum(anc == "C" & der %chin% c("A", "T")),
              WG = sum(anc %chin% c("A", "T") & der == "G"), GW = sum(anc == "G" & der %chin% c("A", "T"))),
          by = Gene]
  g <- merge(a, rc, by = "Gene", all.x = TRUE)
  for (v in c("WC", "CW", "WG", "GW")) g[is.na(get(v)), (v) := 0L]
  st <- function(s) {
    S <- function(v) sum(s[[v]])
    c(m_C = log((S("WC") / (S("A") + S("T"))) / (S("CW") / S("C"))),
      m_G = log((S("WG") / (S("A") + S("T"))) / (S("GW") / S("G"))))
  }
  lv <- levels(droplevels(g$grp))
  out <- data.table::rbindlist(lapply(lv, function(k) {
    s <- g[grp == k]; e <- st(s); b <- replicate(n_boot, st(s[sample.int(nrow(s), nrow(s), TRUE)]))
    data.table::data.table(grouping = by, group = k, genes = nrow(s), stat = names(e), est = e,
                           lo = apply(b, 1, stats::quantile, 0.025, na.rm = TRUE),
                           hi = apply(b, 1, stats::quantile, 0.975, na.rm = TRUE))
  }))
  out[, group := factor(group, levels = lv)]
  out[]
}

plot_sfs_slopes_4fold_vs_intron <- function(tab) {
  #' The SFS-direction slopes of 4-fold sites and of the introns of the same
  #' genes, one panel per direction pair. gBGC acts on both site classes;
  #' selection on codon usage only on the 4-fold sites.
  suppressPackageStartupMessages(require(ggplot2))
  d <- data.table::as.data.table(tab)
  d[, x := as.numeric(group) + data.table::fifelse(site_class == "4-fold sites", -0.06, 0.06)]
  ggplot(d, aes(x, slope, colour = site_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.06, linewidth = 0.45) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.8) +
    facet_wrap(~ pair, nrow = 1) +
    scale_x_continuous(breaks = seq_along(levels(d$group)), labels = levels(d$group)) +
    scale_colour_manual(values = c("4-fold sites" = "#1F78B4", "Introns, same genes" = "#7F7F7F"), name = NULL) +
    labs(x = if (d$grouping[1] == "S") expression(S[Wright] * " bin") else
           expression("Expression level category (log"[10] * ")"),
         y = "Selection from the unfolded spectrum (slope)") +
    theme_custom() + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
}


mutation_cycle_ratio <- function(pol, meta, by = c("S", "expression"), rare_max = 0.05,
                                 n_boot = 500L, seed = 17L) {
  #' Is mutation among the three classes W (A+T), C and G reversible? The
  #' two-force decomposition reads ln(C/W) = m_C + S_C and ln(G/W) = m_G + S_G at
  #' equilibrium. That holds exactly (weak mutation) only if the mutation rates
  #' satisfy Kolmogorov's cycle condition, mu_WC mu_CG mu_GW = mu_CW mu_GC mu_WG
  #' (formal/wright_checks, theorems on the three-class chain); otherwise the
  #' C <-> G flux shifts both log-odds. Rates per ancestral site from rare
  #' polarized variants (DAF <= rare_max), log cycle ratio
  #'   ln[(r_WC r_CG r_GW) / (r_CW r_GC r_WG)],
  #' 0 under reversibility, by group with a gene bootstrap.
  by <- match.arg(by); set.seed(seed)
  x <- merge(data.table::as.data.table(pol), .groups(meta, by), by = "Gene")
  x[, rare := !is.na(der) & daf <= rare_max]
  g <- x[, .(aW = sum(anc %chin% c("A", "T")), aC = sum(anc == "C", na.rm = TRUE), aG = sum(anc == "G", na.rm = TRUE),
             WC = sum(rare & anc %chin% c("A", "T") & der == "C"), CW = sum(rare & anc == "C" & der %chin% c("A", "T")),
             WG = sum(rare & anc %chin% c("A", "T") & der == "G"), GW = sum(rare & anc == "G" & der %chin% c("A", "T")),
             CG = sum(rare & anc == "C" & der == "G"), GC = sum(rare & anc == "G" & der == "C")),
         by = .(Gene, grp)]
  st <- function(s) {
    S <- function(v) sum(s[[v]])
    r <- c(WC = S("WC") / S("aW"), CW = S("CW") / S("aC"), WG = S("WG") / S("aW"),
           GW = S("GW") / S("aG"), CG = S("CG") / S("aC"), GC = S("GC") / S("aG"))
    c(r, log_cycle = log(r[["WC"]] * r[["CG"]] * r[["GW"]] / (r[["CW"]] * r[["GC"]] * r[["WG"]])))
  }
  lv <- c(levels(droplevels(g$grp)), "all genes")
  out <- data.table::rbindlist(lapply(lv, function(k) {
    s <- if (k == "all genes") g else g[grp == k]
    e <- st(s); b <- replicate(n_boot, st(s[sample.int(nrow(s), nrow(s), TRUE)])[["log_cycle"]])
    data.table::data.table(grouping = by, group = k, genes = nrow(s), t(e),
                           lo = stats::quantile(b, 0.025, na.rm = TRUE), hi = stats::quantile(b, 0.975, na.rm = TRUE))
  }))
  out[]
}

# ---------------------------------------------------------------------------
# McDonald-Kreitman test for weak selection at silent sites (Akashi 1995)
# ---------------------------------------------------------------------------

fourfold_fixed_differences <- function(pop_sites, div_sites) {
  #' 4-fold substitutions on the IM lineage: every line carries one base (der)
  #' and both outgroups carry another (anc). Sites where the outgroups disagree
  #' cannot be polarized and are left out.
  x <- .join_sites(pop_sites, div_sites)[n_alleles == 1L & J %chin% .acgt & J == K]
  x[, im := data.table::fcase(A == n, "A", C == n, "C", G == n, "G", T == n, "T", default = NA_character_)]
  x[!is.na(im) & im != J, .(Gene, anc = J, der = im)]
}

akashi_test <- function(poly, fixed, meta, by = c("S", "expression"), common_min = 0.05,
                        n_bins = 20L, n_boot = 500L, seed = 19L) {
  #' The McDonald-Kreitman logic applied to the direction of silent changes
  #' (Akashi 1995, Genetics 139:1067). Per direction pair (favoured vs unfavoured
  #' change; .slope_pairs) and group: polarized polymorphisms P_f, P_u (all
  #' frequencies, and common ones, DAF >= common_min) and fixed differences on the
  #' IM lineage D_f, D_u.
  #'   fixation excess L = ln(D_f / D_u) - ln(P_f / P_u). Selection for the
  #'     favoured base keeps unfavoured changes rare and lets favoured ones fix:
  #'     L > 0. Under neutrality L = 0 whatever the mutation bias, provided the bias
  #'     was constant over the divergence time. GC-biased gene conversion also gives
  #'     L > 0 for weak-to-strong pairs, not for G->C; A<->T is the control.
  #'   line check dev = ln(D_f / D_u) - (a + b), with a + b x the logistic line of
  #'     the SFS-direction slope fitted to the polymorphisms (binned DAF), read at
  #'     x = 1. Under the Poisson random field with constant mutation and selection,
  #'     substitutions sit on that line at x = 1 (odds (theta_f / theta_u) e^S;
  #'     formal/wright_checks, theorem R11), so dev departs from 0 when mutation bias
  #'     or selection changed over time (or with misorientation).
  #' Intervals resample genes; fisher_p is the pooled 2x2 test, which ignores
  #' linkage and is anticonservative.
  #' @param poly polarized polymorphisms (Gene, anc, der, daf), e.g. polarise_fourfold().
  #' @param fixed fixed differences (Gene, anc, der), e.g. fourfold_fixed_differences().
  by <- match.arg(by); set.seed(seed)
  grp <- .groups(meta, by)
  p <- merge(data.table::as.data.table(poly)[!is.na(der), .(Gene, dir = paste0(anc, ">", der), daf)], grp, by = "Gene")
  f <- merge(data.table::as.data.table(fixed)[, .(Gene, dir = paste0(anc, ">", der))], grp, by = "Gene")
  brk <- seq(0, 1, length.out = n_bins + 1L); mid <- (brk[-1] + brk[-length(brk)]) / 2
  p[, bin := findInterval(daf, brk, rightmost.closed = TRUE, all.inside = TRUE)]
  stat <- function(cp, cf) {
    # cp: per-bin favoured/unfavoured polymorphism counts; cf: c(Df, Du)
    Pf <- sum(cp$F); Pu <- sum(cp$U); Pfc <- sum(cp$F[mid >= common_min]); Puc <- sum(cp$U[mid >= common_min])
    ok <- (cp$F + cp$U) > 0
    co <- if (sum(ok) >= 3) suppressWarnings(stats::glm.fit(cbind(1, mid[ok]), cp$F[ok] / (cp$F[ok] + cp$U[ok]),
                                                           weights = (cp$F + cp$U)[ok], family = stats::binomial())$coefficients)
          else c(NA_real_, NA_real_)
    lf <- log(cf[1] / cf[2])
    c(Pf = Pf, Pu = Pu, Df = cf[1], Du = cf[2], L = lf - log(Pf / Pu), L_common = lf - log(Pfc / Puc),
      intercept = co[1], slope = co[2], fixed_logodds = lf, line_at_1 = co[1] + co[2], dev = lf - (co[1] + co[2]))
  }
  out <- list()
  for (k in names(.slope_pairs)) {
    pr <- .slope_pairs[[k]]
    pk <- p[dir %chin% c(pr$fav, pr$unf)][, fav := dir %chin% pr$fav]
    fk <- f[dir %chin% c(pr$fav, pr$unf)][, fav := dir %chin% pr$fav]
    gp <- pk[, .(F = sum(fav), U = sum(!fav)), by = .(Gene, grp, bin)]
    gf <- fk[, .(Df = sum(fav), Du = sum(!fav)), by = .(Gene, grp)]
    for (gname in levels(droplevels(grp$grp))) {
      a <- gp[grp == gname]; b <- gf[grp == gname]
      genes <- union(a$Gene, b$Gene)
      if (!length(genes)) next
      agg <- function(gs) {
        aa <- a[Gene %chin% gs]; bb <- b[Gene %chin% gs]
        cp <- aa[, .(F = sum(F), U = sum(U)), by = bin]
        cp <- merge(data.table::data.table(bin = seq_len(n_bins)), cp, by = "bin", all.x = TRUE)
        cp[is.na(F), F := 0][is.na(U), U := 0]
        stat(cp, c(sum(bb$Df), sum(bb$Du)))
      }
      e <- agg(genes)
      # bootstrap: genes with replacement; duplicated genes counted with multiplicity
      bt <- replicate(n_boot, {
        gs <- sample(genes, length(genes), TRUE); w <- table(gs)
        aa <- a[Gene %chin% names(w)][, m := as.integer(w[Gene])]
        bb <- b[Gene %chin% names(w)][, m := as.integer(w[Gene])]
        cp <- aa[, .(F = sum(F * m), U = sum(U * m)), by = bin]
        cp <- merge(data.table::data.table(bin = seq_len(n_bins)), cp, by = "bin", all.x = TRUE)
        cp[is.na(F), F := 0][is.na(U), U := 0]
        stat(cp, c(sum(bb$Df * bb$m), sum(bb$Du * bb$m)))[c("L", "L_common", "dev")]
      })
      q <- function(r, pp) stats::quantile(bt[r, ], pp, na.rm = TRUE)
      pv <- function(r) min(1, 2 * min(mean(bt[r, ] <= 0, na.rm = TRUE), mean(bt[r, ] >= 0, na.rm = TRUE)))
      fp <- tryCatch(stats::fisher.test(matrix(c(e[["Df"]], e[["Du"]], e[["Pf"]], e[["Pu"]]), 2))$p.value,
                     error = function(err) NA_real_)
      out[[length(out) + 1L]] <- data.table::data.table(
        grouping = by, group = gname, pair = k, genes = length(genes),
        P_fav = e[["Pf"]], P_unf = e[["Pu"]], D_fav = e[["Df"]], D_unf = e[["Du"]],
        L = e[["L"]], L_lo = q("L", 0.025), L_hi = q("L", 0.975), L_p = pv("L"),
        L_common = e[["L_common"]], L_common_lo = q("L_common", 0.025), L_common_hi = q("L_common", 0.975),
        slope = e[["slope"]], fixed_logodds = e[["fixed_logodds"]], line_at_1 = e[["line_at_1"]],
        dev = e[["dev"]], dev_lo = q("dev", 0.025), dev_hi = q("dev", 0.975), fisher_p_pooled = fp)
    }
  }
  r <- data.table::rbindlist(out)
  r[, group := factor(group, levels = levels(grp$grp))]
  r[order(pair, group)]
}

plot_akashi <- function(tab) {
  #' Fixation excess L = ln(D_f/D_u) - ln(P_f/P_u) by group, one panel per
  #' direction pair, 4-fold sites and introns of the same genes (column site_class).
  suppressPackageStartupMessages(require(ggplot2))
  d <- data.table::as.data.table(tab)
  if (!"site_class" %in% names(d)) d[, site_class := "4-fold sites"]
  d[, x := as.numeric(group) + data.table::fifelse(site_class == "4-fold sites", -0.08, 0.08)]
  ggplot(d, aes(x, L, colour = site_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_errorbar(aes(ymin = L_lo, ymax = L_hi), width = 0.08, linewidth = 0.45) +
    geom_point(size = 1.9) +
    facet_wrap(~ pair, nrow = 1) +
    scale_x_continuous(breaks = seq_along(levels(d$group)), labels = levels(d$group)) +
    scale_colour_manual(values = c("4-fold sites" = "#1F78B4", "Introns, same genes" = "#7F7F7F"), name = NULL) +
    labs(x = if (d$grouping[1] == "S") expression(S[Wright] * " bin") else
           expression("Expression level category (log"[10] * ")"),
         y = expression(ln(D[fav] / D[unf]) - ln(P[fav] / P[unf]))) +
    theme_custom() + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
}
