##' Joint site-frequency-spectrum model: mutation bias, a GC-favoring force and a
##' C-over-G preference, estimated together from the unfolded spectra of every
##' class of change (Glémin et al. 2015, Genome Res 25:1215; Clément et al. 2017,
##' PLoS Genet 13:e1006799; demography as frequency-class nuisance parameters).
##'
##' Classes of change (ancestral > derived), W = A or T:
##'   WC (A>C, T>C), CW, WG (A>G, T>G), GW, GC (G>C), CG, AT (A>T), TA (T>A).
##' Each class c has its own mutation input theta_c (free, so base composition need
##' not be at equilibrium) and scaled selection gamma_c = 4 Ne s for the derived
##' allele; the reverse class has -gamma_c. With fitness W = 0, G = b, C = b + c:
##'   gamma_WC = b + c, gamma_WG = b, gamma_GC = c, gamma_AT = gamma_TA = 0.
##' b is the strong-over-weak force (selection for G+C or GC-biased gene
##' conversion: the two are not distinguished within one site class), c the
##' preference for C over G (GC-conservative, so gene conversion cannot produce it).
##'
##' Expected count of class c at derived count i of m (after projection to m):
##'   T[c, i] = theta_c * r_i * F_i(gamma_c),
##'   F_i(g) = choose(m, i) * Int x^(i-1) (1-x)^(m-i-1) (1 - e^(-g(1-x))) / (1 - e^(-g)) dx,
##' r_1 = 1, r_2..r_(m-1) free: any distortion of the spectrum shared by all classes
##' (demography, sampling, linked selection acting alike) is absorbed by r. Observed
##' counts mix in misoriented sites: E[c, i] = (1 - eps) T[c, i] + eps T[rev(c), m - i].
##' Poisson likelihood. theta, r and eps are profiled out by EM for given gammas;
##' the gammas are optimized outside.
##' ____________________________________________________________________________

.sfs_classes <- c("WC", "CW", "WG", "GW", "GC", "CG", "AT", "TA")
.sfs_rev     <- c(WC = "CW", CW = "WC", WG = "GW", GW = "WG", GC = "CG", CG = "GC", AT = "TA", TA = "AT")

sfs_class_of <- function(anc, der) {
  #' Class of change from ancestral and derived bases (NA for anything else).
  w <- anc %chin% c("A", "T")
  data.table::fcase(w & der == "C", "WC", anc == "C" & der %chin% c("A", "T"), "CW",
                    w & der == "G", "WG", anc == "G" & der %chin% c("A", "T"), "GW",
                    anc == "G" & der == "C", "GC", anc == "C" & der == "G", "CG",
                    anc == "A" & der == "T", "AT", anc == "T" & der == "A", "TA",
                    default = NA_character_)
}

sfs_project <- function(sites, m = 100L, group = "grp") {
  #' Hypergeometric projection of polarized sites to a sample of m.
  #' sites: data.table with columns n (called), k (derived count), class, count
  #' (weight) and the grouping column. Sites with n < m are dropped. Returns a
  #' list: for each group, a matrix classes x (1..m-1) of expected counts.
  s <- data.table::as.data.table(sites)[n >= m & k > 0L & k < n & !is.na(class)]
  s <- s[, .(count = sum(count)), by = c(group, "class", "n", "k")]
  u <- unique(s[, .(n, k)])
  u[, u_id := .I]
  P <- vapply(0:m, function(j) stats::dhyper(j, u$k, u$n - u$k, m), numeric(nrow(u)))
  if (is.null(dim(P))) P <- matrix(P, nrow = 1)
  s <- merge(s, u, by = c("n", "k"))
  out <- list()
  for (g in sort(unique(s[[group]]))) {
    M <- matrix(0, length(.sfs_classes), m - 1L, dimnames = list(.sfs_classes, NULL))
    sg <- s[get(group) == g]
    for (cl in intersect(.sfs_classes, unique(sg$class))) {
      x <- sg[class == cl]
      M[cl, ] <- colSums(P[x$u_id, 2:m, drop = FALSE] * x$count)
    }
    out[[as.character(g)]] <- M
  }
  out
}

.gl_nodes <- function(N) {
  #' Gauss-Legendre nodes and weights on [0, 1] (Golub-Welsch).
  b <- seq_len(N - 1) / sqrt(4 * seq_len(N - 1)^2 - 1)
  J <- matrix(0, N, N); J[cbind(1:(N - 1), 2:N)] <- b; J[cbind(2:N, 1:(N - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
}

sfs_kernel <- function(m, N = 200L) {
  #' Precomputed quadrature: K[i, q] = choose(m, i) x_q^(i-1) (1-x_q)^(m-i-1) w_q.
  g <- .gl_nodes(N)
  i <- seq_len(m - 1L)
  lK <- outer(lchoose(m, i), rep(1, N)) + outer(i - 1, log(g$x)) + outer(m - i - 1, log1p(-g$x)) +
        outer(rep(1, m - 1L), log(g$w))
  list(K = exp(lK), x = g$x, m = m)
}

sfs_F <- function(gamma, ker) {
  #' Expected projected spectrum shape F_i(gamma), i = 1..m-1 (neutral: 1/i).
  h <- if (abs(gamma) < 1e-8) 1 - ker$x else expm1(-gamma * (1 - ker$x)) / expm1(-gamma)
  as.vector(ker$K %*% h)
}

.gammas <- function(par, model) {
  g <- setNames(numeric(length(.sfs_classes)), .sfs_classes)
  if (model == "additive") {          # par = c(b, c)
    g[c("WC", "WG", "GC")] <- c(par[1] + par[2], par[1], par[2])
  } else if (model == "pairs") {      # par = c(gWC, gWG, gGC)
    g[c("WC", "WG", "GC")] <- par
  } else if (model == "neutral") {
  }
  g[c("CW", "GW", "CG")] <- -g[c("WC", "WG", "GC")]
  g
}

sfs_profile_loglik <- function(par, N, ker, model, state = NULL, eps = NULL, tol = 1e-10, max_iter = 2000L) {
  #' Profile log-likelihood at given gammas: EM over theta, r and (unless fixed) eps.
  m <- ker$m; cls <- rownames(N); K <- nrow(N)
  g <- .gammas(par, model)[cls]
  F <- t(vapply(g, sfs_F, numeric(m - 1L), ker = ker))
  rv <- match(.sfs_rev[cls], cls)
  flip <- (m - 1L):1                         # index of m - i
  th <- if (!is.null(state)) state$theta else pmax(rowSums(N), 1) / rowSums(F)
  r  <- if (!is.null(state)) state$r else rep(1, m - 1L)
  ep <- if (!is.null(eps)) eps else if (!is.null(state)) state$eps else 0.01
  ll_old <- -Inf
  for (it in seq_len(max_iter)) {
    Tm <- th * F * rep(r, each = K)
    E  <- (1 - ep) * Tm + ep * Tm[rv, flip, drop = FALSE]
    ll <- sum(N * log(pmax(E, 1e-300))) - sum(E)
    if (abs(ll - ll_old) < tol * abs(ll)) break
    ll_old <- ll
    a <- ifelse(E > 0, (1 - ep) * Tm / E, 1)
    tcount <- N * a + (N * (1 - a))[rv, flip, drop = FALSE]
    if (is.null(eps)) ep <- min(max(sum(N * (1 - a)) / sum(N), 0), 0.25)
    for (k in 1:3) {
      th <- rowSums(tcount) / as.vector(F %*% r)
      r  <- colSums(tcount) / colSums(th * F)
      th <- th * r[1]; r <- r / r[1]
    }
  }
  list(ll = ll, theta = th, r = r, eps = ep, E = E, iter = it)
}

sfs_dF <- function(gamma, ker) {
  #' dF_i/dgamma by quadrature of the analytic derivative of the integrand.
  x <- ker$x
  if (abs(gamma) < 1e-6) {
    d <- (1 - x) * (-(1 - x) / 2 + 1 / 2)            # limit of dh/dgamma at gamma = 0
  } else {
    a <- expm1(-gamma * (1 - x)); b <- expm1(-gamma)
    d <- (-(1 - x) * exp(-gamma * (1 - x)) * b + a * exp(-gamma)) / b^2
  }
  as.vector(ker$K %*% d)
}

.gamma_map <- function(model) {
  #' Matrix (classes x params): gamma_class = A %*% par.
  A <- matrix(0, length(.sfs_classes), switch(model, additive = 2L, pairs = 3L, neutral = 0L),
              dimnames = list(.sfs_classes, NULL))
  if (model == "additive") {
    A["WC", ] <- c(1, 1); A["WG", ] <- c(1, 0); A["GC", ] <- c(0, 1)
  } else if (model == "pairs") {
    A["WC", 1] <- 1; A["WG", 2] <- 1; A["GC", 3] <- 1
  }
  A[c("CW", "GW", "CG"), ] <- -A[c("WC", "WG", "GC"), ]
  A
}

sfs_fit <- function(N, ker, model = c("additive", "pairs", "neutral"), eps = NULL, start = NULL, min_count = 1L) {
  #' Maximum-likelihood fit for one group (N = classes x (m-1) matrix of counts):
  #' all parameters jointly (gammas, log theta, log r_2..r_(m-1), logit eps) by
  #' L-BFGS-B with analytic gradients, started from a few EM steps.
  #' min_count > 1 drops derived counts below it (and above m - min_count) from the
  #' likelihood, e.g. min_count = 2 removes singletons and their misoriented mirror.
  model <- match.arg(model)
  N <- N[rowSums(N) > 0, , drop = FALSE]
  cls <- rownames(N); K <- nrow(N); m <- ker$m
  A <- .gamma_map(model)[cls, , drop = FALSE]; ng <- ncol(A)
  rv <- match(.sfs_rev[cls], cls); flip <- (m - 1L):1
  if (anyNA(rv)) stop("every class needs its reverse class: ", paste(cls[is.na(rv)], collapse = ", "))
  g0 <- if (!is.null(start)) start else switch(model, additive = c(0.3, 0.1), pairs = c(0.3, 0.3, 0.1),
                                               neutral = numeric(0))
  em <- sfs_profile_loglik(g0, N, ker, if (model == "neutral") "neutral" else model, eps = eps, max_iter = 200L)
  fix_eps <- !is.null(eps)
  keep_col <- rep(seq_len(m - 1L) >= min_count & seq_len(m - 1L) <= m - min_count, each = K)
  W <- matrix(as.numeric(keep_col), K, m - 1L)
  p0 <- c(g0, log(em$theta), log(em$r[-1]), if (!fix_eps) stats::qlogis(max(em$eps, 1e-4)))
  unpack <- function(p) {
    g  <- if (ng) p[seq_len(ng)] else numeric(0)
    th <- exp(p[ng + seq_len(K)])
    r  <- c(1, exp(p[ng + K + seq_len(m - 2L)]))
    ep <- if (fix_eps) eps else stats::plogis(p[ng + K + m - 1L])
    list(g = g, th = th, r = r, ep = ep)
  }
  cache <- new.env()
  core <- function(p) {
    u <- unpack(p)
    gc <- if (ng) as.vector(A %*% u$g) else rep(0, K)
    F  <- t(vapply(gc, sfs_F, numeric(m - 1L), ker = ker))
    Tm <- u$th * F * rep(u$r, each = K)
    E  <- (1 - u$ep) * Tm + u$ep * Tm[rv, flip, drop = FALSE]
    list(u = u, gc = gc, F = F, Tm = Tm, E = pmax(E, 1e-300))
  }
  fn <- function(p) {
    z <- core(p); cache$p <- p; cache$z <- z
    v <- -(sum(W * (N * log(z$E) - z$E)))
    if (!is.finite(v)) 1e300 else v
  }
  gr <- function(p) {
    z <- if (identical(cache$p, p)) cache$z else core(p)
    u <- z$u
    D <- W * (N / z$E - 1)
    G <- (1 - u$ep) * D + u$ep * D[rv, flip, drop = FALSE]
    GT <- G * z$Tm
    d_th <- rowSums(GT)
    d_r  <- colSums(GT)[-1]
    d_g <- if (ng) {
      dF <- t(vapply(z$gc, sfs_dF, numeric(m - 1L), ker = ker))
      per_class <- rowSums(G * u$th * dF * rep(u$r, each = K))
      as.vector(crossprod(A, per_class))
    } else numeric(0)
    d_e <- if (!fix_eps) sum(D * (z$Tm[rv, flip, drop = FALSE] - z$Tm)) * u$ep * (1 - u$ep) else numeric(0)
    -c(d_g, d_th, d_r, d_e)
  }
  lo <- c(rep(-8, ng), rep(-60, length(p0) - ng)); hi <- c(rep(8, ng), rep(60, length(p0) - ng))
  p0 <- pmin(pmax(p0, lo + 1e-6), hi - 1e-6)
  opt <- stats::optim(p0, fn, gr, method = "L-BFGS-B", lower = lo, upper = hi,
                      control = list(maxit = 5000, factr = 10, pgtol = 0))
  u <- unpack(opt$par)
  nm <- switch(model, additive = c("b", "c"), pairs = c("gWC", "gWG", "gGC"), neutral = character(0))
  list(model = model, par = setNames(u$g, nm), ll = -opt$value, eps = u$ep, theta = setNames(u$th, cls),
       r = u$r, n_snps = sum(N), convergence = opt$convergence, message = opt$message)
}

sfs_fit_groups <- function(spectra, ker, model = "additive", eps = NULL) {
  #' Fit every group of a list from sfs_project(); one row per group.
  data.table::rbindlist(lapply(names(spectra), function(g) {
    fi <- sfs_fit(spectra[[g]], ker, model = model, eps = eps)
    data.table::data.table(group = g, model = model, t(fi$par), eps = fi$eps, ll = fi$ll,
                           n_snps = fi$n_snps)
  }), fill = TRUE)
}

# ---- pipeline helpers (stage 18, 2026-12) ------------------------------------

sfs_sites_fourfold <- function(pop_sites, div_sites, keep = NULL) {
  #' Polarized segregating 4-fold sites (ancestral = base shared by both outgroups):
  #' Gene, pos3, n, k (derived count), count = 1, class. keep: optional data.table
  #' (Gene, pos3) of the sites to use (e.g. one half of each gene's sites).
  pol <- polarise_fourfold(pop_sites, div_sites)[!is.na(der)]
  if (!is.null(keep)) pol <- merge(pol, keep[, .(Gene, pos3)], by = c("Gene", "pos3"))
  pol[, .(Gene, pos3, n, k = n - ac, count = 1L, class = sfs_class_of(anc, der))][!is.na(class)]
}

sfs_sites_from_file <- function(path) {
  #' Segregating sites (Kind S) of a polarized output of calculate_intronic_twostatepi.py.
  x <- data.table::fread(path)[Kind == "S"]
  x[, .(Gene = as.character(Gene), n = as.integer(n), k = as.integer(k), count = as.numeric(count),
        class = sfs_class_of(anc, der))][!is.na(class)]
}

gene_exon_counts <- function(gff) {
  #' Number of CDS segments in the primary (longest=1) transcript of each gene.
  g <- data.table::fread(gff, sep = "\t", header = FALSE, skip = "#", select = c(3, 9),
                         col.names = c("type", "attr"), showProgress = FALSE)
  prim <- g[type == "mRNA" & grepl("longest=1", attr), sub(".*ID=([^;]+).*", "\\1", attr)]
  cds <- g[type == "CDS"][, tx := sub(".*Parent=([^;]+).*", "\\1", attr)][tx %chin% prim]
  cds[, .(n_ex = .N), by = tx][, .(Gene = sub("^MgIM767\\.", "", sub("\\.[0-9]+(\\.v2\\.1)?$", "", tx)), n_ex)]
}

composition_halves <- function(pop_sites, genes, min_sites = 30L,
                                probs = c(0, 0.3, 0.55, 0.75, 0.87, 0.95, 1)) {
  #' Alternate 4-fold sites of each gene (by position) into halves A and B. Genes
  #' are binned on the C content of half A; spectra are read from half B, so the
  #' binning does not select on the frequencies being modeled.
  fs <- data.table::as.data.table(pop_sites)[Gene %chin% genes & n >= 100, .(Gene, pos3, C, n)]
  data.table::setorder(fs, Gene, pos3)
  fs[, half := seq_len(.N) %% 2L, by = Gene]
  qa <- fs[half == 1L, .(QA = mean(C / n), nA = .N), by = Gene][nA >= min_sites]
  qa[, bin := cut(QA, stats::quantile(QA, probs), include.lowest = TRUE, labels = paste0("Q", seq_len(length(probs) - 1)))]
  list(bins = qa[, .(Gene, QA, bin)], half_b = fs[half == 0L & Gene %chin% qa$Gene, .(Gene, pos3)])
}

sfs_gene_spectra <- function(sites, m = 100L, classes = .sfs_classes) {
  #' Projected spectrum of every gene and class: list(genes, M = list(class -> genes x (m-1))).
  #' A group's spectrum is the weighted sum of its genes' rows, so a gene bootstrap
  #' never re-projects. classes: the class labels to tabulate (stage 19 uses finer ones).
  s <- data.table::as.data.table(sites)[n >= m & k > 0L & k < n & !is.na(class)]
  s <- s[, .(count = sum(count)), by = .(Gene, class, n, k)]
  genes <- sort(unique(s$Gene))
  u <- unique(s[, .(n, k)])[, u_id := .I]
  P <- vapply(0:m, function(j) stats::dhyper(j, u$k, u$n - u$k, m), numeric(nrow(u)))
  if (is.null(dim(P))) P <- matrix(P, nrow = 1)
  s <- merge(s, u, by = c("n", "k"))
  s[, g_id := match(Gene, genes)]
  M <- lapply(stats::setNames(classes, classes), function(cl) {
    x <- s[class == cl]
    out <- matrix(0, length(genes), m - 1L)
    if (nrow(x)) {
      r <- rowsum(P[x$u_id, 2:m, drop = FALSE] * x$count, x$g_id)
      out[as.integer(rownames(r)), ] <- r
    }
    out
  })
  list(genes = genes, M = M, m = m)
}

sfs_group_counts <- function(gs, w) {
  #' Class x (m-1) counts for gene weights w (named by gene; missing genes weigh 0).
  wv <- w[gs$genes]; wv[is.na(wv)] <- 0
  t(vapply(gs$M, function(M) as.vector(crossprod(wv, M)), numeric(gs$m - 1L)))
}

sfs_fit_table <- function(gs_list, groups, ker, draw = NULL, model = "additive", eps = NULL,
                          min_count = 1L, drop_classes = NULL, min_snps = 500) {
  #' Fit every site class (gs_list, named) in every group of every grouping
  #' (groups: named list of data.tables Gene, group). draw: optional gene
  #' multiplicities (a bootstrap replicate), named by gene. One row per fit.
  out <- list()
  for (gn in names(groups)) {
    G <- groups[[gn]]
    for (g in levels(factor(G$group))) {
      members <- G[group == g, Gene]
      w <- stats::setNames(rep(1, length(members)), members)
      if (!is.null(draw)) w <- w * draw[members]
      w <- w[!is.na(w) & w > 0]
      for (sc in names(gs_list)) {
        N <- sfs_group_counts(gs_list[[sc]], w)
        if (!is.null(drop_classes)) N <- N[!rownames(N) %in% drop_classes, , drop = FALSE]
        if (sum(N) < min_snps) next
        f <- tryCatch(sfs_fit(N, ker, model, eps = eps, min_count = min_count), error = function(e) NULL)
        if (is.null(f)) next
        out[[length(out) + 1L]] <- data.table::data.table(grouping = gn, group = g, site_class = sc,
          snps = round(sum(N)), b = unname(f$par[1]), c = unname(f$par[2]), eps = f$eps)
      }
    }
  }
  data.table::rbindlist(out)
}

sfs_bootstrap <- function(gs_list, groups, ker, universe, B = 500L, cores = 1L, seed = 1L, ...) {
  #' Gene bootstrap: each replicate resamples the gene universe once and reuses that
  #' draw for every site class and grouping, so differences between site classes are
  #' paired. Replicate b uses set.seed(seed + b), whatever the number of cores.
  one <- function(rep_i) {
    set.seed(seed + rep_i)
    draw <- tabulate(sample.int(length(universe), replace = TRUE), length(universe))
    names(draw) <- universe
    r <- sfs_fit_table(gs_list, groups, ker, draw = draw, ...)
    # not `rep := b`: inside data.table, b would be the column of fitted b values
    if (nrow(r)) r[, rep := rep_i]
    r
  }
  res <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = TRUE)
         else lapply(seq_len(B), one)
  bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), logical(1))
  if (any(bad)) warning(sprintf("%d bootstrap replicates failed", sum(bad)))
  data.table::rbindlist(res[!bad])
}

sfs_summarise <- function(point, boot, ref = "4-fold sites") {
  #' Point estimates with 95% bootstrap intervals, and the paired difference
  #' ref minus each other site class (same genes resampled together).
  ci <- boot[, .(b_lo = stats::quantile(b, 0.025, na.rm = TRUE), b_hi = stats::quantile(b, 0.975, na.rm = TRUE),
                 c_lo = stats::quantile(c, 0.025, na.rm = TRUE), c_hi = stats::quantile(c, 0.975, na.rm = TRUE),
                 reps = .N), by = .(grouping, group, site_class)]
  est <- merge(point, ci, by = c("grouping", "group", "site_class"), all.x = TRUE)
  r <- boot[site_class == ref, .(grouping, group, rep, b_ref = b)]
  d <- merge(boot[site_class != ref], r, by = c("grouping", "group", "rep"))
  dd <- d[, .(diff_lo = stats::quantile(b_ref - b, 0.025, na.rm = TRUE),
              diff_hi = stats::quantile(b_ref - b, 0.975, na.rm = TRUE)), by = .(grouping, group, site_class)]
  merge(est, dd, by = c("grouping", "group", "site_class"), all.x = TRUE)
}
