##' Does the expression-free check of preferred codons (src/preferred_from_introns.R)
##' count contexts correctly and recover known preferences?
##'
##' (1) a random genome with spliced genes on both strands: every count equals a
##'     letter-by-letter reimplementation;
##' (2) CpG-dependent mutation and no selection: no preference, all four codon families
##'     types, although raw usage is far from even;
##' (3) known scaled selection on codons comes back within 0.1;
##' (4) a shift caused only by exon number disappears with matching, a real one stays;
##' (5) two-fold against four-fold families with the same neighbors: a force on bases
##'     gives no difference, a force on codons does; a change of transition rates does too
##'     (dilution by transversions), and only the excess over the measured rates finds selection;
##' (6) the mutation-only expectation returns the equilibrium of known rates.
##' Run from the repository root: Rscript tests/test_preferred_from_introns.R
##' ____________________________________________________________________________

suppressMessages({library(data.table); library(Biostrings)})
source("src/preferred_from_introns.R")
ok <- TRUE
check <- function(cond, msg) { cat(if (isTRUE(cond)) "ok    " else "FAIL  ", msg, "\n", sep = ""); ok <<- ok && isTRUE(cond) }
set.seed(42); b4 <- c("A", "C", "G", "T")

## (1) counts against a naive version ------------------------------------------------
L <- 30000L; sq <- sample(c(b4, "N"), L, TRUE, c(.3, .2, .2, .29, .01)); rc <- function(x) rev(chartr("ACGTN", "TGCAN", x))
gff <- character(); mod <- list(); p <- 200L
add <- function(type, s, e, st, tx) sprintf("chr1\tx\t%s\t%d\t%d\t.\t%s\t.\tID=%s.%s.%d;Parent=%s", type, s, e, st, tx, type, s, tx)
for (g in 1:12) {
  st <- if (g %% 2) "+" else "-"; tx <- sprintf("MgIM767.01G%06d.1.v2.1", g); ge <- sub("\\.1\\.v2\\.1$", ".v2.1", tx)
  ex <- data.table(len = c(90, 61, 74, 105) + 3 * sample(20, 4)); ex[4, len := len + (3 - (sum(ex$len) - 60) %% 3) %% 3]
  gap <- sample(100:300, 3); s <- p + cumsum(c(0, ex$len[1:3] + gap)); ex[, `:=`(s = s, e = s + len - 1L)]
  gff <- c(gff, sprintf("chr1\tx\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Name=x;longest=1;Parent=%s", ex$s[1], ex$e[4], st, tx, ge))
  left <- if (st == "+") "five_prime_UTR" else "three_prime_UTR"; right <- setdiff(c("five_prime_UTR", "three_prime_UTR"), left)
  cds <- copy(ex[, .(s, e)]); cds[1, s := s + 30L]; cds[4, e := e - 30L]
  gff <- c(gff, add(left, ex$s[1], ex$s[1] + 29L, st, tx), add(right, ex$e[4] - 29L, ex$e[4], st, tx), add("CDS", cds$s, cds$e, st, tx))
  mod[[g]] <- list(st = st, cds = cds, ex = ex, gene = sprintf("01G%06d", g)); p <- ex$e[4] + 300L
}
f <- tempfile(); writeLines(c("##gff-version 3", sample(gff)), f)
x <- third_position_contexts(f, DNAStringSet(c(chr1 = paste(sq, collapse = ""))), verbose = FALSE)
same <- vapply(seq_along(mod), function(g) {
  m <- mod[[g]]; pos <- unlist(lapply(1:4, function(i) m$cds$s[i]:m$cds$e[i])); edge <- pos %in% c(m$cds$s, m$cds$e)
  b <- sq[pos]; nb <- sq[pos + (if (m$st == "+") 1L else -1L)]
  if (m$st == "-") { b <- chartr("ACGTN", "TGCAN", rev(b)); nb <- chartr("ACGTN", "TGCAN", rev(nb)); edge <- rev(edge) }
  i <- seq(3, length(b), 3); cod <- paste0(b[i - 2], b[i - 1], b[i]); key <- paste0(cod, ".", nb[i])[!edge[i]]
  key <- key[!grepl("N", key)]; A <- table(factor(key, colnames(x$cds)))
  tri <- character()
  for (j in 1:3) { s <- m$ex$e[j] + 31L; e <- m$ex$s[j + 1] - 31L; if (e - s + 1 < 86) next
    w <- sq[(s - 1L):(e + 1L)]; if (m$st == "-") w <- rc(w); k <- 2:(length(w) - 1); tri <- c(tri, paste0(w[k - 1], w[k], w[k + 1])) }
  B <- table(factor(tri[!grepl("N", tri)], colnames(x$intron)))
  u <- if (m$st == "+") (m$ex$e[4] - 30L):(m$ex$e[4] + 1L) else (m$ex$s[1] - 1L):(m$ex$s[1] + 30L)
  w <- sq[u]; if (m$st == "-") w <- rc(w); k <- 2:31; t3 <- paste0(w[k - 1], w[k], w[k + 1]); U <- table(factor(t3[!grepl("N", t3)], colnames(x$utr3)))
  c(all(A == x$cds[m$gene, ]), all(B == x$intron[m$gene, ]), all(U == x$utr3[m$gene, ]),
    all(table(factor(cod[!grepl("N", cod)], .codons64)) == attr(x$cds, "codons")[m$gene, ]))
}, logical(4))
check(all(same[1, ]), "codons by next base, both strands, codons split by introns and N bases"); check(all(same[2, ]), "trimmed introns by neighbors")
check(all(same[3, ]), "3' UTR by neighbors"); check(all(same[4, ]), "all codons of the gene"); check(sum(x$intron) > 1000, "the test genes do have introns")

## simulated genes with CpG-dependent mutation ------------------------------------------
fam <- codon_families(); idx <- .family_index(fam)
mu <- setNames(ifelse(substr(.trip64, 2, 2) %in% c("A", "T"), 0.32, 0.17), .trip64)
mu[substr(.trip64, 2, 3) == "CG"] <- 0.05; mu[substr(.trip64, 1, 2) == "CG"] <- 0.06                # hypermutable CpG
sim <- function(nG, sel = NULL, base_force = c(A = 0, C = 0, G = 0, T = 0), sites = 40, intron_sites = 20) {
  m <- mu * exp(base_force[substr(.trip64, 2, 2)])                                                  # acts on introns too
  I <- matrix(rpois(nG * 64, rep(intron_sites * m, each = nG)), nG, dimnames = list(NULL, .trip64))
  w <- m[idx$i_int] * exp(if (is.null(sel)) 0 else sel[idx$Codon]); w <- w / ave(w, idx$grp, FUN = sum)
  C <- matrix(0, nG, 256, dimnames = list(NULL, paste0(rep(.codons64, each = 4), ".", .b4)))
  C[, idx$i_cds] <- matrix(rpois(nG * nrow(idx), rep(sites / 4 * w, each = nG)), nG)
  list(C = C, I = I)
}
## (2), (3)
z <- sim(4000); r <- intron_preferred_codons(z$C, z$I, rep(1, 4000), B = 60)
raw <- r$codons[, .(d = max(obs_share) - min(obs_share)), by = Family]
check(max(abs(r$codons$S)) < 0.05 && min(raw$d) > 0.05, sprintf("no selection: largest |S| %.3f although shares within a family differ by up to %.2f", max(abs(r$codons$S)), max(raw$d)))
check(mean(r$families$GC_over_AT_lo > 0 | r$families$GC_over_AT_hi < 0) <= 0.2, "no selection: C/G over A/T separated in at most a fifth of families")
sel <- setNames(rnorm(64, 0, 0.5), .codons64); z <- sim(4000, sel); r <- intron_preferred_codons(z$C, z$I, rep(1, 4000), B = 20)
tr <- r$codons[, .(S, t = sel[Codon] - mean(sel[Codon])), by = Family]
check(max(abs(tr$S - tr$t)) < 0.1, sprintf("known selection recovered, largest error %.3f", max(abs(tr$S - tr$t))))
check(all(r$families$Intron_Codon == r$codons[, .(k = Codon[which.max(sel[Codon])]), by = Family]$k | r$families$Margin < 0.1), "the favored codon is named in every family with a margin above 0.1")
z2 <- lapply(c("all", "no_CpG"), function(cx) intron_preference(expected_codon_counts(z$C, z$I, rep(1, 4000), contexts = cx)))
check(!any(c("Ala", "Pro", "Ser_4", "Thr") %in% z2[[2]]$Family) && nrow(z2[[1]]) == 59L, "contexts without CpG leave out the NCN families")

## (4) matching -----------------------------------------------------------------------------
four_C <- setNames(numeric(64), .codons64); four_C[fam[Degeneracy == 4 & base == "C", Codon]] <- 0.5
z1 <- sim(1500, four_C); z0 <- sim(1500); C <- rbind(z1$C, z0$C); I <- rbind(z1$I, z0$I); ex <- rep(c("few", "many"), each = 1500)
top <- c(sample(1500, 800), 1500 + sample(1500, 200)); rest <- setdiff(seq_len(3000), top)                # top genes: mostly few exons
u <- preference_shift(C, I, top, rest, B = 50)[measure == "C_over_G_4fold"]; mt <- preference_shift(C, I, top, rest, key = ex, B = 50)[measure == "C_over_G_4fold"]
check(abs(u$estimate - 0.5 * (0.8 - 0.35)) < 0.06 && u$lo > 0.1 && abs(mt$estimate) < 0.05 && mt$matched_share == 1, sprintf("shift from exon number alone: %.2f unmatched, %.2f matched", u$estimate, mt$estimate))
## (5) bases or codons ------------------------------------------------------------------------
two <- function(top) same_neighbor_shift(rbind(top$C, z0$C), 1:1500, 1501:3000, B = 50)[Family == "two-fold minus four-fold"]
b <- two(sim(1500, base_force = c(A = 0, C = 0.6, G = 0.6, T = 0)))
twofold_G <- setNames(numeric(64), .codons64); twofold_G[c("TTG", "AGG")] <- 0.6; cc <- two(sim(1500, twofold_G))
check(all(abs(b$shift) < 0.1), sprintf("a force of 0.6 on C and G bases: two-fold minus four-fold at most %.2f", max(abs(b$shift))))
check(all(abs(cc[pair == "G over A", shift] - 0.6) < 0.1) && all(abs(cc[pair == "C over T", shift]) < 0.1), "a force of 0.6 on two G-ending codons is found where it is, and only there")
g <- preference_by_group(rbind(z1$C, z0$C), rbind(z1$I, z0$I), ex, B = 30)[measure == "C_over_G_4fold"]
check(abs(g[group == "few", estimate] - 0.5) < 0.05 && abs(g[group == "many", estimate]) < 0.05, "preference by group of genes")
## (5b) a change of mutation rates alone, and the same with selection added: usage_shift_vs_mutation()
q_bulk <- matrix(c(0, 1, 3, 1, 1.5, 0, 1, 5, 5, 1, 0, 1.5, 1, 3, 1, 0), 4, byrow = TRUE, dimnames = list(b4, b4)) * 1e-2
q_top <- q_bulk; q_top["A", "G"] <- 2 * q_top["A", "G"]; q_top["T", "C"] <- 2 * q_top["T", "C"]
fam <- as.data.table(codon_families()); ch <- .codon_changes(fam)
sel0 <- setNames(numeric(nrow(fam)), fam$Codon); sel1 <- sel0
sel1[c("TTG", "AGG", "TTC", "TGC", "AGC")] <- 0.5                       # two-fold families only
one_set <- function(q, sel, nG, off) {
  K <- matrix(0, nG, nrow(fam), dimnames = list(paste0("g", off + seq_len(nG)), fam$Codon))
  for (f in unique(fam$Family)) { cs <- fam$Codon[fam$Family == f]; b <- substr(cs, 3, 3)
    v <- .stationary(q[b, b]) * exp(sel[cs]); K[, cs] <- rpois(nG * length(cs), rep(60 * length(cs) * v / sum(v), each = nG)) }
  C <- matrix(0, nG, 256, dimnames = list(rownames(K), paste0(rep(.codons64, each = 4), ".", b4))); for (n in b4) C[, paste0(fam$Codon, ".", n)] <- K / 4
  rt <- q[cbind(substr(ch$from, 3, 3), substr(ch$to, 3, 3))]
  X <- matrix(rpois(nG * nrow(ch), K[, ch$from] * rep(rt, each = nG)), nG, dimnames = list(rownames(K), ch$change))
  list(C = C, X = X)
}
m0 <- one_set(q_bulk, sel0, 1500, 0); m1 <- one_set(q_top, sel0, 1500, 1500); m2 <- one_set(q_top, sel1, 1500, 3000)
run <- function(m) usage_shift_vs_mutation(rbind(m$C, m0$C), rbind(m$X, m0$X), 1:1500, 1501:3000, B = 40)
r1 <- run(m1); r2 <- run(m2); nb <- grepl("two-fold minus four-fold|Same neighbors", r1$measure)
naive <- same_neighbor_shift(rbind(m1$C, m0$C), 1:1500, 1501:3000, B = 5)[is.na(fold), shift]
check(all(naive > 0.1), sprintf("faster transitions alone give two-fold minus four-fold of %.2f to %.2f: the contrast is not a test against mutation by itself", min(naive), max(naive)))
check(all(r1$observed[nb] > 0.1) && max(abs(r1$excess)) < 0.06, sprintf("mutation alone: predicted, largest excess %.3f", max(abs(r1$excess))))
check(mean(r1$excess_lo <= 0 & r1$excess_hi >= 0) >= 0.7, "mutation alone: intervals of the excess cover 0")
check(max(abs(r2$excess[nb] - 0.5)) < 0.06, sprintf("selection of 0.5 on two-fold codons added: excess %.2f to %.2f", min(r2$excess[nb]), max(r2$excess[nb])))
## (5c) the explicit model: codon counts at the equilibrium of mutation x fixation, known fitness, rates not reversible
set.seed(11); Ftrue <- setNames(rnorm(nrow(fam), 0, 0.6), fam$Codon); Ftrue <- Ftrue - ave(Ftrue, fam$Family)
K <- matrix(0, 800, nrow(fam), dimnames = list(NULL, fam$Codon))
for (f in unique(fam$Family)) { cs <- fam$Codon[fam$Family == f]; b <- substr(cs, 3, 3)
  v <- .stationary(q_bulk[b, b] * .fixation_ratio(outer(Ftrue[cs], Ftrue[cs], function(i, j) j - i))); K[, cs] <- rpois(800 * length(cs), rep(150 * length(cs) * v, each = 800)) }
C <- matrix(0, 800, 256, dimnames = list(NULL, paste0(rep(.codons64, each = 4), ".", b4))); C[, paste0(fam$Codon, ".A")] <- K
X <- matrix(rpois(800 * nrow(ch), K[, ch$from] * rep(q_bulk[cbind(substr(ch$from, 3, 3), substr(ch$to, 3, 3))], each = 800)), 800, dimnames = list(NULL, ch$change))
ms <- mutation_selection_by_group(C, X, rep("all", 800), B = 40); e <- ms$codons$F - Ftrue[ms$codons$Codon]
check(max(abs(e)) < 0.15 && abs(mean(e * sign(Ftrue[ms$codons$Codon]))) < 0.02, sprintf("explicit model: fitness of %d codons recovered, largest error %.3f", nrow(ms$codons), max(abs(e))))
check(mean(ms$codons$lo <= Ftrue[ms$codons$Codon] & ms$codons$hi >= Ftrue[ms$codons$Codon]) > 0.85, "explicit model: intervals cover the known fitness")
## (5d) a force on bases (0.5 on every G- and C-ending codon) is fitness, but not codon-specific fitness
Fb <- setNames(ifelse(substr(fam$Codon, 3, 3) %in% c("G", "C"), 0.5, 0), fam$Codon)
for (f in unique(fam$Family)) { cs <- fam$Codon[fam$Family == f]; b <- substr(cs, 3, 3)
  v <- .stationary(q_bulk[b, b] * .fixation_ratio(outer(Fb[cs], Fb[cs], function(i, j) j - i))); K[, cs] <- rpois(800 * length(cs), rep(150 * length(cs) * v, each = 800)) }
C[, paste0(fam$Codon, ".A")] <- K
X <- K[, ch$from] * rep(q_bulk[cbind(substr(ch$from, 3, 3), substr(ch$to, 3, 3))], each = 800); colnames(X) <- ch$change   # expected counts: no sampling noise
m <- mutation_selection_by_group(C, X, rep("all", 800), B = 5)$measures; nb <- grepl("two-fold minus four-fold|Same neighbors", m$measure)
check(max(abs(m$fitness[nb])) < 0.02, sprintf("a force of 0.5 on bases: same-neighbors contrast of fitness at most %.3f", max(abs(m$fitness[nb]))))
check(all(abs(m$fitness[grepl("two-fold families|C and G over", m$measure)] - 0.5) < 0.04), "a force on bases: 0.5 recovered in two-fold and four-fold families")
## the reader: missing lines, three codons, two differences, nonsynonymous, too few lines, majority as origin
f <- tempfile(); writeLines(c("Gene\tCodon_Pos\tAA\tRef_Codon\tIs_Preferred\tGenomic_Positions\tCodon_Variants\tFrequencies",
  "g1\t1\tA\tGCC\tF\t1,2,3\tGCC:153;NNN:30;GCA:4\tx", "g1\t2\tA\tGCC\tF\t1,2,3\tGCC:4;GCA:153\tx", "g1\t3\tT\tACA\tF\t1,2,3\tACA:158;NNN:29\tx",
  "g1\t4\tA\tGCC\tF\t1,2,3\tGCC:150;GCA:4;GCT:3\tx", "g1\t5\tL\tTTA\tF\t1,2,3\tTTA:150;CTA:4\tx", "g1\t6\tF\tTTT\tF\t1,2,3\tTTT:150;TTA:4\tx",
  "g1\t7\tA\tGCC\tF\t1,2,3\tGCC:30;GCA:1\tx", "g2\t1\tF\tTTT\tF\t1,2,3\tNNN:5;TTT:100;TTC:8\tx", "g3\t1\tF\tTTT\tF\t1,2,3\tTTT:100;TTC:8\tx"), f)
v <- rare_third_position_variants(f, c("g1", "g2"), c(0.1, 0.03))
check(sum(v[[1]]) == 3 && v[[1]]["g1", "GCCGCA"] == 1 && v[[1]]["g1", "GCAGCC"] == 1 && v[[1]]["g2", "TTTTTC"] == 1 && sum(v[[2]]) == 2, "rare third-position variants are read and filtered")
## (6) equilibrium: reversible rates with stationary shares mu -------------------------------------
h <- CJ(prev = b4, nxt = b4, anc = b4); share <- mu[paste0(h$prev, h$anc, h$nxt)]; share <- share / ave(share, h$prev, h$nxt, FUN = sum); h[, sh := share]
A <- h[, .(Kind = "A", Gene = "g", anc, der = "", n = NA, k = NA, count = round(1e7 * 0.25), prev, `next` = nxt)]
S <- h[, .(der = b4), by = .(prev, nxt, anc, sh)][der != anc]; S <- merge(S, h[, .(prev, nxt, der = anc, sd = sh)], by = c("prev", "nxt", "der"))
S <- S[, .(Kind = "S", Gene = "g", anc, der, n = 100L, k = 3L, count = round(1e5 * sd), prev, `next` = nxt)]      # rate to b proportional to share of b
f <- tempfile(fileext = ".csv"); fwrite(rbind(A, S), f); v <- mutation_only_expectation(f)
m2 <- mu / ave(mu, paste0(substr(.trip64, 1, 1), substr(.trip64, 3, 3)), FUN = sum)
check(max(abs(v[1, ] - m2)) < 1e-3, "equilibrium of known rates")

if (!ok) { cat("preferred codons from introns: FAILED\n"); quit(status = 1) }
cat("preferred codons from introns test passed\n")
