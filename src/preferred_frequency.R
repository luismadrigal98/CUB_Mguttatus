preferred_frequency_by_gene <- function(codon_freq_file, preferred, genetic_code,
                                        min_called = 50L)
{
  #' Per-gene mean frequency of the preferred codon, from the lines' codon counts.
  #'
  #' Replaces data/all_chromosomes.codon_frequencies_preferred.txt (February
  #' 2026), which Sections 12.2-12.3 read until 2026-11-26. That file had two
  #' problems: its preferred codons were AnaCoDa's (Val GTG, and one codon per
  #' amino-acid letter, so Arg AGG and Ser AGC were applied to the four-fold
  #' CGN and TCN codons, where they cannot occur), and its Preferred_Freq counted
  #' missing genotypes (NNN) as non-preferred, so a gene's value fell with its
  #' missing-data rate.
  #'
  #' Here each codon position is assigned to its synonymous family from the
  #' reference codon (genetic_code, e.g. CTN -> Leu_4, TTR -> Leu_2), the
  #' preferred codon is the one this study calls for that family
  #' (detect_preferred_codons(), Call == "preferred"), and the frequency is
  #' preferred / called among lines with a fully called codon. Positions in
  #' families without a preferred call (Met, Trp, stops, unresolved families)
  #' and positions with fewer than `min_called` called lines are skipped.
  #'
  #' @param codon_freq_file data/all_chromosomes.codon_frequencies.txt
  #'   (columns Gene, Ref_Codon, Codon_Variants "CODON:count;...").
  #' @param preferred preferred_detection$preferred (Family, Preferred_Codon, Call).
  #' @param genetic_code named vector codon -> family label (genetic_code_dna_long).
  #' @param min_called minimum number of lines with a called codon (default 50,
  #'   as for the 4-fold site tables).
  #' @return data.table(Gene_name, Mean_preferred_freq, n_sites); attribute
  #'   "families" lists the family -> preferred codon map used.
  #' ___________________________________________________________________________

  pref <- data.table::as.data.table(preferred)[Call == "preferred", .(Family, Preferred_Codon)]
  if (!nrow(pref)) stop("no families with a preferred call")
  fam_of <- data.table::data.table(Ref_Codon = names(genetic_code), Family = unname(genetic_code))
  fam_of <- merge(fam_of, pref, by = "Family")

  x <- data.table::fread(codon_freq_file, select = c("Gene", "Ref_Codon", "Codon_Variants"),
                         showProgress = FALSE)
  x <- merge(x, fam_of, by = "Ref_Codon")
  x[, site := .I]
  ent <- stringi::stri_split_fixed(x$Codon_Variants, ";")
  long <- data.table::data.table(site = rep(x$site, lengths(ent)), entry = unlist(ent, use.names = FALSE))
  rm(ent)
  long[, `:=`(codon = substr(entry, 1L, 3L), n = as.integer(substring(entry, 5L)))]
  long <- long[!grepl("[^ACGT]", codon)]
  long[, pref_codon := x$Preferred_Codon[site]]
  per_site <- long[, .(called = sum(n), n_pref = sum(n[codon == pref_codon])), by = site]
  rm(long)
  per_site <- per_site[called >= min_called]
  per_site[, `:=`(Gene = x$Gene[site], freq = n_pref / called)]
  out <- per_site[, .(Mean_preferred_freq = mean(freq), n_sites = .N), by = Gene]
  out[, Gene_name := paste0("MgIM767.", Gene)][, Gene := NULL]
  data.table::setcolorder(out, "Gene_name")
  data.table::setattr(out, "families", pref)
  out[]
}
