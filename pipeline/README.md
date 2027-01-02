# The CUB paper pipeline

`main_CUB.R` runs the stage scripts in `pipeline/stages/` in order, in one R
session, through `pipeline/runtime.R`. Until 2026-11-26 the pipeline was one
4,244-line script; it is kept verbatim at `archive/main_CUB_monolith_2026-11-26.R`,
and the first split of it into stages reproduced it byte for byte.

## Running

```bash
Rscript main_CUB.R                 # every stage
Rscript main_CUB.R --list          # stage ids
Rscript main_CUB.R --from 14       # resume at stage 14 (loads results/checkpoints/after_13.rds)
Rscript main_CUB.R --only 15       # rerun one stage from the checkpoint before it
sbatch Bash_scripts/run_main_CUB.sh [same options]    # cluster
```

Every run writes `results/run/`:

| File | Content |
|---|---|
| `run_info.tsv` | git commit (and whether the tree was dirty), options, stages, seeds, strict mode, R version, host, SLURM job |
| `input_manifest.tsv` | size and md5 of every file under `data/` |
| `stage_timings.tsv` | seconds and peak memory per stage |
| `sessionInfo.txt` | package versions |
| `key_numbers.tsv` | the contested numbers the manuscript cites (U, V, S counts, divergence times, two-force contrasts, SFS slopes, hump check, single-copy ratios, misorientation), with intervals and the stage that computed them |
| `FAILED.tsv` | stage, error and call, if a stage stopped the run |
| `previous/<run_id>/` | the first four files of earlier runs (`--only` and `--from` replace the current ones) |

Stage 00 also lists every input file with the stage that reads it, and in
strict mode stops at once if any is missing.

Checkpoints (`results/checkpoints/after_NN.rds`) hold the objects later stages
read (`pipeline/checkpoint_contents.tsv`) and the random-number state, so a
resumed run reproduces an uninterrupted one.

## What makes it robust (changes of 2026-11-26)

- **Strict inputs.** A missing required input stops the run with its name
  (`cub_require()`). The single script skipped whole sections silently: the
  divergence block, the intron controls, and the intronic calibration of U and V,
  which every S in the paper depends on. `CUB_STRICT=0` restores the old behavior
  for development.
- **No stale reads.** The U, V calibration used to read
  `results/neutral_mutation_parameters.csv` back from disk, so without the SFS
  inputs it used whatever a previous run had left there. It now uses the fit in
  memory.
- **Reproducible bootstraps.** The CDC bootstrap ran on parallel workers that
  were never seeded, so CDC p-values changed between runs. Each gene now draws
  from `set.seed(1998 + i)`, independent of the number of cores. Each stage NN
  starts from `set.seed(1998 + NN)`, so editing one stage no longer shifts the
  bootstrap draws of every stage after it (`--seed-stream` restores the single
  stream, for comparisons with the old script).
- **Packages and modules.** 28 packages, attached in the old order, replace a
  54-entry list. A missing package used to end the loading loop silently inside
  a `tryCatch`, leaving every later package unattached. 39 explicit `src/`
  files replace sourcing all 76, which also loaded four functions defined twice.
- **Cores.** `parallelly::availableCores()` (the SLURM allocation) replaces
  `parallel::detectCores()` (the whole node).
- **Preferred-codon frequency.** Supplementary Figure 3 was drawn from a
  February 2026 per-site file built with AnaCoDa's codons (Val GTG; Arg AGG and
  Ser AGC applied to the four-fold CGN and TCN codons), and it counted missing
  genotypes as non-preferred. It is now computed from the lines' codon counts
  with this study's calls (`src/preferred_frequency.R`).
- **No figure titles.** `theme_custom()` blanks titles and subtitles; the stage
  code no longer sets them. Counts that were in the Fig 5A subtitle are printed
  to the log for the legend.
- **Stable legends.** With two legends and no explicit order, ggplot2 breaks the
  tie with a hash that varies between runs, so legend rows swapped from one run to
  the next. The divergence and partition plots now set `guide_legend(order = )`;
  verified pixel-identical to the published panels. Set it in any new plot with
  more than one legend.
- **g:Profiler.** Each GO result is saved with its query, background and
  g:Profiler version, and reused only if the service is unreachable and the
  gene lists are identical.
- **The reframe analyses are pipeline stages** (stage 15): selection vs mutation
  by SFS slopes and rare-variant decomposition, the two-force composition
  (C over A+T, G over A+T, C over G), the corrected diversity hump, the
  misorientation estimate with corrected slopes, and the single-copy check.

## Gene-specific mutation bias (2026-11-27)

S_Wright reads every gene at the genome-wide U, V. A gene whose own bias differs
gets an S that is off by the difference in bias log-odds (exactly, in the
weak-mutation limit; `formal/wright_checks`, `shat_global_error`). The rare
variants show that bias rising with S, so S_Wright stretches the S axis (in
`tests/test_local_bias.R`, a bias trend of that size gives S_Wright a slope of
1.16 on the true S; S_local 1.01).

| Where | What |
|---|---|
| stage 06 | `S_local`: each gene's S at its own intronic C content (empirical-Bayes shrinkage, `local_mutation_bias()`), U + V kept. Columns `Q0_local`, `n_intron_local`, `S_local` in `Wright_per_gene_S_Wright.csv`; `S_local_summary.csv`; `FigS_S_local_vs_S_Wright` |
| stage 14 | Fig 7C and 7D on the S_local axis, Wright read at each bin's own bias (`divergence_turnover_fixed_by_S_local.csv`, `pi_and_divergence_by_S_local_components.csv`, `FigS_*_by_S_local`); the Fig S11 local-bias panel uses the same S_local |
| stage 15 | SFS slopes, decomposition and two-force by S_local; two-force against each group's own intronic baseline; `mutation_cycle_ratio.csv`, the reversibility of mutation among C, G and A+T that the two-force decomposition assumes (log cycle ratio 0) |
| stage 15 | McDonald-Kreitman test for weak selection at silent sites (Akashi 1995): direction of polymorphisms vs substitutions on the IM lineage, 4-fold sites and introns of the same genes, by S_Wright, S_local and expression (`mcdonald_kreitman_akashi.csv`, `FigS_mcdonald_kreitman_by_*`). Fixation excess L = ln(D_fav/D_unf) - ln(P_fav/P_unf); `dev` compares the fixed class with the SFS-slope line at frequency 1 (Lean R11), a check of constant mutation bias and selection over time |

S_local subtracts what the introns of the same gene carry, gBGC and splice
constraint included, so it measures the force specific to 4-fold sites.

The algebra is machine-checked (`formal/wright_checks/WrightChecks/Relaxed.lean`):
the S offset; pooled SFS odds = (sum of mutation weights ratio) x e^(S x) whatever
the genes' mutation weights; the misorientation inversion and the exact
condition under which misorientation inflates the slope; detailed balance in the
three-class chain holding iff Kolmogorov's cycle condition. `formal/numeric_crosscheck.R`
checks the R functions against these forms (58 checks).

## Expression measure, breadth and Arg CGN (2026-12-30)

Stage 01 used to average log10(CPM + 1) over all 29 libraries. Ten of them are shallow
PacBio Iso-Seq libraries (all five pools, five of the eight leaf libraries), and CPM is
not corrected for transcript length. Breadth counted libraries, not tissues.

| Column (name unchanged) | Before | Now (`src/expression_profiles.R`) |
|---|---|---|
| `Mean_Log10_Exp` | mean of log10(CPM + 1), 29 libraries | log10(FPKM + 1) on the annotated transcript length, 19 Illumina libraries, averaged over replicates, then lines, then the 8 tissues |
| `Max_Log10_Exp` | highest library | highest of the 8 tissue means |
| `Exp_breadth` | libraries above 1 CPM (0 to 29) | tissues above 1 CPM (0 to 8) |
| `Geom_Mean_CPM` | | renamed `Geom_Mean_FPKM` |

`data/compiled_expression_IM767.txt` is unchanged (AnaCoDa reads it). The library table and
the lengths, `data/expression_libraries.tsv` and `data/expression_transcript_length.tsv`, come
from `miscellanea_code/make_expression_input_tables.R`, which also checks the matrix against the
Salmon files. The reads were quantified on IM62 transcripts, so the lengths are those.

What follows from the new scale:

- **Expression windows** (`PARTITION_*`, now in stage 01). Moved by the share of genes above
  each limit, before any curve was drawn on the new scale: bulk 1.2 to 1.0, trough 1.4-2.0 to
  1.2-1.8, dip 1.8-2.2 to 1.6-2.0, crossover 2.2 to 2.0, elite 2.4 to 2.2. The crossover was
  read off the old curve; in the scratch run the new one reaches zero around 1.6-1.8 and 2.0 is the first
  category clearly above it.
  The functions in `src/` no longer carry defaults for these limits.
- **Expression groups** of stages 15 and 18 are now by gene rank (`expression_groups()`: thirds,
  with the top third split at the 90th and 98th percentiles). The fixed log10 bins would have
  left 67 genes in the top one.
- **Smooths on breadth** have at most 8 or 9 distinct values, fewer than mgcv's default basis:
  `k` is set (`smooth_k()`), and the fixed breadth levels in plots are 1, 4 and 8.

**Arg CGN has no preferred codon** (`S_EXCLUDED_FAMILIES`, stage 05) and is out of S, of the
preferred/unpreferred classes and of the tRNA comparison. Stage 05 refits each leading codon against
its best rival of the other base class (C/G vs A/T) and writes `preferred_codon_head_to_head.csv`. CGC
and CGT cannot be told apart with either measure, and no gene encodes the tRNA that pairs exactly with
CGC. Gly GGC over GGT is also borderline (0.20, 95% CI -0.02 to 0.43) but stays in: 35 genes encode the
tRNA that pairs exactly with GGC and none the one for GGT. Without Gly as well, S >= 1 in 16.7% of genes
and not 16.3% (rank correlation 0.97). Analyses that compare bases and not preferred codons (4-fold
diversity, the site-frequency spectra, divergence) still use all eight 4-fold families.

**What to expect from the first full run** (from a scratch run with few bootstraps). The excess of
preferred over unpreferred polymorphism above the crossover grows from +6.9% to +18.6%, because long
genes that CPM ranked too high leave the top group, and the dip before the crossover (-5.8%) disappears.
That larger number is not by itself stronger evidence of selection for preferred codons. Against the
A/T control the preferred pairs barely gain (C/W minus A/T: +8.5 points before, +11.4 [2.3, 21.5] now);
what grows is the lag of the G/W pairs (G/W minus A/T: -11.0 before, -25.7 [-35.5, -15.6] now). The new
top genes are short (median CDS 708 nt, 1,134 nt for all genes), so quote the contrast next to its
length-matched version (`pipeline/exploratory/expression_measures_2026-12-30/`, script 13).

Checkpoints now carry a data version (`.data_version` in `runtime.R`), and one written before this
change is refused: run every stage from 00.

## The next cluster run

The intronic script gained `--polarized-out` (2026-11-26): the intronic spectrum
polarized by both outgroups, which stage 15 needs for the gBGC test. Rerun it,
then the pipeline after it:

```bash
cd /home/l338m483/scratch/CUB/CUB_Mguttatus && git pull
JID=$(OUTGROUPS="JUNG1=data/divergence/intron_outgroup_JUNG1.fa.gz KONZA=data/divergence/intron_outgroup_KONZA.fa.gz" \
  sbatch --parsable Bash_scripts/run_intronic_twostate.sh \
    /home/l338m483/scratch/VCF_lines/Lines187.to.IM767v2.1.vcf.gz \
    data/Mguttatusvar_IM767_887_v2.1.gene.gff3 data/intron_2_allele.csv data/intron_sfs_by_gene.csv)
sbatch --dependency=afterok:$JID Bash_scripts/run_main_CUB.sh
```

Check the intronic log for `Writing data/intron_polarized_sfs.csv (... polarized
segregating sites ...)`, then `results/run/stage_timings.tsv` (all `TRUE`) and
`results/run/key_numbers.tsv`.

## Mapping controls for the joint SFS model (2026-12)

Introns map and call worse than coding sequence, and missingness depends on the allele a
line carries (common non-reference alleles drop lines out of the calls). Two site classes
that map like coding sequence but carry no codon selection check that the 4-fold vs intron
contrast of the joint SFS model (`src/sfs_joint_model.R`) is not a mapping artifact:

- **UTR exons**: `calculate_intronic_twostatepi.py --region utr`, the UTR pieces of the
  primary transcript minus every CDS position of any isoform, polarized with UTR outgroup
  tracks (`divergence_by_gene.py --utr-tracks`); output split into `_utr5` and `_utr3`.
- **Splice-proximal introns**: `--junction-window 30,150`, intronic positions 31–150 bp
  from a splice site, whose reads overlap the exon. This is a mapping filter on the same
  introns, not a positional analysis of selection (positional work stays in
  `paper2_linked_selection.R`).

Cluster (outputs in `data/mapping_controls/`, never over the intronic files), then the pipeline
from stage 15 (the checkpoints after 15-17 of runs before 2026-12-09 lack the objects stage 18
reads, so `--only 18` on them fails):

```bash
mkdir -p data/mapping_controls/divergence
DIV=$(UTR_TRACKS=1 sbatch --parsable Bash_scripts/run_divergence_by_gene.sh "" data/mapping_controls/divergence)
REGION=utr OUTGROUPS="JUNG1=data/mapping_controls/divergence/utr_outgroup_JUNG1.fa.gz KONZA=data/mapping_controls/divergence/utr_outgroup_KONZA.fa.gz" \
  POLARIZED_OUT=data/mapping_controls/utr_polarized_sfs.csv \
  sbatch --dependency=afterok:$DIV Bash_scripts/run_intronic_twostate.sh \
  /home/l338m483/scratch/VCF_lines/Lines187.to.IM767v2.1.vcf.gz data/Mguttatusvar_IM767_887_v2.1.gene.gff3 \
  data/mapping_controls/utr_2_allele.csv data/mapping_controls/utr_sfs_by_gene.csv
JUNCTION_WINDOW=30,150 OUTGROUPS="JUNG1=data/divergence/intron_outgroup_JUNG1.fa.gz KONZA=data/divergence/intron_outgroup_KONZA.fa.gz" \
  POLARIZED_OUT=data/mapping_controls/intron_junction_polarized_sfs.csv \
  sbatch Bash_scripts/run_intronic_twostate.sh \
  /home/l338m483/scratch/VCF_lines/Lines187.to.IM767v2.1.vcf.gz data/Mguttatusvar_IM767_887_v2.1.gene.gff3 \
  data/mapping_controls/intron_junction_2_allele.csv data/mapping_controls/intron_junction_sfs_by_gene.csv
```

Give the UTR and junction sbatch lines `--parsable` and capture their ids (`UTR=$(...)`,
`JUN=$(...)`), then start the pipeline when both have finished:

```bash
sbatch --dependency=afterok:$UTR:$JUN Bash_scripts/run_main_CUB.sh --from 15
```

Stage 18 bootstraps every site class (SFS_BOOT, default 500 replicates): about 30 min on 16 cores
with 4-fold sites and introns, roughly 2.5x that with the three mapping-control classes.

Tests: `python3 tests/test_intronic_regions.py`, `python3 tests/test_divergence_utr_tracks.py`.

## Kinds of change (stage 19, 2026-12-24)

Stage 18 fits one force b to every strong-over-weak change. At 4-fold sites that force is
not uniform: it is largest for changes that gain or lose a CpG and absent from
transversions that do not touch one. Stage 19 fits one force per kind of change
(`src/sfs_kind_of_change.R`): transition or transversion, changing a CpG or not, and
C<->G changes by which allele makes the CpG. It asks whether the CpG preference is
specific to coding sequence, so the introns, UTRs and splice-proximal introns need the
two flanking bases of every site. `calculate_intronic_twostatepi.py --context-fasta` adds
them (columns `prev`, `next`, transcript orientation; the genome must be the VCF's
reference, or the script stops). At 4-fold sites the stage reads them from the genome.

One command on the login node submits the three extractions (about 75 min each, outputs in
`data/context/`, nothing else overwritten) and stage 19 after them:

```bash
bash Bash_scripts/submit_kind_of_change.sh               # DRY_RUN=1 prints the calls only
AFTER=<job id> bash Bash_scripts/submit_kind_of_change.sh   # a main_CUB run is still going
```

Stage 19 stops if the new intron table, summed over the flanking bases, is not the table
stages 15 and 18 used. It needs `fourfold_sites`, `div_sites_tab` and `control_meta`, taken
from the checkpoint after stage 17 when the one after 18 predates 2026-12-24. Cost: about
0.7 core-minutes per bootstrap replicate with all five site classes (`SFS_BOOT`, default 500).

| Output (`results/`) | Content |
|---|---|
| `sfs_kind_of_change_summary.csv` | every force with its 95% interval, and 4-fold minus each other class (paired bootstrap) |
| `sfs_transitions_by_neighboring_base.csv` | C<->T by next base, G<->A by previous base |
| `sfs_kind_of_change_sensitivity.csv` | without singletons; misorientation fixed at 1% |
| `sfs_kind_of_change_bootstrap.csv` | the replicates |
| `figure_panels/FigK_*` | the forces by kind, exon count, expression and neighboring base |

What it cannot separate: selection on CpG (methylation included) from a recent rise in the
rate of every kind of mutation at CpG in coding sequence only.

**Misread ancestors (added 2027-01-02).** The main table fits one misorientation rate. Two
checks follow it: one free rate per kind of change (`sfs_kind_of_change_misorientation_per_kind.csv`),
and a grid of extra G/C>A/T transitions read as A/T>G/C (`sfs_kind_of_change_misorientation_grid.csv`).
In a scratch run (40 bootstraps) the excess of 4-fold sites over introns stays: non-CpG
transitions 0.38 [0.34, 0.43], CpG transitions 0.63 [0.59, 0.67]. An error shared by both site
classes cancels; to remove the non-CpG excess, 7-8% of these transitions would have to be
misread at 4-fold sites and none more in introns.

**C over G by expression (added 2027-01-02).** `sfs_allele_design()` reads the same spectra as a
force for C over G whatever the change, which gene conversion cannot produce
(`sfs_C_over_G_by_expression.csv`). It is the polymorphism counterpart of stage 20.

## Codon preference against introns, and the mutation-selection model (stage 20, 2027-01-02)

Stage 05 takes the preferred codon from the most highly expressed genes. de Oliveira et al.
(2021, MBE 38:3247) show that this can name the wrong codon. Stage 20 asks the question without
expression: which codon is used more than introns of the same genes predict, at third positions
with the same two neighboring bases (`src/preferred_from_introns.R`)? Mutation, CpG effects, gene
conversion and regional composition act on introns too, so they are part of the expectation.

| Output (`results/`) | Content |
|---|---|
| `preferred_codons_vs_introns.csv` | per family: the codon called from expression, from introns, from 3' UTRs, from rare intron SNPs (mutation only), from the top 2% and from intronless genes, with margins and 95% intervals |
| `codon_preference_vs_introns.csv`, `preferred_codons_vs_introns_no_CpG.csv` | preference of every codon, all contexts and without CpG |
| `codon_preference_vs_introns_by_expression.csv` | preference by expression for codons, 3' UTRs and 5' UTRs |
| `codon_preference_shift_top_vs_bulk.csv` | top 2% against the 33-90% bulk, also matched on exon number and CDS length |
| `same_neighbors_two_vs_four_fold.csv` | the same base change beside the same bases in two-fold and four-fold families, observed usage only |
| `codon_usage_shift_vs_mutation_rates.csv` | change of usage with expression, the change that measured mutation rates predict, and the rest |
| `mutation_selection_by_expression.csv`, `codon_fitness_by_expression.csv` | explicit mutation-selection model: usage, mutation alone and fitness, by expression |
| `mutation_selection_checks.csv` | the model without ribosomal proteins, and against bulk genes with the CDS lengths of the top 2% |
| `figure_panels/FigP_A-C` | preference by expression; usage split into mutation and fitness; preference of every codon |

**The explicit model.** Yang & Nielsen (2008, MBE 25:568) write the share of a codon as the
equilibrium of mutation times exp(F), F being the scaled fitness of the codon. They fit both parts
to substitutions between species, with one set of mutation rates for every site. Here mutation is
measured: one rate per codon change, from synonymous variants at frequency <= 10% (or 3%) at the
same codons of the same genes. F (4Nes) is what the codon shares need on top. CODEML's own test
is not used: with mutation that depends on neighboring bases it can reject the neutral model without selection
(their Discussion), and it needs alignments with other species.

How to read it:

- **Base class is the easy part.** Third positions are richer in G and C than introns, so C/G-ending
  calls are nearly automatic. The exact codon, C or G, is the informative comparison.
- **The expression pattern has a control, and it is not clean.** 3' UTRs barely shift. 5' UTRs do
  shift toward C at the top, by about half as much as codons. Introns shift the other way in C over G.
- **Usage in two-fold against four-fold families is not a test against mutation.** A change of
  transition rates gives a difference too, because transversions dilute it in four-fold families.
  The test is the same contrast for fitness, after the measured rates are taken out.
- **Fitness is not only codon selection.** In a two-fold family F is the log ratio of rare variants away
  from a codon to rare variants toward it. A force gives that, gene conversion included, and so does a
  composition that is not at equilibrium. A constant force on bases cancels in the same-neighbors contrast.
  A recent change of transition rates does not cancel after T, but it has the same sign in both kinds of
  family, which is not what the pairs after G show.
- **These are not independent of stage 19.** Both read spectra of overlapping variants.
- Composition is a long-term average. It does not say that selection of this size acts today.

Needs `control_meta` (checkpoint after stage 17, 18 or 19) and the calls of stage 05. About 2 minutes
with `INTRON_BOOT=500` (default). After a full run made before this stage existed:

```bash
sbatch Bash_scripts/run_main_CUB.sh --only 19,20
```

## Tests

```bash
Rscript tests/test_pipeline_static.R       # seconds: parse, every call resolves, packages, no titles
Rscript tests/test_wright_core.R           # Wright Q, pi, inversion, exact fixed-difference prediction
Rscript tests/test_sfs_slope_simulation.R  # ~2 min: SFS slope recovers S, ignores mutation bias, misorientation
python3 tests/test_intronic_polarized.py   # synthetic VCF: --polarized-out counts, strands, outputs unchanged
python3 tests/test_polarized_context.py    # flanking bases of polarized sites, both strands, all site classes
Rscript tests/test_sfs_joint_model.R       # joint SFS model: recovers known forces, gradients, bootstrap
Rscript tests/test_sfs_kind_of_change.R    # by kind of change: CpG tags, neighbors, recovery, bootstrap
Rscript tests/test_preferred_from_introns.R  # contexts counted right; no false preference; known selection recovered
Rscript tests/test_expression_profiles.R   # expression level, maximum, breadth; windows; smooths on breadth
Rscript tests/test_local_bias.R            # S_local recovers S when mutation bias varies with S
Rscript formal/numeric_crosscheck.R        # R code against the Lean-proved closed forms
(cd formal/wright_checks && lake build)    # the proofs (Lean 4 + Mathlib in ~/.elan)
Rscript tests/compare_results.R <results_A> <results_B> [report.tsv]   # two runs, file by file
```

## Stages and what the manuscript takes from each

| Stage | Former section | Manuscript items (output in `results/`) |
|---|---|---|
| 00 setup | 1-2 | packages, modules, globals, plant preferred-codon table |
| 01 data | 3 | CDS, codon counts, expression (`Expression_Profiles_Summary.csv`), expression windows of stages 11-15 |
| 02 CUB metrics, CDC | 4-5 | Fig 1 (`codon_usage_barplot.pdf`, `pr2_plot.pdf`); Fig S1 (`neutrality_plot.pdf`, `enc_plot.pdf`); Table S1 (G-test) |
| 03 CDC vs expression | 5.5-6 | Fig 2 (`GAM_Interaction_Predictions_CDC.pdf`); Fig S4 (`CDC_detrended_Medians_CI.pdf`) |
| 04 CAI | 7 | Fig S2 (`CAI_by_expression_group_Median_CI.pdf`) |
| 05 optimal codons, tRNA | 8.2 | Fig 3 (`codon_share_expression_regimes.pdf`); Fig 6 (`trna_supply_vs_preference.pdf`); Fig S7 (`preferred_codon_regime_contrast.pdf`) |
| 06 Wright, drift barrier | 8.3.4-8.3.5 | Fig 5A (`Drift_barrier_distribution.pdf`); `Wright_per_gene_S_Wright.csv`; handoff for `supplementary_anacoda.R` (Fig 5B, Fig S6, Table S5) |
| 07 GO, top genes | 8.4-8.5 | Tables S2-S3 (`Go_enrichment_selection_S_Wright.csv`, `Top_genes_strong_selection_S_Wright.csv`) |
| 08 ordination | 10 | Fig S5 (`CA_preference_biplot.pdf`, `PCA_preference_biplot.pdf`) |
| 09 comparative plants | 9 | Fig 4 (`plant_codon_preference_comparison_colored.pdf`) |
| 10 tRNA correlation | 11 | cited correlation (`tRNA_analysis_copynumber/`, `aa_trna_sanity_check/`) |
| 11 diversity by expression | 12.1-12.1b-bis | Fig 7A (`figure_panels/Fig7A_*`); recombination control |
| 12 polymorphism partition | 12.1c | Fig S8 (`figure_panels/FigS_polymorphism_partition_two_class.pdf`) |
| 13 intron controls | 12.1e-12.1h | Fig 7B; Fig S13; Table S6 (`pi_4fold_over_intron_by_S.csv`) |
| 14 divergence | 12.1i | Fig 7C-D; Figs S9-S12, S14; Table S7 (`divergence_0fold_4fold_intron_by_expression.csv`) |
| 15 selection vs mutation | 12.1j-12.1k | reframe: `FigS_sfs_selection_slopes_by_*`, `FigS_composition_mutation_selection_by_*`, `FigS_two_force_composition_by_expression`, `FigS_diversity_hump_corrected`, `FigS_sfs_slopes_4fold_vs_intron_by_*` (the gBGC test), and the tables listed in the stage |
| 16 preferred frequency | 12.2-12.3 | Fig S3 (`Preferred_Mean_preferred_freq_Partial_Effect.pdf`) |
| 17 hump by compartment | 14 | the former "hump" claim; superseded by stage 15 (b), see below |
| 18 joint SFS model | new (2026-12) | the 4-fold vs intron force b, with mapping controls |
| 19 SFS by kind of change | new (2026-12-24) | the same force split by CpG and transition/transversion (`sfs_kind_of_change_*.csv`, `FigK_*`); C over G by expression |
| 20 preferred codons vs introns | new (2027-01-02) | preferred codons without expression; codon usage split into measured mutation and fitness, by expression (`FigP_*`); no outgroup |

Not produced by the pipeline: Table 1 (intron and intergenic nucleotide
frequencies, an AnaCoDa input), Table S4 (sequencing replicates) and Table S8
(glossary). `pipeline/exploratory/codon_site_gams_by_ending.R` (the former
Section 16) is not run: it used the AnaCoDa-era preferred codons, its C- vs
G-ending split has no meaning now that every four-fold call is C-ending, and the
manuscript does not cite it.

## Open items for the manuscript

- **Section 14's hump test** (paired t-test over chromosomes of GC-segregating
  vs AT-only 4-fold minus intron diversity) compares site classes whose neutral
  diversity differs anyway. The corrected check (stage 15 b) finds the effect of
  selection on 4-fold diversity cannot be isolated empirically; the Results
  claim must follow it.
- **Supplementary Figure 3** changes with the corrected preferred-codon
  frequency (`preferred_frequency_new_vs_AnaCoDa_file.csv` records old vs new).
- **SFS slopes** are inflated by misoriented sites when mutation is AT-biased
  (2% misorientation turns S = 1 into a slope of 1.5 in the simulation test).
  Report them next to the slopes corrected at the estimated rate
  (`outgroup_disagreement_and_misorientation.csv`,
  `sfs_direction_slopes_misorientation.csv`).
- CDC p-values and everything bootstrapped change once at the Monte Carlo level
  (per-gene and per-stage seeds); re-check cited intervals against the new run.
