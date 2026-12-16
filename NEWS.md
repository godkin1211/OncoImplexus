# OncoImplexus 1.5.2

## Bug fixes

* `read_sv_vcf()` no longer reads paired BND records twice. Callers such as
  DRAGEN and Manta write each BND junction as two mate records.
  StructuralVariantAnnotation pairs them into one SV, but the fallback that
  adds unpaired BNDs matched only on record id, so it added the second mate
  of every pair as a separate SV. Every BND junction, intra- and
  interchromosomal, was counted twice (in one DRAGEN sample, 2,071 SVs >= 1 kb
  instead of 1,505). The duplicates inflated chromoanasynthesis and
  chromothripsis evidence. In `germline_mode` they made every translocation
  look like a same-orientation duplicate call, so all translocations were
  removed and no chromoplexy could be found. BND records are now matched on
  the junction (both breakends), and only truly unpaired records are added.
  This affects any BND-style SV VCF read since 1.1.0. Re-run analyses of such
  VCFs.
* Unpaired BND records now get the remote strand right. The strand of the
  mate breakend was inverted relative to StructuralVariantAnnotation (`t[p[`
  gave `+` instead of `-`). Intrachromosomal unpaired BNDs are now typed
  DEL/DUP/h2hINV/t2tINV from their strands instead of all being labelled TRA.

# OncoImplexus 1.5.1

## Bug fixes

* `germline_mode = TRUE` no longer removes balanced translocations.
  Its pre-filter, `flag_locally_clustered_breakpoints()`, flagged any two
  interchromosomal SVs within 1 kb. The two junctions of every balanced break
  fall within a few bp of each other, so it removed every reciprocal
  translocation and every chromoplexy junction without a deletion bridge.
  A cluster of exactly two SVs with opposite orientations (the two sides of
  one double-strand break) is now kept. Same-orientation duplicate calls and
  piles of three or more calls are still removed. Use
  `keep_balanced_breaks = FALSE` for the old behavior.
  In the new germline benchmark scenarios, chromoplexy recall at the Likely
  level rose from 0.12 to 0.73 (from 0.00 to 0.68 without deletion bridges),
  with precision 1.00. Every remaining miss is a 3-chromosome chain, which
  germline mode excludes by design (`min_chromoplexy_chromosomes = 4`).
  Somatic analyses are not affected.

## New features

* `simulate_chromoanagenesis()` has a `"repeat_artifact"` decoy: 2-5
  same-orientation interchromosomal calls piled up at one locus. Decoys can be
  repeated.
* The simulation benchmark has two germline scenarios (`germline`,
  `germline_no_bridges`), run with `germline_mode = TRUE`, and reports what the
  germline pre-filter removed in `germline_filter.csv`. A fourth argument runs a
  subset of scenarios.

# OncoImplexus 1.5.0

## New features

* `extract_events()` returns one row per called event across chromothripsis,
  chromoplexy and chromoanasynthesis, plus a long `members` table listing the
  SVs of each event. Chromothripsis membership replays the cluster selection of
  `statistical_criteria()`, so member counts match `clusterSize` and
  `number_TRA`; chromoplexy chains are collapsed into connected components;
  chromoanasynthesis regions take SVs with a breakpoint inside the region.
* `export_events_vcf()` writes those events as a multi-record VCF (one record
  per SV, tagged `INFO/EVENT`), usable directly with Verix:
  `verix bench -f multi multi -l EVENT EVENT`. Events that share SVs are
  merged by default (`overlap = "merge"`) because Verix expects each
  breakpoint to belong to a single event per callset.
* `flag_chromoanasynthesis_recurrence()` classifies chromoanasynthesis regions
  by cross-sample recurrence, taking diagnosis into account.
* `simulate_chromoanagenesis()` plants chromothripsis, chromoplexy and
  chromoanasynthesis events from published mechanistic models, along with
  decoys that should not be called and background SVs. It returns SVs, CN
  segments and the truth in the `extract_events()` layout.
  `benchmark_events()` scores calls against that truth (per-mechanism recall
  and precision, a mechanism confusion table and decoy calls).
  `inst/benchmark/run_simulation_benchmark.R` runs replicated scenarios and,
  if Verix is installed, also scores them with Verix.

## Changes in behavior

* The default `min_chromothripsis_size` is now 6 (was 1).
  `classify_chromothripsis()` needs at least 6 intra-chromosomal SVs for any
  positive call, so smaller clusters only added noise downstream.
* `classify_chromothripsis()` now keeps the SV-cluster `start`/`end` computed
  by `statistical_criteria()`. Driver-gene annotation and the HTML report
  therefore use the real chromothripsis region instead of the whole
  chromosome, so genes far from the shattered region are no longer reported.
* Germline chromoanasynthesis calls are hardened against noisy CN profiles:
  new `require_topology_evidence` (enabled by `germline_mode`) and better
  de-duplication of nested sliding windows.
* `SVs()` now raises an error when `sv_id` and the coordinates differ in
  length. It used to warn and renumber `sv_id` from 1, which silently broke
  the link between events, reports and exported VCFs and the original calls.
* Changes calibrated with the simulation benchmark (30 replicates in each of
  4 scenarios; DO17373 calls unchanged):
  * Chromothripsis: the chromosomal breakpoint enrichment test counts all
    breakpoints on the chromosome, as ShatterSeek documents it, instead of
    only translocations (inherited from ShatterSeek 1.1). A purely
    intrachromosomal event used to get `NA` and could pass the clustering
    criterion only through the exponential test. The test is now one-sided.
  * Chromoplexy: a chain is statistically significant only if every
    same-chromosome link is closer than chance (the weakest link decides),
    with Benjamini-Hochberg adjustment over the nearest-neighbour p-values of
    all interchromosomal breakpoints in the sample. Before, a chain was
    significant if its single best link was. Because the two junctions of a
    balanced translocation are always about 1 bp apart, a reciprocal
    translocation plus any translocation within ~10 Mb was called "Likely
    chromoplexy". In a busy genome (400 background SVs), "Likely" precision
    rose from 0.74 to 1.00 and recall went from 1.00 to 0.95. `fdr` now
    reports the weakest link's adjusted p-value.
  * Chromoanasynthesis: topology (tandem duplications, linked chains,
    fold-backs) counts intrachromosomal SVs with at least one breakpoint in
    the CN window. Before, both breakpoints had to fall inside it. The gradient
    window covers only the monotonic part of the CN profile, so nested
    duplications were never counted and almost no event reached "Likely"
    (baseline recall 0.00, now 0.27, precision 0.92).
* `BiocGenerics` and `foreach` are no longer in `Depends` (neither was used),
  so `library(OncoImplexus)` no longer attaches them. `MASS` and `tidyr` are
  no longer required. The cancer gene list cache now lives inside the package
  instead of `.GlobalEnv`.

## Removed

* The exported debugging helpers `debug_circos_svs()`,
  `debug_chromoanagenesis_result()` and `debug_mixed_mechanisms()`.
* The unused `*_v2` chromoplexy evaluation functions
  (`evaluate_chromoplexy_chain_v2()` and helpers). They were not exported, had
  no callers and depended on functions that no longer exist; detection uses
  the `_v3` pipeline.

## Bug fixes

* The HTML report no longer fails when no DNA-repair signatures are available.
* `cluster.SV()` no longer builds an O(n^2) adjacency matrix, which exhausted
  memory on samples with many SVs.
* `summary()` methods for `chromoanagenesis`, `chromoanasynthesis` and
  `mixed_mechanisms` are registered as S3 methods again (they had been
  exported as plain functions).
* `plot_chromoanagenesis_circos()` no longer produces duplicated `start`/`end`
  columns when the chromothripsis table already carries coordinates.

## Infrastructure

* Added a testthat suite with regression tests for the fixes above, run on
  GitHub Actions for pushes and pull requests.
* Added an `R CMD check` workflow. `.Rbuildignore` now keeps local sample data
  and analysis scripts out of source tarballs, and `LICENSE` is the DCF stub
  required by `MIT + file LICENSE` (full text in `LICENSE.md`).
