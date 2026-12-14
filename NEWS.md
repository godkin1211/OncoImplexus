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
