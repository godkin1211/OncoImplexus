# Simulation benchmark

```sh
Rscript inst/benchmark/run_simulation_benchmark.R [out_dir] [n_replicates] [verix_path]
```

Each replicate is a simulated hg38 sample from `simulate_chromoanagenesis()`.
It contains 2 chromothripsis (CT), 2 chromoplexy (CP) and 2 chromoanasynthesis
(CS) events, three decoys and background SVs. The decoys are a balanced
two-chromosome translocation, a small deletion cluster and a focal
amplification. The script runs `detect_chromoanagenesis()` on each sample and
scores the calls with `benchmark_events()`. An event counts as recalled when
a call shares at least half of its SVs and has the right mechanism. Results
are pooled over replicates.

| Scenario | Change from baseline |
|---|---|
| `baseline` | 60 background SVs, CT 10–30 fragments, CP 3–6 chromosomes, CS 4–10 duplications |
| `small_events` | CT 8–12 fragments, CP 3 chromosomes, CS 3–4 duplications |
| `busy_genome` | 400 background SVs |
| `no_deletion_bridges` | CP junctions are balanced (no deletion bridges) |
| `germline` | `germline_mode = TRUE`; adds three repeat-region artifact decoys |
| `germline_no_bridges` | as `germline`, with balanced CP junctions |

## Results (v1.5.0, 30 replicates, 60 events per mechanism and scenario)

"Likely" means calls at `level = "likely"`: High-confidence CT, Likely CP and
Likely CS.

| Mechanism | Scenario | Likely recall | Likely precision | Possible recall | Possible precision |
|---|---|---|---|---|---|
| CT | baseline | 0.75 | 1.00 | 0.80 | 0.93 |
| CT | busy_genome | 0.45 | 1.00 | 0.57 | 0.95 |
| CT | small_events | 0.05 | 1.00 | 0.13 | 1.00 |
| CP | baseline | 0.98 | 1.00 | 1.00 | 0.98 |
| CP | busy_genome | 0.95 | 1.00 | 1.00 | 0.68 |
| CP | no_deletion_bridges | 0.85 | 1.00 | 1.00 | 0.97 |
| CS | baseline | 0.27 | 0.92 | 0.83 | 0.84 |
| CS | busy_genome | 0.40 | 0.77 | 0.90 | 0.14 |
| CS | small_events | 0.08 | 1.00 | 0.33 | 0.68 |

No decoy is called at the Likely level. At the Possible level, the balanced
translocation is called CP in 20 of 120 samples and the deletion cluster is
called CS in 17 of 120.

These runs motivated three changes, all listed in NEWS.md: the
chromothripsis enrichment test, the weakest-link test for chromoplexy chains,
and how chromoanasynthesis counts SVs in its topology criterion. Before those
changes, Likely CS recall was 0.00 and, in the busy genome, Likely CP precision
was 0.74, with balanced translocations called Likely CP in 20 of 120 samples.

## Germline mode

`germline_mode = TRUE` removes interchromosomal breakpoints that pile up
locally, as repeat-region mapping artifacts do. Up to 1.5.0 this pre-filter
also removed every balanced break, because the two junctions of a balanced
break are a few bp apart. From 1.5.1 a pair of opposite-orientation breakends
is kept.

Interchromosomal SVs removed by the pre-filter (30 replicates per scenario):

| Origin | 1.5.0 | 1.5.1 |
|---|---|---|
| Chromoplexy (with deletion bridges) | 72% | 0% |
| Chromoplexy (no deletion bridges) | 100% | 0% |
| Reciprocal translocation decoy | 100% | 0% |
| Repeat-region artifact decoy | 100% | 100% |
| Background translocations | 0% | 0% |

| Mechanism | Scenario | Likely recall 1.5.0 → 1.5.1 | Likely precision 1.5.1 | Possible recall 1.5.0 → 1.5.1 | Possible precision 1.5.1 |
|---|---|---|---|---|---|
| CP | germline | 0.12 → 0.73 | 1.00 | 0.13 → 0.75 | 1.00 |
| CP | germline_no_bridges | 0.00 → 0.68 | 1.00 | 0.00 → 0.80 | 1.00 |
| CT | germline | 0.62 | 1.00 | 0.65 | 0.87 |
| CS | germline | 0.28 | 0.97 | 0.75 | 0.84 |

All the missed germline CP chains span 3 chromosomes. Germline mode requires 4
(`min_chromoplexy_chromosomes = 4`); chains of 4–6 chromosomes were all
detected. Reciprocal translocations are kept in the data but are not called
chromoplexy. The repeat artifacts are synthetic: their only features are
same-orientation calls or 3–5 calls at one locus, which is what the filter
tests. These numbers show the filter no longer removes balanced breaks. They
do not show how well it removes artifacts in real germline data.

## Reading these numbers

* **The simulation is a model.** Events follow published mechanisms: random
  fragment order and orientation with loss for CT (Korbel & Campbell 2013),
  closed translocation chains with deletion bridges for CP (Baca et al. 2013),
  and nested duplications for CS (Liu et al. 2011). Real events are messier.
  Use the numbers to compare detector versions, not as accuracy estimates on
  real data. Thresholds were not tuned to simulator-specific features such as
  the simulated region sizes.
* **Small chromothripsis is missed by design.** After loss, 8–12 fragments
  leave about 4–7 junctions. That is under the 6 interleaved SVs and 7
  oscillating segments that the ShatterSeek criteria require.
* **"Possible chromoanasynthesis" is mostly a CN-gradient flag.** Any CN
  window with a gradient also passes "not BFB" and "local", which is 3 of the
  4 criteria. In a busy genome, random DEL/DUP background produces many such
  windows (precision 0.14). Rely on the Likely tier, or set
  `require_topology_evidence = TRUE`.
* **Chromoplexy chain search can take detours.** A path can step through an
  unrelated breakpoint by ADJACENCY edges without including that breakpoint's
  SV. When it does, the weakest-link test correctly rejects the chain. The
  path search does not always enumerate the clean chain as well, which
  accounts for most of the remaining CP misses at the Likely level.
* **Verix** (`verix bench -f multi multi -l EVENT EVENT`) is run on the first
  replicate of each scenario at the Possible level. It is mechanism-agnostic
  and counts a match as "complete" only when SV membership agrees almost
  exactly, so its F1 is much lower than the `benchmark_events()` recall.
  Most mismatches are "partial": the event is found but its SV set
  differs. In the busy genome, 83% of query events are "spurious", which is
  the CS Possible noise described above.
