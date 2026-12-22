# GA search controls and effort accounting

The GA measures a CF/contact-function scoring proxy. The entropy of its score
histogram describes how this population occupies energy bins. It cannot establish
a Boltzmann ensemble entropy, physical equilibration, or binding free energy.

## Replaying and testing search changes

All switches in the table default to off. Test them independently. Exact
fixed-seed agreement with historical valid runs is a requirement for the
off path under [METHODOLOGY.md §1](../../METHODOLOGY.md#1-reproducibility--parity-gate-run-before-any-merge).
The enabled paths can change the sampled population, the stopping generation,
or both. Their unit tests do not establish an accuracy or speed benefit.
For multithreaded determinism and accuracy comparisons use METHODOLOGY.md
§§2–3. No switch below changes the final pose-ranking rule.

| Setting | Effect when enabled |
| --- | --- |
| `FLEXAIDDS_SEC_GUARD=1` | Use the joint CF trajectory and maximum per-gene entropy test below. Independent stagnation, adaptive-patience, and endpoint-only exits cannot bypass it. |
| `FLEXAIDDS_RESCUE_SYNC=1` | Draw representable bins for catastrophic rescue and encode matching genes. Refresh CF for dirty parents, recompute selection weights and update adaptive fitness statistics after catastrophic, basin or BOOM injection. |
| `FLEXAIDDS_MUTATION_31BIT=1` | Keep the classic 32 draws per locus and discard the sign bit of the resulting code. Applies to the GA path with gene limits. Granular mutation uses its existing independent rule. |
| `FLEXAIDDS_RNG_STREAM_FIX=1` | Keep each thread's logical generators independent. A stream switch cannot rewind the previous sequence. |
| `FLEXAIDDS_VORONOI_KEYED_JITTER=1` | Derive hull-fallback jitter from the master seed and pose/atom identity without consuming a stream draw. This switch is independent of stream isolation. |
| `FLEXAIDDS_PHENOTYPE_UNIQUE=1` | Compare complete canonical phenotype-bin vectors, including the initialization and reproduction stages. The existing phenotype-changing mutation policy remains active. |

The classic uniqueness map retains historical rounded keys for replay. Exact
bin comparisons can distinguish negative coordinates that collide under the
classic rounding rule. Both policies fail explicitly after 10,000 consecutive
rejections at one slot. Accepting a proposal resets that count. The limit
detects lack of progress and does not prove the remaining space is empty.
Exhaustion does not grant permission to accept duplicates. Granular mode
retains its per-generation reset.

## Reading the SEC trace

The guard fixes the CF histogram edges at the generation-zero minimum and
maximum and counts values below and above that range in two overflow bins.
It also measures the usual adaptive-support H. A qualifying check requires
both entropies at or below the existing soft threshold, a contracted IQR and
10th-to-90th percentile width relative to generation zero, and a raw span no
larger than the original. A zero width may remain zero. Quantile indices are
the floor of the requested fraction times the last sorted index.

Every gene must have normalized allele entropy below the configured diversity
threshold, including when the rescue monitor is off. The guard uses 0.3 if
the threshold was left unset. Across the entire configured window the range
of each entropy must be within the configured tolerance in nats. Changes in
IQR must be within that tolerance times the original IQR. The extrema and
10th and 90th percentiles use the original 10th-to-90th width as their scale.
No width may end above its value at the start of the window. A failed check,
grid repartition or rescue clears the window without moving the reference.
A nonfinite reference prevents convergence. With the guard enabled,
`ENTRCNVG=0` keeps the trace and disables the guarded exit.

`FLEXAIDDS_NO_SEC` retains its presence-based contract, including the literal
value `0`. It now also suppresses `FLEXAIDDS_ADAPTIVE_GENERATIONS` patience.
For a full-depth diagnostic trace use both `FLEXAIDDS_NO_SEC=1` and
`FLEXAIDDS_SEC_GUARD=1`. The `[SEC-CHECK]` record reports `would_stop`
without ending the search. `FLEXAIDDS_BENCHMARK` alone only suppresses legacy
stagnation termination. Full depth still permits human stop and abort files.

## Reading the effort records

- `[GA-SEARCH]` reports the selected controls. The legacy paths warn when
  sign-bit collapse, unsynchronized rescue or rewind-prone fallback occurs.
- `[GA-STOP]` reports the exit reason and completed reproductions. A check
  before reproduction at generation 50 means 49 completed generations.
- `[GA-CALLS]` separates initialization, repopulation, rescue, reproduction,
  monitoring and post-search work inside one GA invocation. These are deltas of
  the process-wide `eval_chromosome` counter and assume serial GA invocations
  within one process. Direct target calls outside that function are excluded.
  The terminal process-wide `[EVALS]` can include later exact rescoring.
- Generation timing divides elapsed monotonic wall time by measured calls for
  those same completed generations and reports `n/a` if no calls occurred.
- `[GA-SNAPSHOTS]` distinguishes allocated capacity, written prefix and
  deduplicated survivors. Storage is a checked slab for the actual saved
  fraction. Reordering records does not change ownership of the slab.

The focused regressions exercise synthetic populations, decoding, parent
selection, interleaved jitter, and the real generation loop with a synthetic
target. Use the full build and test procedure in METHODOLOGY.md §4 before
integration. A passing synthetic fixture does not verify campaign outputs.

## Regional multi-model chromosomes

A multi-model chromosome has one more gene than the number of physical
coordinates. The final gene selects the receptor model. The regional winner,
its saved copy and the model-identity routines retain that gene. Coordinate
reconstruction and CF evaluation use only the physical parameters. The
single-model layout and the existing model-strain convention are unchanged.

Regional docking still sets the translation step to the span of the local
index range. For a region with more than two points, that choice can exclude
interior grid indices from ordinary random initialization. This ownership
repair leaves the sampling rule unchanged. The multi-model regression tests
check array bounds and the selected receptor index. They do not establish
coverage of the regional grid or accuracy of the conformer search.
