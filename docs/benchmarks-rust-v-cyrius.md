# Benchmarks: Rust 1.2.0 against the Cyrius port

Speed is measured, not gated (CLAUDE.md). Each module's benchmarks joined this record at its milestone, and every
Rust benchmark (48, `rust-old/benches/benchmarks.rs`) has its Cyrius twin with the same inputs.

- **Rust:** criterion on the frozen crate at tag `1.2.0` (`rust-old/bench-history.csv`, commit `adadf54`, run
  2026-11-17T01:47Z), rustc 1.100.0.
- **Cyrius:** `cyrius bench` (`tests/rasayan.bcyr`) on cyrius 6.7.18, x86_64 ELF (the 2.1.0 section: 6.7.24). Each operation runs in a batch of 10⁶
  (fewer where noted) inside a plain loop whose result is kept, so every Cyrius number includes the loop and a call
  that criterion's inlined, black-boxed loop doesn't have (the `noop` row, 3 ns).
- **Machine:** AMD Ryzen 7 5800H, Linux 7.2, both columns.

## Summary (2.0.0)

Every one of the 48 Rust benchmarks has its Cyrius twin with the same inputs. M9 added the last four:
competitive_inhibition, substrate_inhibition, sequential_bisubstrate and eadie_hofstee_fit. The Cyrius column below is
one `cyrius bench` run at M9 (load 0.7); the Rust column is the frozen 1.2.0 run. The sections after it hold each
part's own measurements and the reasons behind them.

| Benchmark | Rust 1.2.0 | Cyrius 2.0.0 | Cyrius / Rust |
|---|---|---|---|
| michaelis_menten | 1.45 ns | 11 ns | 7.6× |
| hill_equation | 17.8 ns | 155 ns | 8.7× |
| mixed_inhibition | 4.28 ns | 33 ns | 7.7× |
| ping_pong | 2.75 ns | 21 ns | 7.6× |
| arrhenius | 5.91 ns | 50 ns | 8.5× |
| lineweaver_burk_fit | 99.3 ns | 347 ns | 3.5× |
| nernst | 9.61 ns | 73 ns | 7.6× |
| goldman | 11 ns | 92 ns | 8.4× |
| dose_response | 20.3 ns | 154 ns | 7.6× |
| metabolic_tick | 17.6 ns | 107 ns | 6.1× |
| protein_lookup | 3.38 ns | 6 ns | 1.8× |
| molecular_weight | 23.1 ns | 152 ns | 6.6× |
| bioenergy_tick | 27.2 ns | 128 ns | 4.7× |
| enzyme_lookup | 4.43 ns | 82 ns | 18.5× |
| glycolysis_tick | 113 ns | 690 ns | 6.1× |
| tca_tick | 75.4 ns | 468 ns | 6.2× |
| etc_tick | 43.2 ns | 173 ns | 4.0× |
| beta_ox_tick | 19.7 ns | 82 ns | 4.2× |
| amino_catab_tick | 19.7 ns | 99 ns | 5.0× |
| network_tick | 1.02 µs | 4.46 µs | 4.4× |
| network_tick_1s | 55.76 µs | 236.58 µs | 4.2× |
| mapk_tick | 48.8 ns | 213 ns | 4.4× |
| signaling_tick | 154 ns | 700 ns | 4.5× |
| isoelectric_point | 1.81 µs | 18.24 µs | 10.1× |
| isoelectric_point_bjellqvist | 1.81 µs | 18.29 µs | 10.1× |
| extinction_coefficient | 30.5 ns | 165 ns | 5.4× |
| chou_fasman | 298 ns | 1.74 µs | 5.8× |
| substitution_score | 2.29 ns | 15 ns | 6.6× |
| needleman_wunsch_10 | 441 ns | 972 ns | 2.2× |
| needleman_wunsch_300 | 173.87 µs | 526.35 µs | 3.0× |
| ptm_scan_20 | 190 ns | 339 ns | 1.8× |
| domain_scan_20 | 141 ns | 362 ns | 2.6× |
| competitive_inhibition | 3.46 ns | 29 ns | 8.4× |
| substrate_inhibition | 2.4 ns | 24 ns | 10.0× |
| sequential_bisubstrate | 2.81 ns | 26 ns | 9.3× |
| eadie_hofstee_fit | 85.9 ns | 339 ns | 3.9× |
| receptor_occupancy | 1.61 ns | 13 ns | 8.1× |
| fick_flux | 2.51 ns | 20 ns | 8.0× |
| net_charge | 143 ns | 1.62 µs | 11.3× |
| composition | 292 ns | 485 ns | 1.7× |
| score_alignment | 62.1 ns | 180 ns | 2.9× |
| calcium_tick | 40.2 ns | 145 ns | 3.6× |
| jak_stat_tick | 46.9 ns | 152 ns | 3.2× |
| pi3k_tick | 39.6 ns | 141 ns | 3.6× |
| receptor_tick | 10.2 ns | 74 ns | 7.2× |
| nuclear_receptor_tick | 9.16 ns | 76 ns | 8.3× |
| neurotransmitter_tick | 48 ns | 344 ns | 7.2× |
| hormonal_tick | 33.4 ns | 209 ns | 6.3× |

The median ratio is 6.2× (1.7× to 18.5×). Three costs account for most of it:

- **The correctly rounded transcendentals** (ADR 0003): `pow` is about 140 ns, against glibc's 12. They give the
  same bits on every target.
- **The harness loop and a real call** per operation (the `noop` row, 3 ns). Criterion inlines the call into a
  black-boxed loop.
- **No inlining across modules or vectorization** at the pinned toolchain.

The largest ratios fall into three groups:

- **enzyme_lookup, 18.5×**: a case-folded name search over the table. rustc folds it to compares, where the port
  runs a byte loop per entry.
- **net_charge and isoelectric_point, 10–11×**: each evaluation is many correctly rounded `pow` calls, 14 bisection
  steps of them for the pI.
- **The one-line rate laws** (substrate_inhibition, sequential_bisubstrate, competitive_inhibition, 8–10×): the call
  and the loop are most of a 2–3 ns Rust body.

The smallest ratios, 1.7× to 3×, are the sequence functions: composition, the PTM and domain scans,
Needleman-Wunsch and score_alignment. They are integer byte loops with no transcendental, where the two compilers
are closest. The MCP tools and the ai client have no Rust benchmark: their Cyrius-only measurements are in the M8
sections.

## 2.1.0: cyrius 6.7.24

The method was A/B: 2.0.1's tree built with cyrius 6.7.18 and 2.1.0's with 6.7.24, the three compiled benchmark programs
(`rasayan`, `mcp`, `ai`) alternated old, new, new, old three times, each number the median of its six passes. Other
projects' builds kept the machine busy (load 16–48, 16 threads), so every time here is about twice what the sections
below measured on a quiet machine: compare the two columns with each other, not with the Rust column or an earlier
section. The controls are `stdlib/f64_exp` and `stdlib/f64_ln`, x87 instructions that no compiler changes: 0.91 and
0.97. A difference under 10% is no result.

None of the 123 rows is slower. The median ratio is 0.60.

| Benchmark | 2.0.1 on 6.7.18 | 2.1.0 on 6.7.24 | |
|---|---|---|---|
| an f64's serde_json text | 8.73 µs | 2.84 µs | 0.32× |
| a document of ten f64 fields, written | 73.6 µs | 25.3 µs | 0.34× |
| a trace event with three f64 fields, written | 12.2 µs | 4.36 µs | 0.36× |
| MCP `tools/list` | 126.8 µs | 37.2 µs | 0.29× |
| hill_equation | 356 ns | 189 ns | 0.53× |
| enzyme_lookup | 157 ns | 86 ns | 0.54× |
| glycolysis_tick | 1,701 ns | 983 ns | 0.58× |
| network_tick | 11.52 µs | 6.83 µs | 0.59× |
| signaling_tick | 1,618 ns | 1,040 ns | 0.64× |
| needleman_wunsch_300 | 1,326 µs | 1,053 µs | 0.79× |

A second A/B, two passes each at load 36–40, set 2.0.1's own sources built with 6.7.24 against 2.1.0: the median ratio
is 0.98, so most of the gain is the compiler's and the stdlib's. What 2.1.0's own changes give:

| Benchmark, both on 6.7.24 | 2.0.1's sources | 2.1.0 | |
|---|---|---|---|
| an f64's serde_json text | 5.87 µs | 3.00 µs | 0.51× |
| an f64's Display text | 6.32 µs | 3.01 µs | 0.48× |
| a document of ten f64 fields, written | 51.7 µs | 25.7 µs | 0.50× |
| a trace event with three f64 fields, written | 8.56 µs | 4.47 µs | 0.52× |

The rows `mathx/cr_exp`, `cr_expm1`, `cr_ln` and `cr_pow` are `ganita/exp_cr`, `expm1_cr`, `ln_cr` and `pow_cr` now, the
stdlib's functions for the same values.

## 2.0.1: the P(-1) audit

The method was A/B: 2.0.0's tree (`git archive` of the 2.0.0 commit) and 2.0.1's, alternated four times
(old→new twice, then new→old twice), each number the minimum of its four `cyrius bench` runs. Other projects' builds
were running on the machine (load 2.4–2.8), so a difference under about 5% is not a result. The median of 2.0.1 over
2.0.0 is 0.99 across the 123 benchmarks.

| Benchmark | Rust 1.2.0 | Cyrius 2.0.0 | Cyrius 2.0.1 | Cyrius / Rust | What changed |
|---|---|---|---|---|---|
| composition | 292 ns | 519 ns | 252 ns | 0.86× | the 26 counts zeroed as words, not 208 bytes by the stdlib's byte-loop `memset` |
| enzyme_lookup | 4.43 ns | 87 ns | 58 ns | 13× | each entry's length from the generated offsets (no `strlen`), tested first |
| net_charge | 143 ns | 1.74 µs | 1.59 µs | 11× | the counts zeroed as words; the side-chain match stops at its first hit |

The ticks are within 5% of 2.0.0. MAPK, PI3K, JAK-STAT, calcium and the network measure 4–5% slower, while
glycolysis, TCA, signaling and bioenergy measure 2–4% faster. That is code placement, not the changes: every function
after `src/error.cyr` moved, and PI3K's tick with its 2.0.0 event block put back measures the same 153 ns. One
measurement shaped the event fix. The first version kept each event's 2 KB buffer (`_RY_EV_CAP`) in the tick's frame,
and that cost the ticks 5–10% with the event filtered out: jak_stat 165 → 181 ns, etc 187 → 207, metabolic
115 → 129. So the 25 TRACE events build in `_ry_trace_f1` … `_ry_trace_f5`, which hold the buffer in their own frame.
A written event costs what it did (4.7–5.0 µs for three f64 fields to the ring buffer).

## M1 (Cyrius only: the layers are crate-private in Rust, inlined into every tick)

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| noop (harness floor) | 3 | an empty function |
| integrate/relax, `k·dt` 0.01 / 5 | 21 / 70 | the Estrin series / `_ry_cr_expm1` |
| integrate/produce_decay | 22 / 73 | |
| integrate/activate | 27 / 75 | |
| guard/conc, take, shift | 8, 10, 17 | after `_ry_is_finite` / `_ry_is_nan` were inlined (M2 part 1): 9, 9, 16 before |
| guard/positive, accepted | 16 | a value-form Result (18 before) |
| a trace event, filtered out | 4 | the inlined gate |
| a trace event, three f64 fields, written | 5,070 | fmtf's exact printer and sakshi's ring buffer |
| an f64's serde_json / Display text | 3,715 / 3,805 | fmtf's exact bignum printer, vendored from impetus: recorded, not changed here |
| a ten-field JSON document written / read | 31,004 / 6,752 | the read: bayan's tree on an arena, then serde's rules |

## M2 part 1: enzyme

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| michaelis_menten | 1.45 | 12 | 13 | `_ry_guard_conc` and the division; Rust inlines the whole call into the loop |
| hill_equation | 17.80 | 166 | 171 | one correctly rounded `pow` (ADR 0003), ~140 ns, against glibc's ~12 |
| mixed_inhibition | 4.28 | 36 | 40 | two inhibition factors, a guarded division |
| ping_pong | 2.75 | 23 | 27 | |
| arrhenius | 5.91 | 53 | 53 | one correctly rounded `exp` (~46 ns, ADR 0003) |
| lineweaver_burk_fit | 99.31 | 368 | 413 | seven points; the transform applied in both passes, no copy (10⁵ iterations) |
| enzyme_lookup | 4.43 | 82 | 99 | `"Catalase"`, the third entry: a case-folded first-byte check before each length (99 before) |

The review (CLAUDE.md work loop step 5) inlined `_ry_is_finite` as `(x - x) == 0.0` and `_ry_is_nan` as `x != x`,
each one branch-free expression with the bit test's answers on every pattern (`tests/guard.tcyr`: every special class
and 10⁶ random patterns, x86_64 and aarch64), and gave `ry_lookup_enzyme` its first-byte check. What is left is the
calls Rust inlines away and the correctly rounded primitives, which are the accuracy target (ADR 0003), not a cost to
remove.

## M2 part 2: membrane

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| nernst | 9.61 | 80 | one correctly rounded `ln` (53 ns, ADR 0003), against glibc's ~5; four guards, one division |
| goldman | 10.99 | 95 | the same `ln`; two three-term weighted sums, three guards |
| fick_flux | 2.51 | 22 | `_ry_guard_conc`, two guards, one multiply and one divide |

Nothing to remove in review: each is a straight transcription with no allocation, and the gap is the correctly rounded
`ln` and the calls Rust inlines into its benchmark loop.

## M2 part 3: signal

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| dose_response | 20.31 | 169 | the Hill fraction: one correctly rounded `pow` (~140 ns, ADR 0003) |
| receptor_occupancy | 1.61 | 14 | `_ry_guard_conc`, one division, three tests |

Cyrius only (Rust has no bench for them):

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| SecondMessenger tick, dt 0.01 | 105 | three relaxations on the series branch, three `unit` guards, the inlined trace gate |
| SecondMessenger tick, dt 1 | 256 | three correctly rounded `expm1` (~50 ns each) |
| SecondMessenger activate_gq | 42 | four `unit` guards and the IP3 → Ca2+ coupling |

## M2 part 4: metabolism

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| metabolic_tick | 17.58 | 117 | Rust's loop body: a default state, consume_atp(2), regenerate_atp(0.1) |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| regenerate_atp, dt 100 | 157 | the lactate clearance on `expm1` (~50 ns) |
| energy_charge | 53 | the adenylate-kinase split: one `sqrt`, three divisions |

Where the time goes: about 17 calls per tick to the guard and Rust-semantics helpers (`_ry_guard_conc` ×5, `_ry_min`
×4, `_ry_max` ×2, `_ry_guard_unit`, `_ry_guard_valid_dt`, the relaxation, the rate), each a few ns, which Rust inlines
into its loop. They are multi-statement, and `#inline` takes only a single expression at the pin, so the calls stay;
rewriting the M1 foundation's helpers branch-free (with the bit-pattern proofs M2 part 1 gave `_ry_is_finite`) is the
lever if a consumer's profile asks for it.

## M2 part 5: energy

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| bioenergy_tick | 27.22 | 152 | Rust's loop body: a default state, set_exertion(6), tick(1 min); `k·dt` = 1.39 takes the activation's correctly rounded `expm1` (~50 ns, ADR 0003) |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| met_from_power(150, 70) | 27 | the ACSM equation, two guards |
| tick at 12 MET, 0.5 min | 129 | `expm1`, the glycogen shift |

Measured with the machine quiet (load below 1.5; the reference rows, michaelis_menten 12 ns and nernst 79 ns, as
before). The rest of the tick's gap is the same helper calls as metabolism's (`_ry_guard_conc`, `_ry_guard_unit`,
`_ry_max`, the guards; M2 part 4).

## M3 part 1: protein

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| protein_lookup | 3.38 | 6 | 6 | `'W'` through the 26-entry index |
| molecular_weight | 23.10 | 153 | 153 | 20 residues: a lookup call per byte |
| isoelectric_point | 1,807.8 | 18,279 | 18,279 | 14 halvings × up to 9 correctly rounded `pow` (~140 ns each, ADR 0003) |
| isoelectric_point_bjellqvist | 1,812.1 | 18,335 | 18,335 | the same, plus the terminal scan |
| extinction_coefficient | 30.51 | 167 | 167 | a lookup call per byte |
| chou_fasman | 298.31 | 1,839 | 2,437 | Rust's 20-residue peptide; the window sums now pick their column once |
| net_charge | 143.37 | 1,636 | 1,636 | nine `pow` |
| composition | 292.31 | 499 | 499 | |

Measured with the machine quiet (load below 1; the reference rows as before).


## M3 part 2: alignment

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| substitution_score | 2.29 | 18 | 23 | W/Y in BLOSUM62: two index calls; the table pick and the cell read now in place |
| needleman_wunsch_10 | 441.27 | 1,056 | 1,532 | 10 × 10 on BLOSUM62, gap −4; the scratch from an arena reset per call |
| needleman_wunsch_300 | 173,870 | 571,517 | 917,157 | 300 × 280: 6.8 ns a cell (Rust 2.1); 10.9 before review |
| score_alignment | 62.12 | 194 | 213 | 10 residues, ungapped; the saturation now inline |

Measured at load 1.4–2.6 (another project's jobs), with the reference rows (michaelis_menten 12 ns, nernst 80–81 ns)
the same as on a quiet machine. The review cut the Needleman-Wunsch cell from three clamps to one. Rust's
`diag.max(up).max(left)` over saturated sums equals the clamp of the max of the exact i64 sums, because a clamp is
monotone, so every cell keeps its value and the 5,530 rows are unchanged. The loop also carries `prev[j]` and
`curr[j]` in locals, steps pointers instead of multiplying indices, and sign-extends the matrix byte without a branch.

## M3 part 3: ptm

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| ptm_scan_20 | 189.71 | 374 | 560 | the 20 residues once (four sites); a caller buffer of 60 records, where Rust allocates a Vec and a String per site |

Measured at load 4.0–4.7 (another project's jobs), with the reference rows 2–3 % above their quiet values (nernst 82
ns against 80, score_alignment 199 against 194). The review decoded the next character in the scan loop itself
instead of two helper calls per character (560 → 447 ns). It also stopped the myristoylation check at a missing Gly
before it decodes its six-character window (447 → 384; 374 on the final run).

## M3 part 4: domain

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| domain_scan_20 | 140.60 | 383 | 410 | the 20 residues once (no hit); a caller buffer of 180 records, where Rust allocates a Vec of chars and a Vec of hits |

Measured at load 2.3–2.5, with the reference rows at their quiet values (michaelis_menten 12 ns, nernst 79 ns). A
probe of the scan: 109 ns for one residue (filling the ring's first 26 positions), 322 ns for 20 residues that start
no pattern, 1,268 ns for 100. That is about 12 ns a character for the decode and the first-character dispatch. The
review loaded each position's code and start byte in place instead of through the ring helper (410 → 383 ns).

## M4a part 1: glycolysis

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| glycolysis_tick | 112.68 | 755 | 808 | Rust's loop body: a default state, one tick of 0.01 s at ATP 6, ADP 0.5, NAD+/NADH 700; two correctly rounded `pow` (PFK-1's and pyruvate kinase's Hill fractions, ~146 ns each, ADR 0003) against glibc's ~12 |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state stepped on (no reset) | 777 | the pools move off the default |
| tick_regulated, modifier 0.3 | 751 | the network's entry: `tick` with citrate's PFK-1 modifier |
| gapdh_nad_factor | 21 | one guard, two divisions |
| guard/take, guard/shift | 8, 10 | 10 and 17 before the review |

Measured at load 2.0–2.7 (another project's jobs), with the reference rows at their quiet values (michaelis_menten
12 ns, nernst 80 ns, `_ry_cr_pow` 146 ns). After the two `pow` calls (~290 ns), the rest of the tick is about 75 calls
to the rate laws, the guards and the Rust-semantics helpers, which Rust inlines into its loop. The review made each
transfer one call instead of two or three: `_ry_guard_take` compares its operands directly (both are > 0 there), and
`_ry_guard_shift` writes its `take`s out (glycolysis_tick 808 → 755 ns, bioenergy_tick 152 → 148). The rate laws stay
calls: they are `src/enzyme.cyr`'s public functions, multi-statement, so `#inline` does not take them at the pin.

## M4a part 2: TCA

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| tca_tick | 75.40 | 507 | Rust's loop body: a default state, one tick of 0.01 s at pyruvate 0.1, ATP 6, ADP 0.5, NAD+/NADH 700; one correctly rounded `pow` (isocitrate dehydrogenase's Hill fraction, ~145 ns, ADR 0003) and one `sqrt` |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state stepped on (no reset) | 502 | |
| glycolysis feeding TCA, one step | 1,280 | Rust's integration loop body: a glycolysis tick, a TCA tick on its pyruvate, the pyruvate taken back |

Measured at load 2.0–2.8, with the reference rows at their quiet values (michaelis_menten 12 ns, nernst 80 ns,
`_ry_cr_pow` 143 ns). After the `pow`, the tick is about 60 calls to the rate laws, the guards and the Rust-semantics
helpers, which Rust inlines; the transfers are one call each since part 1's review. Nothing further to take out in
review: the rate laws are `src/enzyme.cyr`'s public functions, multi-statement, so `#inline` does not take them.

## M4b part 1: ETC

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Before review (ns) | Notes |
|---|---|---|---|---|
| etc_tick | 43.17 | 197 | 218 | Rust's loop body: a default state, one tick of 0.01 s at NADH 0.5, FADH2 0.1, O2 1, ADP 0.5; no transcendental |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state stepped on (no reset) | 192 | |
| full respiration, one step | 1,629 | Rust's integration loop body: glycolysis, TCA on its pyruvate, the ETC on their NADH and FADH2 |

Measured at load 3.9–4.5 (another project's jobs), with the reference rows within 4 % of their quiet values
(michaelis_menten 12 ns, nernst 81–83 ns). The tick makes about 40 calls (the guards, `_ry_min`, `_ry_max`, the
three-value pump split, the transfers), which Rust inlines. The review wrote `_ry_guard_unit`'s clamp out, one call
per guard instead of two (218 → 197 ns; the SecondMessenger tick at dt 0.01, which makes three, 105 → 91 ns).

## M4b part 2: β-oxidation

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| beta_ox_tick | 19.72 | 88 | Rust's loop body: a default state, one tick of 0.01 s at no malonyl-CoA and NAD+/NADH 700; no transcendental |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state stepped on (no reset) | 111 | |
| feeding TCA, one step | 656 | Rust's integration loop body: a β-oxidation tick, its acetyl-CoA added to TCA's, a TCA tick |

Measured at load 4.4–4.9 (another project's jobs), with the reference rows within 3 % of their quiet values
(michaelis_menten 12 ns, nernst 82 ns). The tick is two Michaelis-Menten calls, three guards, two transfers and the
chain's counts.

## M4b part 3: amino-acid catabolism

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| amino_catab_tick | 19.66 | 105 | Rust's loop body: a default state, one tick of 0.01 s at α-KG 0.3 and NAD+/NADH 700; no transcendental |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state stepped on (no reset) | 101 | |
| feeding TCA, one step | 600–604 | Rust's integration loop body: a catabolism tick on TCA's α-KG, the five skeletons added to TCA's pools, a TCA tick on the pyruvate |

Measured at load 1.4–1.8, with the reference rows at their quiet values (michaelis_menten 11 ns, ping_pong 23 ns,
nernst 79 ns), the same in two runs. The tick is a ping-pong rate, two Michaelis-Menten calls, two concentration
guards, the NAD+ factor's `min`, three capped transfers and the six routed skeletons; Rust inlines all of them.

## M5 part 1: the metabolic network's solve layer (Cyrius only)

Rust 1.2.0's `network_tick` times the whole step, which ports at part 2; the solve layer and the validator are
private or have no Rust bench, so part 1 records them alone.

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| `balanced_nad_ratio` | 1,036–1,051 | a resting step's inputs (h 0.02 s: the pool at ratio 700, the producers' NADH, Complex I's and LDH's capacities): 14 iterations, 16 excess calls |
| `end_of_step_nadh` | 333–338 | the same step's pool plus production: 10 iterations |
| `MetabolicNetwork::validate` | 950–962 | the default network: five pathway validators, then the five pools (38 guards) |

Measured at M5 part 3 on a quiet machine (load 2.8–3.5, two runs), with the reference rows at their quiet values in
the same runs (michaelis_menten 12 ns, glycolysis_tick 746–761 ns, amino_catab_tick 107–109 ns). Part 1's figures,
taken at a load of 5–18, were 2.3–3.4× high. Probe 4 measured 582 ns and 259 ns on its own mix of inputs (fewer
iterations on average); Rust's verbatim functions took 155–187 ns and 98–119 ns there. Hoisting GAPDH's resting
normaliser out of the balance's excess (an exact change, every row identical) gave no difference the load let through,
so it was not kept.

## M5 part 2: the metabolic network's step

| Benchmark | Rust 1.2.0 (µs) | Cyrius (µs) | Notes |
|---|---|---|---|
| network_tick | 1.016 | 4.86–4.91 | Rust's loop body: a default network, one tick of 0.01 s (one step: two producer runs, two solves, the ETC) |
| network_tick_1s | 55.76 | 259–262 | a default network, one tick of 1 s: 50 sub-steps of 0.02 s |

Measured at M5 part 3 on a quiet machine (load 2.8–3.5, two runs; the reference rows as above). Part 2's estimate,
measured at a load of about 20 and scaled by glycolysis_tick's factor, was ≈ 4.8 µs and ≈ 250 µs.

The step is two producer runs (glycolysis, β-oxidation, amino-acid catabolism, TCA: about 1.5 µs quiet each), the
two solves, the ETC step and the bookkeeping. Its fluxes first reached the tick through the stdlib's `memcpy`, which
moved a byte at a time until cyrius 6.7.19: 496 bytes cost 1.9 µs there and 65 ns by struct assignment, so the step's
392 bytes of nested fluxes and `tick`'s 496-byte copy were a quarter of a tick. They became struct assignments, and the
zeroing a word loop (since 2.1.0 the stdlib's `memset`): `tick` went from 15.3 to 11.3 µs in the same loaded
conditions, the same as one `step`.

## M6 part 1: MAPK

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| mapk_tick | 48.77 | 234–235 | Rust's loop body: a default state, one tick of 0.01 s at growth factor 0.5 (the series branch) |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state ticked on (no reset) | 230–231 | |
| tick of 5 s (10 sub-steps of 0.5 s) | 4,370–4,376 | each sub-step's four integrator calls on the `exp_m1` branch (a correctly rounded `exp_m1` each) |

Measured on a quiet machine (load 3.6–3.7, two runs), with the reference rows at their quiet values (michaelis_menten
12 ns, glycolysis_tick 734–758 ns, amino_catab_tick 106–107 ns). A step is three Michaelis-Menten rates, two
`activate` and two `relax` calls, the feedback and the guards.

## M6 part 2: PI3K

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| pi3k_tick | 39.62 | 153–154 | Rust's loop body: a default state, one tick of 0.01 s at receptor activity 0.5 (the series branch) |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state ticked on (no reset) | 150–151 | |
| tick of 5 s | 314 | one step, its three `activate` calls on the `exp_m1` branch |

Measured on a quiet machine (load 3.1–3.4, two runs), with the reference rows at their quiet values (michaelis_menten
12 ns, glycolysis_tick 752–757 ns, mapk_tick 233–234 ns). A tick is three Michaelis-Menten rates and three
`activate` calls.

## M6 part 3: JAK-STAT

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| jak_stat_tick | 46.90 | 159–161 | Rust's loop body: a default state, one tick of 0.01 s at cytokine 0.5 (the series branch) |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state ticked on (no reset) | 156 | |
| tick of 5 s | 319–324 | one step, its three integrators on the `exp_m1` branch |

Measured on a quiet machine (load 0.97–1.04, two runs), with the reference rows at their quiet values (michaelis_menten
11 ns, glycolysis_tick 693–724 ns, mapk_tick 226 ns, pi3k_tick 148–150 ns). A tick is two Michaelis-Menten rates, SOCS's
inhibition, the three integrators and the Patankar dimer step's division.

## M6 part 4: calcium

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| calcium_tick | 40.23 | 152–154 | Rust's loop body: a default state, one tick of 0.01 s at IP3 0.5 (one sub-step, the series branch) |

Cyrius only:

| Benchmark | Cyrius | Notes |
|---|---|---|
| tick, the state ticked on (no reset) | 149–150 ns | |
| tick of 1 s | 10.6–10.7 µs | 100 sub-steps, about 106 ns each |
| tick of 1000 s | 168 µs | 1000 sub-steps of 1 s, PMCA's `produce_decay` on the `exp_m1` branch |

Measured on a quiet machine (load 1.4–1.6, two runs), with the reference rows at their quiet values (michaelis_menten
11–12 ns, glycolysis_tick 724–729 ns, mapk_tick 227 ns, pi3k_tick 149 ns, jak_stat_tick 162 ns). A sub-step is three
saturating rates, the gate's clamp, the pair cap, `take`, the influx's fourth power and `produce_decay`.

## M6 part 5: receptor

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| receptor_tick | 10.24 | 82–83 | Rust's loop body: a default state, one tick of 0.01 s at ligand 0.5 |

Cyrius only:

| Benchmark | Cyrius (ns) | Notes |
|---|---|---|
| tick, the state ticked on (no reset) | 77–78 | |
| tick of 100 s | 90 | every outflow at its cap |

Measured at load 3.9–4.2 (two runs), with the reference rows at their quiet values (michaelis_menten 12 ns,
glycolysis_tick 751–754 ns, calcium_tick 158–159 ns). A tick is five capped transfers, the total and the synthesis,
and the four pool updates; no transcendental.

## M6 part 6: nuclear_receptor

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| nuclear_receptor_tick | 9.16 | 82 | Rust's loop body: a default state, one tick of 0.01 s at hormone 0.5 |

Cyrius only: the state ticked on (no reset) 78 ns; a tick of 100 s 146 ns (the expression's `produce_decay` on the
`exp_m1` branch). Measured at load 2.8, with the reference rows at their quiet values (michaelis_menten 12 ns,
glycolysis_tick 731 ns, receptor_tick 79 ns).

## M6 part 7: the signaling network

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| signaling_tick | 154.4 | 696 | Rust's loop body: a default network, one tick of 0.01 s at growth factor 0.5, cytokine 0.3, IP3 0.2 |

Cyrius only: the network ticked on (no reset) 679 ns; every crosstalk gain at 0.5, 696 ns. Measured at load 0.4,
with the reference rows at their quiet values (michaelis_menten 11 ns, glycolysis_tick 690 ns, mapk_tick 214 ns). A
tick is the four pathway ticks (MAPK 214, PI3K 149, JAK-STAT 162, calcium 153 ns alone) and the crosstalk terms.

## M7 part 1: neurotransmitter

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| neurotransmitter_tick | 47.99 | 346 | Rust's loop body: a default state, one tick of 0.01 s at acetyl-CoA 0.5, stimulus 0.5 |

Cyrius only: the state ticked on (no reset) 340 ns; a 100-s tick (every integrator on its correctly rounded `exp_m1`)
824 ns. Measured at load 0.4, with the reference rows at their quiet values (michaelis_menten 11 ns, glycolysis_tick
688 ns, mapk_tick 216 ns). A tick is six capped Michaelis-Menten syntheses, seven `produce_decay` and two `relax`
integrations, and the two trace-level checks.

## M7 part 2: hormonal

| Benchmark | Rust 1.2.0 (ns) | Cyrius (ns) | Notes |
|---|---|---|---|
| hormonal_tick | 33.37 | 211 | Rust's loop body: a default state, one tick of 0.01 s at the default input |

Cyrius only: the state ticked on (no reset) 208 ns; a 100-s tick (every integrator on its correctly rounded `exp_m1`)
536 ns. Measured at load 0.6, with the reference rows at their quiet values (michaelis_menten 11 ns, glycolysis_tick
690 ns, mapk_tick 215 ns). A tick is three Michaelis-Menten rates, the two feedback factors and the light factor, and
six `produce_decay` integrations.

## M8 part 1: mcp

Rust 1.2.0 has no MCP benchmark; these are Cyrius-only (`tests/mcp.bcyr`), each on an arena reset per call, as a
server runs them.

| Benchmark | Cyrius | Notes |
|---|---|---|
| mcp/tools/call michaelis_menten | 12.0 µs | bote's codec: parse, schema check, handler, reply (probe 6 measured 13.5 µs) |
| mcp/tools/list | 50.3 µs | the eight definitions with their schemas and annotations |
| mcp/kinetics michaelis_menten | 3.5 µs | the handler alone: the argument tree, the rate, the reply |
| mcp/protein isoelectric_point (76 residues) | 23.1 µs | the handler alone; the bisection's 14 charge evaluations on correctly rounded pow |
| mcp/alignment needleman_wunsch (10 × 7) | 3.3 µs | the handler alone |
| mcp/ptm (18 residues) | 12.2 µs | the handler alone: the scan and nine sites written |

Measured at load 0.2, with michaelis_menten at its quiet 11 ns.

## M8 part 2: ai

Rust 1.2.0 has no ai benchmark; these are Cyrius-only (`tests/ai.bcyr`), the client's work outside the network, each on
an arena reset per call.

| Benchmark | Cyrius | Notes |
|---|---|---|
| ai/query body | 7.3 µs | the system prompt (308 bytes) and the question, escaped and written as serde_json writes the body |
| ai/chat answer read | 7.9 µs | a hoosh 2.12.3 chat completion read by serde's rules into the response |
| ai/model list read | 3.4 µs | two models |

Measured at load 0.2, with michaelis_menten at its quiet 11 ns.
