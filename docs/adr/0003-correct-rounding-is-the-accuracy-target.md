# 0003 — Correct rounding is the accuracy target

**Status**: Accepted; amended for 2.1.0 (where the functions live, below)
**Date**: 2026-11-16

**Item 2 superseded by [0005](0005-accuracy-is-the-reference.md)** (2026-11-17): the golden rows hold the correctly rounded values themselves; the `.cr.tsv` files are gone and no row is "accepted under ADR 0003".

## Context

The oracle's transcendentals come from glibc 2.44 through Rust std: `powf` (6 call sites, including
four `10^x` Henderson–Hasselbalch terms that LLVM may lower to `exp10`), `exp` (2), `ln` (2) and
`exp_m1` (1, the exact integrators' large-step branch). glibc is not correctly rounded everywhere.
The Cyrius stdlib's `f64_exp`/`f64_ln` builtins use x87 on x86 and a polyfill on aarch64, so their
bits differ by target; its polyfills are ≤ 1 ulp but not correctly rounded; it has no public expm1.
The maintainer's standing policy (kimiya ADRs 0005/0006, ushma ADR 0004) is to be better than glibc.

rasayan also leans on Rust's `min`/`max`/`clamp` NaN semantics (62 call sites; the guard layer is
built on them), which the stdlib `f64_min`/`f64_max` do not share.

## Decision

1. **Every transcendental primitive rasayan calls is correctly rounded** and target-independent —
   exp, expm1, ln, pow — as private `_ry_cr_*` functions in `src/mathx.cyr`, vendored from ushma's
   `src/mathx.cyr` (itself kimiya's subset). `_ry_min`, `_ry_max`, `_ry_clamp`, `_ry_is_finite`,
   `_ry_is_nan` and `_ry_powi` reproduce Rust's semantics exactly.
2. **The class-C reference is the corrected oracle**: Rust's operation sequence evaluated with
   correctly rounded primitives (MPFR, `mpfr_ref.py`). Rows where glibc misrounds go to
   `tests/golden/<module>.cr.tsv` and are counted "accepted under ADR 0003". A port value equal to
   glibc's misrounded value on such a row is a failure.
3. **Class C is compared exactly** (0 ulp) once a function is on the `_ry_cr_*` primitives.
4. **Functional parity is unchanged**: results, error codes, check order and branches follow the
   oracle; if a corrected primitive changes a branch, the corrected oracle takes the other branch
   and so must the port.
5. **Which libm call each `powf` site really makes is attributed by disassembling the oracle's
   release build** (M0 step 5), so `exp10` lowering is modeled, not guessed.

## Consequences

- **Positive** — results are the best a double can hold and identical on x86_64 ELF, PE and aarch64.
- **Negative** — rasayan carries a fourth private copy of the primitives (after impetus, kimiya and
  ushma) until upstream hosts a shared set (plan §8).
- **Neutral** — M0 step 8 measures the stdlib alternatives against MPFR, recording what this buys.

## Alternatives considered

- **Stdlib polyfills (≤ 1 ulp, same bits).** Not correctly rounded and no expm1.
- **Copy glibc's bits.** Target-dependent and knowingly wrong in the last place.

## Amendment — 2.1.0 (2026-12-24): the functions are the stdlib's

The decision stands and every golden row keeps its bits. The shared set the *Negative* consequence waits for exists:

- **exp, expm1, ln and pow are ganita's** `ganita_f64_exp_cr`, `ganita_f64_expm1_cr`, `ganita_f64_ln_cr` and
  `ganita_f64_pow_cr` (since ganita 1.3.0; 1.5.1 in cyrius 6.7.24's stdlib). The copy in `src/mathx.cyr`, its tables
  (`src/mathx_data.cyr`) and their generator are gone.
- **`min`, `max`, `clamp` and the saturating `as u32` are the stdlib's** `f64_min`, `f64_max`, `f64_clamp` and
  `f64_to_u32_sat`: since cyrius 6.7.21 they follow Rust in both operands. `src/mathx.cyr` keeps three small functions:
  `_ry_powi` (Rust's repeated multiplication), and `_ry_is_nan` / `_ry_is_finite`, which every guard inlines.
- **What checks them here.** The class-C golden rows compare exactly, as before. `tests/rounding.tcyr` holds 57 results
  from MPFR at arguments chosen to be hard to round or at a branch's edge (`scripts/oracle/rounding_cases.py`), and
  `scripts/oracle/cr_verify.py` compares ganita's functions with MPFR over a sweep, so a ganita that stopped rounding
  correctly fails rasayan's gates and not only its own.
