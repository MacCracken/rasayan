# Issues — rasayan

rasayan's issues folder, as every project in the ecosystem keeps one. It holds the issues rasayan raised in
other repositories (below); rasayan's own issues are added here in the same format. A closed one moves to
[`archived/`](archived/) with a note on what closed it.

**Open: none.** Everything rasayan raised upstream is fixed in the toolchain and libraries 2.1.0 is pinned to.

## Raised in other repositories, all closed

What rasayan's probes found in the toolchain and the libraries it builds on during the port, written up in each
target repository's own format and filed there on 2026-11-16. Each went to the repository that owns the code. Where the
defect was already filed by a sibling, rasayan added a section to that issue (an `.addendum.md` here) instead of a
duplicate. This folder keeps rasayan's copies of the texts; the reproducers live in cyrius,
`docs/development/issues/repros/2026-11-16-<slug>.sh`, and exit 1 while the defect is present. All five were run
again for 2.1.0 on cyrius 6.7.24, and exit 0; the one for the unlisted include pins 6.7.18 in the manifest it writes,
and ran with that pin raised.

| Issue (target; filed by) | Closed in | In rasayan 2.1.0 |
|---|---|---|
| [An unlisted stdlib include compiles the toolchain's copy with no word](archived/2026-11-16-unlisted-stdlib-include-resolves-from-the-toolchain.md) (cyrius) | 6.7.20 | the build names the file; one test, for sandhi |
| [A truth test of an f64 is not diagnosed](archived/2026-11-16-f64-truth-test-is-not-diagnosed.md) (cyrius) | 6.7.20 | probe 12 expects the warning |
| [The exponent-literal error never says "exponent"](archived/2026-11-16-exponent-literal-diagnostic-never-says-exponent.md) (cyrius) | 6.7.20 | probe 12 checks the new text |
| [The guide's note on comparing builtin results is stale](archived/2026-11-16-guide-builtin-result-compare-note-is-stale.md) (cyrius) | 6.7.20 | nothing to change |
| [`f()?;` on a `#must_use` fn warns](archived/2026-11-16-must-use-warns-on-question-mark-propagation.md) (cyrius) | 6.7.20 | `src/` writes `?` |
| [`f64_min` / `f64_max` drop a NaN only as the first operand](archived/2026-11-11-f64-min-max-drop-nan-only-as-first-operand.addendum.md) (cyrius; pravash) | 6.7.21 | the stdlib's functions in place of rasayan's |
| [`vec` and `str_builder` abort](archived/2026-11-11-vec-keeps-outgrown-buffer-and-aborts.addendum.md) (cyrius; pravash) | 6.7.21 | the forms that return -1 |
| [`memcpy` / `memset` are byte loops](archived/2026-11-02-memcpy-memset-byte-loops-dominate-frame-copies.addendum.md) (cyrius; not sent, closed first) | 6.7.19 | the stdlib's `memset` in place of a word loop |
| [Correctly rounded exp, ln, pow and expm1](archived/2026-11-09-correctly-rounded-exp-sin-cos-hypot.addendum.md) (ganita; impetus) | ganita 1.3.0 | ganita's functions in place of a vendored copy |
| [`sakshi_span_enter` has no level check](archived/2026-11-11-span-enter-has-no-level-check.addendum.md) (sakshi; ushma) | sakshi 2.6.0 | rasayan opens no span |
| [A JSON integer above `i64::MAX` refuses the document](archived/2026-11-09-json-integer-above-i64-max-refuses-the-document.addendum.md) (bayan; impetus) | bayan 1.11.2 | an f64 field takes such an integer; no reader has a `usize` field |
| [No serde-compatible shortest f64 printer](archived/2026-11-11-no-serde-compatible-shortest-f64-printer.addendum.md) (bayan; ushma) | bayan 1.11.2, cyrius 6.7.23 | `lib/float_text.cyr` in place of a vendored copy |
| [No client bundle](archived/2026-11-15-pramana-no-client-bundle-for-tool-calling.addendum.md) (hoosh; pramana) | hoosh 2.13.2 | not used: rasayan keeps the Rust client's request bytes |

## Seen, and not filed

These are other projects' behaviour that rasayan works with. None stops anything here.

- **bote's `tool_def_new` and `tool_registry_new` store into their `alloc` without a null check** (bote 3.9.0,
  `src/registry.cyr`), so a registration without memory crashes inside bote. Every tool server registers at start-up,
  where nothing is left to report to.
- **sandhi keeps POST and its body on a 301 or 302**, where the Rust client's reqwest switched to GET, and after the last
  allowed hop returns the 3xx as the answer (sandhi 1.14.10). rasayan reports it as `Err(RY_ERR_PROVIDER)` where the Rust
  client had `Http`. No hoosh route redirects.
- **bayan refuses what serde_json skips over**: a lone surrogate escape, or text that is not UTF-8, in a member the
  reader does not know. [ADR 0004](../../adr/0004-serde-compatible-json.md) lists both.
- **`cyrius distlib` warns for the `-mcp` and `-full` bundles** that bote's names are undefined. That is the bundle's
  contract (its consumer declares bote). The `-mcp` bundle does not build for PE through majra, which has no PE futex:
  a recorded constraint.
- **bote's protocol differences from Rust bote 0.92** (annotations in `tools/list`, a bare handler record sent as a text
  block, schema violations as tool errors, `-32602` for an unknown tool): each follows the MCP spec bote targets. They
  are port divergences (ADR 0002 rows 11–13), not bote defects.
