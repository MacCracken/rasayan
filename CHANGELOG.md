# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.1.0] - 2026-12-24

The toolchain moves from cyrius 6.7.18 to 6.7.24 and the optional bote from 3.8.15 to 3.9.0. rasayan stops carrying what
the stdlib lacked: the correctly rounded `exp`, `ln`, `exp_m1` and `pow`, the f64 printer for serde_json's text, and the
minimum, maximum, clamp and cast with Rust's rules are the stdlib's now. No public name, signature or error code
changes, and every golden row keeps its bits. It is a minor release because some documents that were refused are now
read, and a few that were read are now refused (below).

A project that builds rasayan 2.1.0 needs cyrius 6.7.23 or later, for the stdlib's `float_text`. mastishk's and
sharira's own test suites for the parts that call rasayan pass on it, built at 6.7.24.

### Changed

- **json** (ADR 0004): the `ry_<type>_from_json` readers and the AI client's answers are read closer to serde_json, on
  bayan 1.11.7. Read now, and refused by 2.0.1:
  - an integer past the i64 range, in an f64 field, which takes the nearest double, or in a member the type does not
    have;
  - a repeated key in a member the type does not have, or that member itself given twice. A field given twice is still
    refused, as serde refuses it;
  - nesting to 512 levels (128 before).
- **json**, the other way. Refused now, and read by 2.0.1:
  - the integer `-0` in an integer field, which was 0. serde_json refuses it too. In an f64 field it is −0.0, as in
    serde_json; it was +0.0;
  - **a string or a key that is not UTF-8 inside a member the type does not have.** serde_json reads past it, and so did
    2.0.1; bayan refuses the document.
- **mcp**: a tool's f64 arguments take an integer of any size. **An arguments document is refused whole when any
  string in it is not UTF-8 or any number in it is past the largest double**, read or not, as serde_json refuses it: the
  reply names the first argument the tool misses. 2.0.1 read past the number, and counted only the bad string as absent.
- The correctly rounded functions are ganita's (`ganita_f64_exp_cr`, `_expm1_cr`, `_ln_cr`, `_pow_cr`; ADR 0003), the
  f64 text is `lib/float_text.cyr`'s, and `f64_min`, `f64_max`, `f64_clamp` and `f64_to_u32_sat` replace rasayan's own.
- `src/` writes `f()?` where it spelled the propagation out: the compiler no longer warns about it.
- **bote 3.9.0** in `[lib.mcp]`: the tools' definitions and replies are the same.

### Added

- `tests/rounding.tcyr`: `exp`, `ln`, `exp_m1` and `pow` at 57 arguments that are hard to round or sit at a threshold,
  against MPFR (`scripts/oracle/rounding_cases.py` writes the table and checks it). `scripts/oracle/cr_verify.py` now
  sweeps ganita's functions: 5,314,811 arguments on each of x86_64 ELF, aarch64 and PE, no mismatch.
- Tests for each JSON rule above, for the MCP arguments, and for a request body that does not fit its memory. The suites
  hold 2,186 checks (2,029 in 2.0.1); `tests/tables.tcyr` lost the 8 that read the removed tables.

### Performance

None of the 123 benchmarks is slower, and the median one takes 0.60 of the time. Six alternating passes of each release,
medians, on a machine that other builds kept busy (load 16–48), so the times are high and only the ratios count. The two
rows on the CPU's own `exp` and `ln` instructions, which no compiler changes, measure 0.91 and 0.97: read a difference
under 10% as none.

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

Most of it is the toolchain: 2.0.1's own sources built with 6.7.24 are within 2% of 2.1.0 at the median. This release's
own part is the text of an f64, which takes half as long on the stdlib's printer, and what writes one. The full method
is in `docs/benchmarks-rust-v-cyrius.md`.

`build/rasayan`, the whole library linked with its smoke check, is 816,280 bytes (1,116,472 before).

### Fixed

- **json, mcp**: reading a document or a tool's arguments wrote the JSON library's global error record, so two threads
  reading at once both wrote it, and `SECURITY.md` says that the library writes no such state. The parse keeps its state
  in the call's own frame now.
- **CI**: the toolchain installer is fetched to a file and then run. Piped into the shell, a failed fetch ran nothing
  and the step passed.
- Notices that said GPL-3.0 say GPL-3.0-only, version 3 of the License only, as the manifest always has.

### Removed

- `src/mathx_data.cyr`, `src/fmtf.cyr` and most of `src/mathx.cyr` (2,761 lines), with `scripts/vendor_fmtf.py` and
  `scripts/oracle/mathx_tables.py`, which wrote them. All were private, among them the count of non-finite values
  written as `null`, the only global the library's own code wrote besides the log level.

### Docs

- Every issue rasayan had raised in cyrius, ganita, sakshi, bayan and hoosh is fixed there. They are in
  `docs/development/issues/archived/`, each with what closed it.
- `scripts/oracle/README.md` and the parity harness's comments no longer give the `.cr.tsv` correction files, or glibc's
  values, as what the class-C rows are compared with. Since ADR 0005 that is the correctly rounded value, in the golden
  files themselves.
- `SECURITY.md` says which event outputs several threads may share: stderr or a file, not sakshi's plain ring buffer.
- The roadmap's planned minors move up by one, since this release is 2.1.0: API additions are 2.2, model fidelity 2.3,
  and so on.

## [2.0.1] - 2026-11-18

A P(-1) audit of the 2.0.0 port. `src/` was read against `rust-old/` in four independent reviews, every finding was
checked against the code, and the data tables were checked against their published sources. No public signature
changes, and every golden row gives the result it gave in 2.0.0 (124,970 ok, 81 accepted, on x86_64 ELF, PE and
aarch64). Results change only for input Rust 1.2.0 cannot hold (bytes that are not UTF-8, a negative length, a token
with CR or LF) or for invalid input that was reported under the wrong code. 48 new checks (1,873 → 1,921). Each new
test group was run against 2.0.0's `src/` and fails there, except logging's, which needs the new buffer constant to
compile.

### Security

- **mcp: the ptm and domain replies could carry bytes the scan never wrote.** Both handlers wrote a motif or fragment
  without checking the tag of `ry_ptm_site_motif` / `ry_domain_hit_fragment`. A sequence that is not UTF-8 made one
  "character" longer than the 24- and 100-byte bounds: a lead byte followed by a run of continuation bytes (the
  example was `"N" + 0xC2 + 30 × 0x80 + "SA"`). The accessor then returned Err, and the reply took its code (8) as a
  length, writing 8 bytes of an unwritten stack buffer (ptm) or of the reused request arena (domain). Three fixes:
  - the handlers check the tag;
  - an argument string that is not UTF-8 reads as absent (`_ry_mcp_str`). serde_json refuses such a document before a
    Rust handler sees it, and bote passes the bytes through. This also ends a 3-byte read past a lone lead byte given
    as an alignment residue;
  - the scans read a character as at most four bytes (Fixed).
- **alignment: a negative length read before the allocation.** `ry_needleman_wunsch_a` sized its scratch from the
  length and returned the word before its allocation as the score. It now returns None (`Ok(0)`), as for an empty
  sequence.

### Fixed

- **ptm, domain** — a character is a lead byte and at most three continuation bytes, as in UTF-8. A longer run of
  continuation bytes begins another character every four bytes, so a motif stays within 24 bytes and a fragment
  within `RY_DOMAIN_MAX_FRAGMENT_BYTES` for any input. Valid UTF-8 scans exactly as before.
- **protein, alignment** — a negative length reads as an empty sequence (None) in `ry_molecular_weight`,
  `ry_isoelectric_point_with`, `ry_extinction_coefficient`, `ry_chou_fasman_a`, `ry_score_alignment` and Needleman-Wunsch.
  The scans already did this. 2.0.0 returned a value instead: water's mass (molecular weight), the bare termini's pI,
  zero coefficients (extinction), a length of −5 (score_alignment).
- **logging: events allocate nothing.** In 2.0.0 an event's 256-byte stack buffer grew onto the never-freed heap
  whenever a field's Display form ran long (1e-300 is 302 characters, −5e-324 is 327). That was at TRACE, on every
  tick that met such a value, and a refused grow exits the process (`_sb_die`). Now:
  - every event is built in `_RY_EV_CAP` (2,048) bytes, enough for the header and five fields of 327 bytes;
  - the helpers append with `_ry_sb_fit`, which never grows a builder. A caller's text past the buffer (a model name,
    a pathway name) is cut at its end;
  - `_ry_fail_f` (whose bound adds a second Display value) and `_ry_fail_text` are built the same way.
  For every value the event text is the same as before.
- **ai** — the client hardening:
  - `_ry_ai_headers` checks sandhi's refusals. 2.0.0 sent the request without a header sandhi had refused: a token
    holding CR or LF went out unauthenticated, and an out-of-memory dropped `Content-Type`;
  - `ry_biochem_client_with_token` refuses a token holding CR or LF (0, the token unchanged);
  - a turn whose role is none is `Err(RY_ERR_INVALID_PARAMETER)` before anything is sent, not
    `Err(RY_ERR_OUT_OF_MEMORY)`;
  - `ry_biochem_client_with_deadlines` returns 1, as its siblings do on success. It returned 0, their failure value;
  - the `HTTP status <n>` text of a failure event is built only when DEBUG is on.
- **mcp** — the ptm and domain handlers count the hits, then allocate exactly that many records, as Rust's `Vec`
  holds them. 2.0.0 sized for the worst case: 12 MB (ptm) and 36 MB (domain) at the 100,000-byte limit, on a request
  arena that keeps its chunks. Two 100,000-residue requests now take under 4 MB together, their documents included.
  `_ry_mcp_rawf` reserves the longest Display form (336 bytes, not 40).
- **beta_oxidation** — `ry_beta_ox_config_validate` refuses a `chain_length` past 4294967295 (Rust's `u32`). A longer
  one validated, but its JSON did not read back.
- **enzyme** — `ry_lineweaver_burk_fit` and `ry_eadie_hofstee_fit` carry `#must_use`, as Rust's fits do. The three
  tests that dropped their results now assert them (Rust's `unwrap`). The private `_ry_{glycolysis,tca,etc}_config_check`
  are `#must_use` too.
- **CI** — the `oracle` job ran `cargo test` on `rust-old/`, against ADR 0005 (no Rust is run anywhere). It is replaced
  by a `reference` job running `gen.py --check`, `validate.py`, `mpfr_ref.py --check` and `mathx_tables.py --check`.
  That job uses MPFR and hoosh 1.3.0's source, fetched as text and checked against the sha256 crates.io's index
  publishes. The release workflow resolves dependencies with `--locked`.

### Changed

- **Layout checks** — the hand-written byte offsets are checked at compile time (`#assert`): the network's nested
  records (`_RY_NET_*`, `_RY_NETCFG_*`, `_RY_NETFLUX_*`, `_RY_NETTICK_SIZE`, `_RY_PROD_*`), the amino-acid config's
  carbon routing at byte 32, and the step rates at `+ 40` in the glycolysis, TCA and ETC fluxes. A field added to a
  nested record now stops the build, rather than silently moving the fields its neighbours read (the 2.2.x additions).
- **Shared helpers** — `_ry_zero_words` (in `src/error.cyr`, the network's former `_ry_pathway_zero`) clears every
  record that was cleared by the stdlib's byte-at-a-time `memset`, as `sizeof(T) / 8` words. The 25 TRACE events of one
  to five f64 fields call `_ry_trace_f1` … `_ry_trace_f5` (`src/logging.cyr`), past the same level gate.
- **Documentation**
  - SECURITY.md now describes the Cyrius library. It had kept the Rust crate's `forbid(unsafe_code)`, Send + Sync,
    cargo-deny and rustls lines. It now covers the reentrancy rules (scratch in each call's frame; one record is not
    to be stepped from two threads), the AI client across threads (sandhi's TLS contract), and the mitigations above.
  - Architecture note 001 is corrected: a function-local array is on the stack since cyrius 6.3.15 (measured at 6.7.18),
    and it is module-level data that crosses the static-data advisory. CONTRIBUTING names the level-gated event
    helpers in place of sakshi spans.
  - Module docs:
    - PAM250 is Dayhoff's 1978 matrix as printed. It differs from NCBI's recomputed PAM250 in four pairs. BLOSUM62
      matches NCBI's cell for cell;
    - an invalid matrix or pKa set computes as the default, and the writers refuse it;
    - the neurotransmitter bridges state the clearance floor and the units (six bridges, normalized units);
    - receptor and nuclear_receptor lose a false sentence about the signaling network's readers;
    - the error-message, JSON-writer and AI-client docs are corrected (heap use of the plain forms, a U+0000 in an
      answer).
  - The data tables were checked against their sources and match: Kyte-Doolittle, the four pKa sets, Pace's extinction
    coefficients, Chou-Fasman (Prevelige & Fasman 1989), and R and F as the exact SI products.

### Performance

Measured with `cyrius bench` on x86_64: 2.0.0's and 2.0.1's trees alternated, four runs each, the minimum of each
(`docs/benchmarks-rust-v-cyrius.md`, 2.0.1). Other builds were loading the machine (load 2.4–2.8), so a difference
under about 5% is not a result:
- composition 519 → 252 ns (Rust 1.2.0: 292 ns): its 26 counts are zeroed as words, not 208 bytes;
- enzyme_lookup 87 → 58 ns (Rust 4.43 ns): each entry's length comes from the generated offsets, with no `strlen`,
  and is tested first, as `eq_ignore_ascii_case` does;
- net_charge 1.74 → 1.59 µs: the counts are zeroed as words, and the side-chain match stops at its first hit.
- The median over the 123 benchmarks is 0.99. The ticks are within 5% of 2.0.0: MAPK, PI3K, JAK-STAT, calcium and the
  network measure 4–5% slower, glycolysis, TCA, signaling and bioenergy 2–4% faster. That is where the code now sits,
  not what it does. PI3K's tick with its 2.0.0 event block put back measures the same 153 ns, since every function
  after `src/error.cyr` moved. Keeping the 2 KB event buffers in the ticks' frames measured 5–10% slower with the
  event filtered out, so they live in the helpers instead.

## [2.0.0] - 2026-11-18

rasayan 2.0.0 is the Cyrius port of the Rust crate 1.2.0 ([port plan](docs/development/rasayan-port-plan.md)). Every
Rust module, public item, test (723 of 723), benchmark (48 of 48) and example has a Cyrius counterpart. The 125,051
golden rows hold each function's accurate value (binary64 with correctly rounded primitives, MPFR; [ADR
0005](docs/adr/0005-accuracy-is-the-reference.md)), and the port matches them on x86_64 ELF, PE and aarch64. The Rust
crate stays on crates.io at 1.2.0, frozen in `rust-old/` as the functional spec.

### Breaking

- **The library is Cyrius.** Rust consumers stay on 1.2.0. Cyrius consumers declare rasayan and include a profile's
  bundle (`dist/rasayan.cyr`, `-mcp`, `-ai`, `-full`). The names carry `ry_` (ADR 0001); errors are `RY_ERR_*` codes in
  a value-form `Result`, wide results fill the caller's record, and `Vec` results fill a caller buffer. [ADR
  0002](docs/adr/0002-port-api-divergences.md) lists every difference, and the [migration
  guide](docs/guides/migration-2.0.md) maps the API.
- **Transcendentals are correctly rounded** (ADR 0003): results can differ from 1.2.0's in the last bit wherever
  glibc misrounds, and are the same on every target.

Cyrius port, M0 part 1 ([port plan](docs/development/rasayan-port-plan.md) §4 steps 0–2),
part 2a (steps 4–5, first part), part 2b (step 6), part 2c-1 (step 7 and the corrected oracle),
part 2c-2 (the correctly rounded primitives), part 2c-3 (their dense MPFR sweep), part 3a (step 8's
three-target baselines and `scripts/gates.sh`, step 9's probes 1–4, 8 and 12) and part 3b (probes 6, 7, 10 and 11,
the profiles, and step 10's upstream drafts). M0 is complete. M1 part 1 (the foundation's error codes, guard layer
and integrators), part 2 (logging, the failure events, the surface-parity and Rust-test gates) and part 3 (the
JSON writers and readers) follow: M1 is complete. M2 part 1 (enzyme), part 2 (membrane), part 3 (signal), part 4
(metabolism) and part 5 (energy) follow: M2 is complete. M3 part 1 (protein), part 2 (alignment), part 3
(ptm) and part 4 (domain) follow: M3 is complete. M4a part 1 (glycolysis) and part 2 (TCA) follow: M4a is
complete. M4b part 1 (the electron transport chain), part 2 (β-oxidation) and part 3 (amino-acid catabolism)
follow: M4b is complete, and with it M4. M5 part 1 (the metabolic network's types, validators, solve layer and
codecs), part 2 (its step) and part 3 (the steady-state run, the long runs, the soak) follow: M5 is complete.
M6 part 1 (the MAPK cascade), part 2 (PI3K/Akt/mTOR), part 3 (JAK-STAT) and part 4 (calcium) follow; then the
reference moves to accuracy with no Rust in the tooling ([ADR 0005](docs/adr/0005-accuracy-is-the-reference.md)), and
part 5 (receptor) is the first module its Python generator writes. Part 6 (nuclear_receptor) and part 7 (the signaling
network) complete M6; M7 part 1 (neurotransmitter) and part 2 (hormonal) complete M7; M8 part 1 (the MCP tools) and
part 2 (the hoosh client) complete M8; M9 is the release.

### Added

- **docs/examples/basic.cyr** (M9) — `examples/basic.rs` on `dist/rasayan.cyr`, with Rust's `{:w.p}` formatting done
  exactly (the double's value rounded half to even, on fmtf's bignum). Its output is `docs/examples/basic.expected`,
  written by `gen.py` from the same calls (MPFR's ln and pow); `scripts/gates.sh` builds it, with no warning line,
  and compares the two byte for byte
- **The doc tests** (M9) — glycolysis.rs's usage example (`tests/glycolysis.tcyr`, `doc_usage`) and ai.rs's `no_run`
  example (`tests/ai.tcyr`, `doc_example`, compiled and not run, as in Rust)
- **The last four benchmark twins** (M9) — competitive_inhibition 3.46 → 29 ns, substrate_inhibition 2.40 → 24,
  sequential_bisubstrate 2.81 → 26, eadie_hofstee_fit 85.9 → 339: all 48 Rust benchmarks have theirs, and
  `docs/benchmarks-rust-v-cyrius.md` opens with the summary table (median 6.2×)
- **docs/guides/migration-2.0.md** (M9) — the Rust 1.2.0 API mapped onto the Cyrius one; the README and the getting
  started guide for 2.0.0
- **src/ai.cyr**, **src/ai_http.cyr**, **src/ai_client_data.cyr** (M8 part 2, `[lib.ai]`) — `ai.rs`'s `BiochemClient`
  as a synchronous hoosh client on sandhi: `RyBiochemClient` (the base URL with its trailing slashes trimmed, the
  model, the system prompt), `ry_biochem_client_new`, `_with_system_prompt`, and the Cyrius-only `_with_token` and
  `_with_deadlines` (ADR 0002 rows 5–6: Rust's defaults, 10 s to connect and no request deadline, no token); `query`,
  `chat`, `enzyme_query`, `pathway_query`, `protein_query` (each request body as hoosh 1.3's `to_chat_body` gives
  serde_json; each answer read as its `infer` reads it, serde's derive rules on `ChatCompletionResp`), `health`,
  `list_models` (`RyInferenceResponse`, `RyModelInfo`, `RyMessage`, `RyRole`), each with an `_a` form on the caller's
  allocator; Rust's two DEBUG events. The query prompts are generated by `gen.py` into `src/ai_client_data.cyr`.
  `src/ai.cyr` (the client, the bodies, the answers) calls no sandhi, so the parity harness checks it without the TLS
  stack; `src/ai_http.cyr` makes the requests
- **src/error.cyr** (M8 part 2) — `RY_ERR_PROVIDER` (9) and `RY_ERR_HTTP` (10), appended: hoosh's `Provider` (an
  error status or an answer hoosh 1.3 would not read) and `Http` (no answer)
- **`[lib.full]`** (M8 part 2) — `dist/rasayan-full.cyr`: `[lib]` with both integrations; its consumer declares bote
  and sandhi
- **tests/golden/ai_client.tsv** (M8 part 2, 258 rows, A) — `gen.py` (`ai_client()`) on hoosh 1.3's client.rs (read
  as text from the crate registry) and ai.rs: the client's construction, 93 request bodies (the system prompt, the
  questions and turns with quotes, backslashes, control bytes and non-ASCII), 104 chat answers and 21 model lists read
  (every optional field absent, null and mistyped, the u32 bounds, the sequence form, a repeated field, status
  1xx–6xx), 13 health statuses. All 258 match the port on the first run
- **tests/ai.tcyr** (M8 part 2, 13 checks) — the 4 `ai.rs` tests (the crypto-provider one as its claim: a client
  builds with nothing installed first), every call against a server that is not there, the settings and the events:
  **the ledger at 723 of 723**. Probe 7 now runs the client itself against the hoosh 2.12.3 stub: 6 of 6 bodies and
  8 of 8 outcomes identical to the reference's. **tests/ai.bcyr**: the body and the answers' reading
- **benchmarks** (M8 part 2, Cyrius only) — a query body 7.3 µs, a chat answer read 7.9 µs, a model list read 3.4 µs
- **src/mcp.cyr**, **src/mcp_data.cyr** (M8 part 1, `[lib.mcp]`) — `mcp.rs` on bote 3.8.15's core profile: the eight
  tools (kinetics, metabolism, signal, protein, membrane, alignment, ptm, domain), each a bote handler that reads its
  arguments as serde_json's `Value` accessors do and answers Rust's `json!` record as serde_json writes it (keys
  sorted), on the request's allocator (`bote_req_alloc()`; each handler's `_a` form on the caller's); the input limits
  (`RY_MCP_MAX_SEQUENCE_LEN`, `RY_MCP_MAX_ALIGNMENT_CELLS`) and every error record Rust gives; `ry_register_tools` (each
  tool read-only by `ann_read_only()`, Rust's DEBUG `registered MCP tool` event per tool, its WARN on a refusal),
  `ry_create_dispatcher`, `ry_tool_names`. The definitions (name, description, inputSchema as serde_json writes the
  schema) are generated by `gen.py` from mcp.rs into `src/mcp_data.cyr`
- **tests/golden/mcp.tsv** (M8 part 1, 1,113 rows, A) — `gen.py` (`mcp()`): `tool_names`, the eight definitions,
  `register_tools`, and 1,103 handler replies (every function of every tool on valid arguments, each argument missing,
  as a string and over 15 edges; non-finite results, unknown functions and actions, the pKa sets, the i32 and
  sequence-length guards, the matrices, the PTM and domain scans), each reply on the Python models of the library
  functions (MPFR's pow, exp and ln). All 1,113 match the port on the first run
- **tests/mcp.tcyr** (M8 part 1, 21 checks) — the 31 `mcp.rs` tests, the dispatcher ones through bote's codec, and the
  registration event: the ledger at 719 of 723. **tests/mcp.fcyr**: the eight handlers on 20,000 fuzzed argument
  documents (160,000 replies, each one JSON object bayan reads back). **tests/mcp.bcyr**: tools/call and tools/list
  through bote and four handlers alone
- **benchmarks** (M8 part 1, Cyrius only: Rust has no MCP benchmark) — a tools/call round trip 12.0 µs, tools/list
  50.3 µs, the kinetics handler 3.5 µs
- **src/hormonal.cyr**, **src/hormonal_data.cyr** (M7 part 2) — `hormonal.rs` transcribed: `RyHormonalState` (CRH, ACTH,
  cortisol, melatonin, oxytocin, BDNF), `RyHormonalConfig` (20 rates, gains, Kms and the feedback Ki), `RyHormonalInput`
  and `RyHormonalFlux`; the defaults (from `src/hormonal_data.cyr`, by `gen.py`); both validators (the config's 16
  non-negative parameters first, then its four divisors, Rust's order); `ry_hormonal_state_tick` and the private
  `_ry_hormonal_state_tick_with_acth_feedback` (the inputs sanitized; CRH → ACTH → cortisol with the hypothalamic and
  pituitary feedback arms on the start-of-step cortisol; melatonin under light, oxytocin, BDNF; every level by
  `produce_decay`); mastishk's two bridges (`ry_cortisol_from_hpa`, `ry_melatonin_from_serotonin`); the four codecs.
  Rust's `hormonal_tick` trace event and its invalid-dt event under `rasayan::hormonal`
- **tests/golden/hormonal.tsv** (M7 part 2, 1,121 rows: A 291, B 569, C 235, T 26) — `gen.py` (`hormonal()`, MPFR):
  the three defaults, both validators over every field and Rust's check order, 150 bridge rows (every argument's edges,
  mastishk's call shapes, seeded), 510 single ticks (26 step lengths at two drives, every state, input and config
  field's edges, Rust's feedback cases, seeded) and 144 at an explicit pituitary Ki (4, inf, 10³⁰⁰, 0, −4, NaN, 1), 26
  trajectories (Rust's runs: stress against rest, social contact, exercise, the hour at three stress levels, large
  steps, the set point at dt 0.5 and 2 with and without the pituitary arm, the CRH bolus; a light sweep, NaN and inf
  recovery, seeded) and the serde documents. All 1,121 match the port on the first run
- **tests/hormonal.tcyr** (M7 part 2, 42 checks) — the 25 `hormonal.rs` unit tests and its 4 integration tests
  (the stress-response chain with the transmitters among them), both events: the ledger at 688 of 723. The fuzz
  harness reads the four documents (1,267 read and written back) and ticks every valid state and every valid config
- **benchmarks** (M7 part 2) — hormonal_tick, Rust → Cyrius: 33.4 → 211 ns
- **src/neurotransmitter.cyr**, **src/neurotransmitter_data.cyr** (M7 part 1) — `neurotransmitter.rs` transcribed:
  `RyNeurotransmitterState` (11 levels and precursor pools), `RyNeurotransmitterConfig` (21 rates and Kms) and
  `RyNeurotransmitterFlux` (14 rates); the defaults (from `src/neurotransmitter_data.cyr`, by `gen.py`); both validators
  (the config's rates first, then its six Kms, Rust's order); `gaba_glutamate_ratio`; `ry_neurotransmitter_state_tick`
  (the stimulus and acetyl-CoA sanitized; each synthesis capped at its precursor; the precursors relaxing to plasma; the
  glutamine–glutamate–GABA cycle and choline recycling conserved); mastishk's six bridges (`ry_serotonin_synthesis_rate`,
  `ry_dopamine_level`, `ry_gaba_glutamate_ratio`, `ry_norepinephrine_level`, `ry_acetylcholine_level`,
  `ry_endorphin_level`, the clearance floor continuous); the three codecs. Rust's `neurotransmitter_tick` trace event and
  its invalid-dt event under `rasayan::neurotransmitter`
- **tests/golden/neurotransmitter.tsv** (M7 part 1, 1,279 rows: A 341, B 710, C 207, T 21) — `gen.py`
  (`neurotransmitter()`, MPFR): the two defaults, both validators over every field and Rust's check order, 50
  `gaba_glutamate_ratio` rows, 351 bridge rows (every argument's edges, the old Michaelis-Menten poles, seeded), 516
  single ticks (25 step lengths at two drives, every field's and every config field's edges, the acetyl-CoA × stimulus
  grid, Rust's no-precursor, scarce-precursor and fast-AChE cases, seeded), 21 trajectories (Rust's runs: rest, the hour
  at rest and without stimulus, large steps, the stimulus sweep, NaN and inf recovery, seeded) and the serde documents.
  All 1,279 match the port on the first run
- **tests/neurotransmitter.tcyr** (M7 part 1, 40 checks) — the 31 `neurotransmitter.rs` unit tests and its 2
  integration tests, both events: the ledger at 659 of 723. The fuzz harness reads the three documents (560 read and
  written back) and ticks every valid state and every valid config
- **benchmarks** (M7 part 1) — neurotransmitter_tick, Rust → Cyrius: 48.0 → 346 ns
- **src/signaling.cyr**, **src/signaling_data.cyr** (M6 part 7) — `signaling.rs` transcribed: `RySignalingNetwork`,
  `RySignalingConfig` and `RySignalingFlux` (the four pathways' records nested at fixed offsets, the config's three
  crosstalk gains after them), `RySignalingInput`; the defaults (every pathway's; the gains 0; the input from
  `src/signaling_data.cyr`, by `gen.py`); both validators (each pathway's in order, then the gains); `ry_signaling_network_tick`
  (the inputs sanitized; Ras → PI3K, Ca2+ → Ras and Akt → Raf from the start-of-tick state; MAPK through its
  crate-private `tick_with_raf_inhibition`, then PI3K, JAK-STAT and calcium); the serde codecs of all four, nested.
  Rust's `signaling_tick` trace event under `rasayan::signaling`
- **tests/golden/signaling.tsv** (M6 part 7, 679 rows: A 317, B 88, C 253, T 21) — `gen.py` on `mpfr_ref.py`'s four
  tick models (which reproduce all 1,640 tick rows of their modules): the three defaults, both validators over every
  leaf, 341 single ticks (22 step lengths, the inputs' edges, every leaf's edges, each gain over 0, 0.5, 2, 10⁶, NaN and
  inf, each pathway parameter at 0, seeded), 21 trajectories (Rust's crosstalk runs among them) and the nested serde
  documents (a sequence form, an unknown nested member, a missing pathway, a repeated one). All 679 match the port on
  the first run
- **tests/signaling.tcyr** (M6 part 7, 23 checks) — the 13 `signaling.rs` unit tests and its 3 integration tests, and
  the trace event: the ledger at 626 of 723. The fuzz harness reads the four documents (1,218 read and written back)
  and ticks every valid network and every valid config
- **benchmarks** (M6 part 7) — signaling_tick, Rust → Cyrius: 154 → 696 ns
- **src/nuclear_receptor.cyr**, **src/nuclear_receptor_data.cyr** (M6 part 6) — `nuclear_receptor.rs` transcribed:
  `RyNuclearReceptorState`, `RyNuclearReceptorConfig`, `RyNuclearReceptorFlux`; the defaults and field-name blobs (written by
  `gen.py`); both validators; `ry_nuclear_receptor_state_free_receptor`; `ry_nuclear_receptor_state_tick` (binding from
  the free pool, dissociation and translocation capped together at the bound complex, export capped at the nucleus,
  gene expression by `produce_decay` from the start-of-step nuclear level); the serde codecs of all three, with node
  readers. Rust's `nuclear_receptor_tick` trace event under `rasayan::nuclear_receptor`
- **tests/golden/nuclear_receptor.tsv** (M6 part 6, 628 rows: A 178, B 370, C 57, T 23) — `gen.py`'s `stateful()`
  generator, the shared form for the modules from here on: the defaults, both validators, `free_receptor` (50), 377
  single ticks (26 step lengths across `produce_decay`'s series cutoff at 6.25 s; the edges; Rust's cases — the delayed
  response, decay without hormone, export back to the free pool), 23 trajectories (Rust's ten-hour runs at 0.1, 1, 5
  and 100 s among them) and the serde documents; class C where the expression's `produce_decay` takes `exp_m1`. All 628
  match the port on the first run
- **tests/nuclear_receptor.tcyr** (M6 part 6, 19 checks) — the 11 `nuclear_receptor.rs` unit tests (the ten-hour
  conservation runs with the analytic steady state) and its 2 integration tests, and the trace event: the ledger at
  610 of 723. The fuzz harness reads the three documents (1,858 read and written back) and ticks every valid state of
  bound + nuclear <= 1 and every valid config
- **benchmarks** (M6 part 6) — nuclear_receptor_tick, Rust → Cyrius: 9.2 → 82 ns
- **src/receptor.cyr**, **src/receptor_data.cyr** (M6 part 5) — `receptor.rs` transcribed: `RyReceptorState`,
  `RyReceptorConfig`, `RyReceptorFlux`; the defaults and field-name blobs (`src/receptor_data.cyr`, written by
  `gen.py`); both validators; `ry_receptor_state_total`; the private `outflow` (capped at the pool) and `outflow_pair`
  (two exits scaled together); `ry_receptor_state_tick` (binding, dissociation and GRK, internalization, recycling and
  degradation, capacity-limited synthesis, the pools updated from this tick's transfers); the serde codecs of all three,
  with node readers for the signaling network. Rust's `receptor_tick` trace event is a level-gated sakshi event under
  `rasayan::receptor`
- **tests/golden/receptor.tsv** (M6 part 5, 717 rows: A 189, B 506, T 22) — the first module `scripts/oracle/gen.py`
  writes: the defaults, both validators over every field's edges, `total` (50), `outflow` and `outflow_pair` (30
  each), 396 single ticks (25 step lengths at three ligand levels, each state field's and each rate's edges, the
  ligand's edges, Rust's cases — binding capped at the surface, the refill from a 0.2 surface — and seeded states
  inside the capacity), 22 trajectories (Rust's runs, among them the four hour-long runs and the 10,000-s refill; a
  dose-response sweep, NaN and inf recovery, seeded runs) and the serde documents. All 717 match the port on the first
  run
- **tests/receptor.tcyr** (M6 part 5, 20 checks) — the 12 `receptor.rs` unit tests (the four hour-long capacity runs,
  binding capped, the refill to capacity) and the 2 receptor integration tests, as they are written, and the trace
  event: the Rust-test ledger at 597 of 723. The fuzz harness reads every input as the three documents (1,453 read and
  written back bit for bit) and ticks every valid state of total <= 1 and every valid config
- **benchmarks** (M6 part 5) — receptor_tick, Rust → Cyrius: 10.2 → 83 ns
- **docs/adr/0005-accuracy-is-the-reference.md** — the golden values are accurate (binary64 with correctly rounded
  primitives, MPFR), rust-old/ is the functional spec (read as text, never run, deleted after the port), and no Rust
  is run anywhere in the tooling. Amends ADR 0001, supersedes ADR 0003 item 2
- **scripts/oracle/golden.py** — the format-1 writer in Python (tokens, Rust's `{:?}` note text with its tie rule and
  string escapes, the header); it re-renders all 119,256 existing notes byte for byte
- **scripts/oracle/gen.py** — the generator for the modules ported from M6 part 5 on: input vectors on the grids'
  xorshift64*, accurate outputs from a Python transcription of the source with MPFR's primitives, the data files in the
  existing layout; `--check` regenerates in memory and compares bytes (a gate step)
- **scripts/probes/probe_{substeps,solver,json,mcp,ai}.py** — the probes' references in Python, from rust-old's source
  text: the sub-step counts (44,266 cases) and the implicit NADH solves (200,000) byte-identical to the retired Rust
  binaries' output; the JSON documents and float texts (the writers reproduce the retired output's 1,234 documents and
  330,628 doubles exactly, `--verify`); the MCP dispatcher's 19 answers (byte-identical); the AI client's 8 requests
  and outcomes (identical request lines, bodies, headers and outcome lines)
- **src/calcium.cyr**, **src/calcium_data.cyr** (M6 part 4) — `calcium.rs` transcribed: `RyCalciumState`,
  `RyCalciumConfig`, `RyCalciumFlux`; the defaults from the generated consts (the module's constants were generated at
  M0 into `src/constants.cyr` and `src/constants_private.cyr`) and the three types' field-name blobs; both validators;
  `ry_plasma_membrane_influx` (the constitutive leak plus SOCE) and `ry_calcium_state_total_amount`;
  `ry_calcium_state_tick`: ceil(dt / 0.01) sub-steps clamped to [1, 1000], each the IP3R gate (IP3, CICR,
  inactivation), the ER ↔ cytosol exchange capped at its pools (the private `cap_pair`, `take`), then influx against
  PMCA by `produce_decay`; the mean fluxes over dt. The serde codecs of all three, with node readers for the signaling
  network. Rust's `calcium_tick` trace event is a level-gated sakshi event under `rasayan::calcium`
- **tests/golden/calcium.tsv** (M6 part 4, 856 rows, a new module: A 208, B 595, C 16, T 37) — the defaults, both
  validators over every field's edges (pairs where the order picks the error, Rust's refusals),
  `plasma_membrane_influx` (142: the edges, Rust's 0–1000 uM sweep, the SOCE constant's neighbourhood),
  `total_amount` (39), the private `cap_pair` (40: under and over the pool, a non-positive and a NaN pool), 390 single
  ticks (the default at 29 step lengths across the sub-step boundary, the budget's end at 10 s and the `exp_m1`
  branch's start at 125 s; each state field over its edges; IP3's edges; each config field over its edges; Rust's
  cases; the release capped at a near-empty store, SERCA at the cytosol, PMCA on `exp_m1` at a short step, the gate
  weight capped; seeded), 37 trajectories (Rust's runs, among them ten minutes of rest at 1 s, the store's depletion and
  refill, the amount's bookkeeping, coarse against fine sub-stepping and the large steps to 10⁶ s; a dose-response
  sweep, IP3 on and off, NaN recovery, seeded runs) and the serde documents. Every tick runs through the oracle's API
  and a verbatim copy (`v_calcium.rs`, with `cap_pair` and the private volume ratio) that must agree; it is class C
  where a sub-step's `produce_decay` takes the `exp_m1` branch. MPFR's `exp_m1` changes none of the 53 class-C and -T
  rows (`calcium.cr.tsv` is empty). `validate.py` re-derives every row (125,056 independent checks) and catches each
  flipped value
- **tests/calcium.tcyr** (M6 part 4, 36 checks) — the 17 `calcium.rs` unit tests (the two-hour rest, the store's
  depletion and its hour-long refill, the amount's bookkeeping, sub-stepping, the large steps) and the 2 calcium
  integration tests, as they are written, and the trace event: the Rust-test ledger at 583 of 723. The fuzz harness
  reads every input as the three documents (2,014 read and written back bit for bit) and ticks every valid state
  within 10⁶ uM and every valid config, which stay valid with finite fluxes
- **benchmarks** (M6 part 4) — calcium_tick, Rust → Cyrius: 40.2 → 153 ns
- **src/jak_stat.cyr**, **src/jak_stat_data.cyr** (M6 part 3) — `jak_stat.rs` transcribed: `RyJakStatState`,
  `RyJakStatConfig`, `RyJakStatFlux`; the defaults from the generated consts and the three types' field-name blobs;
  both validators (SOCS non-negative, the three pools fractions); `ry_jak_stat_state_tick` (JAK by `activate` under
  SOCS's inhibition; STAT-P by `relax` toward its share of the free pool, skipped unless the total rate is > 0; the
  modified Patankar–Euler dimer step, STAT-P + 2·dimer conserved; SOCS by `produce_decay` from the new dimers); the
  serde codecs of all three, with node readers for the signaling network. Rust's `jak_stat_tick` trace event is a
  level-gated sakshi event under `rasayan::jak_stat`
- **tests/golden/jak_stat.tsv** (M6 part 3, 677 rows, a new module: A 231, B 240, C 183, T 23) — the defaults, both
  validators over every field's edges (pairs where the order picks the error, Rust's own cases), 423 single ticks
  (the default at 25 step lengths across the three switches' series cutoffs; each state field over its edges; the
  cytokine's edges; each config field over its edges; Rust's SOCS-feedback, decay and dimerization-only cases; STAT's
  relax skipped by a zero and a NaN total; the dimer step's denominator at and below 0; the capacity at 0 and clamped;
  seeded states inside the conservation law), 23 trajectories (Rust's runs, among them the hour at 0.5 s and 100 s and
  six minutes of it at 0.01 s, the conservation and equilibrium runs, the small-dt comparison; a dose-response sweep,
  cytokine on and off, NaN recovery, seeded runs) and the serde documents (a duplicated field refused). Every tick runs
  through the oracle's API and a verbatim copy (`v_jak_stat.rs`) that must agree; it is class C where an integrator
  takes the `exp_m1` branch. `jak_stat.cr.tsv` holds 4 rows (3 ticks, 1 trajectory), 1 ulp in glibc's `exp_m1`; the
  port gives the correctly rounded rows (ADR 3). `validate.py` re-derives every row (123,961 independent checks) and
  catches each flipped value
- **tests/jak_stat.tcyr** (M6 part 3, 24 checks) — the 12 `jak_stat.rs` unit tests (the hour-long conservation runs
  at three step lengths, the dimerization equilibrium, the explicit-Euler reference) and the 2 JAK-STAT integration
  tests, as they are written, the trace event and a refused document: the Rust-test ledger at 564 of 723. The fuzz
  harness reads every input as the three documents (1,266 read and written back bit for bit) and ticks every valid
  state inside the conservation law and every valid config, which stay valid with STAT-P + 2·dimer <= 1
- **benchmarks** (M6 part 3) — jak_stat_tick, Rust → Cyrius: 46.9 → 160 ns
- **src/pi3k.cyr**, **src/pi3k_data.cyr** (M6 part 2) — `pi3k.rs` transcribed: `RyPi3kState`, `RyPi3kConfig`,
  `RyPi3kFlux`; the defaults from the generated consts and the three types' field-name blobs; both validators;
  `ry_pi3k_state_tick` (PIP3 by PI3K against PTEN, then Akt, then mTOR, each by integrate's `activate` from the level
  above's updated value); the serde codecs of all three, with node readers for the signaling network. Rust's
  `pi3k_tick` trace event is a level-gated sakshi event under `rasayan::pi3k`
- **tests/golden/pi3k.tsv** (M6 part 2, 549 rows, a new module: A 182, B 162, C 186, T 19) — the defaults, both
  validators over every field's edges, 348 single ticks (the default at 21 step lengths across the series cutoff;
  each state and config field over its edges; the receptor activity's edges; PTEN up and off; seeded states and
  configs), 19 trajectories (Rust's runs with and without stimulus and PTEN, dt 1000, a dose-response sweep, stimulus on
  and off, the same minute at 0.01 and 5 s, NaN recovery, seeded runs) and the serde documents. Every tick runs through
  the oracle's API and a verbatim copy (`v_pi3k.rs`) that must agree; it is class C where `activate` takes the `exp_m1`
  branch. `pi3k.cr.tsv` holds 9 rows, 1 ulp each, where glibc's `exp_m1` misrounds; the port gives the correctly
  rounded rows (ADR 3). `validate.py` re-derives every row (122,995 independent checks) and catches each flipped value
- **tests/pi3k.tcyr** (M6 part 2, 20 checks) — the 11 `pi3k.rs` unit tests (the explicit-Euler reference, stiff rates
  at dt 100) and the 2 PI3K integration tests, as they are written, and the trace event: the Rust-test ledger at 550
  of 723. The fuzz harness reads every input as the three documents (1,653 read and written back bit for bit) and
  ticks every valid state and config, which stay in [0, 1]
- **benchmarks** (M6 part 2) — pi3k_tick, Rust → Cyrius: 39.6 → 154 ns
- **src/mapk.cyr**, **src/mapk_data.cyr** (M6 part 1) — `mapk.rs` transcribed: `RyMapkState`, `RyMapkConfig`,
  `RyMapkFlux`; the defaults from the generated consts and the three types' field-name blobs; both validators;
  `ry_mapk_state_tick` and the crate-private `tick_with_raf_inhibition` (the signaling network's Akt → Raf crosstalk):
  the ERK feedback from the step's start, Ras and Raf by integrate's `activate`, MEK and ERK by the
  dual-phosphorylation relax (the private `dual_phospho_steady_state` and `dual_phosphorylation`), sub-steps of
  `dt / ceil(dt / 0.5)` capped at 1000 past 0.5 s; the serde codecs of all three, with node readers for the signaling
  network. Rust's `mapk_tick` trace event is a level-gated sakshi event under `rasayan::mapk`
- **tests/golden/mapk.tsv** (M6 part 1, 877 rows, a new module: A 228, B 282, C 342, T 25) — the defaults, both
  validators over every field's edges, 419 single ticks (the default at 24 step lengths: frame times, exact multiples
  of 0.5 s and an ulp either side, the 1000-step cap; each state field and each config field over its edges; the
  growth factor's edges; seeded states and configs), 60 Raf-inhibited ticks, the dual-phosphorylation helpers (103
  rows), 25 trajectories (Rust's runs to the steady state with and without feedback, a dose-response sweep, stimulus
  on and off, Akt's inhibition switched on, NaN recovery, seeded runs) and the serde documents. Every tick runs
  through the oracle's API and a verbatim copy (`v_mapk.rs`), which must agree bit for bit; it is class C where
  `activate` or `relax` takes the `exp_m1` branch. `mapk.cr.tsv` holds 51 rows: glibc's `exp_m1` misrounds on those
  steps (1–12 ulp through the cascade), and the port gives the correctly rounded rows (ADR 3). `validate.py`
  re-derives every row (122,249 independent checks) and catches each of 15 flipped values but one that changed only a
  NaN's payload (any NaN matches; a finite flip in that row is caught)
- **tests/mapk.tcyr** (M6 part 1, 31 checks) — the 17 `mapk.rs` unit tests (the explicit-Euler reference, the
  dt-100 stability with strong feedback, the bisected Hill coefficient of the ERK dose response) and the 2 MAPK
  integration tests, as they are written, and the trace event: the Rust-test ledger at 537 of 723. The fuzz harness
  reads every input as the three documents (791 read and written back bit for bit) and ticks every valid state and
  config, which stay in [0, 1]
- **benchmarks** (M6 part 1) — mapk_tick, Rust → Cyrius: 48.8 → 235 ns
- **src/pathway.cyr** (M5 part 3) — `ry_metabolic_network_run_to_steady_state`: ticks until the exponential moving
  average of the net ATP flux (ALPHA 0.1, seeded from the second tick) moves by less than the tolerance, checked from
  the 12th tick; the last flux into the caller's record and the ticks returned (Rust's `usize` an i64; below 1, no
  tick). Rust's DEBUG event when `max_steps` runs out is a level-gated sakshi event under `rasayan::pathway`
- **tests/golden/pathway.tsv** (M5 part 3, +31 rows, 2,877 in all; class T) — 17 `run_to_steady_state` rows (Rust's
  tests' calls, the 0, 1, 11 and 12 step counts, infinite, zero, NaN and negative tolerances, invalid steps, other step
  lengths, an anoxic start, PDH off) and 14 trajectories (rest over the same minute at 0.02, 0.1, 1 and 5 s; anoxia and
  reoxygenation; exercise and recovery; fasting; a glucose bolus; NaN cofactors recovering; seeded networks; another
  chain length), all matching bit for bit on the first run. `mpfr_ref.py` and `validate.py` model both (121,082
  independent checks); the correctly rounded `pow` changes none of them
- **tests/pathway.tcyr** (M5 part 3, 78 checks) — the 3 `run_to_steady_state` tests and its DEBUG event: every
  `pathway.rs` test and the network's 4 integration tests are ported, the Rust-test ledger at 518 of 723, pathway in
  the surface-parity list (45 of 45 public items)
- **scripts/probes/p5_soak.cyr** (M5 part 3, probe 5) — 10⁶ network steps from the default: zero bytes of global heap
  growth, the network valid throughout, ATP + ADP conserved; in `scripts/probes/run.sh --gate`
- **src/pathway.cyr** (M5 part 2) — the network's step, transcribed in Rust's operation order (P9): the private
  `produce` (glycolysis's `tick_regulated` with citrate's Randle inhibition, β-oxidation with the ACC-derived
  malonyl-CoA, amino-acid catabolism on TCA's α-KG, the skeletons into the cycle, TCA, cataplerosis) and `step`
  (plasma supply through `relax`; the producer probe as a frame copy of the network, `var probe = *p`, probe 2; the
  self-consistent ratio solve; the end-of-step NADH solve, LDH and the lactate export; the ETC's crate-private `step`
  on the solved NADH; the ATP/ADP pool limited to [−atp, adp]); `ry_metabolic_network_tick_in` (sub-steps at
  `ceil(dt / 0.02)` capped at 5000, by Rust's division, probe 1) and `ry_metabolic_network_tick` (the resting
  environment). Rust's `network_tick` trace event is a level-gated sakshi event under `rasayan::pathway`. The step's
  copies are struct assignments and its zeroing a word loop: the stdlib's `memcpy` and `memset` move a byte at a time
  (a 496-byte copy 1.9 µs, the assignment 65 ns; an addendum to the open cyrius issue is drafted in
  `docs/development/issues/`)
- **tests/golden/pathway.tsv** (M5 part 2, +930 rows, 2,846 in all; classes C and B) — 890 single steps
  (`pathway::MetabolicNetwork::step`, one sub-step): the default at nine step lengths, each of the 33 fields and the
  environment's 4 over their edges, each of the 104 config fields at 0 and doubled, the chain lengths, Rust's tests'
  states, worked states (rest at 10, 60 and 300 s, anoxia, exercise, fasting) at four step lengths, and seeded
  networks. Each records the two solves' iteration counts and exits, from a transcription of `produce` and `step`
  whose network and tick must be the oracle's `tick_in`'s bit for bit on every row. 36 `tick_in` rows (the invalid
  steps, exact multiples of 0.02 s and an ulp either side, the 5000-step cap, worked states over longer ticks) and 4
  `tick` rows. The steps reach glycolysis's and TCA's Hill `powf`: `pathway.cr.tsv` holds 1 row, the 5000 sub-steps of
  0.2 s where glibc misrounds one PFK-1 `pow` and the trajectory moves; the port gives the correctly rounded row (ADR
  3). `mpfr_ref.py` models the step (and reproduces all 923 class-C rows with glibc's `pow`), `validate.py` re-derives
  every row with MPFR's and this machine's libm (121,051 independent checks) and catches each of 6 flipped values in
  sampled step rows
- **tests/pathway.tcyr** (M5 part 2, 73 checks) — the 22 `pathway.rs` unit tests that tick the network and the 4
  network integration tests, as they are written (ATP + ADP conserved over 2000 ticks at dt 0.01–5, the carbon
  balance over 300 s at any dt, the dt-invariant resting state, 30 minutes at rest, anoxia's Pasteur effect and
  recovery, exercise), and the trace event: the Rust-test ledger at 515 of 723. The fuzz harness steps every accepted
  valid network (188), which stays valid and conserves ATP + ADP to 1e-12
- **benchmarks** (M5 part 2) — network_tick, Rust → Cyrius: 1.02 → 4.9 µs; network_tick_1s 55.8 → 260 µs (measured
  on a quiet machine at part 3)
- **src/pathway.cyr**, **src/pathway_data.cyr** (M5 part 1) — `pathway.rs`'s types and everything but the step:
  `RyMetabolicNetwork` (the five pathway states nested in place, then the shared pools; 264 bytes),
  `RyNetworkConfig`, `RyNetworkFlux`, `RyNetworkEnvironment`, `RyNetworkExchange`, `RyNetworkTick`. The defaults
  come from the generated consts and the pathways' own defaults; the six types' field-name blobs are generated. The
  three validators (each pathway's own first, then the shared pools, in Rust's order), `respiratory_quotient`, and
  the private NAD+/NADH solve layer transcribed statement for statement (P9): `nad_factor`, `ratio_of`,
  `nadh_oxidized`, `ldh_capacity`, `solve_decreasing` (its closure a fn pointer and a context through callptr, with
  an optional out-pointer for the iterations and the exit), `balanced_nad_ratio` and `end_of_step_nadh`. The
  crate-private `NetworkFlux::accumulate` and `NetworkExchange::accumulate` for part 2's sub-steps, and the nested
  serde codecs of all six types ([ADR 0002](docs/adr/0002-port-api-divergences.md) rows 10 and 15). The step
  (`tick`, `tick_in`) joins at part 2, `run_to_steady_state` at part 3
- **tests/golden/pathway.tsv** (M5 part 1, 1,916 rows, a new module, no transcendental: classes A and B) — the six
  defaults. `MetabolicNetwork::validate` over every field's edges and two bad groups in every order (599 rows),
  `NetworkConfig::validate` over every field of the 104 (365), `NetworkEnvironment::validate` (63), the RQ around
  f64::EPSILON (104). The solve layer through a verbatim copy (`scripts/oracle/src/v_pathway.rs`): the helpers,
  `solve_decreasing` on the Rust tests' closures, 242 `balanced_nad_ratio` and 246 `end_of_step_nadh` rows on the
  network's inputs and the edges, each with its iteration count and exit from a counting copy whose result must be
  the verbatim function's. 58 `accumulate` rows and the nested serde documents (read rows re-read correctly rounded
  through the document's tree, `reads::read_row_tree`). Every row matches on the first run; `validate.py`
  re-derives every row from its own model (120,121 independent checks) and catches each of 33 flipped values
- **tests/pathway.tcyr** (M5 part 1, 31 checks) — the 9 `pathway.rs` unit tests that need no network step, as they
  are written, and the nested layout, the sums, every codec's round trip and the solves' counts: the Rust-test
  ledger at 489 of 723. The fuzz harness reads every input as the six network documents (1,122 read and written
  back bit for bit)
- **benchmarks** (M5 part 1, Cyrius only) — `balanced_nad_ratio` and `end_of_step_nadh` on a resting step's inputs
  and `MetabolicNetwork::validate` (`docs/benchmarks-rust-v-cyrius.md`); Rust's `network_tick` joins at part 2
- **src/amino_catabolism.cyr**, **src/amino_catabolism_data.cyr** (M4b part 3) — `amino_catabolism.rs` transcribed:
  `RyCarbonSkeletonOutput`, `RyAminoCatabState`, `RyAminoCatabConfig` (its routing a nested struct, in place) and
  `RyAminoCatabFlux`. The defaults come from the generated consts, with the four types' generated field-name blobs.
  The routing's `total` and all three validators (each fraction finite and non-negative, then the sum within 0.01 of
  1; the config's own fields before its routing). `ry_amino_catab_state_tick`: transamination (ping-pong, capped at
  both the pool and the α-KG passed in), GDH scaled by the NAD+ factor, the NH4+ sink, each transfer capped at its
  pool, the skeletons by the routing. The serde codecs of all four (the config's routing a nested object or array),
  and the crate-private `accumulate` for M5. Rust's `amino_catabolism_tick` trace event is a level-gated sakshi event
  under `rasayan::amino_catabolism`
- **tests/golden/amino_catabolism.tsv** (M4b part 3, 1,380 rows, a new module, no transcendental: classes A, B and
  T) — the defaults. The routing's `total` and validator over 127 routings each (every fraction over its edges, sums
  just inside and outside the 0.01 band). The state's validator (129 rows) and the config's (153: every field over its
  edges, then its routing). 721 single `tick` rows: each pool and parameter over its edges, α-KG and NAD+/NADH pairs
  (the NAD+ factor's cap, no α-KG, bad inputs), time steps, and seeded states and configs. 57 `accumulate` rows, 19
  trajectories (Rust's runs, its large-dt conservation test at dt 1 and 5, no clearance, a protein meal refilling the
  pool, α-KG scarce then plentiful, a low NAD+ ratio, a ketogenic routing, a degenerate start), 7 rows of Rust's
  amino-acid-to-TCA coupling, and the serde documents. Every row
  matches on the first run; `validate.py` re-derives every row (117,827 independent checks), and catches each of 35
  flipped golden values
- **tests/amino_catabolism.tcyr** (M4b part 3, 41 checks) — the 23 `amino_catabolism.rs` unit tests and the 4
  integration tests that now come due (`test_amino_catab_flux_serde_roundtrip`,
  `test_carbon_skeleton_output_serde_roundtrip`, `test_amino_catab_feeds_tca`, `test_amino_catab_validation`), as
  they are written, and `accumulate`, the trace event and the config's nested routing in JSON: the Rust-test ledger at
  480 of 723, 0 due and unported. The fuzz harness reads every input as the four documents (1,503 read and written
  back bit for bit), and steps every accepted valid state, and the default state on every accepted valid config: the
  pools stay valid, the flux finite, and nitrogen is conserved to 1e-12
- **benchmarks** (M4b part 3) — amino_catab_tick, Rust → Cyrius: 20 → 105 ns
- **src/beta_oxidation.cyr**, **src/beta_oxidation_data.cyr** (M4b part 2) — `beta_oxidation.rs` transcribed:
  `RyBetaOxState`, `RyBetaOxConfig` (its `chain_length: u32` an integer word) and `RyBetaOxFlux`; the defaults from
  the generated consts (the chain length an integer const) and the three types' generated field-name blobs; both
  validators (an even chain >= 4 first); `cycles` and `acetyl_coa_per_fa`; `ry_beta_ox_state_tick` (activation, then
  CPT-I-gated oxidation, each capped at its pool; an odd chain's carbon kept as `chain_length / 2` equivalents); the
  serde codecs (the chain length a JSON integer in u32's range); the private `acetyl_carbon_equivalents` and the
  crate-private `accumulate` for M5. Rust's `beta_oxidation_tick` trace event is a level-gated sakshi event under
  `rasayan::beta_oxidation`
- **tests/golden/beta_oxidation.tsv** (M4b part 2, 1,014 rows, a new module, no transcendental: classes A, B and T) —
  the defaults. Both validators (every chain length from 0 to u32::MAX, each f64 parameter over its edges, the
  chain-first order). `cycles`, `acetyl_coa_per_fa` and the carbon equivalents over 21 chain lengths. 628 single
  `tick` rows: each pool over its edges, 15 malonyl-CoA and NAD+/NADH pairs (CPT-I's Ki, the fed state, the NAD+
  factor's cap), 20 time steps, every chain length, each parameter's edges, and seeded states and configs. 57
  `accumulate` rows, 24 trajectories (Rust's runs, its large-dt and odd-chain tests, C4 and C24, fed to fasted,
  lipolysis, low NAD+, a degenerate start), 7 rows of Rust's β-oxidation-to-TCA coupling, and the serde documents (the
  chain length's integer rules among them). Every row matches on the first run; `validate.py` re-derives every row
  (116,017 independent checks)
- **tests/beta_oxidation.tcyr** (M4b part 2, 49 checks) — the 23 `beta_oxidation.rs` unit tests and the 3
  integration tests that now come due (`test_beta_ox_flux_serde_roundtrip`, `test_beta_ox_feeds_tca`,
  `test_beta_ox_validation`), as they are written, and `accumulate`, the trace event and the codecs' integer field:
  the Rust-test ledger at 453 of 723, 0 due and unported. The fuzz harness reads every input as the three documents
  (918 read and written back bit for bit), and steps every accepted valid state: it stays valid and conserves carbon to
  1e-12
- **benchmarks** (M4b part 2) — beta_ox_tick, Rust → Cyrius: 20 → 88 ns
- **src/etc.cyr**, **src/etc_data.cyr** (M4b part 1) — `etc.rs` transcribed (P9: the five rates from the sanitized
  state, then each carrier pool's consumers before its producers, the proton budget capped at the H+ there):
  `RyEtcState`, `RyEtcConfig`, `RyEtcFlux` (the five complex rates as consecutive fields with
  `ry_etc_flux_complex_rates` as the array view, [ADR 0002](docs/adr/0002-port-api-divergences.md) row 14); the
  defaults from the generated consts and field-name blobs; both validators (the threshold in [0, 1), H+ per NADH at
  least per FADH2); `ry_etc_state_tick`; the serde codecs of all three. Also the crate-private items the metabolic
  network calls at M5: the `EtcDrive` struct (`_RyEtcDrive`), `step` (Complex I's rate at one NADH concentration, its
  consumption capped at another), `complex_i_capacity`, `accumulate`, and the private `pump_stoichiometry` (a
  three-value return). Rust's `etc_tick` trace event is a level-gated sakshi event under `rasayan::etc`
- **tests/golden/etc.tsv** (M4b part 1, 1,572 rows, a new module, no transcendental: classes A, B and T) — the
  defaults. Both validators over every field's edges, and pairs where Rust's check order picks the error. The pump
  split over 59 configs, Complex I's capacity over 147 states and configs. 796 single `tick` rows: each state field
  and each of the 14 parameters over its edges, 22 supplies (Rust's no-O2, no-NADH, ADP and NADH-only cases, the cap
  test's tiny supplies over 50 s, every input at its Km), 20 time steps, and seeded states and configs. 114 `step` rows
  with the NADH concentration and availability apart, 57 `accumulate` rows, 25 trajectories (Rust's runs, its P/O
  test, the electron-conservation test at dt 1 and 5, NaN recovery, anoxia and reoxygenation, ADP depletion,
  uncoupling, the network's drive), 7 rows of Rust's full respiration pipeline (glycolysis, TCA and the ETC
  together), and the serde documents. Every row matches on the first run; every `tick` row also runs through the
  copy's `step`, which must give the oracle's bits. `validate.py` re-derives every row (114,763 independent checks)
- **tests/etc.tcyr** (M4b part 1, 55 checks) — the 24 `etc.rs` unit tests and the 3 integration tests that now
  come due (`test_etc_flux_serde_roundtrip`, `test_glycolysis_tca_pathway_validation`,
  `test_full_respiration_pipeline`), as they are written, and the network's entry points, the trace event and the
  codecs' refusals: the Rust-test ledger at 427 of 723, 0 due and unported. The fuzz harness reads every input as
  the three documents (984 read and written back bit for bit), and steps every accepted valid state: it stays valid,
  consumes no more than it is offered, and balances its electron pairs to 1e-12
- **benchmarks** (M4b part 1) — etc_tick, Rust → Cyrius: 43 → 197 ns
- **src/tca.cyr**, **src/tca_data.cyr** (M4a part 2) — `tca.rs` transcribed (P9: PDH and the eight rates, then every
  pool-capped transfer, in Rust's order): `RyTcaState`, `RyTcaConfig` and `RyTcaFlux` (the nine step rates as
  consecutive fields with `ry_tca_flux_step_rates` as the array view, [ADR 0002](docs/adr/0002-port-api-divergences.md)
  row 14); their defaults from the generated consts and field-name blobs; both validators; `ry_tca_state_tick` (PDH
  capped at the pyruvate supplied, the flux into the caller's record); `total_pool`; the serde codecs of all three;
  the crate-private `TcaFlux::accumulate` for M5. Rust's `tca_tick` trace event is a level-gated sakshi event under
  `rasayan::tca`
- **tests/golden/tca.tsv** (M4a part 2, 2,321 rows, a new module) — the defaults. Both validators over every field's
  edges, and pairs where Rust's check order picks the error. The pool over 221 states. 1,307 single `tick` rows: each
  state field and each of the 32 parameters over its edges, 29 supplies (PDH capped at a 1 µM supply, the ATP/ADP
  ratio's EPSILON edge and its overflow, the NAD+/NADH factor through MDH's 0.1 floor to its cap of 2), 20 time steps,
  and seeded states and configs. 57 `accumulate` rows, 37 trajectories (Rust's tests: the exact carbon balance at four
  time steps, the 30,000-step acetyl-CoA stoichiometry; high ATP, an energy crisis, hypoxia, anaplerosis, enzyme
  deficiencies, a degenerate start), 8 rows of Rust's glycolysis-to-TCA coupling loop, and the serde documents. 1,270
  rows are class C, through isocitrate dehydrogenase's Hill `powf`. Every row matches at 0 ulp on the first run, and
  the corrected `pow` changes none (tests/golden/tca.cr.tsv: 0 rows). `validate.py` re-derives every row (112,912
  independent checks) and `mpfr_ref.py` models the class C and T rows, the coupling with glycolysis's model
- **tests/tca.tcyr** (M4a part 2, 55 checks) — the 26 `tca.rs` unit tests and the 2 integration tests that now
  come due (`test_tca_flux_serde_roundtrip`, `test_glycolysis_feeds_tca`), as they are written, and the network's
  `accumulate`, the trace event and the codecs' refusals: the Rust-test ledger at 400 of 723, 0 due and unported. The
  fuzz harness reads every input as the three documents (830 read and written back bit for bit), and steps every
  accepted valid state with a pyruvate supply: it stays valid and balances its carbon to 1e-12
- **benchmarks** (M4a part 2) — tca_tick, Rust → Cyrius: 75 → 507 ns
- **src/glycolysis.cyr**, **src/glycolysis_data.cyr** (M4a part 1) — `glycolysis.rs` transcribed (P9: every rate,
  then every pool-capped transfer, in Rust's order): `RyGlycolysisState`, `RyGlycolysisConfig` and `RyGlycolysisFlux`;
  their defaults from the generated consts; both validators (the Vmax, then the divisors, then the fold change);
  `ry_glycolysis_state_tick` (fills the caller's flux); `total_intermediates` and `total_carbon`; the serde codecs of
  all three. Also the crate-private entry points the metabolic network calls at M5: `tick_regulated` (citrate's PFK-1
  modifier), `gapdh_nad_factor` and `GlycolysisFlux::accumulate`. The flux's `step_rates: [f64; 10]` is ten
  consecutive fields named for their enzymes, with `ry_glycolysis_flux_step_rates` as the array view
  ([ADR 0002](docs/adr/0002-port-api-divergences.md) row 14). Rust's `glycolysis_tick` trace event is a level-gated
  sakshi event under `rasayan::glycolysis`
- **tests/golden/glycolysis.tsv** (M4a part 1, 3,239 rows, a new module) — the defaults. Both validators over every
  field's edges, and pairs where Rust's check order picks the error. The pools over 255 states. `gapdh_nad_factor`
  over 226 ratios. 1,483 single `tick` rows: each state field and each of the 38 parameters over its edges, 28
  cofactor triples (the ATP/ADP ratio's EPSILON edge and its overflow, NAD+/NADH from 0.1 to 1e300), 20 time steps
  from 5e-324 to f64::MAX, and seeded states and configs. 124 `tick_regulated` rows over the PFK-1 modifier's range,
  57 `accumulate` rows, 32 trajectories (Rust's tests, the Randle cycle, a fed cell, hypoxia, an energy crisis, enzyme
  deficiencies, a degenerate start) and the serde documents. 1,588 rows are class C, through PFK-1's and pyruvate
  kinase's Hill `powf`. Every row matches at 0 ulp, and the corrected `pow` changes none
  (tests/golden/glycolysis.cr.tsv: 0 rows). The crate-private rows run through verbatim copies
  (`scripts/oracle/src/v_glycolysis.rs`), and every `tick` row also runs through the copy at a modifier of 1.0, which
  must give the oracle's bits. `validate.py` re-derives every row (110,092 independent checks) and `mpfr_ref.py`
  models the class C and T rows
- **tests/glycolysis.tcyr** (M4a part 1, 61 checks) — the 25 `glycolysis.rs` unit tests as they are written, and
  the network's entry points, the trace event and the codecs' refusals: the Rust-test ledger at 372 of 723, 0 due and
  unported. The fuzz harness reads every input as the three documents (884 read and written back bit for bit), and
  steps every accepted valid state: it stays valid and conserves carbon
- **benchmarks** (M4a part 1) — glycolysis_tick, Rust → Cyrius: 113 → 755 ns
- **src/domain.cyr** (M3 part 4) — `domain.rs` transcribed: `RyDomainType` (CatalyticTriad reserved, as in Rust),
  `ry_scan_domains` (RGD, DEAD, C-terminal KDEL, the basic NLS, Walker A, the PS00018 EF-hand loop, the leucine
  zipper's heptads and the PS00028 C2H2 finger at its nine spacings, matched by character with positions as
  character indices; the hits go into a caller buffer of `RyDomainHit` records in Rust's sorted order, emitted in
  that order with no sort, over a 32-slot ring of the characters ahead instead of Rust's `Vec<char>`),
  `ry_domain_hit_fragment` (a fragment is a byte range into the sequence, read with ASCII letters uppercased) and the
  serde writers of DomainType and DomainHit
- **tests/golden/domain.tsv** (M3 part 4, 3,922 rows, a new module) — `scan_domains` over 3,895 sequences (the edges;
  every Rust test's sequence; each slot of the eight patterns filled with 64 characters: both cases, whitespace,
  control characters, `"` and `\`, 2- and 4-byte UTF-8; KDEL one character short of the C-terminus; the C2H2 finger
  at every spacing from x(1)/x(2) to x(5)/x(6) and one C starting nine fingers; the six proteins and Zif268 in both
  cases; 300 seeded sequences, 100 with motifs planted; a 3,000-residue protein) and the serde documents. All class
  A, all matching on the first run; `validate.py` models every row (106,327 independent checks)
- **tests/domain.tcyr** (M3 part 4, 35 checks) — the 24 `domain.rs` unit tests as they are written, and the Cyrius
  forms (a buffer one hit short refused and left as it was, a lowercase fragment read uppercased, the documents): the
  Rust-test ledger at 347 of 723, 0 due and unported. The fuzz harness scans every input: 12,503 hits, each sorted
  by start, inside the sequence, of a type the scan reports, with a fragment range inside the input
- **benchmarks** (M3 part 4) — domain_scan_20, Rust → Cyrius: 141 → 383 ns
- **src/ptm.cyr** (M3 part 3) — `ptm.rs` transcribed: `RyPtmType`, `ry_scan_ptm_sites` (the PROSITE N-glycosylation,
  PKA, CK2 and N-myristoylation patterns, the Ser/Thr/Tyr acceptors and the Cys candidates, matched by character with
  positions as character indices; the sites go into a caller buffer of `RyPtmSite` records in Rust's sorted order,
  emitted in that order with no sort), `ry_disulfide_bond_count`, `ry_ptm_site_motif` (a motif is a byte range into
  the sequence, read with ASCII letters uppercased) and the serde writers of PtmType and PtmSite
- **tests/golden/ptm.tsv** (M3 part 3, 3,568 rows, a new module) — `scan_ptm_sites` over 1,762 sequences (the edges;
  every Rust test's sequence; each slot of the four patterns filled with 64 characters: both cases, whitespace,
  control characters, `"` and `\`, 2- and 4-byte UTF-8; the six proteins in both cases; 300 seeded sequences; a
  3,000-residue protein), `disulfide_bond_count` over them and a 100,000-residue sequence, and the serde documents
  (escapes and non-ASCII motifs among them). All class A, all matching on the first run; `validate.py` models every
  row (102,405 independent checks)
- **tests/ptm.tcyr** (M3 part 3, 37 checks) — the 16 `ptm.rs` unit tests as they are written, and the Cyrius forms (a
  buffer one site short refused and left as it was, a lowercase motif read uppercased, the documents): the Rust-test
  ledger at 323 of 723, 0 due and unported. The fuzz harness scans every input: 110,475 sites, each sorted, inside
  the sequence, with a residue its pattern names and a motif inside the input; the disulfide count is half the Cys
  sites
- **benchmarks** (M3 part 3) — ptm_scan_20, Rust → Cyrius: 190 → 374 ns
- **src/alignment.cyr** (M3 part 2) — `alignment.rs` transcribed: `RyMatrix` over the generated BLOSUM62 and PAM250
  tables, `ry_substitution_score`, `ry_score_alignment` (`RyAlignmentScore`; Rust's byte-length check, then the
  residues), and Needleman-Wunsch (`ry_needleman_wunsch_a`: two rolling rows of the shorter sequence, Rust's swap kept,
  its saturating i32 sums reproduced with one clamp per cell, which is exact because a clamp is monotone), with the
  serde writers of Matrix and AlignmentScore
- **tests/golden/alignment.tsv** (M3 part 2, +5,768 rows) — `score_alignment` over 116 pairs × both matrices (seeded
  equal-length pairs in mixed case, the Rust tests' pairs, length mismatches, non-ASCII pairs of equal byte length,
  1,000 Trp against themselves); Needleman-Wunsch over 138 pairs at ten gap penalties (`i32::MIN`, `i32::MAX` and
  −10⁹ among them), each pair also swapped, the benches' 300 × 280 pair, and a 100,000 × 20 pair both ways; the
  serde documents. All class A, all matching on the first run; `validate.py` models every row with Rust's saturating
  arithmetic (98,837 independent checks)
- **tests/alignment.tcyr** (M3 part 2, 28 checks) — the 19 `alignment.rs` unit tests, the integration and the
  validation test as they are written (Rust's full-table reference against the two-row DP, Durbin's HEAGAWGHEE
  example, the saturating gaps): the Rust-test ledger at 307 of 723, 0 due and unported. The fuzz harness aligns the
  two halves of every input: Needleman-Wunsch symmetric, a sequence against itself never below its ungapped score
- **benchmarks** (M3 part 2) — the four twins, Rust → Cyrius: substitution_score 2.3 → 18 ns, needleman_wunsch_10
  441 → 1,056 ns, needleman_wunsch_300 173.9 → 571.5 µs, score_alignment 62 → 194 ns
- **src/protein.cyr** (M3 part 1) — `protein.rs` transcribed: `RyAminoAcid` and `ry_amino_acid` over the generated
  table, `ry_lookup` / `ry_try_lookup`, `ry_molecular_weight`, `ry_composition` (a caller buffer of pairs),
  `RyPkaSet` with `ry_net_charge(_with)` and `ry_isoelectric_point(_with)` (Henderson-Hasselbalch on the correctly
  rounded `pow`, Bjellqvist's position-dependent termini, the 14-halving bisection), `ry_extinction_coefficient`, and
  Chou-Fasman (`ry_chou_fasman_a`, `RySecondaryStructure`: the four rules on integer sums, its turn candidates
  heapsorted into Rust's order); the serde writers of AminoAcid, ExtinctionCoefficient, PkaSet and
  SecondaryStructure. A sequence is `(ptr, n)` UTF-8 read as bytes, which gives Rust's `chars()` answers for valid
  UTF-8 (port plan §2 item 6)
- **RY_ERR_BUFFER_TOO_SMALL** (M3 part 1) — error code 8, Cyrius only: a caller buffer too small for a result Rust
  returns as a `Vec` ([ADR 0002](docs/adr/0002-port-api-divergences.md) rows 1, 3)
- **tests/golden/protein.tsv** (M3 part 1, +14,065 rows) — every function over 281 sequences (the edges: the 20 codes
  in both cases, the six non-code letters, whitespace, NUL, non-ASCII, an emoji, a combining mark; the Rust tests'
  peptides; ubiquitin, hen lysozyme, horse myoglobin and cytochrome c, human calmodulin, bovine RNase A; 150 seeded
  peptides; one 100,000-residue protein), the net charge at 14 pH values for each of the four sets, `try_lookup` over
  68 characters, Chou-Fasman over 515 sequences (200 drawn to exercise every rule), the serde documents. Class C
  12,341 (`powf`), A 897, B 827: all match on the first run; `protein.cr.tsv` has 0 rows (glibc's pow is correctly
  rounded on every call here), so Rust's 1.1.0 bit-exact pI test holds as written. `validate.py` models every row,
  Chou-Fasman's rules included (93,069 independent checks)
- **tests/protein.tcyr** (M3 part 1, 380 checks) — the 68 `protein.rs` unit tests, 2 integration and 8 validation
  tests as they are written (ExPASy's pI for six proteins with Bjellqvist, the bit-exact 1.1.0 values, the Chou-Fasman
  rule tests and ubiquitin's pinned prediction): the Rust-test ledger at 286 of 723, 0 due and unported. The fuzz
  harness runs every protein function on every input: a weight finite and positive, at most 26 letters, a finite
  charge, every pI in [0, 14], oxidized >= reduced >= 0, one Chou-Fasman value per byte or none
- **benchmarks** (M3 part 1) — the nine twins: protein_lookup 3.4 → 6 ns, molecular_weight 23 → 153,
  isoelectric_point 1,808 → 18,279 and Bjellqvist 1,812 → 18,335 (≈126 correctly rounded `pow` calls, ~140 ns each),
  extinction_coefficient 31 → 167, chou_fasman 298 → 1,839, net_charge 143 → 1,636 (nine `pow`), composition
  292 → 499
- **src/energy.cyr** (M2 part 5) — `energy.rs` transcribed: `RyBioenergyState` with `validate`, `is_anaerobic`,
  `o2_consumption`, `energy_available`, and the two mutators `set_exertion` and `tick` (phosphocreatine on
  `_ry_integrate_activate`, glycogen on `_ry_guard_shift`), the `Default` and the serde codec; the four bridge
  functions sharira and kiran call, `ry_atp_demand_from_power`, `ry_fatigue_rate_from_energy`,
  `ry_recovery_rate_modifier` (its bool an i64) and `ry_met_from_power` (the ACSM equation). Rust's two `trace!`
  events are level-gated sakshi events under `rasayan::energy`
- **src/energy_data.cyr** (M2 part 5) — `BioenergyState::default()`'s four values
  (`RY_ENERGY_BIOENERGY_STATE_DEFAULT_*`), generated by `rustsrc::default_literal` and checked against the API
- **tests/golden/energy.tsv** (M2 part 5, 4,509 rows) — the four bridges over 14 edge values per argument and seeded
  calls; every method over 128 states; single steps of `set_exertion` (14 exertions) and `tick` (21 time steps, the
  activation's series cutoff ±1 ulp at each state's own rate); **sharira's call shape**, 148 rows of sharira 1.1.0's
  `MetabolicCoupling::tick` as it calls rasayan each frame (`met_from_power` → `set_exertion` → `tick(dt_seconds as
  f32 / 60)` → `energy_available` → the two multipliers; port plan §2 item 11); 35 trajectory frames, Rust's
  calibration scenarios (depletion at 10 MET, the PCr half-time, sprints at 30 and 40 MET in 0.01-s steps, glycogen
  endurance, resynthesis, one tick against many) and sharira sessions (a 60-Hz warm-up, a 6-s sprint at 100 Hz, ten
  minutes steady, recovery; ~11,000 frames). Class B 3,096, C 877 (`exp_m1`), A 501, T 35: all match on the first
  run. `energy.cr.tsv` holds 4 `tick` rows where glibc's `expm1` misrounds; the port gives the correctly rounded value
  (ADR 0003). `validate.py` models every row, sharira's included, and checks its class (79,004 independent checks)
- **tests/energy.tcyr** (M2 part 5, 93 checks) — the 29 `energy.rs` unit tests and 3 integration tests as they are
  written (Rust's `minutes_until` calibration helper included; two of the integration tests span energy, metabolism
  and enzyme), plus both events' text and a refusal's: the Rust-test ledger at 208 of 723, 0 due and unported, no M2
  test left. The fuzz harness reads every input as a BioenergyState too and ticks it: both reserves stay in [0, 1]
- **benchmarks** (M2 part 5) — the twin: bioenergy_tick 27.2 → 152 ns (Rust's body: a default state,
  set_exertion(6), a 1-min tick, whose activation takes the correctly rounded `expm1`, ~50 ns of it); Cyrius only,
  met_from_power 27 ns, a tick at 12 MET on the `expm1` branch 129 ns
- **src/metabolism.cyr** (M2 part 4) — `metabolism.rs` transcribed: `RyMetabolicState` with the adenylate-kinase split
  (`_ry_metabolism_scaled_adenylates`, Rust's private `Option` as 1 and four f64s in a caller buffer, or 0), `amp`,
  `free_adp`, the Atkinson `energy_charge`, `aerobic_atp_yield`, `is_anaerobic`, `metabolic_rate`, and the two
  mutators: `consume_atp` (returns what it consumed) and `regenerate_atp` (ATP from ADP and glucose, lactate made
  anaerobically and cleared on `_ry_integrate_relax`); `validate` (nad_ratio's own reason in its failure event), the
  `Default` and the serde codec. Rust's two `trace!` events are level-gated sakshi events under `rasayan::metabolism`
- **src/metabolism_data.cyr** (M2 part 4) — `MetabolicState::default()`'s six values
  (`RY_METABOLISM_METABOLIC_STATE_DEFAULT_*`), generated by `rustsrc::default_literal` and checked against the API
- **tests/golden/metabolism.tsv** (M2 part 4, 5,088 rows) — every read-only method over 329 states (the default varied
  field by field over 14 edges, the Rust tests' states, the 13 × 13 ATP-and-pool grid of Rust's energy-charge sweep,
  60 seeded physiological states); single-step rows of `consume_atp` (14 amounts) and `regenerate_atp` (20 time steps,
  the lactate clearance's series cutoff ±1 ulp at each state's own oxygen); 33 trajectory frames, scripts that can
  also set a public field: Rust's bench loop, its conservation test at four oxygen levels, a hypoxic episode and
  recovery over an hour, glucose running out under anoxia and fed back, degenerate starts. Class B 3,868, A 670, C 517
  (the clearance's `exp_m1`), T 33: all match on the first run. `metabolism.cr.tsv` holds 10 `regenerate_atp` rows
  where glibc's `expm1` misrounds; the port gives the correctly rounded value (ADR 0003). `validate.py` models every
  row and checks its class (74,491 independent checks)
- **tests/metabolism.tcyr** (M2 part 4, 98 checks) — the 26 `metabolism.rs` unit tests and 2 integration tests as
  they are written (the hand-computed AMP and charge, conservation over 200 steps at four oxygen levels, the
  glucose and lactate stoichiometry, the lactate half-life), plus both events' text and two refusals' Display text:
  the Rust-test ledger at 176 of 723, 0 due and unported. The fuzz harness reads every input as a MetabolicState
  too: written and read back bit for bit, its energy charge in [0, 1], a step from valid pools conserving ATP + ADP
- **benchmarks** (M2 part 4) — the twin: metabolic_tick 17.6 → 117 ns (a default state, consume, regenerate: about
  17 calls to the guard and Rust-semantics helpers, which Rust inlines); Cyrius only, regenerate_atp at 100 s 157 ns
  (the clearance's `expm1`), energy_charge 53 ns
- **src/signal.cyr** (M2 part 3) — `signal.rs` transcribed: `ry_dose_response` (on enzyme's
  `_ry_enzyme_hill_fraction`, the correctly rounded `pow`), `ry_receptor_occupancy`, and `RySecondMessenger`, the
  first stateful type: `activate_gs` / `_gi` / `_gq` and `tick` update it in place (three exact relaxations on
  `_ry_integrate_relax`), with `validate`, `intensity`, the `Default` and the serde codec. Rust's four `trace!` events
  are level-gated sakshi events under `rasayan::signal`, their fields in Rust's order
- **src/signal_data.cyr** (M2 part 3) — `SecondMessenger::default()`'s three values
  (`RY_SIGNAL_SECOND_MESSENGER_DEFAULT_*`), generated from the oracle's API and checked against the `Self { … }`
  literal (`rustsrc::default_literal`, which membrane's `IonicState` now uses too)
- **class T, trajectory** (M2 part 3) — a golden row can be a script: a state, then operations; its outputs are the
  full state after it, compared bit for bit against the corrected oracle (the harness, `tsv.rs`, `validate.py` and
  `mpfr_ref.py`, whose models now run scripts)
- **tests/golden/signal.tsv** (M2 part 3, 6,025 rows) — dose-response and occupancy over 14 edge values per argument
  and 300 seeded calls; single-step rows of every mutator and `tick` (the default state varied over the edges and 60
  seeded states, at 14 intensities or 25 time steps, each decay rate's series cutoff ±1 ulp among them); 57
  trajectory frames over runs of up to 10⁴ steps at dt 0.001 … 5 s (relaxation after a pulse, periodic Gq, Gs and Gi
  alternating, a NaN start, every dt in turn); `validate`, `intensity`, the serde documents. Class B 4,402, C 1,442
  (`powf`, `exp_m1`), T 57, A 124: all match on the first run. `signal.cr.tsv` holds 4 `tick` rows where glibc's
  `expm1` misrounds; the port gives the correctly rounded value (ADR 0003). `validate.py` models every row and checks
  each row's class against its branch (69,397 independent checks)
- **tests/signal.tcyr** (M2 part 3, 79 checks) — the 21 `signal.rs` unit tests and 3 integration tests as they are
  written, plus the four events' text and the refusal's Display text: the Rust-test ledger at 148 of 723, 0 due and
  unported. The fuzz harness reads every input as a SecondMessenger too (3,212 documents accepted across the three
  codecs, each written and read back bit for bit) and steps it: every level stays in [0, 1]
- **benchmarks** (M2 part 3) — the two twins: dose_response 20.3 → 169 ns (a correctly rounded `pow`, ~140 ns of it),
  receptor_occupancy 1.6 → 14; Cyrius only, a SecondMessenger tick 105 ns (series) / 256 ns (three `expm1`),
  activate_gq 42 ns
- **src/membrane.cyr** (M2 part 2) — `membrane.rs` transcribed: `ry_nernst` (the charge an i64, `z as f64` exact),
  `ry_goldman` (its two weighted sums in Rust's order), `ry_fick_flux` (a negative D's zero flux is −0, as Rust's),
  `RyMembranePermeability` and `RyIonicState` with their `validate` (the permeability's own reason, "permeability must
  be non-negative", in the failure event), `ry_ionic_state_resting_potential`, the `Default`s
  (`ry_<type>_default(&out)`) and the serde codecs of both types. Nernst and Goldman call the correctly rounded
  `_ry_cr_ln` (ADR 0003)
- **src/membrane_data.cyr** (M2 part 2) — `IonicState::default()`'s six values, generated
  (`RY_MEMBRANE_IONIC_STATE_DEFAULT_*`) from the oracle's API and checked against the `Self { … }` literal of
  `impl Default for IonicState`, beside `DEFAULT_PERMEABILITY`'s
- **tests/golden/membrane.tsv** (M2 part 2, +1,738 rows) — Nernst over 14 edge values per argument, nine charges
  (i32::MIN and MAX included), 300 seeded physiological calls and the ratio's overflow and underflow; Goldman over
  every one of its ten inputs' edges, 300 physiological and 100 wild states, single-ion and no-ion permeabilities,
  sums that overflow or cancel; Fick, both validators, the resting potential, both defaults, the serde documents.
  Class C 1,026 (`ln`), B 450, A 262: all match on the first run but one reader row, an integer `-0`, bayan's filed gap
  (ADR 0004). `membrane.cr.tsv` (0 rows: glibc's `log` is correctly rounded on every call here); `mpfr_ref.py` gains
  `log` and the membrane models, `validate.py` models every membrane row on its own (63,369 independent checks)
- **tests/membrane.tcyr** (M2 part 2, 85 checks) — the 19 `membrane.rs` unit tests, 7 integration tests and 3
  validation tests (E_K ≈ −89 mV, E_Na ≈ +67 mV, the Goldman resting potential) as they are written, plus each
  refusal's Display text, the exact serde_json documents and −0 passing: the Rust-test ledger at 124 of 723, 0 due
  and unported. The fuzz harness reads every input as an IonicState and a MembranePermeability too: 2,462 accepted,
  each written and read back bit for bit
- **benchmarks** (M2 part 2) — the three membrane twins: nernst 9.6 → 80 ns, goldman 11.0 → 95 (each one correctly
  rounded `ln`, 53 ns), fick_flux 2.5 → 22
- **src/enzyme.cyr** (M2 part 1) — `enzyme.rs` transcribed: the rate laws (`ry_michaelis_menten`, `ry_hill_equation`
  and the shared `_ry_enzyme_hill_fraction`, the competitive / uncompetitive / mixed / substrate inhibition models,
  `ry_reversible_michaelis_menten`, `ry_haldane_keq`, `ry_ping_pong`, `ry_sequential_bisubstrate`, `ry_q10_rate`,
  `ry_arrhenius`, `ry_arrhenius_relative`), the two linearized fits (no copy of the data: the transform runs in each
  pass of the centred regression), `RyKineticFit`, `RyEnzymeParams` (validate, catalytic efficiency, rate),
  `RyKnownEnzyme` with `ry_known_enzyme` / `ry_lookup_enzyme` over the generated table, and the serde codecs of the
  three types ([ADR 0002](docs/adr/0002-port-api-divergences.md) row 2 for the Option forms)
- **tests/golden/enzyme.tsv** (M2 part 1, +7,159 rows) — every function over its base point varied one argument at a
  time across 14 edge values, 300 seeded realistic calls each, the Rust tests' cases; the fits over ideal, noisy,
  slow-enzyme, degenerate, filtered and short data; the methods; the serde documents. Class B 4,870, C 2,040 (Hill and
  Q10's `powf`, Arrhenius's `exp`), A 249: all match on the first run. `enzyme.cr.tsv` (0 rows: glibc's pow and exp are
  correctly rounded on every call here), written by `mpfr_ref.py`, whose models now share one machinery (`Prims`,
  `model_corrections`; integrate moved onto it, its file unchanged). `validate.py` models every enzyme row on its own
  (61,625 independent checks)
- **tests/enzyme.tcyr** (M2 part 1, 140 checks) — the 58 `enzyme.rs` unit tests, 11 integration tests and 13
  validation tests (hemoglobin's Hill curve, malonate's competitive inhibition, Arrhenius, the enzyme database's
  reference values) as they are written: the Rust-test ledger at 95 of 723, 0 due and unported
- **docs/benchmarks-rust-v-cyrius.md** (M2 part 1) — the Rust-v-Cyrius record, M1's Cyrius-only numbers and enzyme's
  seven twins: michaelis_menten 1.45 → 12 ns, hill_equation 17.8 → 166 (a correctly rounded pow), mixed_inhibition
  4.3 → 36, ping_pong 2.8 → 23, arrhenius 5.9 → 53 (a correctly rounded exp), lineweaver_burk_fit 99 → 368,
  enzyme_lookup 4.4 → 82
- **src/json.cyr** (M1 part 3b) — the readers, on bayan's value tree on the caller's arena: `_ry_jr_parse` (with a
  raw-control-byte scan: serde_json refuses one in any string, bayan doesn't), `_form` / `_at` (serde's object and
  sequence forms; keys UTF-8-checked), `_f64` (±inf refused), `_opt_f64`, `_int` (a typed range, no floats), `_str` /
  `_char` (UTF-8-checked), `_f64_array`, `_f64_fields` (an all-f64 struct by a NUL-separated name list); `_ry_utf8_valid`
- **tests/golden/json.tsv** (M1 part 3b, +1,265 reader rows) — serde_json's decision on each document for f64, String,
  char, u32, usize, i32, `Option<f64>`, `[f64; 5]` and an all-f64 struct (`MembranePermeability`): every number form
  and malformed spelling, escapes and surrogates, raw control bytes and invalid UTF-8 (refused where read or in a
  key, accepted in an unread string, as serde_json skips it), missing, repeated, null and mistyped fields, unknown
  fields however deep, the sequence form, 1,000 seeded documents. The value is the correctly rounded one: serde_json
  as rasayan builds it misreads 325 of them, and refuses `1.7976931348623158e308` (it rounds past f64::MAX). 1,246 rows
  match; 19 are bayan's filed gaps (an integer `-0`, integers at or past 2⁶³, a repeated key, nesting past 128 or a
  lone surrogate in an unread member), accepted under ADR 0004 only when bayan reports that reason. `validate.py`
  re-derives all 1,265 with Python's json and serde's rules (54,466 independent checks)
- **tests/json.tcyr** (M1 part 3b, 57 checks: + a nested struct through its node, a write-then-read round trip bit for
  bit, one arena over 10,000 documents, each reader's edges) and the fuzz harness's JSON target (50,000 inputs: 1,520
  read as a struct, 0 bad answers under `--poison --bounds`)
- **benchmarks** (M1 part 3b) — reading a three-field document 1.9 µs, a ten-field one with 17-digit values 6.8 µs
- **src/json.cyr** (M1 part 3a) — the serde_json writers every type's codec writes with: `_ry_jw_byte`, `_key`,
  `_f64` (fmtf's serde_json form, `null` for NaN and ±inf), `_str` (serde_json's escapes), `_char`, `_u64` (a usize
  as unsigned, past i64::MAX included), `_i64`, `_null`, `_opt_f64`, `_f64_array`, `_unit`. Each takes the builder's
  allocator, reserves its worst case through the non-aborting grow first and returns -1 when refused, writing
  nothing: no writer can reach lib/str.cyr's process exit (ADR 0004's amendment)
- **src/error.cyr** (M1 part 3a) — `RY_ERR_DESERIALIZE` (6) and `RY_ERR_OUT_OF_MEMORY` (7), appended after Rust's
  variants (`RY_ERR_COUNT` 8)
- **tests/golden/json.tsv** (M1 part 3a, 18,855 rows, class A) — serde_json 1.0.154's text for every scalar kind the
  69 serde types hold (f64, String, char, u32, usize to `usize::MAX`, i32, `Option<f64>`, `[f64; 5]`) and Rust's
  Display of an f64, over 9,262 doubles: the specials, every power of ten and its neighbours, both sides of the
  positional / exponent switches, powers of two, the subnormal and normal edges, 2⁵³ neighbours, 30 exact ties found
  by an exact-fraction search (where Display rounds up and serde_json to even), 2,500 seeded. All byte-identical on
  the first run. `validate.py` re-derives every row from Python's shortest digits and an exact tie test, and the
  strings from Python's json.dumps (53,201 independent checks)
- **tests/json.tcyr** (27 checks: a document field by field, the unsigned usize path, the reserve bounds, and a builder
  on an allocator that refuses its first allocation: every writer returns -1, nothing is written, the process goes on)
- **benchmarks** (M1 part 3a) — an f64's text 3.7 µs (serde_json form) / 3.8 µs (Display); a ten-field document
  31 µs: fmtf's exact bignum printer, impetus's code, vendored, so its speed is recorded, not changed here (ushma
  measured the same, about 3 µs per 17-digit double). No Rust twin (rasayan's benches have no serde bench)
- **src/logging.cyr** (M1 part 2) — `ry_log_init` / `ry_log_init_with_level` (Rust's `logging::init` /
  `init_with_level`), `ry_log_parse` and `ry_log_level_of`: `RASAYAN_LOG` read exactly as Rust's `EnvFilter` reads ADR
  0002 row 8's grammar (lists of level words, digits 0–5, `rasayan[=<level>]`; an empty value is OFF), anything else
  refused with a warning and the default applied; `RY_LOG_OFF`. The event helpers Rust's 31 events port through:
  the inlined gates `_ry_trace_on` / `_ry_debug_on` / `_ry_warn_on` and a stack-buffer builder (`_ry_ev`,
  `_ry_ev_f` / `_i` / `_b` / `_s`, `_ry_trace` / `_ry_debug` / `_ry_warn`) writing Rust's fmt-layer text
- **src/error.cyr** (M1 part 2) — the failure events: `_ry_fail_f` (NonFinite, NegativeConcentration,
  InvalidParameter with any reason) and `_ry_fail_text` (UnknownAminoAcid, UnknownPathway) emit Rust's Display text of
  the error at DEBUG; `_ry_sb_on` and the guard's refusals moved here from `src/guard.cyr`
- **tests/golden/logging.tsv** (M1 part 2, 196 rows, class A) — for each `RASAYAN_LOG` form (level names in three
  cases, digits, blanks, misspellings, `rasayan=` variants, other, prefix and per-module targets, lists, span and
  field directives, non-ASCII and non-UTF-8 bytes) and each default, the level Rust's own filter gives each of the 20
  event targets: the generator compiles `logging.rs`'s `EnvFilter` statement verbatim (`v_logging.rs`) and sets the
  real variable per row. 135 rows identical, 61 accepted under ADR 0002 row 8. `validate.py` re-derives the 100 rows in
  the grammar from the rule and checks the targets against its own scan (34,346 independent checks)
- **tests/logging.tcyr** (87 checks: every form the port reads, pinned; the refused ones; the default; init; each
  helper's text and gate through sakshi's hook) and 4 more in **tests/guard.tcyr** (98): Rust's
  `test_error_display_*` integration tests, as the failure events' text
- **scripts/surface_parity.py** (M1 part 2; ushma's, adapted) — every public Rust item of a ported module has its
  Cyrius name: constants 6/6, error 7/7, logging 2/2, and all 61 public scalar constants of the scheduled modules;
  0 missing. **scripts/rust_test_ledger.py** and `docs/development/rust-test-ledger.md` — 723 Rust tests (628 unit,
  70 integration, 25 validation), 13 ported, 0 due and unported, 710 counted under their milestones; an integration
  test is due when the modules its body names or imports are ported. Both run in `scripts/gates.sh`
- **tests/rasayan.fcyr** (M1 part 2) — 50,000 seeded inputs (ushma's mutator) through `ry_log_parse` and
  `ry_log_level_of` under `--poison --bounds`: 0 out-of-range answers
- **benchmarks** (M1 part 2) — a trace event behind its gate: 4 ns filtered out; 5.07 µs built (three f64 fields) and
  written to sakshi's ring buffer
- **src/error.cyr** (M1 part 1) — `RY_ERR_*` codes in `RasayanError`'s variant order, append-only (`RY_ERR_NONE` 0,
  `NEGATIVE_CONCENTRATION`, `INVALID_PARAMETER`, `UNKNOWN_AMINO_ACID`, `UNKNOWN_PATHWAY`, `NON_FINITE` 5;
  `RY_ERR_COUNT`), `ry_error_name` (the Rust variant name the corpus uses) and `ry_error_message`
  ([ADR 0002](docs/adr/0002-port-api-divergences.md) row 1)
- **src/guard.cyr** (M1 part 1) — crate-private `guard.rs` transcribed as `_ry_guard_*`: the validators `finite`,
  `non_negative`, `positive`, `fraction`, `at_least` return a value-form `Result` (`Ok(0)` / `Err(code)`); with DEBUG
  on, a refusal first emits Rust's Display text of its error as one sakshi event (`invalid parameter: km = 0 (must be
  > 0)`), built in a 512-byte stack buffer with `src/fmtf.cyr`'s Display form, so it never allocates; below DEBUG it
  costs one level test. The sanitizers `valid_dt`, `conc`, `unit`, `take`, `shift`, with Rust's NaN semantics and
  `shift`'s −0 from an empty product pool
- **src/integrate.cyr** (M1 part 1) — `_ry_integrate_step_factors` (the degree-4 Estrin series below `SERIES_MAX`,
  `_ry_cr_expm1` at and above it), `relax`, `produce_decay`, `activate`, every operation in Rust's order (P9)
- **tests/golden/guard.tsv** (5,575 rows, class A: every validator over the specials, both sides of 0 and 1 and of
  seven `at_least` bounds, and seeded values; `take` over 14² and `shift` over 14³ edge combinations), **integrate.tsv**
  (5,998 rows: class B 2,963 on the series branch, class C 3,035 on `exp_m1`; `step_factors` at the Rust tests' grid,
  four ulps either side of the cutoff and decades to 1e6, the integrators at nine frame times × fifteen `k·dt` targets
  from 1e-12 to 1e6, the Rust tests' cases and seeded steps) and **integrate.cr.tsv** (39 rows where glibc's `expm1`
  misrounds, ADR 0003). The generator reaches the crate-private functions through verbatim copies
  (`scripts/oracle/src/v_guard.rs`, `v_integrate.rs`) that `verbatim.rs` proves are byte-identical spans of
  `rust-old/src` on every run. `mpfr_ref.py` models integrate's sequence and first proves it reproduces every class-C
  row with glibc's `expm1`; `validate.py` models guard and integrate on its own, with the modelled Rust lines pinned
  (34,246 independent checks)
- **tests/guard.tcyr** (86 checks: Rust's four `guard.rs` tests, every error code's name and message, and each
  refusal's event captured through sakshi's subscriber hook and compared with Rust's Display text, the 374-byte
  −5e-324 case included) and **tests/integrate.tcyr** (16: Rust's five `integrate.rs` tests)
- **docs/development/issues/2026-11-16-must-use-warns-on-question-mark-propagation.md** (M1 part 1) — filed in cyrius's
  working tree with its repro: `f()?;` on a `#must_use` function warns that the result is discarded although `?`
  consumes and propagates it, so `src/` writes the propagation out until it is fixed
- **benchmarks** (`tests/rasayan.bcyr`, x86_64, 10⁶ calls each): an integrator step 21 / 22 / 27 ns on the series
  branch (`relax` / `produce_decay` / `activate`) and 70 / 73 / 75 ns on `expm1`; `conc` 9, `take` 9, `shift` 16 and
  an accepted `positive` 18 ns. No Rust twin: the functions are crate-private and inlined into every tick

- **scripts/oracle** — the golden-value generator (crate `rasayan-oracle`, `publish = false`): drives
  `rust-old/` read-only (path dependency, `features = ["full"]`, `Cargo.lock` seeded from the oracle's)
  and writes `tests/golden/constants.tsv` (67 rows: every public scalar const, class A),
  `tests/golden/math.tsv` (18,826 rows: every std f64 method rasayan's library calls, over its call
  sites' ranges; A 5,380 · B 2,352 · C 11,094) and `src/constants.cyr` (the 67 constants as `RY_` /
  `RY_<MODULE>_` consts). TSV format 1, byte-compatible with the sibling ports; the header records
  rasayan 1.2.0, rustc 1.100.0 and `glibc 2.44 x86_64 fma`, and `--check` refuses a corpus from
  another glibc. `validate.py` independently re-derives the constants (incl. the two const
  expressions), every `src/constants.cyr` literal and every class A/B math row (7,866 checks, 0
  failures). The libm attribution: `exp`, `expm1`, `log`, `pow` from glibc; `10_f64.powf` stays `pow`
  (no `exp10`); `powi(2)` is an inline multiply; `ceil` is compiler-builtins' (`scripts/oracle/README.md`)
- **scripts/probes/p0_math.cyr** — the math check: `f64_max`/`f64_min` return NaN for a NaN second
  operand where Rust returns the other value; `f64_round` rounds ties to even; `f64_to` truncates to
  i64 where Rust's `as u32` saturates; `0.0 - x` loses the −0 that Rust's `-x` gives
  (`docs/development/port-parity.md` §0)
- **tests/constants.tcyr** — compiles `src/constants.cyr` and checks a sample bit for bit against the
  golden rows
- **table data** (M0 part 2b), generated by scripts/oracle, never typed by hand
  ([ADR 0002](docs/adr/0002-port-api-divergences.md) row 10):
  - `src/protein_data.cyr`: `AMINO_ACIDS` as `RY_AMINO_ACID_*` columns with an index constant per
    residue; the private lookup index, side chains, the four pKa sets (one table indexed by the
    `PkaSet` value), the position-dependent Bjellqvist termini, the Chou-Fasman parameters and bend
    frequencies, and 23 private scalars;
  - `src/alignment_data.cyr`: BLOSUM62 and PAM250 (`i8[400]`, row-major), the residue order and the
    26-entry index;
  - `src/enzyme_data.cyr`: `KNOWN_ENZYMES` as `RY_KNOWN_ENZYME_*` columns and index constants, and
    `REGRESSION_REL_TOL`;
  - `src/membrane_data.cyr`: `DEFAULT_PERMEABILITY`, one const per field;
  - `src/ai_data.cyr`: the client's system prompt (`[lib.ai]` only);
  - `src/constants_private.cyr`: the 16 private constants of the other modules, `_RY_<MODULE>_<NAME>`.

  Strings are NUL-terminated byte blobs with `u16` offsets; an `Option<f64>` is a `HAS_` bool column
  beside its value. Public values come from the oracle's API, private ones from their Rust
  initializers (`scripts/oracle/src/rustsrc.rs`: a tokenizer and a const evaluator), with a proof
  that every `const` and `static` item in `rust-old/src` (123) is generated (120) or excused with a
  reason (3: the rustls `Once`, two MCP usage strings). 1,270 golden rows pin every cell
  (`protein`, `alignment`, `enzyme`, `membrane`, `ai`, `constants_private`): through the API where
  one exists (`AMINO_ACIDS[i]`, `lookup`, `KNOWN_ENZYMES[i]`, `lookup_enzyme`, `substitution_score`
  for all 800 matrix cells), else as read from the source. `validate.py` re-derives every row,
  every generated cell and the completeness with its own parser of the Rust source (11,540 checks,
  0 failures); `scripts/oracle/probe_tables.py` compiles all 2,470 generated values with the Cyrius
  compiler, with identical output on ELF, aarch64 and PE
- **tests/tables.tcyr** — compiles every generated source together and checks 69 sampled cells
  (f64 bits, signed `i8` cells, `u32` / `u8` / `bool` columns, names through the blob offsets);
  part 2c-2 adds `src/mathx_data.cyr` and 8 checks of its cells (77)
- **tests/parity.tcyr** (M0 part 2c-1) — the parity harness: replays every golden row in
  `cyrius test` and reports each as ok / FAILED / measured / accepted / pending, per function with
  an ulp histogram; the exit code is the number of failing modules. `tests/parity_core.cyr` and
  `tests/ulp.cyr` come from ushma's harness (its sign-of-zero rule included: a zero must carry the
  oracle's sign in every class), with a histogram bucket for a zero of the other sign and a list of
  the class-B rows that needed their 2-ulp tolerance. Every constant and table row (index
  constants included) matches the generated sources; every class A/B math row matches on the
  builtins and on `tests/parity_math.cyr`, the `_ry_max` / `_ry_min` / `_ry_clamp` / `_ry_is_nan` /
  `_ry_is_finite` / `_ry_powi` / `_ry_f64_to_u32` helpers with Rust's semantics (test-side until M1
  moves them into `src/`). The 11,094 class-C rows run on the stdlib's functions and are measured,
  not gated, against the corrected oracle: no stdlib function is correctly rounded on them
  (`docs/development/port-parity.md` §2). 9,069 ok, 0 failed, 0 pending; the same on `--bounds`
  and aarch64
- **corrected oracle** (M0 part 2c-1, [ADR 0003](docs/adr/0003-correct-rounding-is-the-accuracy-target.md)) —
  `scripts/oracle/mpfr_ref.py` gives correctly rounded exp, expm1, log and pow through the system
  MPFR (ctypes, no Python package; self-checks include exact ties, the subnormal and overflow ends
  and every `10^k` from 1e-330 to 1e311), and `--write` evaluates every class-C math row with them:
  glibc 2.44 misrounds 96 of 11,094 rows by 1 ulp (exp_m1 94, 85 of them on the integrators'
  large-step branch; exp 1; powf 1; ln 0), written to `tests/golden/math.cr.tsv`, which the
  harness compares class C against. `validate.py` re-derives the whole set with a second MPFR
  binding of its own (default exponent range, a Ziv loop, its own rounding to binary64) and checks
  the file's format, every listed row, that no misrounded row is missing, and that each listed
  glibc value is this machine's libm result (22,634 checks, 0 failures)
- **src/mathx.cyr, src/mathx_data.cyr** (M0 part 2c-2, [ADR 0003](docs/adr/0003-correct-rounding-is-the-accuracy-target.md),
  port plan P4) — the correctly rounded, target-independent `_ry_cr_exp`, `_ry_cr_expm1`, `_ry_cr_ln`
  and `_ry_cr_pow` (Rust's `exp`, `exp_m1`, `ln`, `powf`, the `10_f64.powf` sites included), vendored
  from ushma's `src/mathx.cyr` (ushma commit `24893c9`, itself kimiya's subset, kimiya commit
  `5b14c85`): the reachability closure of the four primitives and their fast / accurate entry points,
  37 functions, byte-identical to ushma's but for the `_us_` → `_ry_` rename, every proof and error
  bound kept; atan2, tanh and what only they call are not vendored. Beside them, rasayan's own
  Rust-semantics helpers `_ry_is_nan`, `_ry_is_finite`, `_ry_max`, `_ry_min`, `_ry_powi`, moved from
  `tests/parity_math.cyr` in port-parity §0.8's forms (ushma's mathx has equivalents; one definition
  each). `scripts/oracle/mathx_tables.py` (ushma's generator, kimiya's originally, with every
  assertion the error analyses rely on) writes `src/mathx_data.cyr` from MPFR: 32 tables and
  constants, exactly the ones `src/mathx.cyr` reads (`--check`), bit-identical to ushma's
  (`--check-ushma`). The parity harness gates every class-C row at 0 ulp against the corrected
  oracle: 20,067 ok, 0 failed, 0 measured, 96 accepted (ADR 3: the port is correctly rounded on every
  row glibc misrounds, exp_m1 94, exp 1, powf 1), the same on x86_64 ELF, `--bounds` and aarch64
  (`docs/development/port-parity.md` §2d)
- **scripts/oracle/cr_verify.py** (M0 part 2c-3, [ADR 0003](docs/adr/0003-correct-rounding-is-the-accuracy-target.md)) —
  the dense MPFR sweep of `_ry_cr_exp`, `_ry_cr_expm1`, `_ry_cr_ln` and `_ry_cr_pow`, from ushma's tool
  (ushma commit `24893c9`, kimiya's originally) cut to the four: ushma's argument families unchanged with
  their seeds (binade-uniform domains, thresholds ± thousands of ulps, reduction and table edges, pow's exact
  and midpoint families, the Lefèvre–Muller and Hubrecht–Jeannerod–Zimmermann hard cases), plus rasayan's
  call sites over their ranges (Arrhenius, the integrators' `expm1`, Nernst / Goldman, Hill, Q10,
  Henderson–Hasselbalch `10^x`) and every class-C corpus argument. A Cyrius driver built into
  `build/cr-verify/` runs each argument through the full function, the fast path (with its rounding test's
  flag) and, on a 100,000-argument sample plus every special, hard and corpus argument, the forced accurate
  path. 5,314,811 arguments per target, the accurate path forced on 411,760: 0 mismatches against MPFR,
  the fast path equal to the full result wherever its test passes, bits and flags identical on x86_64 ELF,
  aarch64 and PE (fallback rates: exp 2.45·10⁻⁴, expm1 5.06·10⁻³, ln 5.49·10⁻⁵, pow 1.58·10⁻⁴). `--quick`
  (a fixed tenth, 542,062 arguments, ~11 s on ELF and aarch64) for routine use; `--tamper <fn>` flips one
  result bit in the driver and must be reported (it is). On the special values glibc 2.44 misrounds
  `exp(2⁻⁵³)`, `expm1(1)` and two published hard pow cases, which the port gets right
  (`docs/development/port-parity.md` §2e)
- **scripts/gates.sh** (M0 part 3a, port plan §4 step 8, §6) — every gate in one run, from ushma's script: the
  frozen oracle's tests, the generator `--check` and its clippy, `validate.py`, `mpfr_ref.py --check`,
  `mathx_tables.py --check(-ushma)`, `probe_tables.py --all-targets`, `cr_verify.py --quick` on three targets; the
  build and `distlib --check`; `cyrius test` on x86_64 ELF, `--bounds`, PE (wine) and aarch64 (qemu) one at a time,
  each log required to carry its parity and file summaries with 0 warning lines, one parity summary across the four
  and every log equal to ELF's but for the ungated builtin shadow lines; `bench`, `fuzz --poison --bounds`,
  per-file `fmt --check` / `lint` / `doc --check`, `vet`, `deps --locked`, `audit` (by its exit status) and the
  probes; coverage, surface parity and the test ledger are named SKIPs until M1. Logs in `build/gates/`, never
  `/tmp`; a staged file fails the run. 84–117 s, all green. The three-target baseline: `8 modules, 0 failing | rows:
  20067 ok, 0 failed, 0 measured, 0 pending, 96 accepted (ADR 3: 96)` on every target
  (`docs/development/port-parity.md` §2f)
- **scripts/probes/** (M0 part 3a, port plan §4 step 9; write-ups in `docs/development/port-parity.md` §3), run by
  `scripts/probes/run.sh` (`--gate` in gates.sh), with two oracle bins in `scripts/oracle/src/bin/`:
  - `p1_substeps.cyr` + `probe_substeps.rs`: the network, calcium and mapk sub-step counts (`ceil`, the saturating
    `as u32`, `.max(1)`, the guard) on 44,266 dt values (every exact multiple k·h up to the caps ± 1–2 ulps, the
    specials, a seeded sweep), the Rust copies tied to the real ticks through the public API: 0 mismatches on x86_64
    ELF, aarch64 and PE. In Rust an exact multiple takes k + 1 sub-steps for 342 of the network's 5,000 k, and
    `dt * 50.0` for `dt / 0.02` would change 150 counts: the port transcribes the division;
  - `p2_memory.cyr`: the network's producer probe (`self.clone()`, 33 f64, 264 bytes) as a frame copy costs 11 ns
    with 0 bytes of heap over 10⁶ steps; an arena reset per step works too (+33 ns); a fresh `alloc` leaks 264 B
    per step. Probe 5's soak of the real network moves to M5;
  - `p3_wide_results.cyr`: `Vec`-shaped results (PTM sites, domain hits, Chou-Fasman labels, composition) into a
    caller buffer + count: 0 heap and the fastest shape (labels 1.95 µs per 1,000 residues against 12.2 µs for a
    refilled vec, whose `vec_push` also aborts on a failed allocation);
  - `p4_solver.cyr` + `probe_solver/`: the network's implicit NAD+/NADH solves (Illinois regula falsi and both
    balances) transcribed onto a fn pointer + context struct, against a verbatim copy of the private Rust functions
    (each block text-checked against `rust-old/src`) on 10⁵ + 10⁵ seeded balances, physiological to non-finite:
    bit-identical results with identical iteration counts and exits on x86_64 ELF, aarch64 and PE; the
    algebraically equal textbook secant step differs on 56,505 of the 200,000 (the gate requires it to);
  - `p8_span_cost.cyr`: Rust 1.2.0 emits 31 tracing events and no span; around Michaelis-Menten a raw sakshi span
    costs 204 ns even filtered out, a level-gated event helper 11 ns;
  - `p12_f64_hygiene.cyr`: CLAUDE.md's f64 rules confirmed at 6.7.18 (traps 1–6 and small hex consts diagnosed;
    `if (x)`, `0.0 - x` for `-x` and a hex const ≥ 2⁵² silent; exponent notation a compile error);
  - `probe_io.cyr`: the shared token reader
- **dist/rasayan.cyr** — the `[lib]` bundle (`cyrius distlib --all`), from M0 part 2c-2: the
  constants, the correctly rounded primitives and the table data; CI checks it is current
  (`cyrius distlib --check`)
- **src/fmtf.cyr** (M0 part 3b; [ADR 0004](docs/adr/0004-serde-compatible-json.md) amendment) — the shortest-digit
  f64 printer in serde_json's and Rust's Display forms, vendored from impetus (commit `809ea0f`) by ushma's mechanical
  rule with `_ry_` names; `scripts/vendor_fmtf.py` writes it and `--check-ushma` proves it is ushma's copy renamed
  (a gates.sh step). In `[lib]` after `src/mathx.cyr`, so `dist/rasayan.cyr` gains a requires block
  (`include "lib/str.cyr"`) and a sidecar, `dist/rasayan.deps`
- **dist/rasayan-mcp.cyr, dist/rasayan-ai.cyr** (M0 part 3b) — the `[lib.mcp]` and `[lib.ai]` bundles and their
  sidecars: `[lib]`'s modules (and `src/ai_data.cyr` in `[lib.ai]`) until `src/mcp.cyr` and `src/ai.cyr` join at M8
- **scripts/probes** (M0 part 3b; `docs/development/port-parity.md` §3):
  - `p6_bote.cyr` + `p6_compare.py` + the oracle bin `probe_mcp`: `rasayan_kinetics` registered on bote 3.8.15's core
    profile as Rust registers it, its `michaelis_menten` handler transcribed; against Rust's `create_dispatcher()` on
    19 requests, every `tools/call` payload (13) and the 1,343-byte inputSchema byte-identical on x86_64 ELF,
    aarch64 and PE; Rust bote 0.92 lists its tools in a random order (64 orders in 64 dispatchers); a round trip
    14.8 µs and 1,880 B of process heap (measured);
  - `p7_hoosh.cyr` + `p7_hoosh_stub.py` + `p7_compare.py` + the oracle bin `probe_ai`: hoosh 2.12.3 (read from its
    source) serves the hoosh 1.3 client's three paths and fields unchanged; the Cyrius requests on sandhi reproduce
    the Rust bodies byte for byte (6 of 6) with the same Content-Type and Accept, and the answers map identically (8
    of 8), against loopback stubs only;
  - `p10_manifest.sh` + `p10_manifest/`: the manifest, the three bundles and a consumer of each on three targets —
    a core consumer pulls neither bote nor sandhi; a bote-core consumer cannot build for PE (bote's graph brings
    `lib/majra.cyr`, which has no PE futex — a recorded constraint of the `-mcp` bundle);
  - `p11_json.cyr` + the oracle bin `probe_json`: 1,234 serde_json documents of nine rasayan types rewritten byte for
    byte by hand-written writers on `src/fmtf.cyr` and read back by bayan (all but 2, a usize ≥ 2⁶³); fmtf matches
    serde_json and Display on all 330,628 doubles of the sweep, bayan's printer differs on 18,350; a control build
    must fail. `run.sh --gate` runs all four (p6 on three targets, p11 on ELF and PE)
- **docs/development/issues/** (M0 step 10) — filed 2026-11-16 into each owning repository (folded stdlib modules to their own repos, not cyrius; uncommitted there), in each target's issue format:
  4 new issues (cyrius: an unlisted stdlib include compiles the toolchain's copy unvendored and unlocked; `if (x)` on
  an f64 is not diagnosed; the exponent literal's diagnostics never say "exponent"; the guide's 6.6.10 compare note
  is stale), each with a repro that exits 1 at 6.7.18; 7
  addenda to open issues (cyrius f64 min/max and `vec_push` / `str_builder` aborts, ganita's correctly rounded tier,
  sakshi's span level, bayan's i64 range and printer, hoosh's client bundle)
- **tests/rasayan.bcyr** — benchmarks of the four primitives beside the stdlib functions they replace
  (x86_64, per call: `_ry_cr_exp` 46 ns vs the x87 `f64_exp` 17, `_ry_cr_ln` 56 vs `f64_ln` 38,
  `_ry_cr_expm1` 54 vs `_gn_expm1` 85, `_ry_cr_pow` 149 vs `ganita_f64_pow` 209; measured, not gated)

### Changed

- **the reference** (ADR 0005) — the golden values are the accurate ones: the 218 rows the corrected-oracle files held
  (glibc misrounds them; MPFR's value is the correct one) carry the correctly rounded outputs in the golden files
  themselves, and every golden header names the MPFR reference instead of rustc and glibc. `validate.py` compares every
  class-C and -T row with its own MPFR model directly (the glibc cross-checks and the correction parsing are gone);
  `mpfr_ref.py --check` is a second, independent MPFR model of the same rows (its `--write` of correction files is
  gone). Parity: 119,175 ok then (119,892 with receptor), 81 accepted (ADR 2 and 4), ADR 3's count 0
- **scripts/gates.sh**, **scripts/probes/run.sh** — no cargo step: `gen.py --check` replaces the generator's check;
  the probes run on the Python references; the data files' headers name `validate.py` (or `gen.py`) instead of cargo
- **CLAUDE.md**, **CONTRIBUTING.md**, **README.md**, **SECURITY.md**, **scripts/oracle/README.md** — rust-old/ is the
  functional spec, accuracy the reference, no Rust in the tooling
- **src/glycolysis.cyr**, **src/tca.cyr**, **src/etc.cyr**, **src/beta_oxidation.cyr**, **src/amino_catabolism.cyr**
  (M5 part 1) — each of the 16 JSON readers now parses its document and calls `_ry_<type>_from_node`, which reads a
  node of a parsed tree; the network's readers call the same functions for their nested values. No behaviour
  changes: every golden row of the five modules still matches
- **scripts/oracle/validate.py** (M4b part 2) — the ETC's full respiration rows and β-oxidation's coupling rows run
  TCA's (and glycolysis's) `pow`: the model now takes MPFR's for them and requires glibc's to give the golden value on
  the recorded platform, as each module's own class C rows do (both corrected-oracle files stay empty)
- **scripts/oracle/src/verbatim.rs**, **scripts/oracle/src/v_beta_oxidation.rs** (M4b part 2) — β-oxidation's
  private `acetyl_carbon_equivalents` (a local trait's method, as the ETC's `pump_stoichiometry`) and `accumulate`
  copied verbatim
- **tests/parity.tcyr** (M4b part 2) — the β-oxidation dispatcher (its config's `chain_length` override an `i:`
  token) and the β-oxidation-to-TCA coupling rows
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M4b part 2) — β-oxidation is ported: its 16 public
  items have their names
- **cyrius.cyml** (M4b part 2) — `src/beta_oxidation_data.cyr` and `src/beta_oxidation.cyr` in the three bundles
  after `src/etc.cyr`
- **src/guard.cyr** (M4b part 1) — `_ry_guard_unit` writes Rust's `clamp(0.0, 1.0)` out (its two comparisons in its
  order) instead of calling `_ry_clamp`: one call per guard. The 151 `guard::unit` rows and every tick row are
  unchanged
- **scripts/oracle/src/verbatim.rs**, **scripts/oracle/src/v_etc.rs** (M4b part 1) — the ETC's crate-private items
  copied verbatim; the private `EtcConfig::pump_stoichiometry`, a method of the oracle's own public type, is compiled
  as the one method of a local trait implemented for it
- **scripts/oracle/src/reads.rs** (M4b part 1) — the array field's key is a parameter (`complex_rates`)
- **tests/parity.tcyr** (M4b part 1) — the ETC dispatcher (`step` with the drive's five values) and the full
  respiration pipeline rows, which run three ported pathways
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M4b part 1) — the ETC is ported: its 15 public
  items have their names
- **cyrius.cyml** (M4b part 1) — `src/etc_data.cyr` and `src/etc.cyr` in the three bundles after `src/tca.cyr`
- **scripts/oracle/src/reads.rs** (M4a part 2) — the `from_slice` rows' re-read of each number at its correctly
  rounded value (ADR 0004), moved out of `m_glycolysis.rs` at its second user, the `step_rates` count a parameter;
  `validate.py`'s flux reader likewise (`serde_flux`). The glycolysis corpus is unchanged
- **tests/parity.tcyr** (M4a part 2) — the TCA dispatcher (`tca::TcaState::tick` gated at 0 ulp, class C) and the
  glycolysis-to-TCA coupling rows, which run both ported pathways
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M4a part 2) — TCA is ported: its 16 public items
  have their names
- **cyrius.cyml** (M4a part 2) — `src/tca_data.cyr` and `src/tca.cyr` in the three bundles after `src/glycolysis.cyr`
- **src/guard.cyr** (M4a part 1) — `_ry_guard_take` compares its operands directly instead of calling `_ry_min`
  (both are > 0 there, so neither is NaN or a zero, and equal operands have equal bits), and `_ry_guard_shift` writes
  both of its `take`s out: one call per transfer on every pathway tick. The 3,440 guard rows and every tick row are
  unchanged
- **scripts/oracle/src/verbatim.rs** (M4a part 1) — a copy may hold several `// @verbatim` blocks. An inherent method
  can only be copied inside an `impl` of a local mirror type, so `v_glycolysis.rs` holds three
- **tests/parity.tcyr** (M4a part 1) — the glycolysis dispatcher: a config is the default with `i:<field> f:<value>`
  overrides; `tick` and `tick_regulated` gated at 0 ulp (class C)
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M4a part 1) — glycolysis is ported: its 21 public
  items have their names
- **cyrius.cyml** (M4a part 1) — `src/glycolysis_data.cyr` and `src/glycolysis.cyr` in the three bundles after
  `src/domain.cyr`
- **tests/parity.tcyr** (M3 part 4) — the domain dispatcher: each scan row also checks that a buffer one hit short
  is refused and left as it was, and that an exact buffer gives the same records
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M3 part 4) — domain is ported: its 14 public items
  have their names (`ZincFingerC2H2` mapped to `RY_DOMAIN_TYPE_ZINC_FINGER_C2H2`, the motif's name kept whole)
- **cyrius.cyml** (M3 part 4) — `src/domain.cyr` in the three bundles after `src/ptm.cyr`
- **tests/parity.tcyr** (M3 part 3) — the ptm dispatcher: each scan row also checks that a buffer one site short is
  refused and left as it was, and that an exact buffer gives the same records
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M3 part 3) — ptm is ported: its 14 public items
  have their names
- **cyrius.cyml** (M3 part 3) — `src/ptm.cyr` in the three bundles after `src/alignment.cyr`
- **tests/parity.tcyr** (M3 part 2) — `alignment::substitution_score`'s 1,008 table rows run through the ported
  `ry_substitution_score` (M0 answered them from the generated tables)
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M3 part 2) — alignment is ported: its 9 public
  items have their names
- **cyrius.cyml** (M3 part 2) — `src/alignment.cyr` in the three bundles after `src/protein.cyr`
- **tests/parity.tcyr** (M3 part 1) — `protein::lookup` and the `AMINO_ACIDS` rows run through the ported
  `ry_lookup` / `ry_amino_acid` (M0 answered them from the generated columns), the character decoded from its UTF-8
- **Performance** (M3 part 1) — chou_fasman 2,437 → 1,839 ns: the window sums pick their table column once, not per
  residue
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M3 part 1) — protein is ported: its 27 public items
  have their names (`AMINO_ACIDS` mapped to `RY_AMINO_ACID_COUNT` and `ry_amino_acid`)
- **cyrius.cyml** (M3 part 1) — `src/protein.cyr` in the three bundles after `src/energy.cyr`
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M2 part 5) — energy is ported: its 24 public items
  have their names; no M2 module is left in SCHEDULED
- **cyrius.cyml** (M2 part 5) — `src/energy_data.cyr` and `src/energy.cyr` in the three bundles after
  `src/metabolism.cyr`; `tests/golden/modules.txt` lists 15 modules
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M2 part 4) — metabolism is ported: its 15 public items
  have their names
- **cyrius.cyml** (M2 part 4) — `src/metabolism_data.cyr` and `src/metabolism.cyr` in the three bundles after
  `src/signal.cyr`; `tests/golden/modules.txt` lists 14 modules
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M2 part 3) — signal is ported: its 20 public items
  have their names
- **cyrius.cyml** (M2 part 3) — `src/signal_data.cyr` and `src/signal.cyr` in the three bundles after
  `src/membrane.cyr`; `tests/golden/modules.txt` lists 13 modules
- **src/json.cyr** (M2 part 2) — enzyme's all-f64 struct writer moves here as `_ry_jw_f64_fields`, beside the reader
  `_ry_jr_f64_fields`: membrane's two types are its third and fourth users
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M2 part 2) — membrane is ported: its 15 public items
  have their names (`DEFAULT_PERMEABILITY` mapped to its three field consts and `ry_membrane_permeability_default`)
- **cyrius.cyml** (M2 part 2) — `src/membrane.cyr` in the three bundles after `src/membrane_data.cyr`
- **tests/parity.tcyr** (M2 part 2) — every serde reader row flags bayan's filed `-0` gap for ADR 0004 (the enzyme and
  membrane rows as the json module's), so a stale flag never carries over
- **src/mathx.cyr** (M2 part 1) — `_ry_is_finite` is `(x - x) == 0.0` and `_ry_is_nan` is `x != x`, each one
  branch-free `#inline` expression with the bit tests' answers on every pattern (`tests/guard.tcyr`: every special
  class and 10⁶ random patterns, x86_64 and aarch64)
- **Performance** (M2 part 1) — michaelis_menten 13 → 12 ns, mixed_inhibition 40 → 36, ping_pong 27 → 23,
  lineweaver_burk_fit 413 → 368, enzyme_lookup 99 → 82 (a first-byte check before each name's length), guard/positive
  18 → 16 (`docs/benchmarks-rust-v-cyrius.md`)
- **scripts/surface_parity.py**, **scripts/rust_test_ledger.py** (M2 part 1) — enzyme is ported: its 30 public items
  have their names (`KNOWN_ENZYMES` mapped to `RY_KNOWN_ENZYME_COUNT` and `ry_known_enzyme`)
- **cyrius.cyml** (M2 part 1) — `src/enzyme.cyr` in the three bundles after `src/enzyme_data.cyr`
- **cyrius.cyml** (M1 part 3b) — `bayan` in `[deps] stdlib` (already vendored and locked through bote's graph; the
  lock is unchanged); the bundles' sidecars require it. Every compile now takes bayan and its unicode tables in:
  `scripts/gates.sh` 156 → 249 s, most of it `probe_tables.py` (5 → 67 s; bayan's filed unicode-tables issue)
- **cyrius.cyml** (M1 part 3a) — `src/json.cyr` in `[lib]`, `[lib.mcp]` and `[lib.ai]` after `src/logging.cyr`
- **cyrius.cyml** (M1 part 2) — `src/logging.cyr` in `[lib]`, `[lib.mcp]` and `[lib.ai]` after `src/integrate.cyr`;
  the sidecars add `log` and `io`
- **ADR 0002** (M1 part 2) — row 8 records the grammar as built and what Rust does outside it (a misspelled or
  blank-padded level is a target there, so rasayan goes silent; an empty `RASAYAN_LOG` is OFF); row 7 the event
  helpers and the failure events
- **scripts/oracle** (M1 part 2) — `tracing` 0.1.44 and `tracing-subscriber` 0.3.23 as direct dependencies, at the
  versions and features `rust-old/` resolves (the lockfile only lists them on the oracle's own entry); `Tok::B`, an
  `s:` token of raw bytes
- **cyrius.cyml** (M1 part 1) — `[lib]`, `[lib.mcp]` and `[lib.ai]` bundle `src/error.cyr`, `src/guard.cyr` and
  `src/integrate.cyr` after `src/fmtf.cyr`; the bundles' sidecars now require `sakshi` and `result`. `result` is listed
  in `[deps] stdlib` (it was vendored and locked already, through `io`)
- **src/mathx.cyr** (M1 part 1) — `_ry_clamp` and `_ry_f64_to_u32` moved in from `tests/parity_math.cyr` (removed),
  unchanged; the parity harness and probes 1 and 4 take them from `src/mathx.cyr`
- **tests/parity.tcyr** (M1 part 1) — dispatchers for `guard` and `integrate`; integrate's class-C functions gated at 0
  ulp against the corrected oracle; errors by `ry_error_name`. 31,601 rows ok and 135 accepted (ADR 3), 0 failed
- **cyrius.cyml** (M0 part 3b) — `sakshi` and `log` in `[deps] stdlib` (vendored and locked; part 3a's probe 8 had
  compiled the toolchain's sakshi unvendored); the optional `[deps.bote]` (tag 3.8.15, `dist/bote-core.cyr`) behind
  `[features] mcp = ["bote"]`, which `cyrius deps --features mcp` vendors and locks with bote's libro, majra, patra
  and sigil (`cyrius.lock` 66 rows, 5 commits); `[lib.mcp]` and `[lib.ai]`. `deps --locked` is clean.
- **ADR 0002** (M0 part 3b) — rows 5 and 6 filled from probe 7 (a synchronous sandhi client with explicit deadlines;
  no hoosh API mapping needed), rows 11–13 from probe 6 (bote 3.8.15's `tools/list`, `tools/call` and error framing
  against Rust bote 0.92's); **ADR 0004** amended from probe 11 (the vendored printer, `null` for non-finite f64s,
  exact reads, usize ≥ 2⁶³, non-aborting writers).
- **scripts/oracle** (M0 part 3b) — the probe bins `probe_mcp`, `probe_ai` and `probe_json`; bote 0.92, hoosh 1.3,
  serde, serde_json and tokio named as direct dependencies at exactly the versions and features the oracle already
  resolves (the lockfile gains only the edges; the oracle's build is unchanged).
- **scripts/gates.sh, scripts/probes/run.sh** (M0 part 3b) — `vendor_fmtf.py --check-ushma`, `distlib --check` over
  the three bundles, fmt/lint over `scripts/probes/*/`, probes 6, 7, 10 and 11 in the gate (a truncated wine run is
  re-run once, and says so). The whole gate: 144 s, all green.
- **CLAUDE.md / ADR 0002** — rules from the M0 part 3a probes: level-gated event helpers instead of
  spans (row 7), `Vec` results into caller buffers with `Ok(count)` and no `vec_push` (row 3), the
  producer probe as a frame copy, algebraically equal rewrites are not transcriptions, `gates.sh` as
  the single gate.
- **port** — `cyrius port` (Cyrius 6.7.18): the Rust 1.2.0 crate moved to `rust-old/` as tagged
  (sources byte-identical to tag `1.2.0`), with its scripts, workflows, README, architecture overview,
  benchmark history and `Cargo.lock` (now tracked). The Rust bench baseline at the tag is recorded in
  `rust-old/bench-history.csv` (commit `adadf54`, 48 benchmarks).
- **repo** — Cyrius skeleton (`src/main.cyr`, `tests/rasayan.{tcyr,bcyr,fcyr}`, `cyrius.cyml` with
  `version = "${file:VERSION}"`, `cyrius.lock`, vendored `lib/`); `CLAUDE.md` translated to the Cyrius
  process and rules; CI runs `deps --locked`, `test`, `test --bounds`, `bench`, `audit` and the frozen
  oracle's tests; README, CONTRIBUTING and SECURITY describe the port.
- **docs** — ADRs 0001–0004 accepted (port with a frozen oracle; API divergences; correct rounding;
  serde-compatible JSON); `docs/development/state.md`.
- **cyrius.cyml** — `math` added to the `[deps]` stdlib leaves (`lib/math.cyr` vendored, `cyrius.lock`
  28 entries): the math probe calls `f64_min`/`f64_max`/`f64_clamp`. Part 2c-1 adds `ganita` and
  `overflow` to `[test] stdlib` only (`cyrius.lock` 30 entries): the harness's saturating ulp
  arithmetic, and ganita's `pow` and `expm1` as the measured stdlib counterparts.
  Part 2c-2 adds `[lib]`: `src/constants.cyr`, `src/constants_private.cyr`, `src/mathx_data.cyr`,
  `src/mathx.cyr` and the protein, alignment, enzyme and membrane data, in dependency order
  (`src/ai_data.cyr` belongs to `[lib.ai]`, M8).
- **tests/parity.tcyr** (M0 part 2c-2) — class C (`powf`, `exp`, `ln`, `exp_m1`) runs on
  `src/mathx.cyr`'s correctly rounded primitives with a 0-ulp bound against the corrected oracle,
  where it was measured on the stdlib; a port value equal to glibc's misrounded one fails. The
  stdlib's functions (the `f64_exp` / `f64_ln` builtins and polyfills, `ganita_f64_pow`, `_gn_expm1`)
  stay as ungated shadow lines. `tests/parity_math.cyr` keeps only `_ry_clamp` and `_ry_f64_to_u32`
  (no counterpart in ushma's mathx) until M1.

### Removed

- **scripts/oracle/** Rust crate (ADR 0005) — `Cargo.toml`, `Cargo.lock`, `build.rs`, the 68 source files (19,589
  lines: the golden generator, its verbatim copies of rust-old's private functions, the five probe binaries); the
  18 `tests/golden/*.cr.tsv` correction files; the gate steps `cargo test` (rust-old), the generator's `--check` and
  clippy

### Fixed

- **tests/rasayan.fcyr** (M6 part 3) — the fuzz harness's summary line printed 50 bytes of a 49-byte string, a NUL
  that made `grep` read its output, and the gate log, as binary
- **tests/rasayan.bcyr** (M2 part 2) — the Display-form JSON bench discarded `_ry_jw_reserve`'s `#must_use` result,
  a build warning since M1 part 3a; it writes only after a successful reserve now
- **scripts/probes/p10_manifest.sh** (M2 part 2) — the scratch copy found where to add its `[lib.mcp]` stand-in by
  the module that ended the list (`src/membrane_data.cyr`), so `src/membrane.cyr` after it left the edit undone, its
  assertion failed unnoticed and both stand-in consumers failed to build. Each stand-in now goes last in its list,
  whichever module ends it, and a failed edit fails the probe

### Performance

- **src/guard.cyr** (M4b part 1, review) — `_ry_guard_unit` without its inner call: etc_tick 218 → 197 ns (Rust 43),
  the SecondMessenger tick at dt 0.01 105 → 91 ns
- **src/guard.cyr** (M4a part 1, review) — the transfer guards without their inner calls: guard/take 10 → 8 ns,
  guard/shift 17 → 10 ns; glycolysis_tick 808 → 755 ns (Rust 113: two correctly rounded `pow`, ~146 ns each, ADR
  0003), bioenergy_tick 152 → 148 ns (Rust 27)
- **src/domain.cyr** (M3 part 4, review) — each position's code and start byte loaded in place rather than through
  the ring helper (`#inline` leaves about 1 ns a call): domain_scan_20 410 → 383 ns (Rust 141)
- **src/ptm.cyr** (M3 part 3, review) — the scan decodes the next character in place, and the myristoylation check
  stops at a missing Gly before it reads its window: ptm_scan_20 560 → 374 ns (Rust 190)
- **src/alignment.cyr** (M3 part 2, review) — one clamp per Needleman-Wunsch cell instead of three (the clamp of
  the max of the exact sums is Rust's max of saturated sums), the row values in locals, pointer steps, and a branchless
  sign extension: needleman_wunsch_300 917.2 → 571.5 µs, needleman_wunsch_10 1,532 → 1,056 ns (Rust 173.9 µs, 441 ns);
  substitution_score 23 → 18 ns (Rust 2.3) with the table pick in place; score_alignment 213 → 194 ns (Rust 62)

## [1.2.0] - 2026-11-16

The final Rust release and the oracle for the Cyrius port
([port plan](docs/development/rasayan-port-plan.md), [ADR 0001](docs/adr/0001-cyrius-port-with-rust-oracle.md)).
It batches the remaining model fixes from the 1.1.0 audit so the port copies a corrected model.
The public API only grows (every 1.1.0 item unchanged, verified by diffing the public surface);
the changes below alter simulated values and are listed so consumers can recalibrate.
Bridge functions used by mastishk and sharira return values identical to 1.1.0.

### Changed — metabolic network (`pathway`)

- **Explicit NAD+/NADH pool, solved implicitly.** The ETC used to receive only the NADH produced
  *this tick* (oxidizing 2.6% of it at dt = 0.1 s and 57% at dt = 5 s), so results depended on the
  step size and `nad_ratio` collapsed. Now NADH = `NAD_POOL_TOTAL / (1 + nad_ratio)` and each step
  solves the end-of-step NADH by backward Euler against Complex I and LDH, with the producers'
  NAD dependence included (a probe on a copy of the network, then Illinois regula falsi; arithmetic
  only, fixed iteration cap). The resting state is the same from dt = 1 ms to 5 s (NAD+/NADH within
  0.3 %, ATP within 0.04 %). Ticks longer than `NETWORK_MAX_SUBSTEP` (0.02 s) are sub-stepped
  (`NETWORK_MAX_SUBSTEPS` = 5000).
- **Environment: ATP demand and plasma exchange.** New `NetworkEnvironment` (ATP demand, plasma
  glucose / fatty acids / amino acids) and `MetabolicNetwork::tick_in`, returning `NetworkTick`
  (`flux` + `NetworkExchange`: substrate uptake, lactate export, ATP demand met). `tick()` runs a
  resting cell (`RESTING_ATP_DEMAND`). Demand is saturable in ATP (`ATP_DEMAND_KM`), so a cell whose
  demand exceeds supply settles at low ATP instead of locking at zero. Before, there was no demand
  (ADP hit 0 within 10 s) and no supply (glucose, fat and amino acids gone within minutes).
- **Missing physiology added**: lactate dehydrogenase + lactate export (`LDH_VMAX`, `LDH_KM_*`) —
  the NAD+ source that keeps glycolysis running under anoxia (Pasteur effect: glycolysis ×1.5–2.8,
  lactate ×5) and full recovery on reoxygenation; ACC-derived malonyl-CoA throttling CPT-I
  (`MALONYL_PER_ACETYL_COA`); citrate inhibition of PFK-1 (`PFK_KI_CITRATE`, the Randle cycle);
  cataplerosis of malate above the resting TCA pool (`TCA_POOL_REFERENCE`, `CATAPLEROSIS_RATE`);
  α-KG consumed by transamination and returned by GDH; substrate transport constants.
- Resting steady state (default config and environment): NAD+/NADH ≈ 1126, ATP/ADP ≈ 10.6,
  pmf 0.56, RQ 0.88, pyruvate 0.027 mM, acetyl-CoA 0.83 mM, all pools bounded for hours.
- `NetworkConfig::nad_ratio_sensitivity` is unused (documented; still validated).

### Changed — pathway modules

- **etc** — Complex I is Michaelis-Menten in NADH (`COMPLEX_I_KM_NADH` = 2 µM); FAD-linked electrons
  enter Q directly up to Complex II's capacity (FADH2 is not a free pool). Defaults recalibrated so
  the chain carries resting electron flux at the default carrier states: `complex_i_vmax` 0.5 → 3.5,
  `complex_ii_vmax` 0.2 → 0.5, `complex_iii_vmax` 0.8 → 6.0, `complex_iv_vmax` 0.6 → 7.0,
  `atp_synthase_vmax` 1.0 → 3.3.
- **glycolysis** — kinase nucleotide saturation (`HK_KM_ATP`, `PFK_KM_ATP`, `PGK_KM_ADP`,
  `PK_KM_ADP`: no ATP, no phosphorylation); GAPDH is Michaelis-Menten in NAD+
  (`GAPDH_KM_NAD_FRACTION`) instead of scaling with the NAD+/NADH ratio. Defaults: `hk_ki_g6p`
  10 → 0.02 mM (hexokinase I Ki is tens of µM; hexose phosphates piled up without bound),
  `aldo_vmax_f`/`_r` 0.05/0.02 → 0.5/0.2 (aldolase was rate-limiting), `pfk_atp_half_inhibition`
  15 → 6.
- **tca** — PDH product inhibition by acetyl-CoA (`PDH_KI_ACETYL_COA`); `pdh_vmax` 0.1 → 0.3.

### Changed — signaling, physiology, neuroendocrine

- **calcium** — plasma-membrane Ca2+ entry: constitutive leak + store-operated entry, Hill 4 on ER
  depletion (`plasma_membrane_influx`, `PM_CA_LEAK`, `SOCE_MAX`, `SOCE_K_ER`; Luik et al. 2008); ER/
  cytosol volume ratio 0.185 (`ER_CYTOSOL_VOLUME_RATIO`) so exchange conserves amount
  (`CalciumState::total_amount`); `ER_CA_REFERENCE` is public. The default state is now a true steady
  state (it lost ~40 % of its calcium per hour); sustained IP3 gives a ≈ 1 µM SOCE plateau and the store
  refills. Default `er_leak_rate` 0.01 → 1/150 (the leak exceeded SERCA's maximum at rest).
- **mapk** — ultrasensitivity via the quasi-steady state of distributive dual phosphorylation for
  MEK and ERK (Huang & Ferrell 1996): effective Hill coefficient 1.85 open-loop, 1.16 with the
  default ERK feedback (which flattens it, as in Sturm et al. 2010). Large-dt sub-stepping
  (`SUBSTEP_MAX_DT` 0.5 s, `MAX_SUBSTEPS`) removes a period-2 alternation at dt = 100. Steady ERK at
  full growth factor 0.611 → 0.449.
- **energy** — PCr recovers first-order with a 30 s half-time (`PCR_RECOVERY_HALF_TIME`; Harris
  1976) instead of ~18 min; depletion is calibrated to sprint data (`PCR_DEPLETION_RATE` 0.02 → 0.25 /min
  per MET above threshold) and keys off `anaerobic_threshold` (`PCR_DEMAND_THRESHOLD` kept, no longer
  read). Glycogen lasts ≈ 106 min at 10 MET (was ≈ 18; Bergström 1967): `GLYCOGEN_DEPLETION_RATE`
  0.005 → 0.0006, new `GLYCOGEN_ANAEROBIC_RATE`, `GLYCOGEN_RECOVERY_RATE` 0.002 → 0.001 (6 %/h). For
  sharira: the fatigue multiplier at 10 MET after 30 min is 1.93 (was pinned at 3.0 once energy hit 0
  at 18 min); sharira's tests still pass.
- **metabolism** — Atkinson energy charge with AMP: `adp` is the low-energy pool split by the
  adenylate kinase equilibrium (`ADENYLATE_KINASE_KEQ` = 0.44; Lawson & Veech 1979), new `amp()` and
  `free_adp()`; finite for every input, 0 at ATP = 0.
- **hormonal** — pituitary arm of glucocorticoid feedback on ACTH (`ACTH_FEEDBACK_KI`; Keller-Wood &
  Dallman 1984); resting cortisol −15 %, CRH-pulse response half-width 75 → 69 s. Time constants stay
  compressed (documented).

### Changed — sequence analysis

- **protein** — selectable pKa sets: `PkaSet` (`Lehninger` default, `Bjellqvist` = ExPASy Compute pI,
  `Emboss`, `Ipc`), `isoelectric_point_with`, `net_charge_with`. `isoelectric_point`/`net_charge` are
  bit-identical to 1.1.0. Bjellqvist matches ExPASy for ubiquitin (6.56), lysozyme (9.32), myoglobin,
  cytochrome c, calmodulin and RNase A to ≤ 0.006.
- **protein** — Chou-Fasman now follows the 1978 method (nucleation, extension until ⟨P⟩ < 1.00,
  Pro rules, acceptance thresholds, overlap by segment averages, turns by bend-frequency product),
  in exact integer arithmetic (parameters ×100, bend frequencies ×1000 from Prevelige & Fasman 1989).
  Predictions change (e.g. ubiquitin's strands and helix are now recovered).
- **enzyme** — `KNOWN_ENZYMES`: catalase Km 25 mM → 1.1 M (the pair consistent with kcat/Km 4 × 10⁷,
  below the diffusion limit); pyruvate kinase is the muscle M1 isoform (Hill n 4.0 → 1.0, Km 0.2 →
  0.05 mM). PFK-1's *E. coli* Hill coefficient is documented, not changed.
- **mcp** — `rasayan_protein` takes an optional `pka_set` for `isoelectric_point`/`net_charge`.

### Added

- `docs/development/rasayan-port-plan.md` and `docs/adr/` (ADR 0001 accepted: decisions P1–P9).
- Benchmarks `network_tick_1s`, `isoelectric_point_bjellqvist`.
- Tests: 625 → 689 with default features (593 unit, 70 integration, 25 validation, 1 doc; 725 with
  `--all-features`) — network dt-invariance, sub-steps bit-identical to manual steps, carbon balance
  with plasma exchange at dt 0.01–5, NADH pool bookkeeping to 1e-12, anoxia/recovery, exercise,
  calcium steady state and refill, MAPK Hill coefficient, PCr half-time and glycogen endurance,
  ExPASy pI, Chou-Fasman rules, enzyme-database diffusion limit.

### Performance

Criterion medians from interleaved A/B runs against a 1.1.0 worktree (pinned to one core, 2
repetitions; other workloads shared the machine), plus the `bench-history.csv` row
`2026-11-17T00:23:19Z`.

- `network_tick` (one 0.01 s tick from the default state) 259 → 930 ns (×3.6): the producer probe on a
  copy of the network plus two implicit NADH solves (≈ 10 Illinois evaluations each), LDH, transport and
  the feedbacks. This buys the dt-invariance above; the 1.1.0 network was cheaper because it was wrong.
  New `network_tick_1s` (50 sub-steps): 50.9 µs.
- `bioenergy_tick` 8.5 → 25.9 ns: PCr now relaxes exactly (`integrate::activate`); the benchmark's 1-min
  step takes the `exp_m1` branch (sharira's 0.1 s steps take the series branch).
- `calcium_tick` 17.6 → 23.9 ns (PM influx/efflux solved exactly), `mapk_tick` 38.8 → 45.0 ns (QSS
  targets), `signaling_tick` 124 → 146 ns, `hormonal_tick` 30.0 → 32.5 ns.
- `chou_fasman` 401 → 321 ns (−20 %, integer arithmetic). `isoelectric_point_bjellqvist` (new) 1.70 µs,
  the same cost as the Lehninger set.
- All other benchmarks are unchanged within run-to-run noise (±5 %).

## [1.1.0] - 2026-11-16

P(-1) scaffold hardening pass plus a toolchain and dependency update. The public
API is unchanged apart from additions (verified by diffing every public item
against 1.0.0); behaviour changes below are bug fixes.

### Breaking (feature `mcp` only)

- **mcp** — `bote` moves 0.50 → 0.92, so `register_tools(&mut bote::Dispatcher)` now takes a
  bote 0.92 `Dispatcher`. Migration: depend on `bote = "0.92"` alongside `rasayan` with
  `features = ["mcp"]`. No downstream crate in the ecosystem enables `mcp` today.

### Changed

- **toolchain** — MSRV 1.89 → 1.100 (`rust-version`, CI, CONTRIBUTING, CLAUDE.md). The CI MSRV
  job now sets `RUSTUP_TOOLCHAIN`; before, `rust-toolchain.toml` (`stable`) outranked the
  action and the "MSRV" job silently tested stable.
- **deps** — pinned to current releases: serde 1.0.229, thiserror 2.0.21, tracing 0.1.44,
  tracing-subscriber 0.3.23, serde_json 1.0.154, tokio 1.54, hoosh 1.3, bote 0.92;
  criterion 0.5 → 0.8.2 (benches use `std::hint::black_box`). Dropped the redundant
  `homepage` key (cargo 1.100 manifest lint) and two unused cargo-deny license allowances.
- **lib** — `#![forbid(unsafe_code)]`.
- **ci** — the release workflow attached `BENCHMARKS.md`, but the bench script writes
  `benchmarks.md`, so releases shipped without the benchmark table.
- **error** — `RasayanError::NonFinite { name, value }`; `InvalidParameter` message no longer
  says "kinetic" for non-kinetic parameters.
- **all `validate()`** — reject NaN/±inf (previously `x < 0.0` let them through) and reject zero
  for every constant used as a divisor (Km, Ki, K½, capacities, thresholds); multipliers
  documented as ≥ 1 are enforced. New: `NetworkConfig::validate`, `SignalingConfig::validate`,
  `CarbonSkeletonOutput::validate`; `MetabolicNetwork::validate` now covers `nad_ratio`,
  `oxygen`, `malonyl_coa`; β-oxidation rejects odd or < 4 chain lengths.
- **all `tick()`s and state mutators** — a non-finite or non-positive `dt` is a no-op returning
  a zero flux (every `*Flux` now derives `Default`), and inputs are sanitized (NaN → 0,
  concentrations ≥ 0, fractions in [0, 1]). Before, a single NaN frame time zeroed most state
  through `f64::max` or left ETC/MAPK state NaN forever through `clamp`; a NaN growth factor
  drove MAPK/PI3K at maximum; a NaN acetyl-CoA drove ACh synthesis at full rate.
- **mapk, pi3k, jak_stat, hormonal, neurotransmitter, signal, metabolism** — first-order and
  activation updates use closed-form exponential solutions instead of explicit Euler (a
  series accurate to ~1e-9 for small `k·dt`, `exp_m1` beyond): stable, non-overshooting and
  in range for any `dt` (e.g. MAPK at dt = 100 no longer flips 0 ↔ 1), within 1% of the old
  Euler step at dt = 0.001. `calcium` sub-steps internally (≤ 0.01 s per step, at most 1000 per tick).
- **glycolysis, tca, etc, beta_oxidation, amino_catabolism, calcium, receptor,
  nuclear_receptor, neurotransmitter** — each consuming flux is capped at the pool it drains,
  so a large `dt` can no longer create mass through a post-hoc clamp; fluxes report the
  amount actually moved. Carbon (glycolysis, TCA, network), electrons (ETC), nitrogen
  (amino catabolism), STAT, receptor and adenine nucleotide totals are now conserved for any
  `dt` (tested at dt 0.01–5, some to dt 100).
- **constants** — `R_GAS` and `FARADAY` use the exact SI 2019 values (8.314462618…,
  96485.33212…); new `BODY_TEMP_K = 310.15`.
- **protein** — `lookup` is O(1) (compile-time 26-entry table); `isoelectric_point`/`net_charge`
  count ionizable groups once (pI bit-identical on 14 reference sequences).

### Fixed

- **ai** — `BiochemClient::new` panicked whenever no rustls crypto provider was installed:
  hoosh 1.3 builds reqwest with `rustls-no-provider` and only installs one in its own tests.
  `ai` now installs ring's provider once (keeping any provider the application installed).
- **mcp** — `rasayan_signal` passed EC50 and Emax to `dose_response` swapped; `rasayan_membrane`
  reported millivolts as `potential_v` and multiplied by 1000 again for `potential_mv`;
  `rasayan_metabolism` `regenerate_atp` passed the glucose `amount` as the time step and ignored
  `oxygen` (now `dt` and `oxygen`, `amount` still accepted); integer arguments (`z`,
  `gap_penalty`) were truncated with `as i32`; an unknown `matrix` silently fell back to
  BLOSUM62; `q10` read its reference temperature from `km` (now `temp_ref`, `km` still
  honoured); non-finite results serialized as `null` (now errors); `sequence_length` counted
  bytes. New input limits for untrusted callers: `MAX_SEQUENCE_LEN` (100,000) and
  `MAX_ALIGNMENT_CELLS` (25M). Tools carry read-only MCP annotations; `register_tools` counts
  and logs registration failures instead of ignoring them.
- **alignment** — Needleman-Wunsch allocated a full (m+1)×(n+1) table to return only a score
  (two 50k-residue sequences ≈ 10 GB, an uncatchable abort) and `i * gap_penalty` overflowed
  i32 (panic in debug, wrong score in release). Now two rolling rows (O(min(m, n)) memory),
  residues pre-indexed, saturating arithmetic; `score_alignment` saturates too.
- **enzyme** — `hill_equation` returned NaN for negative or huge substrate and 0 instead of
  Vmax/2 for tiny S = K (now `vmax / (1 + (K/S)^n)`, shared with `signal::dose_response` and
  `receptor_occupancy`); MM / bi-substrate / inhibition functions clamp negative inputs (no more
  negative rates or MM-pole blow-ups); `[I] = 0` means no inhibition for any Ki and
  `Ki = f64::INFINITY` is documented as "no inhibitor"; `q10_rate` with Q10 ≤ 0 returns 0;
  `lineweaver_burk_fit` rejected nothing (now `None` for Km/Vmax ≤ 0 or non-finite, like
  Eadie-Hofstee); `linear_regression` used an absolute ε on the naive denominator and returned
  `None` for clean slow-enzyme data (Vmax 1e-12 M/s) — now centred sums with a relative
  tolerance.
- **metabolism** — hypoxic ATP regeneration charged 30 ATP/glucose and produced 0.1 lactate/ATP
  at any O2; now 2 + 28·O2 ATP/glucose and 2 lactate per anaerobically processed glucose.
  `aerobic_atp_yield` jumped 2 → 15 at O2 = 0.5 (now continuous). Lactate never cleared, so
  `is_anaerobic` latched true forever (now first-order clearance, `LACTATE_CLEARANCE_RATE`).
  `consume_atp(-x)` created ATP and drove ADP negative.
- **energy** — `met_from_power` used ~20 mL O2/min/W; now the ACSM leg-ergometry equation
  (100 W at 70 kg: 9.2 → 6.5 MET; 400 W: 33.6 → 20.0). `fatigue_rate_from_energy` could
  return < 1 despite its documented ≥ 1. Docs: `ATP_HYDROLYSIS_DG` is ΔG°′ (not cellular);
  `atp_demand_from_power` returns mmol/s.
- **membrane** — `nernst`/`goldman` return 0 for non-positive or non-finite temperature;
  `fick_flux` documents units and sign; default permeabilities are documented as squid-axon
  ratios (Hodgkin & Katz 1949).
- **signal** — `activate_gq` added Ca2+ from the IP3 *total* on every call (even at zero
  intensity); now from the increment. Second-messenger decay is exponential as documented.
- **etc** — H2O produced was 1 per O2; O2 + 4e⁻ → 2 H2O. Config `h_per_nadh`/`h_per_fadh2` were
  ignored (pumping hard-coded 4/4/2); they now set the per-complex split (defaults unchanged).
- **pathway** — clamping ATP and ADP separately created/destroyed adenine nucleotide (now
  conserved exactly); amino-acid pyruvate not consumed in its tick was lost; FADH2 shifted the
  NAD+/NADH ratio; `run_to_steady_state(max_steps = 0)` still ticked once.
- **beta_oxidation** — odd chains silently lost a carbon (now reported as carbon-equivalents).
- **neurotransmitter** — precursors were consumed and never replenished (glutamine exhausted in
  ~53 s at full stimulus, so "resting" levels drifted to 0): Trp/Tyr now relax toward plasma
  levels (`PLASMA_TRYPTOPHAN`, `PLASMA_TYROSINE`, `PRECURSOR_TRANSPORT_RATE`), cleared
  glutamate and GABA return to glutamine, AChE returns choline (pools conserved to 1e-9).
  Synthesis can no longer consume more precursor than exists in a step. Bridge functions were
  discontinuous near zero clearance (1e-12 → 10¹²×, 0 → 100×) and had a pole for small
  negative inputs (`dopamine_level(-1.9, 1, 0.05)` = −30.4): now `s / max(rate,
  MIN_CLEARANCE_RATE)` with sanitized inputs. Outputs for mastishk's call shapes are unchanged.
- **hormonal** — `cortisol_from_hpa` divided by zero at feedback = −2 and flipped sign below;
  `melatonin_from_serotonin` returned inf/NaN for negative light. Docs now state what the
  bridges return and that rate constants are compressed simulation time.
  `test_cortisol_negative_feedback` could not fail; rewritten.
- **receptor** — constant synthesis grew the receptor pool without bound (total ≈ 37 after 1 h
  at zero ligand); synthesis is now capacity-limited and binding capped at the surface pool.
- **nuclear_receptor** — binding ignored the nuclear pool and export went nowhere (total 1.625,
  nuclear pinned at the clamp); total receptor is now conserved (new `free_receptor()`).
- **jak_stat** — dimerisation did not consume STAT-P (dimer fraction reached 3.9); 2 STAT-P per
  dimer now, conserved exactly.
- **signaling** — Akt→Raf inhibition was a post-step subtraction independent of Raf; it now adds
  to Raf's deactivation rate. Doc no longer claims ERK→STAT cross-talk.
- **mapk** — docs claimed "ultrasensitive dual phosphorylation" (each tier is one MM step);
  ERK feedback Ki is now `ERK_FEEDBACK_KI`.
- **protein** — Gly mass was the monoisotopic 75.03 (average 75.07); all 20 masses now use
  ExPASy/IUPAC average values (ubiquitin 8564.78 Da vs ExPASy 8564.84). `molecular_weight("")`
  returns `None` like the other sequence functions.
- **ptm** — N-glycosylation ignored PS00001's {P} at +3; myristoylation only checked index 0
  (missed every Met-initiated protein, e.g. c-Src) and only part of PS00008; results were not
  sorted by position as documented. Removed the unimplemented signal-peptide claim.
- **domain** — C2H2 zinc finger matched H-x(2,3)-H instead of PS00028's H-x(3,5)-H, skipped the
  hydrophobic position and missed C-terminal fingers; Walker A required G instead of [AG];
  EF-hand used a 7-residue approximation instead of PS00018's 12-residue loop (missed all four
  calmodulin EF-hands, false hit in its linker). KDEL check no longer allocates.

### Added

- `mcp::MAX_SEQUENCE_LEN`, `mcp::MAX_ALIGNMENT_CELLS`, `constants::BODY_TEMP_K`,
  `metabolism::LACTATE_CLEARANCE_RATE`, `mapk::ERK_FEEDBACK_KI`, `calcium::SUBSTEP_MAX_DT`,
  `calcium::MAX_SUBSTEPS`, `neurotransmitter::{PLASMA_TRYPTOPHAN, PLASMA_TYROSINE,
  PRECURSOR_TRANSPORT_RATE, MIN_CLEARANCE_RATE}`, `GlycolysisState::total_carbon`,
  `CarbonSkeletonOutput::total`, `NuclearReceptorState::free_receptor`.
- Internal `guard` (validation, sanitization, pool-capped transfers) and `integrate` (exact
  one-step solutions) modules replace per-module copies.
- Tests: 422 → 625 with default features (535 unit, 70 integration, 19 validation, 1 doc;
  660 with `--all-features`) — NaN/negative/zero-dt
  and NaN-input cases for every tick, conservation laws at large `dt`, stoichiometry
  (glycolysis carbon, TCA 3:1:1:2, β-oxidation 8/7/7, ETC P/O), PROSITE motif cases
  (calmodulin, c-Src, Zif268), Needleman-Wunsch against a full-table reference, MCP limits.
- Benchmark `needleman_wunsch_300`.

### Performance

Criterion medians, `bench-history.csv` baseline `2026-11-16T20:59:55Z` (1.0.0 code) →
`2026-11-16T22:18:38Z` (this change, pinned to one core). Ticks are re-checked with interleaved
A/B runs against a 1.0.0 worktree because other workloads shared the machine.

- Faster: `substitution_score` 7.37 → 2.35 ns (−68%); `molecular_weight` 58.9 → 21.7 ns (−63%);
  `isoelectric_point` 2.70 → 1.90 µs (−30%); `eadie_hofstee_fit` 128 → 90 ns (−30%);
  `competitive_inhibition` 4.54 → 3.13 ns (−31%); `protein_lookup` 4.46 → 3.13 ns (−30%);
  `bioenergy_tick` 13.6 → 8.6 ns (−37%); `receptor_tick` 13.4 → 9.7 ns (−28%);
  `metabolic_tick` 23.8 → 19.9 ns (−17%); `hill_equation` 20.9 → 17.8 ns (−15%).
  `needleman_wunsch_300` (new): 345 → 166 µs in interleaved A/B against 1.0.0 (−52%), with
  O(min(m, n)) instead of O(m·n) memory.
- Slower — the price of unconditional large-`dt` stability, exact pool capping and input
  sanitization on tick paths: `etc_tick` 16.0 → 41.9 ns, `pi3k_tick` 10.5 → 26.2 ns,
  `mapk_tick` 19.6 → 41.0 ns, `jak_stat_tick` 15.0 → 29.2 ns, `signaling_tick` 76 → 135 ns,
  `beta_ox_tick` 11.2 → 18.5 ns, `neurotransmitter_tick` 33 → 49 ns, `nuclear_receptor_tick`
  5.9 → 8.8 ns, `network_tick` 225 → 269 ns (+19%); `nernst`/`goldman`/`fick_flux` +1–3 ns
  from finiteness checks. The closed-form updates were tuned from a first cut (degree-6
  Horner series: `mapk_tick` 52 ns, `pi3k_tick` 36 ns, `signaling_tick` 162 ns) to a
  division-free degree-4 Estrin series (41 / 27 / 130 ns).

## [1.0.0] - 2026-04-01

### Added

- **validation** — 19 validation tests cross-checking models against published experimental data: Michaelis-Menten, Hill (hemoglobin O2 binding), competitive inhibition (malonate), Arrhenius temperature sensitivity, Nernst (K+/Na+ equilibrium potentials), Goldman resting potential, isoelectric point (Lehninger pKa), extinction coefficient (Pace values), BLOSUM62 matrix entries, enzyme database (carbonic anhydrase, catalase, hexokinase)
- **serde** — 28 new serde roundtrip tests covering all remaining Serialize+Deserialize public types (Config, Flux, Input structs across all modules) + serialization tests for Serialize-only types (AlignmentScore, ExtinctionCoefficient, AminoAcid, KnownEnzyme)
- **benchmarks** — 16 new criterion benchmarks: competitive_inhibition, substrate_inhibition, sequential_bisubstrate, eadie_hofstee_fit, receptor_occupancy, fick_flux, net_charge, composition, score_alignment, calcium_tick, jak_stat_tick, pi3k_tick, receptor_tick, nuclear_receptor_tick, neurotransmitter_tick, hormonal_tick (total: 45 benchmarks)

- **energy** — 4 bridge functions for sharira integration: `atp_demand_from_power` (mechanical watts → ATP mM/s), `fatigue_rate_from_energy` (energy depletion → fatigue multiplier), `recovery_rate_modifier` (aerobic/anaerobic → recovery scaling), `met_from_power` (watts + body mass → MET value)

### Fixed

- **error handling** — Verified zero unwrap/panic/expect in non-test library code across all 25 modules

### Performance

- Test coverage: 90.43% (1588/1756 lines) measured via cargo-tarpaulin
- 422 total tests (332 unit + 70 integration + 19 validation + 1 doctest)
- 45 criterion benchmarks with 3-point trend history

## [0.6.0] - 2026-04-01

### Added

- **mcp** — MCP tool definitions via bote: 8 tools (`rasayan_kinetics`, `rasayan_metabolism`, `rasayan_signal`, `rasayan_protein`, `rasayan_membrane`, `rasayan_alignment`, `rasayan_ptm`, `rasayan_domain`) with JSON Schema parameter validation, `register_tools()` and `create_dispatcher()` convenience functions. Feature-gated on `mcp`
- **ai** — Hoosh client wrapper (`BiochemClient`): biochemistry-focused system prompt, single query and multi-turn chat, specialized helpers (`enzyme_query`, `pathway_query`, `protein_query`), health check and model listing. Feature-gated on `ai`

### Changed

- Added `mcp` and `ai` feature flags; `full` feature now includes both
- Added `bote`, `hoosh`, `serde_json`, `tokio` as optional dependencies

## [0.5.0] - 2026-04-01

### Added

- **protein** — Isoelectric point (pI) calculation via bisection over Henderson-Hasselbalch equation (Lehninger pKa values), net charge at arbitrary pH
- **protein** — Extinction coefficient estimation at 280nm (Pace et al., 1995): Trp/Tyr/Cystine contributions, oxidized and reduced estimates
- **protein** — Chou-Fasman secondary structure prediction (1978): per-residue helix/sheet/turn/coil assignment with nucleation, extension, and overlap resolution
- **alignment** — BLOSUM62 and PAM250 substitution matrices (20×20 symmetric), single-residue lookup, pairwise alignment scoring with identity calculation
- **alignment** — Needleman-Wunsch global alignment with linear gap penalty (dynamic programming)
- **ptm** — Post-translational modification site scanning: N-glycosylation (N-X-S/T, X≠P), phospho-Ser/Thr/Tyr, PKA sites (RK-RK-X-ST), CK2 sites (ST-XX-DE), disulfide bond potential, N-myristoylation (G-XXXX-ST)
- **domain** — Protein domain motif detection: C2H2 zinc finger, leucine zipper (4-heptad), EF-hand calcium-binding, Walker A/P-loop ATP-binding, RGD cell-adhesion, DEAD-box helicase, nuclear localization signal (NLS), KDEL ER retention signal

### Performance

- `isoelectric_point` (20 residues): 1.85 µs
- `extinction_coefficient` (20 residues): 32 ns
- `chou_fasman` (19 residues): 433 ns
- `substitution_score`: 2.2 ns
- `needleman_wunsch` (10×10): 651 ns
- `ptm_scan` (20 residues): 200 ns
- `domain_scan` (20 residues): 175 ns

## [0.4.0] - 2026-03-31

### Added

- **mapk** — MAPK cascade: Ras→Raf→MEK→ERK with dual phosphorylation ultrasensitivity, ERK→Raf negative feedback, growth factor input
- **pi3k** — PI3K/Akt/mTOR pathway: receptor→PI3K→PIP3→Akt→mTOR growth/survival signaling, PTEN tumor suppressor negative regulation
- **jak_stat** — JAK-STAT pathway: cytokine→JAK→STAT phosphorylation→dimerization→nuclear translocation, SOCS delayed negative feedback
- **calcium** — Calcium oscillation dynamics: IP3R-mediated ER release, CICR positive feedback, SERCA reuptake, IP3R Ca2+-dependent inactivation
- **receptor** — Receptor desensitization: GRK phosphorylation→β-arrestin→internalization→recycling/degradation lifecycle
- **nuclear_receptor** — Nuclear receptor signaling: hormone binding→nuclear translocation→delayed gene expression, steroid/thyroid receptor model
- **signaling** — Signaling network: unified simulation of MAPK/PI3K/JAK-STAT/Ca2+ with crosstalk (Ras→PI3K, Akt→Raf inhibition, Ca2+→Ras via RasGRP)

## [0.3.0] - 2026-03-31

### Added

- **glycolysis** — Full 10-step glycolytic pathway with individual enzyme kinetics, regulatory checkpoints (hexokinase G6P inhibition, PFK ATP/ADP sensing, pyruvate kinase F1,6BP feedforward), configurable parameters, per-tick ATP/NADH flux accounting
- **tca** — TCA (Krebs) cycle: pyruvate dehydrogenase + 8 cycle steps, regulatory checkpoints (citrate synthase, isocitrate DH allosteric/ADP activation, α-KG DH product inhibition), NADH/FADH2/GTP/CO2 flux output
- **etc** — Electron transport chain: complexes I-IV with proton motive force coupling, ATP synthase with ADP-driven kinetics, respiratory control (pmf backpressure), ubiquinone and cytochrome c carrier pools, proton leak (uncoupling)
- **beta_oxidation** — Fatty acid beta-oxidation: acyl-CoA activation (2 ATP cost), CPT-I malonyl-CoA regulation, configurable chain length (default C16 palmitate), acetyl-CoA/NADH/FADH2 output
- **amino_catabolism** — Amino acid catabolism: transamination (ping-pong mechanism), glutamate dehydrogenase oxidative deamination, carbon skeleton routing to 6 TCA entry points, NH4+ clearance model
- **pathway** — Metabolic network: unified simulation connecting glycolysis → TCA → ETC with beta-oxidation and amino catabolism feeding in, shared cofactor pools (ATP/ADP, NAD+/NADH, O2), steady-state flux analysis, respiratory quotient
- **neurotransmitter** — Neurotransmitter synthesis: serotonin (TPH/MAO), dopamine (TH/MAO/COMT/DAT), norepinephrine (DBH), GABA (GAD/GABA-T), glutamate (glutaminase), acetylcholine (ChAT/AChE), endorphins (POMC). Bridge functions: `serotonin_synthesis_rate`, `dopamine_level`, `norepinephrine_level`, `gaba_glutamate_ratio`, `acetylcholine_level`, `endorphin_level`
- **hormonal** — Hormonal pathways: HPA axis cortisol model (CRH → ACTH → cortisol with negative feedback), melatonin synthesis (light-gated suppression), oxytocin (stimulus-dependent), BDNF (activity-dependent). Bridge functions: `cortisol_from_hpa`, `melatonin_from_serotonin`
- **constants** — Added `RESTING_NAD_RATIO` shared constant

### Changed

- **signal** — Exported tuning constants (ACTIVATION_GAIN, decay rates, floor values) as `pub const`
- **energy** — Exported tuning constants (PCR/glycogen rates) as `pub const`
- All pathway `tick()` methods now have `#[must_use]` with descriptive messages
- All `Flux` structs have `#[must_use]` to prevent silent discard of cofactor accounting

### Performance

- `glycolysis_tick`: 80 ns (10 enzymatic steps)
- `tca_tick`: 55 ns (PDH + 8 cycle steps)
- `etc_tick`: 20 ns (5 complexes + pmf)
- `beta_ox_tick`: 9 ns
- `amino_catab_tick`: 10 ns
- `network_tick`: 177 ns (full respiration pipeline)

## [0.2.0] - 2026-03-31

### Added

- **enzyme** — Mixed (noncompetitive) inhibition with separate Ki and Ki' constants
- **enzyme** — Substrate inhibition model (bell-shaped rate curve at excess substrate)
- **enzyme** — Reversible Michaelis-Menten rate equation with product inhibition
- **enzyme** — Haldane relationship connecting equilibrium constant to kinetic parameters
- **enzyme** — Ping-pong (double-displacement) bi-substrate kinetics
- **enzyme** — Sequential (ordered/random) bi-substrate kinetics with ternary complex
- **enzyme** — Arrhenius equation (absolute and two-temperature relative form)
- **enzyme** — Lineweaver-Burk linearization with least-squares Km/Vmax extraction
- **enzyme** — Eadie-Hofstee linearization with least-squares Km/Vmax extraction
- **enzyme** — `KineticFit` result type with Km, Vmax, and R-squared
- **enzyme** — `KnownEnzyme` database: 12 well-characterized enzymes with published Km, kcat, Hill n values (carbonic anhydrase, catalase, hexokinase, TPI, PFK, etc.)
- **enzyme** — `lookup_enzyme()` for case-insensitive enzyme lookup by name

### Changed

- **membrane** — Refactored `goldman()` from 10 parameters to 3 (`temp`, `&IonicState`, `&MembranePermeability`); added `MembranePermeability` struct with default neuron permeability ratios
- **protein** — Removed `Deserialize` from `AminoAcid` (impossible with `&'static str` fields); changed `AMINO_ACIDS` from `static` to `const`
- **enzyme** — Added `#[inline]` to `EnzymeParams::rate()` and `catalytic_efficiency()`
- **energy** — Added `#[inline]` to `is_anaerobic()`, `o2_consumption()`, `energy_available()`
- **membrane** — Added `#[inline]` to `nernst()` and `goldman()`

### Fixed

- **enzyme, signal, membrane** — Escaped `[S]`, `[I]`, `[L]`, `[out]`/`[in]` in doc comments that broke `cargo doc -D warnings`
- **enzyme, metabolism, energy** — Added `validate()` methods to wire up the previously dead `RasayanError` type
- **signal, metabolism, energy** — Added `tracing::trace!()` instrumentation to state-mutating methods
- Cleaned `deny.toml` — removed 7 unused license allowances

### Performance

- `mixed_inhibition`: 3.30 ns
- `ping_pong`: 2.05 ns
- `arrhenius`: 5.43 ns
- `lineweaver_burk_fit` (7 points): 84.4 ns
- `enzyme_lookup`: 3.88 ns

## [0.1.0] - 2026-03-31

### Added

- **enzyme** — Michaelis-Menten kinetics, competitive/uncompetitive inhibition, Hill equation (allosteric cooperativity), Q10 temperature dependence, EnzymeParams with catalytic efficiency
- **metabolism** — MetabolicState tracking ATP/ADP balance, energy charge, aerobic/anaerobic yield, metabolic rate, glucose consumption and ATP regeneration
- **signal** — Signal transduction: dose-response (Hill function), receptor occupancy, SecondMessenger state (cAMP, Ca2+, IP3), Gs/Gq pathway activation, messenger decay
- **protein** — 20 standard amino acids with Kyte-Doolittle hydrophobicity, molecular weight, side-chain pKa. Sequence molecular weight calculation, composition analysis
- **membrane** — Nernst potential, Goldman-Hodgkin-Katz voltage equation, Fick's first law diffusion, IonicState with typical mammalian neuron concentrations
- **energy** — BioenergyState: phosphocreatine/glycogen reserves, MET-based exertion, O2 consumption, anaerobic threshold, energy depletion/recovery dynamics
- **error** — `RasayanError` with variants for negative concentration, invalid parameter, unknown amino acid, unknown pathway
- **logging** — Optional structured logging via `RASAYAN_LOG` env var (feature-gated)
- Initial criterion benchmarks for enzyme kinetics, membrane potential, and signal transduction
