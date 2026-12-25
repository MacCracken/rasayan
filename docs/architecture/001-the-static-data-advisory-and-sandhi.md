# 001 — The compiler's static-data advisory, and why the ai client is two files

The Cyrius compiler prints `warning: large static data (N bytes) — consider alloc() for buffers >4KB` once a
program's static data passes 128 KiB (`_warn_large_static` in the compiler's `src/frontend/parse/fn/def.cyr`: the
test is `totvar > 131072`). Three things make that line easy to cross without noticing:

- **Module-level data counts; a function-local array does not.** Since cyrius 6.3.15 an array local is on the
  calling thread's stack (`CYRIUS_STACK_ARRAYS=0` restores the old shared `.bss` arrays), up to the per-fn frame
  budget of about 120 KB; past it the compiler makes it static and says so (`array local over the per-fn frame
  budget gets STATIC storage: one buffer shared by all calls and all threads`). Measured at 6.7.24: two
  functions with a 70,000-byte local each build with 3,408 B of `.bss` and no advisory, and a local's address differs
  at two recursion depths; at 130,000 bytes both are static, and the advisory comes. (This note said until 2.0.1 that a
  function-local array was static; that was the compiler before 6.3.15.)
- **sandhi's request path brings sigil's TLS stack and its module-level data**, so any program that makes an HTTP
  request through sandhi carries it: probe 10's ai consumer has 40,784 B of `.bss` on ELF at 6.7.24, against 3,448 for
  a core consumer and 21,416 for an mcp one. At 6.7.18 the three
  were 170,864, 61,040 and 80,656.
- **A test build adds the test stdlib** (assert, bench, overflow and freelist), so a `.tcyr` sits higher than the same
  code built by `cyrius build`.

`scripts/gates.sh` fails a run on any warning line that is not a library's, and this one names no file. So:

- `src/ai.cyr` (the client record, the request bodies, the reading of the answers) calls nothing of sandhi, and the
  parity harness includes it without sandhi; `src/ai_http.cyr` holds the requests.
- `tests/ai.tcyr` and `scripts/probes/p7_hoosh.cyr`, which include sandhi, keep their own buffers on the heap
  (`alloc`), which keeps them under the line.

A large new static buffer in a file those builds include can push them over; put it on the heap.

sandhi is in neither `[deps] stdlib` nor `[test] stdlib`, because every module listed there is compiled into every
program or every test, and only `tests/ai.tcyr` and probe 7 call it. They include `lib/sandhi.cyr` from the pinned
toolchain, so the build prints a hint that the file is not vendored and has no lock row. That hint is expected; the pin
is what fixes the file.
