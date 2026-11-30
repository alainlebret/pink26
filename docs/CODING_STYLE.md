# pink26 coding style

pink26 is a teaching library. Students read its code next to the papers of
Gilles Bertrand and Michel Couprie. The code must therefore be, in this order:
**correct and robust**, **readable and pedagogical**, **efficient**.

Pink was written in a very condensed C style. pink26 deliberately is not: when
brevity and clarity conflict, clarity wins. Efficiency comes from good
algorithms and data layout, not from clever expressions.

These rules apply to code owned by pink26. Code copied from Pink
(`src/legacy/include/`, `tests/oracle/pink_ref/`, and the Pink modules admitted
into `src/legacy/`) keeps its original form for traceability; it is improved
only when it is rewritten into `src/core/` or `src/ops/`. Two exceptions apply
to every copied file:

- Encoding: all files are UTF-8. Pink's ISO-8859-1 files were converted, and
  the letters that Pink itself had already lost to U+FFFD were restored by hand
  (see the header of `tests/oracle/vendor.sh`).
- Language: in the admitted modules of `src/legacy/`, the string literals
  (error, abort, and debug messages) are translated into US English, so that
  users get English messages. Comments are not translated. Each translated file
  says so in a `/* pink26: ... */` line under its "Repris de Pink" header;
  `tests/oracle/pink_ref/` keeps Pink's original messages.

## 1. Layout

| Path | Content |
|---|---|
| `include/pink26/` | Public API headers only, installed with the library. Included as `#include <pink26/image.h>`. |
| `src/include/` | Private headers shared inside the library (not installed). Included as `#include "cnum.h"`. |
| `src/core/`, `src/ops/`, `src/legacy/` | `.c` files only. |
| `src/legacy/include/` | Headers copied from Pink, unchanged. |
| `tests/c/`, `tests/oracle/`, `tests/fuzz/`, `tests/python/` | Tests. |

No `.h` file lives next to a `.c` file. File names carry no `p26_` prefix (the
directory already namespaces them); C symbols do (`p26_image_alloc`,
`P26_E_FORMAT`).

## 2. Language and naming

- C11, no compiler extensions without a portable fallback. Fixed-width types
  from `<stdint.h>`; `p26_index` (int64) for pixel indices and sizes in pixels,
  `size_t` for byte counts.
- Identifiers and comments in English.
- Names say what things are: `row_size`, `neighbor_index`, `is_simple`. Single
  letters only for loop counters and for coordinates that match the papers
  (`x`, `y`, `z`, `p`, `q`, `k`).
- Public symbols: `p26_` prefix (functions, types), `P26_` (constants, enum
  values). File-local functions are `static` and unprefixed.
- No abbreviations that a student would have to guess (`nb` → `neighborhood`,
  `rs` is acceptable only next to a comment or where it mirrors Pink's
  `rowsize`).

## 3. Functions

- One responsibility per function. Aim for under 40 lines; a longer function
  needs a reason (e.g. a single algorithm step that reads better unsplit).
- Validate arguments first, then do the work.
- Return a `p26_status`; outputs go through pointer parameters. On error,
  outputs are left in a documented empty state (`*out = NULL`, `*len = 0`).
- Every error path calls `p26_fail(status, "message", ...)` with a message that
  tells the user what was wrong and with which value.
- Resource cleanup: one exit path per function when it owns resources
  (`goto cleanup;` is the accepted C idiom for this, and only for this).
- `const` on every pointer parameter that is not written.
- No `exit()`, `abort()`, or `assert()` on user input. Admitted legacy code
  replaces its `exit()` calls with `P26_LEGACY_ABORT`, which returns
  `P26_E_INTERNAL` to the nearest `p26_legacy_call()`; pink26 code calls
  legacy code only through `p26_legacy_call()` (`src/include/legacy_guard.h`). `assert()` is allowed
  only for internal invariants that no input can break. Leaks on such an
  internal abort are accepted; `tests/lsan.supp` lists the ones LSan reports.
- No mutable global or static state.

## 4. Macros

- Prefer `static inline` functions and `enum`/`static const` constants to
  macros. Macros are allowed for include guards, portability switches, and the
  test framework.
- No magic numbers: name them (`P26_MAX_HEADER_LINE`, `P26_NEIGHBORS_3D_MAX`).

## 5. Comments and documentation

- Every public function has a Doxygen comment in its header: what it does,
  each parameter, the return value, every status it can return, and its
  complexity when not obvious. Every public header has a `/** @file */`
  comment on its role (after the license), and every public macro a `/** */`
  comment: `make docs` (Doxygen) fails on any undocumented public symbol.
- Comments explain **why** and the **mathematics**, not what the next line
  does. Topology code cites its source precisely, e.g.
  `/* Bertrand 1994, Def. 3: p is simple iff T(p) = T'(p) = 1. */`.
  Full references are in `docs/papers/REFERENCES.md`.
- A file starts with its license header and a short paragraph on its role.

## 6. Efficiency

- Choose the algorithm of the paper with its stated complexity; document it.
- Precompute neighbor offsets; avoid per-pixel allocation; keep inner loops
  free of function-pointer calls and redundant bound checks (handle borders
  once, e.g. by padding).
- Measure before micro-optimizing; never trade readability for an unmeasured
  gain.

## 7. Formatting

- Enforced by `.clang-format` (`make format`, checked in CI by
  `make format-check`). Do not hand-format against it.

## 8. Tests

- Test-first. A test name states the behavior (`read_rejects_truncated_data`).
- C tests use minunit (`tests/include/minunit.h`, vendored unmodified) with
  `tests/include/p26_test_helpers.h` (`mu_assert_status`, `mu_assert_i64_eq`,
  the comma-locale helper). Every `MU_TEST` is listed in the file's
  `MU_TEST_SUITE`: an unlisted one fails the build (`-Wunused-function`).
- Prefer value-printing assertions (`mu_assert_status`, `mu_assert_i64_eq`,
  `mu_assert_string_eq`) over `mu_assert(cond, ...)`; a failed assertion
  stops its test, so put assertions in the `MU_TEST` function itself.
- Tests assert values and messages, not only statuses, when the message
  matters to users.
- Every bug fix comes with a regression test.
- Every file of the repository, `tests/oracle/pink_ref` included, is valid
  UTF-8 with no BOM, no U+FFFD and no mojibake: `tests/check_encoding.sh`
  (run by `make test`) fails otherwise; binary files are listed in
  `.gitattributes` as `<path> binary`; files already in UTF-8 are never
  transcoded, Latin-1 files go through `iconv`.

## 9. Review checklist

Reviewers check each change against sections 1-8. A violation of sections 1, 3
(error handling, globals, `exit`) or 5 (missing public documentation) is
Important; naming, length and comment-wording issues are Minor unless they make
the code misleading.
