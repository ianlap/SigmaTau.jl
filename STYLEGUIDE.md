# SigmaTau.jl Style Guide

`SigmaTau.jl` follows the [Official Julia Style Guide](https://docs.julialang.org/en/v1/manual/style-guide/) and SciML scientific-code conventions, combined with a compact, zero-bloat layout. Extended explanations, derivations, and examples belong in `docs/`, not inline in source files.

## 1. File Layout

1. **Header:** Start every file with a 1-line `# ...` summary comment describing its purpose.
2. **Imports:** List `using` / `import` statements immediately below (when applicable).
3. **Constants:** Group module/file constants in a compact block at the top with short trailing `# ...` comments stating physical units, meaning, or regime bounds.
4. **No decorative banners:** Do not use `# === SECTION ===` or `# ── Section ──` dividers.

```julia
# Pairwise phase differences -> windowed Hadamard variance tokens.

const MS = (1, 2, 4, 8)   # tau = tau0 * 2^k, k = 0..3
const WIN_S = 12 * 3600.0 # 12 h window [s]
const STRIDE_S = 3600.0   # 1 h stride [s]
```

## 2. Naming Conventions

Follow the Official Julia Style Guide and [Software Sustainability Institute readability guidance](https://www.software.ac.uk/guide/writing-readable-source-code):

- **Types & modules:** `UpperCamelCase` (`PhaseData`, `ClockModel`, `StabilityResult`).
- **Functions & variables:** lowercase `snake_case` (`kalman_filter`, `sample_statistics`, `chunk_size`).
- **Constants:** `ALL_CAPS_WITH_UNDERSCORES` (`DEFAULT_CONFIDENCE`, `_GR_JMAX`).
- **Mutating functions:** End with `!` (`add_component!`, `_refit!`, `_cap_weights!`).
- **Internal symbols:** Prefix non-public helpers and constants with `_`.
- **Mathematical vs. domain variables:**
  - Use short, standard mathematical symbols in equations and numerical kernels (`tau0`, `m`, `N`, `T`, `alpha`, `nu`, `P`, `Q`, `R`, `Phi`, `i`/`j`/`k`).
  - Use clear, pronounceable names for IO, control flow, and infrastructure locals (`header`, `block`, `fill_vec`, `filtered`, `chunk_size`, `hi_half`, `lo_start`). Avoid cryptic 2-letter abbreviations (`fv`, `fl`, `csz`, `hdr`).

## 3. Docstrings & Comments

- **Exported functions:** Open with the call signature and return type on an indented line (`f(args; kw=...) -> T`), followed by a one-line summary, then one short bullet per keyword (`name=default`: effect). Put extended derivations, tutorials, and examples in `docs/`.
- **Exported structs:** Document each field with a `"..."` field docstring on the line above it so `?Type` displays them.
- **Internal helpers:** Keep docstrings to 1–4 lines (formula, input -> output shapes/units, key contracts), and omit docstrings on trivial 1–3 line helpers. Internal struct fields may use short trailing `# ...` comments.
- **Units in docstrings:** Write units in backticks (`` `[s]` ``) or in words (`in s`), never a bare `[unit]` followed by `(` (Julia Markdown parses `[unit] (...)` as a link).
- **Citations:** Cite sources next to the claim they support as `[Author (year), Eq./Table](@cite key)`.
- **Inline comments:** Explain non-obvious math, paper equations/tables, tuple layouts, magic constants, or index arithmetic with a brief trailing `# ...` comment on the same line (e.g., `# Greenhall & Riley (2003) Eq. (10)`). Do not add narrative block comments above self-explanatory code.

## 4. Control Flow & Idiomatic Julia

- **Flat structure:** Prefer early `return` / `continue` and guard clauses (`cond || throw(...)`) over deeply nested `if`/`else` blocks.
- **No unnecessary bloat:** Keep math expressions direct; avoid one-off wrapper types or redundant type checks that duplicate Julia's dispatch.
- **No `;`-packed statements:** Do not cram unrelated statements onto a single line with `;` just to shrink line count. Short tuple assignments (`a, b = ...`) and single-line short-circuit guards are fine.
- **Performance & stability:** Preserve type stability, `@views`, `@inbounds`, `@simd` (on unit ranges), `Threads.@threads` where appropriate, and `juliac --trim` compatibility where noted (e.g., avoiding `hvcat` / runtime tuple printing on hot or trimmed paths).

## 5. Python (`python/`)

Python bindings mirror the same compact scientific style on top of PEP 8:

1. **Header & imports:** Start with a 1-line module docstring (`"""..."""`), `from __future__ import annotations`, stdlib → third-party → local imports, then a compact constants block with trailing `# ...` comments.
2. **Type annotations:** Use PEP 604 unions (`float | None`, `Sequence[int]`) on all public signatures and dataclass fields.
3. **Docstrings & comments:** Keep public function/class docstrings to 1–4 lines (purpose/formula, input → output types/units, key contracts). Omit `Parameters:` / `Returns:` walls and omit docstrings on trivial 1–3 line helpers. Document dataclass/NamedTuple fields with short trailing `# ...` comments; no section banners or narrative block comments.
4. **Control flow & naming:** Prefer flat early `return`s and guard clauses. Use standard math symbols in math expressions and clear `snake_case` names for wrapper/IO locals.

## 6. Verification

Before committing or pushing changes:

1. Run the Julia test suite: `julia --project=. -e 'using Pkg; Pkg.test()'` (includes `Aqua.test_all(SigmaTau)`).
2. Run the CLI test suite when touching `cli/`: `julia --project=cli cli/test/runtests.jl`.
3. Run the Python test suite when touching `python/`: `pytest python/tests`.
4. Keep all exported APIs, error types, and numerical results backward-compatible unless intentionally breaking.
