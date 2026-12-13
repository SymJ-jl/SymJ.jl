# TODO before release v0.1.0

## Docs

- [x] Rework the intro and calculus sections (tutorial split into four pages, #206)
- [x] Attribution (Claude) on the design notes (design index, release-prep PR)
- [x] Review the feature audit (`notes/feature_audit.md`) so it is up to date, and
  organize it as a roadmap for future development: done, deferred by decision, open
  (#208; brought up to date through #321 on 2026-12-12, with the open review items
  rechecked)
- [x] Organize the SymPy issue audit notes (`notes/sympy_review/`): a summary per round,
  linked from the roadmap (#208)
- [ ] README: status line and installation (`] add SymJ` once registered); badges are in
- [x] Docs deployment: GitHub Pages serves the `gh-pages` branch, updated by CI

## Interface

- [x] Review the exported functions (`src/SymJ.jl`): regrouped in #273 (`SymJ.Commands`,
  `SymJ.All`); Primes.jl functions public (#274); `OrderedDict` exported for printing (#275)
  - [x] internal-looking names unexported: `AbstractSymbolic`, `SymNumber`,
    `SymFunction`, `Assumptions`, `evaluate`, `lambdify_expr`, `register_function!`,
    `numer_denom`, `factor_squarefree`, `squarefree_part`, `divexact`, `nterms`,
    `GruntzError`
  - [x] `SymJ.numer_denom`, `SymJ.factor_squarefree` in the tutorial pages
  - [x] `N`, `gens`, `divides` unexported (#273)
  - [x] names that may clash with other packages: `Poly`, `degree`, `coefficients`
    public, not exported (#277, for Polynomials.jl); the rest kept, with a docs note on
    the clashes with Symbolics, SymEngine, Nemo and others (#278); `Eq` and the
    relations are CommonEq's, `solve` CommonSolve's, `factor` Primes' (shared, no clash)

## Dependencies

- [x] Julia ≥ 1.12 (RischIntegrate main needs 1.12; CI's 1.10 job becomes 1.12)
- [x] Remove the `VERSION >= v"1.12"` test guards and the RischIntegrate 1.0 feature
  checks; RischIntegrate compat "1.5"
- [x] Bump RischIntegrate to 1.5.0 (with #184–#186: answers valid for every real
  parameter value); SymJ's #203 gives a wrong case with 1.4.0 (√(a+bx)√(a-bx), a < 0)
- [x] With that release, add the waiting tests: ∫₀¹ (√x - 1)/log x = log(3/2)
  (RischIntegrate #177) and SymPy #4231 (RischIntegrate #157)

- [x] Primes.jl (#274) and OrderedCollections (#275) added with compat entries
- [x] Compat updates: Dependabot's `julia` ecosystem (`.github/dependabot.yml`) opens
  the compat PRs, so no CompatHelper workflow

## Review

- [x] AppellF1 (#267): provenance and code reviewed by a person

## Release

- [x] Merge or close the open PRs (#203, #204, #205, #206)
- [ ] Merge the release-prep PR
- [x] Wait for Julia 1.13.5 (the fix for julia#65238 is in it); then recheck load time
  and whether the #227 inference barrier can be rolled back (rolled back from 1.13.5 on,
  #307)
- [x] Move the repositories to the SymJ-jl organization (2026-12-12; URLs in #322)
- [ ] General: update the `repo` URLs of RischIntegrate and GruntzLimit (registered under
  `jverzani/`) to `SymJ-jl/`
- [ ] Register v0.1.0 in General (`Project.toml` is at 0.1.0; TagBot tags the release).
  The name has 4 characters, under AutoMerge's minimum of 5, so a registry maintainer
  merges it by hand: say in the registration comment that it follows SymPy's naming
- [ ] Then SymJIntegrate and SymJOSR: SymJ compat entries in place of path or URL
  sources, and register them
