# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.1.2] – 2026-12-07

The code and the results are unchanged.

### Changed

- The `.mltbx` of the GitHub release carries the File Exchange metadata: tags and a cover image.
- The version references in the help text, README and test headers name 1.1.2.
- The documentation and the package metadata name mclspl2 1.1.2 as the dependency.


## [1.1.1] – 2026-12-07

The code and the results are unchanged.

### Added

- The MATLAB package definition `resources/mpackage.json`: name, version, identifier (that of the `.mltbx`), release compatibility (R2016b or later) and the dependency on mclspl2 1.1.1 or later, for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`).
- A File Exchange badge and the installation from File Exchange, the `.mltbx` of the GitHub release and conda and with GNU Octave's `pkg install` in the README.

### Changed

- The version references in the help text, README and test headers name 1.1.1.
- The documentation and the package metadata name mclspl2 1.1.1 as the dependency.


## [1.1.0] – 2026-12-07

Version 1.0.0 republished under a new number for MATLAB Central File Exchange, which does not accept a version twice. The code and the results are unchanged.

### Changed

- The version references in the help text, README and test headers name 1.1.0.
- The documentation and the package metadata (MATLAB toolbox, conda and GNU Octave) name mclspl2 1.1.0 as the dependency.


## [1.0.0] – 2026-12-06

First release of the toolbox-free MATLAB and GNU Octave implementation of rlppinv 3.1.0 and pylppinv 5.1.0 at α = 1. The estimator is mclspl2 1.0.0. The full MATLAB version for every α is mlppinv. The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `lppinvl2` fits equality and inequality rows by least squares with exact variable bounds and optional signed slacks. It accepts `c` for compatibility; the L2 criterion selects among equally well-fitting points. Inequality rows with a `+Inf` right-hand side are removed before the slack matrix is allocated.
- Projector `Z`, column scaling, rank and tolerance options are passed to mclspl2. `m` and `p` can shape the returned variables as a table. The model reports both step outcomes, the Step 1 working set, Step 2 polish and residuals on the retained and original systems.
- Input checks distinguish invalid LP data (`mlppinvl2:input`) from CLSP errors (`mclspl2:input`). Numeric `[]` selects default bounds; `NaN` marks a missing endpoint. `replace_value` checks `x` in variable order using double-precision bounds and tolerance even when the caller supplied an integer tolerance. `[]` disables replacement.
- MATLAB help and README examples cover the objective, soft rows, bounds, slack signs, numerical rank, warnings and diagnostics. The examples distinguish feasibility within numerical rank from LP optimality and the Step 1 working set from the set of binding bounds.
- Ported the applicable R tests and their SciPy BVLS and CLARABEL reference fixtures. The suite, README examples and 230-case parity comparison were verified on MATLAB R2026b, MATLAB R2025b and GNU Octave 11.3. See [MATLAB-Specific Differences](README.md#matlab-specific-differences) for the numerical comparisons and solver differences.

### Fixed

- The test suite no longer selects a field directly from a function result (e.g. `lppinvl2(...).x`), which requires R2019b; the 13 such selections call a local helper `field_` instead, so that each call is still evaluated in place and `&&` and `||` still short-circuit. No production function uses a feature newer than R2016b, but R2016b itself has not been run (found in the third independent review).
