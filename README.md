# mlppinvl2 — Linear Programming via Regularized Least Squares for MATLAB (α = 1)

[![View mlppinvl2 on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185409-mlppinvl2)

**Linear Programming via Regularized Least Squares (LPPinv)** is a two-step estimation method that reformulates linear programs as structured least-squares problems. It is based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/mclspl2 "Convex Least Squares Programming") framework (MATLAB package [mclspl2](https://github.com/econcz/mclspl2)).

LPPinv handles linear inequality, equality and bound constraints in two steps:<br>
(1) it constructs a canonical constraint system and computes a pseudoinverse projection, enforcing the bounds on the variables and the signs of the inequality slacks by bounded-variable least squares;<br>
(2) a convex-programming correction selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in the L2 norm (Ridge, i.e. α = 1, solved exactly without toolboxes).

LPPinv is intended for **underdetermined**, **ill-posed** and **infeasible** linear problems. An LP solver optimizes the objective `c` over the feasible set and returns no solution if the constraints are infeasible. LPPinv fits the constraint rows and uses its norm criterion to select a solution:

- if the constraints are feasible (within the numerical rank of `A`; see [Limitations](#limitations)), LPPinv returns a feasible point, the one of minimum norm;
- if they are not, it returns the least-squares compromise between the constraint rows.

The objective `'c'` is accepted for compatibility with rlppinv and pylppinv but is **not optimized**. Even when the constraints are feasible, the minimum-norm estimate need not attain the LP optimum (see [Example 1](#1-lppinv-vs-an-lp-solver)).

Version 1.1.2 follows the R package [rlppinv](https://cran.r-project.org/package=rlppinv) 3.1.0 and the Python package [pylppinv](https://github.com/econcz/pylppinv) 5.1.0 at α = 1. Its estimator is [mclspl2](https://github.com/econcz/mclspl2) 1.1.2, the toolbox-free counterpart of Stata's `clspl2`. Like [LPPinv.jl](https://github.com/econcz/LPPinv.jl) 1.0.0 and [Stata's `lppinvl2`](https://github.com/econcz/stata-lppinvl2) 2.1.0, it checks each row and variable in its own units.

The full version (every α, Optimization Toolbox) is [mlppinv](https://github.com/econcz/mlppinv). The [MATLAB-specific differences](#matlab-specific-differences) are listed below. All calculations use double precision. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How LPPinv Works](#how-lppinv-works): [The Canonical Form](#the-canonical-form), [The Estimator](#the-estimator), [Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds), [Step 1](#step-1-bounded-least-squares), [Step 2](#step-2-convex-correction), [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver)
- [Quick Example](#quick-example)
- [Examples](#examples):
  [1. LPPinv vs. an LP Solver](#1-lppinv-vs-an-lp-solver),
  [2. Infeasible Constraints: Soft Rows](#2-infeasible-constraints-soft-rows),
  [3. Bounds and Slack Signs](#3-bounds-and-slack-signs),
  [4. Step 2 at α = 1](#4-step-2-at-α--1),
  [5. Reading the Results](#5-reading-the-results)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [What's New in 1.1.2](#whats-new-in-112)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

In MATLAB, install mlppinvl2 from [File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185409-mlppinvl2) (Add-Ons › Get Add-Ons) or by opening `mlppinvl2.mltbx` from the [latest release](https://github.com/econcz/mlppinvl2/releases/latest); either way, mclspl2 is installed as well. The conda channel ilyabolotov has the package `matlab-mlppinvl2` (`conda install -c ilyabolotov matlab-mlppinvl2`), with its dependencies. In GNU Octave, run `pkg install https://github.com/econcz/mclspl2/releases/download/v1.1.2/mclspl2-1.1.2.tar.gz`, then `pkg install https://github.com/econcz/mlppinvl2/releases/download/v1.1.2/mlppinvl2-1.1.2.tar.gz` and `pkg load mlppinvl2`.

To use a copy of the source instead, place mlppinvl2 and [mclspl2](https://github.com/econcz/mclspl2) 1.1.2 in sibling directories. From the `mlppinvl2` directory, run:

```matlab
addpath(fullfile(fileparts(pwd), 'mclspl2'))
addpath(pwd)
```

mlppinvl2 is written for MATLAB R2016b or later (no toolboxes) and GNU Octave 11; the release was tested on MATLAB R2026b and R2025b and on GNU Octave 11.3, not on R2016b itself.

## How LPPinv Works

### The Canonical Form

`lppinvl2` accepts the constraints of a linear program: `A_ub`*x ≤ `b_ub`, `A_eq`*x = `b_eq` and `bounds` on x. Each inequality row receives a slack variable s ≥ 0, and the constraints are written as one linear system in the canonical form of CLSP:

```text
A z = b,      A = [ A_ub  I ]      z = [ x ]      b = [ b_ub ]
                  [ A_eq  0 ]          [ s ]          [ b_eq ]

lb ≤ x ≤ ub   (bounds, x ≥ 0 by default),      s ≥ 0   (slack_sign = true)
```

In the notation of mclspl2, LPPinv solves a general problem (`'problem', 'general'`, i.e. neither AP nor CMLS) with `C` = [`A_ub`; `A_eq`], `S` = [I; 0] (S_ii = +1 encodes "≤"), no model rows (`M`), `bounds` on x and `'slack_sign', true`. x is returned as `model.x` and s as `model.y`.

Rows with `b_ub` = `Inf` impose no restriction and are dropped together with their slacks; `b_ub` = `-Inf` (no x satisfies the row) and an infinite `b_eq` raise an `mlppinvl2:input` error.

The bounds and the signs of the slacks are passed to mclspl2 and enforced exactly in both steps, as in rlppinv (since 3.0.0) and pylppinv (since 5.0.0). Earlier versions appended the bounds as additional constraint rows and replaced out-of-bound values after fitting.

### The Estimator

CLSP solves the canonical system in two steps:

1. **Step 1** finds the best least-squares fit of the rows: with bounds on x or signed slacks (the default), a bounded least-squares solution (bounded-variable least squares, BVLS); otherwise, the minimum-norm pseudoinverse solution.
2. **Step 2** (`'final', true`, the default) keeps this fit and selects, among all points (x, s) that attain it, the one closest to the unbounded pseudoinverse estimate (`model.zhat0`) in the L2 norm (Ridge, α = 1), subject to the bounds.

The properties that matter most in practice:

- **Soft rows, exact bounds.** The inequality and equality rows are least-squares rows; only the bounds on x and the signs of the slacks are exact ([Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds)).
- **ρ and `residual`.** ρ (`model.rho`) is the smallest residual of the *retained* system under the bounds, i.e. after the singular-value cutoff `rcond`; ρ = 0 means feasibility within this numerical rank, not that the rows hold exactly. `model.residual` is the residual of the returned z on the original rows ([Step 1](#step-1-bounded-least-squares)).
- **α = 1 only.** mlppinvl2 solves Step 2 at α = 1, which gives the minimum-norm point; for the Lasso or the Elastic Net, use [mlppinv](https://github.com/econcz/mlppinv) ([Step 2](#step-2-convex-correction)).
- **Working set.** `model.fixed` reports the final working set of Step 1, not the set of components at a bound ([Step 1](#step-1-bounded-least-squares)).
- **Rows of very different scales.** Every row and variable is judged in its own terms. With a diagonal `Z` (the default), blocks with no variable in common are solved separately when their scales differ by more than 10⁶. Within a connected block the supported range of row scales is 10¹²; beyond it mclspl2 issues a [warning](#warnings-and-troubleshooting).

All calculations use double precision; the details of the algorithm are in the [mclspl2 README](https://github.com/econcz/mclspl2 "Convex Least Squares Programming").

#### Soft Rows and Hard Bounds

The rows of `A` are fitted *in least squares*, as in mclspl2:

- **Feasible constraints** (within the numerical rank of `A`) are met up to the numerical tolerance.
- **Infeasible constraints** are traded off against each other as soft least-squares rows. An individual row can still be met exactly: for x₁ = 0, x₁ = 2 and x₂ = 3, the fit is (1, 3), which meets the third row; with equal weights in Example 2, neither row is met.
- **Inequality rows** are free on their feasible side (the slack s ≥ 0 absorbs the difference) and least-squares rows on their infeasible side (s = 0); **equality rows** are least-squares rows.
- **Exact restrictions.** Only the bounds on x and the signs of the slacks are exact (hard) restrictions, enforced in both steps.

#### Step 1: Bounded Least Squares

Step 1 of CLSP computes the unbounded estimate zhat0 = `A`_k⁺`b` (`model.zhat0`) from one SVD of `A` (`A`_k is `A` with the singular values below the cutoff `rcond` set to zero) and solves the bounded least-squares problem

```text
zhat ∈ argmin ‖b − A_k z‖₂   subject to   lb ≤ x ≤ ub,   s ≥ 0
```

by bounded-variable least squares (Lawson–Hanson, Stark–Parker), verified by the full KKT conditions with componentwise tolerances, every variable in the terms of its own rows (`model.zhat`, `model.status.step1`). mclspl2 has no solver-based fallback: as in Stata's `clspl2`, an active set that fails (a cycle, `'iteration_limit'` passes or a failed verification) is continued with Bland's rule for at most 10·n further passes (*'bvls fallback'*, with a warning), where rlppinv uses CVXR and pylppinv scipy's `lsq_linear`.

The smallest residual norm ρ = ‖`b` − `A`_k·zhat‖₂ (`model.rho`) measures the infeasibility of the constraint system *retained by the cutoff* `rcond`: ρ = 0 if the constraints are feasible within the numerical rank of `A`, and ρ > 0 otherwise.

- **Truncation.** Feasibility of the original equations can be lost to this truncation, i.e. a feasible but ill-conditioned system can be returned with ρ > 0 (see *Numerical rank* in [Limitations](#limitations)).
- **`residual`.** `model.residual` = ‖`b` − `A`·z‖₂ is the residual norm of the returned z on the original rows; it equals ρ (up to solver accuracy) unless singular values were discarded.

**Working set.** The components of z (x followed by s) in the final working set of Step 1, i.e. fixed at a bound by the active-set method, are reported in `model.fixed`. This is not the same as lying at a bound, since a free component can also end at a bound: with `A_eq` = I₂, `b_eq` = (2, 1) and bounds (0, 2), the fit is x = (2, 1) and both flags of `model.fixed` are `false`, although x1 is at its upper bound.

#### Step 2: Convex Correction

If `'final', true` (the default), Step 2 of CLSP keeps the fitted vector w* = `A`_k·zhat fixed and selects

```text
z* = argmin ‖z − zhat0‖₂²   subject to   A_k z = w*,   lb ≤ x ≤ ub,   s ≥ 0
```

- **α = 1 only.** mlppinvl2 solves Step 2 at α = 1 (Ridge), exactly by the dual semismooth Newton method of mclspl2. z* is the minimum-norm point (x, s), i.e. the point with the smallest ‖x‖² + ‖s‖² among all bounded least-squares solutions; for feasible constraints, the feasible point of minimum norm.
- **Other α.** For the Lasso or the Elastic Net, use mlppinv; any other `'alpha'` than 1 is an error.
- **Verification and polish.** The solution is verified, every bound and every row of its result in its own terms (`model.status.final`), and polished on its active set and, with a diagonal `Z` such as the default `Z` = I, to the exact minimizer (`model.status.polish` = `true`). If the method fails, z = zhat is returned with a warning (`model.status.final` = *'fallback: \<reason\>'*).

### LPPinv versus an LP Solver

An LP solver and LPPinv return different points:

- **An LP solver** optimizes the objective `c` over the feasible set: an underdetermined LP can have a unique optimum, or none if the objective is unbounded on the feasible set, and the solver returns no solution if the constraints are infeasible.
- **LPPinv** does not optimize `c` (it is accepted for API parity only): it fits the constraint rows by least squares and selects the minimum-norm point. For constraints feasible within the numerical rank of `A`, the result is a feasible point, generally not an optimal one ([Example 1](#1-lppinv-vs-an-lp-solver)); for infeasible constraints, it is the least-squares compromise between the rows ([Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds)).

LPPinv is therefore no substitute for an LP solver when the objective matters; it is useful when a regularized point of an underdetermined, ill-posed or infeasible linear system is sought.

## Quick Example

Each example below is self-contained. The displayed outputs were produced with mlppinvl2 1.1.2 and mclspl2 1.1.2 on MATLAB R2026b (macOS arm64) and reproduced on MATLAB R2025b. The examples also run in GNU Octave 11.3, which uses different random numbers and display formatting.

The Quick Example and Example 5 use the same seed as the R examples. MATLAB, R and Octave draw different random data. Examples 1–4 use fixed data and reproduce the corresponding rlppinv and pylppinv estimates at α = 1 up to rounding.

```matlab
% LPRLS/QPRLS, based on an underdetermined problem with x >= 0

rng(123456789);

% sample (dataset)
% underdetermined LP/QP matrix
A_ub   = randn(50, 500);
% underdetermined LP/QP matrix
A_eq   = randn(25, 500);
% may be inconsistent with A_ub
b_ub   = randn(50, 1);
% may be inconsistent with A_eq
b_eq   = randn(25, 1);
% a solution without refinement (r = 1)
% unique, minimum-norm (alpha = 1)
model  = lppinvl2( ...
             'A_ub', A_ub, 'A_eq', A_eq, 'b_ub', b_ub, 'b_eq', b_eq, ...
             'non_negative', true, ...              % x >= 0 (default)
             'r', 1, ...
             'alpha', 1);

% results
x      = model.x(:);
s      = model.y;                                   % slacks of the A_ub rows
fprintf('status: %s / %s\n', model.status.step1, model.status.final);
fprintf('x hat: min = %.4f  max = %.4f  zeros = %d of %d\n', ...
        min(x), max(x), nnz(x == 0), numel(x));
fprintf('slacks: min = %.4f\n', min(s));
fprintf('rho = %.1e  residual = %.1e\n', model.rho, model.residual);
fprintf('max(A_ub*x - b_ub) = %.1e\n', max(A_ub * x - b_ub));
fprintf('max|A_eq*x - b_eq| = %.1e\n', max(abs(A_eq * x - b_eq)));

clspl2_summary(model)
```

Output:

```text
status: converged / optimal
x hat: min = 0.0000  max = 0.1086  zeros = 233 of 500
slacks: min = 0.0000
rho = 2.0e-15  residual = 2.4e-15
max(A_ub*x - b_ub) = 4.4e-16
max|A_eq*x - b_eq| = 8.9e-16
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                 [0, Inf]
  Slack sign (S >= 0):            true
  Column scaling:                false
  Fixed variables:                 301

Numerical Stability:
  kappaC:                       2.1251
  kappaB:                       1.0000
  kappaA:                       2.1251
  rank:                             75

Goodness of Fit:
  r2_partial:                      NaN
  nrmse:                     2.799e-16
  nrmse_partial:                   NaN
  z_lower:        min=         0  max=    0.1086  mean=    0.0145  sd=    0.0210
  z_upper:        min=         0  max=    0.1086  mean=    0.0145  sd=    0.0210
  x_lower:        min=         0  max=    0.1086  mean=    0.0158  sd=    0.0216
  x_upper:        min=         0  max=    0.1086  mean=    0.0158  sd=    0.0216
  y_lower:        min=         0  max=    0.0074  mean=    0.0020  sd=    0.0025
  y_upper:        min=         0  max=    0.0074  mean=    0.0020  sd=    0.0025
```

The constraints are feasible (ρ ≈ 0): the estimate satisfies `A_ub`*x ≤ `b_ub` and `A_eq`*x = `b_eq` up to rounding, with x ≥ 0 and s ≥ 0 enforced exactly.

Among the feasible points, Step 2 (α = 1) returns the one with the smallest ‖x‖² + ‖s‖². *Fixed variables* counts the components of z = (x, s) in the final working set of Step 1 (see *Working set* in [Step 1](#step-1-bounded-least-squares)), which need not coincide with the zeros of the final x. The goodness-of-fit statistics of `clspl2_summary` refer to the constraint rows (there are no model rows, so `r2_partial` and `nrmse_partial` are `NaN`). The results equal those of mlppinv's Quick Example up to the rounding-level residuals.

## Examples

### 1. LPPinv vs. an LP Solver

```matlab
% LP: maximize x1 + 2 x2 subject to x1 + x2 <= 4, x1 - x2 <= 1,
% x1 + 3 x2 <= 9, x >= 0

% an LP solver minimizes c'*x
c      = [-1; -2];
A_ub   = [1  1;
          1 -1;
          1  3];
b_ub   = [4; 1; 9];
% the LP optimum (a vertex; linprog in mlppinv's example)
x_lp   = [1.5; 2.5];
% c is accepted, but not used
model  = lppinvl2('c', c, 'A_ub', A_ub, 'b_ub', b_ub);

% results
fprintf('LP:       x = %s  c''*x = %.4f\n', mat2str(x_lp'), c' * x_lp);
fprintf('lppinvl2: x = %s  c''*x = %.4f\n', ...
        mat2str(round(model.x' * 1e4) / 1e4), c' * model.x);
fprintf('slacks s = b_ub - A_ub*x: %s\n', mat2str(round(model.y' * 1e4) / 1e4));
fprintf('rho = %.1e  status: %s\n', model.rho, model.status.final);
```

Output:

```text
LP:       x = [1.5 2.5]  c'*x = -6.5000
lppinvl2: x = [2 2]  c'*x = -6.0000
slacks s = b_ub - A_ub*x: [0 1 1]
rho = 2.2e-16  status: optimal
```

The LP optimum is the vertex (1.5, 2.5) (`linprog`, in mlppinv's example, needs the Optimization Toolbox). `lppinvl2` ignores `c` and returns the feasible point with the smallest ‖x‖² + ‖s‖², x = (2, 2): it lies on the first constraint (s₁ = 0) but is not a vertex, so it is a feasible, but not an optimal, solution of the LP.

- **ρ and status.** Look first at ρ (`model.rho`) and `model.status`: ρ ≈ 0 means that the constraints are met (within the numerical rank of `A`, see [Step 1](#step-1-bounded-least-squares)), and *'optimal'* means that Step 2 was solved and verified.
- **Slacks.** The slacks of the inequality rows are returned in `model.y`.

LPPinv is therefore no substitute for an LP solver when the objective matters (see [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver)).

### 2. Infeasible Constraints: Soft Rows

```matlab
% Infeasible constraints: x1 + x2 <= 1 and x1 + x2 = 3, x >= 0

A_ub   = [1 1];
b_ub   = 1;
A_eq   = [1 1];
b_eq   = 3;
for weight = [1, 1e3]                               % weight of the equality row
    model = lppinvl2('A_ub', A_ub, 'b_ub', b_ub, ...
                     'A_eq', weight * A_eq, 'b_eq', weight * b_eq);
    x     = model.x;
    fprintf('weight = %g: x = %s, x1 + x2 = %.4f, s = %.4f\n', ...
            weight, mat2str(round(x' * 1e4) / 1e4), sum(x), model.y(1));
    fprintf(['  rho = %.4f, residual = %.4f, step1 = %s, final = %s, ', ...
             'kappaA = %.1f\n'], ...
            model.rho, model.residual, model.status.step1, ...
            model.status.final, model.kappaA);
end
```

Output:

```text
weight = 1: x = [1 1], x1 + x2 = 2.0000, s = 0.0000
  rho = 1.4142, residual = 1.4142, step1 = converged, final = optimal, kappaA = 3.2
weight = 1000: x = [1.5 1.5], x1 + x2 = 3.0000, s = 0.0000
  rho = 2.0000, residual = 2.0000, step1 = converged, final = optimal, kappaA = 1414.2
```

No x satisfies both rows. With equal weights, both rows are least-squares rows on their violated sides (s = 0), and the estimate is the compromise x1 + x2 = 2 with ρ = √2. A large weight of a row (and its right-hand side) makes it nearly binding, at the cost of a larger κ(`A`); ρ then refers to the weighted system.

### 3. Bounds and Slack Signs

```matlab
% Bounds and slack signs: x1 + x2 + x3 <= 2, x1 - x3 = 0.5, x2 = 2.5
% (infeasible for x >= 0)

A_ub   = [1 1 1];
b_ub   = 2;
A_eq   = [1 0 -1;
          0 1  0];
b_eq   = [0.5; 2.5];
cases  = {'x >= 0 (default)      ', {};
          'x2 <= 2, x3 = 0.25    ', {'bounds', [0 Inf; 0 2; 0.25 0.25]};
          'x >= 0, free slack    ', {'slack_sign', false};
          'x unbounded, s >= 0   ', {'non_negative', false}};
for k = 1:size(cases, 1)
    model = lppinvl2('A_ub', A_ub, 'b_ub', b_ub, 'A_eq', A_eq, 'b_eq', b_eq, ...
                     cases{k, 2}{:});
    x     = model.x;
    fprintf('%s: x = %s, s = %7.4f, rho = %.4f\n', cases{k, 1}, ...
            mat2str(round(x' * 1e4) / 1e4), model.y(1), model.rho);
    fprintf('%24sA_ub*x = %.4f, A_eq*x = %s\n', '', A_ub * x, ...
            mat2str(round((A_eq * x)' * 1e4) / 1e4));
end
```

Output:

```text
x >= 0 (default)      : x = [0.1667 2.1667 0], s =  0.0000, rho = 0.5774
                        A_ub*x = 2.3333, A_eq*x = [0.1667 2.1667]
x2 <= 2, x3 = 0.25    : x = [0.25 2 0.25], s =  0.0000, rho = 0.8660
                        A_ub*x = 2.5000, A_eq*x = [0 2]
x >= 0, free slack    : x = [0.5 2.5 0], s = -1.0000, rho = 0.0000
                        A_ub*x = 3.0000, A_eq*x = [0.5 2.5]
x unbounded, s >= 0   : x = [0 2.5 -0.5], s =  0.0000, rho = 0.0000
                        A_ub*x = 2.0000, A_eq*x = [0.5 2.5]
```

With x ≥ 0, the three rows cannot all be met (ρ > 0); the bounds are always met exactly, and x2 ≤ 2 with the fixed x3 = 0.25 (lo = hi) increase ρ. With `'slack_sign'`, `false`, the inequality slack is free (s < 0), so the row imposes no restriction and the equalities are met exactly; with `'non_negative'`, `false`, the constraints are feasible with x3 < 0.

### 4. Step 2 at α = 1

```matlab
% Step 2 at alpha = 1: the minimum-norm one of the equally well-fitting
% solutions (x >= 0, inconsistent rows); x lists X row by row, X 3 x 3: row
% sums [1 10 10] and column sums [1 10 11] (21 vs 22), trace(X) <= 5

A_eq   = [kron(eye(3), ones(1, 3));                 % row sums
          kron(ones(1, 3), eye(3))];                % column sums
b_eq   = [1; 10; 10; 1; 10; 11];
A_ub   = reshape(eye(3), 1, []);                    % trace
b_ub   = 5;
model  = lppinvl2('A_ub', A_ub, 'b_ub', b_ub, 'A_eq', A_eq, 'b_eq', b_eq, ...
                  'm', 3, 'p', 3);
fprintf('rho = %.4f, residual = %.4f, solver = %s, final = %s\n', ...
         model.rho, model.residual, model.status.solver, model.status.final);
disp(round(model.x * 1e4) / 1e4)
fprintf('trace slack s = %.4f\n', model.y(1));
try
    lppinvl2('A_ub', A_ub, 'b_ub', b_ub, 'A_eq', A_eq, 'b_eq', b_eq, ...
             'alpha', 0.5);
catch err
    fprintf('%s: %s\n', err.identifier, err.message);
end
```

Output:

```text
rho = 0.4082, residual = 0.4082, solver = dual Newton (MATLAB), final = optimal
         0    0.4167    0.7500
    0.4167    2.3333    7.4167
    0.4167    7.0833    2.6667

trace slack s = 0.0000
mclspl2:input: mclspl2 solves Step 2 at alpha = 1 (Ridge); alpha must be empty or 1.
```

The row and column sums are inconsistent, so the smallest achievable residual under x ≥ 0 and trace(X) ≤ 5 is ρ = 0.4082. At α = 1, Step 2 returns the minimum-norm one of these solutions (the same table as mlppinv and pylppinv at α = 1); other α (Lasso, Elastic Net) are available in mlppinv. Any other α is an error.

### 5. Reading the Results

```matlab
% Reading the results: status, Step 1 vs Step 2, summary and a bootstrap t-test

rng(123456789);
A_ub   = abs(randn(10, 40));                        % A_ub*x >= 0 for x >= 0
b_ub   = 1 + rand(10, 1);                           % U(1, 2)
A_eq   = randn(5, 40);
b_eq   = A_eq * rand(40, 1);                        % consistent with x >= 0
b_ub(1) = -1;                                       % infeasible first row
model  = lppinvl2('A_ub', A_ub, 'b_ub', b_ub, 'A_eq', A_eq, 'b_eq', b_eq);

% results
f      = fieldnames(model.status);
for k = 1:numel(f)
    v = model.status.(f{k});
    if ischar(v) && isempty(v), s = '''''';
    elseif isempty(v), s = '[]'; elseif ischar(v), s = v;
    elseif islogical(v), s = mat2str(v); else, s = num2str(v, 6); end
    fprintf('%-12s: %s\n', f{k}, s);
end
fprintf('rho = %.6f  residual = %.6f\n', model.rho, model.residual);
fprintf('||zhat|| (Step 1) = %.6f  ||z|| (Step 2) = %.6f\n', ...
        norm(model.zhat), norm(model.z));
fprintf('violation of the first row: %.6f\n', A_ub(1, :) * model.x - b_ub(1));

clspl2_summary(model)

disp('  Bootstrap t-test:');
res    = clspl2_ttest(model, 'sample_size', 30, 'seed', 123456789);
for key = {'p_one_left', 'p_one_right', 'p_two_sided'}
    fprintf('    %s: %.6f\n', key{1}, res.(key{1}));
end
```

Output:

```text
step1       : converged
rho         : bvls
final       : optimal
solver      : dual Newton (MATLAB)
retry       : ''
polish      : true
tol_v       : 0.000125155
kkt_error   : 8.02719e-15
bound_error : 0
eq_error    : 3.37661e-16
scale       : false
rho = 2.942375  residual = 2.942375
||zhat|| (Step 1) = 1.643457  ||z|| (Step 2) = 1.643457
violation of the first row: 1.930359
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                 [0, Inf]
  Slack sign (S >= 0):            true
  Column scaling:                false
  Fixed variables:                  41

Numerical Stability:
  kappaC:                       8.8219
  kappaB:                       1.0000
  kappaA:                       8.8219
  rank:                             15

Goodness of Fit:
  r2_partial:                      NaN
  nrmse:                        0.4612
  nrmse_partial:                   NaN
  z_lower:        min=   -2.1876  max=         0  mean=   -0.1933  sd=    0.4613
  z_upper:        min=         0  max=    4.2381  mean=    0.3745  sd=    0.8937
  x_lower:        min=   -2.1876  max=         0  mean=   -0.1507  sd=    0.4450
  x_upper:        min=         0  max=    4.2381  mean=    0.2920  sd=    0.8621
  y_lower:        min=   -1.2368  max=         0  mean=   -0.3636  sd=    0.5102
  y_upper:        min=         0  max=    2.3961  mean=    0.7043  sd=    0.9884
  Bootstrap t-test:
    p_one_left: 0.997819
    p_one_right: 0.002181
    p_two_sided: 0.004362
```

`status` reports the outcome of the bounded first step (`step1`), the source of w* (`rho`), the outcome and solver of the second step (`final`, `solver`, `retry`, `polish`), the bound tolerance of the verification (`tol_v`; every equality row is also checked in its own terms, see the mclspl2 README), the achieved errors (`kkt_error`, `bound_error`, `eq_error`) and `scale`; it is the reliable way to check a fit programmatically. Here Step 1 converged, Step 2 was solved, verified and polished, and the bounds hold exactly (`bound_error` = 0); the equal norms show that Step 2 leaves the Step 1 estimate unchanged here. `retry` is always empty in mlppinvl2 (the exact dual Newton method has no solver retries).

The first inequality row cannot be met for x ≥ 0 (`A_ub` ≥ 0 elementwise and b_ub(1) = −1), so ρ > 0 and the estimate violates it in least squares, while the other rows are traded off against it. *Fixed variables* in the summary counts the components of z = (x, s) in the final working set of Step 1. `clspl2_summary` and `clspl2_ttest` are those of mclspl2 (see the mclspl2 README for the interpretation of the t-test); the results equal those of mlppinv up to the rounding-level errors.

## User Reference

For the estimator's capabilities, configuration options and implementation details, see the [mclspl2 package](https://github.com/econcz/mclspl2 "Convex Least Squares Programming"), on which LPPinv is based, and `help lppinvl2`.

For cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance` times the largest singular value.

For example, this call fits x₁ + 2x₂ = 5 with the default settings:

```matlab
model = lppinvl2('c', [], 'A_ub', [], 'b_ub', [], 'A_eq', [1 2], ...
                 'b_eq', 5, 'non_negative', true, 'bounds', [], ...
                 'replace_value', NaN, 'tolerance', sqrt(eps), ...
                 'cond_tolerance', [], 'slack_sign', true, ...
                 'r', 1, 'Z', [], 'rcond', [], 'iteration_limit', [], ...
                 'final', [], 'alpha', [], 'scale', [], 'm', [], 'p', [], ...
                 'i', 1, 'j', 1, 'zero_diagonal', false);
```

The options are name-value pairs, matched exactly (case-sensitive). Omit an option to use its default. `help lppinvl2` documents the options, result fields, errors, warnings and limitations.

**LPPinv Options:**

`'c'` : *numeric vector* of length *p*, optional<br>
Objective function coefficients. Accepted for API parity with rlppinv and pylppinv (and `scipy.optimize.linprog`); not used by CLSP (the objective is not optimized).

`'A_ub'` : *numeric matrix* of size *i* × *p*, optional<br>
Matrix of the inequality constraints `A_ub`*x ≤ `b_ub`. Each row receives a slack variable s_i (S_ii = +1). A row vector is read as a single row.

`'b_ub'` : *numeric vector* of length *i*, optional<br>
Right-hand side of the inequality constraints. Rows with `Inf` impose no restriction and are dropped; `-Inf` raises an `mlppinvl2:input` error (no x satisfies `A_ub`[i, :]*x ≤ −Inf); `NaN` raises an `mclspl2:input` error.

`'A_eq'` : *numeric matrix* of size *j* × *p*, optional<br>
Matrix of the equality constraints `A_eq`*x = `b_eq`. A row vector is read as a single row.

`'b_eq'` : *numeric vector* of length *j*, optional<br>
Right-hand side of the equality constraints. ±`Inf` raises an `mlppinvl2:input` error; `NaN` raises an `mclspl2:input` error.<br>
`A_ub`, `b_ub`, `A_eq` and `b_eq` must be real arrays of at most two dimensions. Complex numbers, categorical values, dates, times and other non-numeric data raise an `mlppinvl2:input` error. Logical, integer, single and sparse data are used as dense doubles. A right-hand side is read in column order (`b(:)`).

`'non_negative'` : *logical*, default = `true`<br>
If `true`, a missing (`NaN`) lower bound is replaced by 0, and negative bounds raise an `mlppinvl2:input` error. If `false`, no default nonnegativity is applied.

`'bounds'` : `[]`, `[low high]` or a *p* × 2 *matrix*, default = `[]`<br>
Bounds on the variables, passed to `clspl2` as `'bounds'` and enforced exactly in both steps (bounded-variable least squares in Step 1, constraints in Step 2):

- a single pair `[low high]` applies to all variables; a *p* × 2 matrix gives one pair per variable;
- `NaN` denotes a missing side: a missing lower bound becomes 0 if `'non_negative'` is `true` (else −`Inf`), a missing upper bound is unbounded;
- `-Inf` below and `Inf` above denote unbounded sides; a `-Inf` lower bound (or any negative bound) requires `'non_negative', false`;
- equal finite endpoints fix a variable; low ≤ high is required. `Inf` below or `-Inf` above is invalid;
- MATLAB and R read `1e400` as `Inf`, so `[0 1e400]` has no upper bound. Pylppinv 5.1.0 rejects the integer `10**400`, which has no float value: "bounds must be numbers within the float range."

If `[]` (0 × 0), the default is `[0 Inf]` for each variable (non-negativity) or, with `'non_negative', false`, no bounds. Other empty values (`zeros(0, 2)`, `zeros(1, 0)`, `{}`) raise an `mlppinvl2:input` error, even with `'non_negative', false`, as rlppinv rejects empty lists, zero-length vectors and zero-row matrices.

`'replace_value'` : *numeric*, `NaN` or `[]`, default = `NaN`<br>
Final replacement value for any component of the returned x that violates its bounds by more than `tolerance`. Since the bounds are enforced exactly by CLSP, this is only a safeguard (`model.status.bound_error` reports the largest bound violation, 0 in practice). If `[]`, no component is replaced.

`'tolerance'` : *positive finite scalar*, default = `sqrt(eps)`<br>
Tolerance of CLSP (passed as `tolerance`: the relative tolerance of the componentwise bound and KKT checks of the bounded Step 1 and of the checks of Step 2, every row within sqrt(`tolerance`) of its terms and tol_v = sqrt(`tolerance`) · s_u, where s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞) is the scale of the unknowns) and of the bound check of `replace_value`. `[]` is the default.

`'cond_tolerance'` : *scalar in [0, 1)* or `[]`, default = `[]`<br>
Relative singular-value cutoff of the condition numbers. If `[]`, the implementation uses an internal relative cutoff of `1e-14`.

`'slack_sign'` : *logical*, default = `true`<br>
If `true`, the slacks of the inequality rows must be ≥ 0 (mclspl2's `slack_sign`), so that each row `A_ub`[i, :]*x ≤ `b_ub`[i] is free on its feasible side and a least-squares row on its infeasible side. If `false`, the slacks are free, and the inequality rows impose no restriction (Example 3).

Please note that either `A_ub` and `b_ub` or `A_eq` and `b_eq` must be provided.

**CLSP Options** (passed to `clspl2` of [mclspl2](https://github.com/econcz/mclspl2)):<br>
`'r'` : *integer*, default = `1`<br>
Number of refinement iterations. Since LPPinv has no model rows (`M`), the refinement has no effect (`model.r` = 1).

`'Z'` : *numeric matrix* or `[]`, default = `[]` (I)<br>
Symmetric idempotent matrix (projector) on (x, s) for the Bott–Duffin inverse. `Z` is square with one row and column per variable or retained slack. With bounds or signed slacks (the default), it must be diagonal (0/1) and a coordinate excluded by `Z` must admit 0.

`'rcond'` : *numeric* or *logical*, default = `[]` (`false`)<br>
Relative cutoff on the singular values of `A`·`Z` after optional column equilibration. It defines `A`_k for both steps. `false`: sqrt(max(size(`A`))·eps) on the nonzero rows; `true`: `tolerance`; a number in [0, 1): the given cutoff. A discarded singular value is treated as an exact zero.

`'iteration_limit'` : *integer*, default = `[]` (*50*)<br>
Number of passes of the bounded Step 1 after which the active set is continued with Bland's rule for at most 10·n further passes (*'bvls fallback'*).

`'final'` : *logical*, default = `[]` (`true`)<br>
If `true`, Step 2 is solved: z minimizes the L2 distance to the unbounded Step 1 estimate `zhat0` subject to `A`_k`z` = w* and to the bounds and slack signs, where w* = `A`_k`zhat` is the fitted vector of the bounded least-squares problem of Step 1. If `false`, `z` = `zhat`.

`'alpha'` : *numeric* or `[]`, default = `[]`<br>
The weight of Step 2, a single value. mlppinvl2 solves Step 2 at α = 1 (Ridge) only, so `'alpha'` must be empty or 1 (else an `mclspl2:input` error). A vector or a cell array raises an `mlppinvl2:input` error ("alpha must be a single value in [0, 1]; selection by NRMSE was removed in 5.0.0.", as in rlppinv). The solution is unique and, for `Z` = I, the minimum-norm point (x, s) among the bounded least-squares solutions. For the Lasso or the Elastic Net, use [mlppinv](https://github.com/econcz/mlppinv).

`'scale'` : *logical* or `[]`, default = `[]` (`false`)<br>
If `true`, `Z` must be diagonal. The columns of `A`·`Z` are equilibrated and both steps use scaled coordinates, including the minimum-norm selection.

`'m'`, `'p'` : *positive integers* or `[]`, default = `[]`<br>
Output rows and columns for `model.x`. Their product must equal the number of variables. If one is supplied, the other is inferred. By default `x` is a column. For a matrix, the variable indices in `A_ub`, `A_eq` and `bounds` run across each row in turn ([Example 4](#4-step-2-at-α--1)).

`'i'`, `'j'`, `'zero_diagonal'` : defaults = `1`, `1`, `false`<br>
These mclspl2 options apply to aggregation problems (AP). They do not add or group rows in LPPinv.

The options `'problem'`, `'C'`, `'S'`, `'M'` and `'b'` of `clspl2` are ignored since LPPinv builds the canonical form itself. R may reject `b` as ambiguous before calling `lppinv`. Any other unrecognized name, e.g. `'solver'`, raises an `mlppinvl2:input` error.

**Value:**
The fitted CLSP model (*struct*; see the mclspl2 README for all fields). Selected fields:

`model.x` : *numeric column vector or matrix*<br>
the variables x in canonical column order, optionally arranged in an `m` × `p` matrix filled row by row.

`model.y` : *numeric vector*<br>
the slacks s of the inequality rows (s = `b_ub` − `A_ub`*x up to the misfit of the rows; empty without `A_ub`).

`model.z`, `model.zhat`, `model.zhat0` : *numeric vector*<br>
final solution z = (x, s), Step 1 (bounded least-squares) estimate and unbounded Step 1 estimate `A`_k⁺`b` (the anchor of Step 2).

`model.A`, `model.b` : *numeric matrix*, *numeric vector*<br>
canonical matrix [`A_ub` | I; `A_eq` | 0] and right-hand side [`b_ub`; `b_eq`] (without the dropped rows).

`model.x_lb`, `model.x_ub`, `model.bounds`, `model.slack_sign`<br>
bounds on x as applied (−`Inf`/`Inf` if unbounded) and as passed to CLSP (one pair per variable) and the sign restriction of the slacks.

`model.rho`, `model.residual`<br>
smallest residual norm ‖`b` − w*‖₂ of the retained system under the bounds (0 if the constraints are feasible within the numerical rank of `A`, i.e. on the system retained by the cutoff `rcond`; the original constraints can be feasible with ρ > 0, see Limitations; `NaN` if `final` is `false`) and residual norm ‖`b` − `A``z`‖₂ of the returned z on the original rows.

`model.status` : *struct*<br>
statuses of the last solve: the outcome of the bounded first step (`step1`), the source of w* (`rho`), the outcome and solver of the second step (`final`, `solver`, `retry`, `polish`), the bound tolerance of the verification (`tol_v`; every equality row is also checked in its own terms), the achieved errors (`kkt_error`, `bound_error`, `eq_error`) and `scale` (Example 5). `final` is *'optimal'*, *'optimal_inaccurate'* (a dual Newton exit that passed the verification at a looser convergence threshold), *'fallback: \<reason\>'* or *'skipped'*; `polish` is `true` or `false` (`[]` if Step 2 is skipped), and `retry` is always `''` (there are no solver retries).

`model.fixed`, `model.fixed_at`, `model.rank`, `model.sv_discarded`<br>
final working set of Step 1 over z (the components the active-set method fixed at a bound; not the set of binding bounds: with `A_eq` = I₂, `b_eq` = (2, 1) and bounds (0, 2), x = (2, 1) with no component fixed) and the pass of fixing, effective rank of `A`·`Z` and discarded singular values.

`model.kappaC`, `model.kappaB`, `model.kappaA`<br>
spectral condition numbers of the constraint rows C_canon, of *B* = `A`·C_canon⁺ and of `A` (without model rows, `A` consists of the constraint rows only).

`model.nrmse`, `model.z_lower`, `model.z_upper`, `model.x_lower`, `model.x_upper`, `model.y_lower`, `model.y_upper`<br>
NRMSE of the constraint rows and heuristic condition-weighted sensitivity bands (`nrmse_partial` and `r2_partial` are `NaN` without model rows).

`clspl2_summary`, `clspl2_corr` (row-deletion diagnostics of the constraint rows) and `clspl2_ttest` of mclspl2 apply to the model.

**Errors:**<br>
An error with the identifier `mlppinvl2:input` (the counterpart of `LPPinvInputError` in pylppinv and `lppinvError` in rlppinv) is raised in the following cases.

- No complete constraint set (`'A_ub'`, `'b_ub'`) or (`'A_eq'`, `'b_eq'`) is given.
- A matrix and its right-hand side have different numbers of rows, or `A_ub` and `A_eq` different numbers of columns.
- The number of bounds is neither 1 nor the number of variables, or a bound is not a (low, high) pair.
- A bound is negative with `'non_negative', true`.
- `b_ub` contains `-Inf` or `b_eq` an infinite value.
- No row with a finite right-hand side remains.
- An option is unknown.
- A scalar option is malformed or `alpha` is a vector or cell array.
- The data are complex or non-numeric.

Errors detected by mclspl2 (e.g. low > high, `NaN` in `b_ub` or an invalid `'alpha'`) have the identifier `mclspl2:input`.

```matlab
try
    lppinvl2('A_ub', eye(2), 'b_ub', [1 -Inf]);
catch err
    disp(err.message)       % err.identifier is 'mlppinvl2:input'
end
% b_ub must not contain -Inf (no x satisfies A_ub*x <= -Inf).
```

| Message | Cause |
|---|---|
| At least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq) must be provided. | Neither pair is given, or a matrix without its right-hand side (or vice versa). |
| A_ub and b_ub must have the same number of rows: …. / A_eq and b_eq must have the same number of rows: …. | Non-conformable right-hand side. |
| A_ub and A_eq must have the same number of columns: …. | Different numbers of variables. |
| b_ub must not contain -Inf (no x satisfies A_ub*x <= -Inf). / b_eq must not contain Inf or -Inf. | An impossible constraint; it is not dropped, since that would hide the infeasibility. |
| At least one constraint with a finite right-hand side must be provided. | All rows have `b_ub` = `Inf`. |
| Bounds length … does not match number of variables …. / Each bounds element must be a (low, high) pair. | Malformed `'bounds'`. |
| Negative lower or upper bounds are not allowed in linear programs. | A negative bound (including `-Inf`) with `'non_negative', true`; use `'non_negative', false`. |
| … must be true or false. / replace_value must be empty, NaN or a number. | Invalid `'non_negative'`, `'slack_sign'` or `'replace_value'`. |
| bounds must be real, not complex. | A bound has a complex endpoint. |
| alpha must be a single value in [0, 1]; selection by NRMSE was removed in 5.0.0. | A vector or cell array. The version in the message refers to pylppinv. |
| A_eq must be a numeric matrix. / b_eq must be a numeric vector. | Non-numeric data (e.g. `char` or `cell`) or more than two dimensions. The same checks apply to `A_ub` and `b_ub`. |
| … must be real, not complex. / … must be numeric, not categorical. / … must be numeric, not a date or time (convert it to numbers explicitly). | Conversion would discard the imaginary part or substitute category codes or time units. |
| lppinv: options must be name-value pairs. / lppinv: option names must be strings. / lppinv: unknown option '…'. | Malformed name-value arguments or an unrecognized name. |

## Warnings and Troubleshooting

mlppinvl2 issues no warnings of its own. The warnings of a fit come from mclspl2 (identifier `mclspl2:warn`):

- a bounded Step 1 that reached `'iteration_limit'` passes: the active set is continued (`status.step1` = *'bvls fallback'* if it then converges);
- a bounded Step 1 that did not converge: the last feasible point is kept (`status.step1` = *'not converged: \<reason\>'*);
- a Step 2 that fell back to `zhat` (`status.final` = *'fallback: \<reason\>'*);
- rows in a connected block of `A` differing in scale by more than 10¹²: the small rows are met only to the rounding of the large ones, even with `status.final` = *'optimal'*. Check the original row residuals and use comparable units where possible.

See the section *Warnings and Troubleshooting* of the [mclspl2 README](https://github.com/econcz/mclspl2 "Convex Least Squares Programming") for their meaning and remedies (a larger `'iteration_limit'` or `'rcond'`).

The reliable way to check a fit programmatically is `model.status` (Example 5); `warning('off', 'mclspl2:warn')` silences the warnings and `warning('error', 'mclspl2:warn')` turns them into errors.

## Limitations

- **The objective is not optimized.** `'c'` is accepted for API parity with pylppinv but is not used: for constraints feasible within the numerical rank of `A`, LPPinv returns the minimum-norm feasible point (α = 1), not an optimal vertex of the LP (Example 1). For the LP optimum, use an LP solver.
- **Soft constraint rows.** For infeasible constraints the equality and inequality rows are traded off in least squares (Example 2). An individual row can still be met exactly. Only bounds on x and slack signs are exact restrictions. A large row weight approximates a hard row at the cost of a larger κ(`A`).
- **Numerical rank.** A discarded singular value is treated as zero in both steps. With `A_eq = diag([1 1e-9])` and `b_eq = [1 2]`, the default fit gives x = (1, 0), ρ = 2 and status *'optimal'*. Either `'rcond', 0` or `'scale', true` recovers the feasible x = (1, 2·10⁹) here. Check `A_eq*x - b_eq` and the positive parts of `A_ub*x - b_ub` on the original rows (using column right-hand sides).
- **The norm includes the slacks.** With the default options, Step 2 minimizes ‖x‖² + ‖s‖². Rescaling an inequality can therefore change x even when its feasible set is unchanged. With `'scale', true`, the norm is computed in the scaled coordinates.
- **Accuracy of Step 2.** Verification checks feasibility, not optimality. Each row is checked in its own terms and the bound tolerance is `tol_v` = sqrt(`tolerance`) · s_u. With a diagonal `Z`, a successful exact polish returns the minimizer up to rounding within the supported range of row scales (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)). If the anchor exceeds the solution in magnitude by about 1/eps, double precision limits optimality to the selected face.
- **No model rows.** LPPinv has no model rows, so `r` > 1, `nrmse_partial`, `r2_partial` and `clspl2_ttest(model, 'partial', true)` have no effect or are not informative.
- **Dense linear algebra.** All matrices are dense. Every solve computes an SVD of the (i + j) × (p + i) canonical matrix and solves the dual of Step 2 by Newton steps, so time and memory grow quickly with the number of variables (see the mclspl2 README).

## MATLAB-Specific Differences

mlppinvl2 1.1.2 follows rlppinv 3.1.0 and pylppinv 5.1.0 at α = 1.

The differences are those of [mclspl2](https://github.com/econcz/mclspl2#matlab-specific-differences) (the exact dual Newton method of Step 2 without toolboxes, the continued active set of Step 1, value semantics, 1-based indices) and the following:

- **α = 1 only.** There is no Lasso or Elastic Net (use mlppinv); `'alpha'` must be empty or 1, and `'solver'` is not an option.
- **Inputs.** Use `[]` for default bounds and `NaN` for a missing endpoint (R: `NULL` and `NA`; Python: `None` for both). Supply a numeric matrix instead of a list of rows or a data frame. Character vector names and MATLAB string scalars are matched exactly. Unknown names are errors.
- **Matrix-shaped output.** mlppinvl2 infers the second dimension when only `m` is given and checks `replace_value` in the same row order as the constraints. In rlppinv 3.1.0, give both dimensions and use `replace_value = NULL` for this case: R's column-order replacement can mark correctly bounded cells as missing.
- **Errors and statuses.** `mlppinvl2:input` corresponds to `lppinvError` in R and `LPPinvInputError` in Python; `mclspl2:input` identifies a CLSP error. Messages use MATLAB notation. A skipped Step 2 returns `NaN` for `rho` and `[]` for `status.polish`. The dual Newton solver records no retries.

**Tests.** `tests/test_mlppinvl2.m` ports the applicable rlppinv 3.1.0 tests at α = 1. `tests/private/lp_cases.m` contains the reference problems from its suite, including SciPy BVLS fitted values and CLARABEL minimum-norm solutions. There are also checks for exact polish, connected-row scale warnings, input errors and the examples. From the `mlppinvl2` directory:

```matlab
addpath('tests'); test_mlppinvl2
```

**Cross-check against R.** The release comparison used 230 cases at α = 1 on MATLAB R2026b, MATLAB R2025b and GNU Octave 11.3. They include 200 random LP-type problems, the R README examples with their original data, six warning cases and invalid or extreme bounds. All 220 fits agreed with rlppinv 3.1.0 to within 9.8·10⁻¹² in any component of z and 1.5·10⁻¹⁴ in ρ and `residual` (absolute differences). The other 10 inputs produced the corresponding error classes.

All working sets and the `step1`, `rho`, `final` and `polish` statuses agreed. R recorded an OSQP retry on four cases; mclspl2 used dual Newton directly. The same six problems triggered estimator warnings: two for row scales and four for the Step 1 iteration limit. The latter report CVXR fallback in R and continued BVLS in MATLAB and Octave. The Octave log also recorded a language-extension warning from its own `mean.m` on first use.

On the same double-precision inputs, pylppinv 5.1.0 produced the same fits and error classes. The largest absolute differences across the three runtimes were 6.6·10⁻¹³ for z and 1.5·10⁻¹⁴ for the residual norm. In the extreme-bound cases Python received floating-point infinity; a Python integer too large for a double is a distinct input (see `bounds` above).

## What's New in 1.1.2

Version 1.1.2 republishes version 1.1.1 with the File Exchange metadata in the `.mltbx`: tags and a cover image; the code and the results are unchanged. The notes of versions 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.1 adds the MATLAB package definition `resources/mpackage.json` (version, identifier, release compatibility and dependencies) for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`), a File Exchange badge and the installation from File Exchange, the GitHub release, conda and GNU Octave's `pkg`; the code and the results are unchanged. The notes of versions 1.1.0 and 1.0.0 follow.

Version 1.1.0 republishes version 1.0.0 (2026-12-06) under a new number for MATLAB Central File Exchange, which does not accept a version twice; the code and the results are unchanged, and the version references in the documentation are updated. Its dependencies are mclspl2 1.1.0. The notes of version 1.0.0 follow.

Version 1.0.0 implements rlppinv 3.1.0 and pylppinv 5.1.0 at α = 1 on mclspl2 1.0.0. See [CHANGELOG.md](CHANGELOG.md) for the release notes.

- `lppinvl2` builds the canonical CLSP system with optional variable bounds, signed slacks, a projector `Z` and column scaling. Only retained inequalities receive slack columns.
- Componentwise checks, solver status, polish and row-scale warnings come from mclspl2. The help includes the options, returned fields, error messages and worked examples.

## Citing

If you use LPPinv in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mlppinvl2, version 1.1.2: Linear Programming via Regularized Least Squares [MATLAB package]. [https://github.com/econcz/mlppinvl2](https://github.com/econcz/mlppinvl2)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{mlppinvl2,
  title   = {{mlppinvl2}: Linear Programming via Regularized Least Squares},
  note    = {MATLAB package version 1.1.2},
  url     = {https://github.com/econcz/mlppinvl2}
}
```

## Acknowledgments

The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
