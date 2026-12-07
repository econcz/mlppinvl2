function model = lppinvl2(varargin)
%LPPINVL2 Linear Programming via Regularized Least Squares (alpha = 1).
%
%   Syntax:
%
%     model = lppinvl2('c', [], 'A_ub', [], 'b_ub', [], 'A_eq', [], ...
%                      'b_eq', [], 'non_negative', true, 'bounds', [], ...
%                      'replace_value', NaN, 'tolerance', sqrt(eps), ...
%                      'cond_tolerance', [], 'slack_sign', true, ...
%                      'r', 1, 'Z', [], 'rcond', [], ...
%                      'iteration_limit', [], 'final', [], 'alpha', [], ...
%                      'scale', [], 'm', [], 'p', [], 'i', 1, 'j', 1, ...
%                      'zero_diagonal', false)
%
%   Description:
%
%   lppinvl2 solves a linear program by Linear Programming via Regularized
%   Least Squares (LPPinv). It writes the constraints, A_ub*x <= b_ub,
%   A_eq*x = b_eq and bounds on x, in the canonical form of the Convex
%   Least Squares Programming (CLSP) estimator and fits them with clspl2
%   of mclspl2 (https://github.com/econcz/mclspl2) at alpha = 1. It is
%   intended for underdetermined, ill-posed and infeasible linear problems.
%
%   The objective c is NOT optimized. With the default options, the result
%   is the minimum-norm point (x, s) among the bounded least-squares
%   solutions: the minimum-norm feasible point for constraints feasible
%   within the numerical rank (rcond) of the canonical matrix, a feasible
%   but in general not an optimal point of the LP, or the minimum-norm
%   least-squares compromise between the constraint rows for infeasible
%   ones.
%
%   Version 1.1.0 of mlppinvl2 implements the methodology of rlppinv
%   3.1.0 and pylppinv 5.1.0 (based on rclsp 3.1.0 and pyclsp 5.1.0) at
%   alpha = 1 on mclspl2 1.1.0, without toolboxes (also in GNU Octave 11).
%   Supply at least one complete constraint pair. Option names are
%   case-sensitive character vectors or MATLAB string scalars. Omit an
%   option to use its default; [] has the meaning listed for each option.
%
%   LPPinv options:
%
%     'c' : numeric vector of length p, optional
%       Objective-function coefficients. Accepted for API parity with
%       rlppinv and pylppinv (and scipy.optimize.linprog); not used by
%       CLSP.
%
%     'A_ub' : numeric matrix of size i x p, optional
%       Matrix of the inequality constraints A_ub*x <= b_ub; each row
%       receives a slack s_i >= 0. A row vector is read as a single row.
%
%     'b_ub' : numeric vector of length i, optional
%       Right-hand side of the inequality constraints. Rows with Inf
%       impose no restriction and are dropped; -Inf raises an
%       mlppinvl2:input error, NaN an mclspl2:input error.
%
%     'A_eq' : numeric matrix of size j x p, optional
%       Matrix of the equality constraints A_eq*x = b_eq. A row vector is
%       read as a single row.
%
%     'b_eq' : numeric vector of length j, optional
%       Right-hand side of the equality constraints. +-Inf raises an
%       mlppinvl2:input error, NaN an mclspl2:input error. All four
%       constraint inputs must be real numeric arrays of at most two
%       dimensions. Logical, integer and sparse data become dense
%       doubles. A right-hand side is read in column order as b(:).
%
%     'non_negative' : logical, default = true
%       If true, a missing (NaN) lower bound is replaced by 0, and negative
%       bounds raise an mlppinvl2:input error. If false, no default
%       nonnegativity is applied.
%
%     'bounds' : [], [low high] or a p x 2 matrix, default = []
%       Bounds on the variables, passed to clspl2 as 'bounds' and enforced
%       exactly in both steps (bounded-variable least squares in Step 1,
%       constraints in Step 2):
%       - a single pair [low high] applies to all variables, a p x 2
%         matrix gives one pair per variable;
%       - NaN denotes a missing side: a missing lower bound becomes 0 if
%         'non_negative' is true (else -Inf), a missing upper bound is
%         unbounded;
%       - -Inf below or Inf above denotes an unbounded side. A -Inf lower
%         bound (like any negative bound) requires 'non_negative', false;
%         otherwise the error is mlppinvl2:input ("Negative lower or
%         upper bounds are not allowed in linear programs.");
%       - MATLAB reads 1e400 as Inf, so [0 1e400] has no upper bound.
%         In pylppinv 5.1.0 the integer 10**400 has no float value and
%         raises an error;
%       - finite low = high fixes a variable; low <= high is required.
%         Inf below or -Inf above is not a valid interval.
%       If [] (0 x 0), the bounds default to [0 Inf] for each variable
%       (non-negativity) or, with 'non_negative', false, to no bounds. Any
%       other empty value (e.g. zeros(0, 2) or zeros(1, 0)) raises an
%       mlppinvl2:input error.
%
%     'replace_value' : numeric scalar, NaN or [], default = NaN
%       Final replacement value for any component of the returned x that
%       violates the bounds (x_lb, x_ub) by more than tolerance (a
%       safeguard; the bounds are enforced exactly by CLSP). If [], no
%       component is replaced.
%
%     'tolerance' : positive finite scalar, default = sqrt(eps)
%       Tolerance of CLSP (the bounds and KKT conditions of the bounded
%       Step 1, the verification of Step 2) and of the bounds in
%       replace_value. [] is the default.
%
%     'cond_tolerance' : scalar in [0, 1) or [], default = []
%       Singular-value cutoff of the condition numbers. If [], the
%       implementation uses an internal relative cutoff of 1e-14.
%
%     'slack_sign' : logical, default = true
%       If true, the slacks of the inequality rows must be >= 0, so that
%       A_ub(i, :)*x <= b_ub(i) is free on its feasible side and a
%       least-squares row on its infeasible side. If false, the slacks are
%       free and the inequality rows impose no restriction.
%
%   Please note that either A_ub and b_ub or A_eq and b_eq must be
%   provided.
%
%   CLSP options (passed to clspl2; see help clspl2):
%
%     'r' : integer, default = 1
%       Number of refinement iterations (no effect without model rows M,
%       which lppinvl2 does not build).
%     'Z' : numeric matrix or []
%       Symmetric idempotent matrix (projector) on (x, s) for the
%       Bott-Duffin inverse. Z is square with one row and column per
%       variable or retained slack. With bounds or signed slacks, it must
%       be diagonal (0/1) and an excluded coordinate must admit zero.
%     'rcond' : numeric, logical or [], default = [] (false)
%       Relative cutoff on the singular values of A*Z after optional
%       column equilibration: false uses sqrt(max(size(A))*eps) on the
%       nonzero rows, true uses tolerance and a number in [0, 1) gives
%       the cutoff directly.
%     'iteration_limit' : integer or [], default = [] (50)
%       Maximum number of passes of the bounded least-squares step; the
%       active set is then continued with Bland's rule ('bvls fallback').
%     'final' : logical or [], default = [] (true)
%       If false, only Step 1 of CLSP is performed.
%     'alpha' : numeric or [], default = [] (1)
%       Regularization parameter, a single value; mlppinvl2 solves Step 2
%       at alpha = 1 (Ridge) only, so it must be empty or 1 (else an
%       mclspl2:input error). A vector or a cell array raises an
%       mlppinvl2:input error. For the Lasso or the Elastic Net, use
%       mlppinv (https://github.com/econcz/mlppinv).
%     'scale' : logical or [], default = [] (false)
%       If true, the columns of A*Z are equilibrated (diagonal Z only).
%       Both steps use scaled coordinates, including the norm selection.
%     'm', 'p' : positive integers or [], default = []
%       Optional row and column counts for the returned x. Their product
%       must equal the number of variables. If one count is omitted, it
%       is inferred. The default x is a column. Variables and bounds are
%       numbered row by row in a matrix-shaped x.
%     'i', 'j', 'zero_diagonal' : defaults = 1, 1, false
%       AP options of clspl2. They do not add or group rows in LPPinv.
%
%   The options 'problem', 'C', 'S', 'M' and 'b' of clspl2 are ignored,
%   since LPPinv builds the canonical form itself; any other name (e.g.
%   'solver', which has no counterpart in mclspl2) raises an
%   mlppinvl2:input error.
%
%   Details:
%
%   The constraints are written as
%
%     [A_ub  I] [x]   [b_ub]
%     [A_eq  0] [s] = [b_eq],
%
%   i.e. a general CLSP problem with C = [A_ub; A_eq] and S = [I; 0],
%   where s are the slacks of the inequality rows. The bounds on x (x >= 0
%   by default) and the sign of the slacks (s >= 0, 'slack_sign', true) are
%   passed to clspl2 as 'bounds' and 'slack_sign'. They are enforced
%   exactly in both steps of CLSP (bounded-variable least squares in Step
%   1, constraints in Step 2).
%
%   The rows themselves are least-squares rows. If the constraints are
%   feasible within the numerical rank, they are met up to the numerical
%   tolerance (rho = 0); if they are infeasible, the misfit of the rows is
%   traded off in least squares (rho > 0), and an individual row may still
%   be met exactly. An inequality row is free on its feasible side (its
%   slack absorbs the difference) and a least-squares row on its
%   infeasible side.
%
%   With Z = I and scale = false, Step 2 selects the minimum-norm (x, s):
%   point with the smallest ||x||^2 + ||s||^2 among the bounded
%   least-squares solutions. Every alpha attains the same residual rho;
%   alpha only selects among the equally well-fitting solutions. Step 2 is
%   solved exactly by the dual semismooth Newton method of mclspl2,
%   verified (every row of its result in its own terms) and polished
%   (status.polish).
%
%   Rows with b_ub = Inf impose no restriction and receive no slack
%   columns. b_ub = -Inf (no x satisfies the row) and an
%   infinite b_eq raise an mlppinvl2:input error; NaN right-hand sides are
%   passed to clspl2, which raises an mclspl2:input error.
%
%   Returns:
%
%   The fitted CLSP model, a struct (see help clspl2 for all fields):
%     x - the variables (a column unless 'm' or 'p' sets its shape);
%     y - the slacks of the inequality rows (empty without A_ub);
%     z, zhat, zhat0 - the final solution (x, s), the Step 1 (bounded
%       least-squares) estimate and the unbounded Step 1 estimate A_k^+*b
%       (the anchor of Step 2);
%     A, b - the canonical matrix [A_ub I; A_eq 0] and right-hand side
%       [b_ub; b_eq] (without the dropped rows);
%     x_lb, x_ub, bounds, slack_sign - the bounds on x as applied
%       (-Inf/Inf if unbounded) and as passed to CLSP, and the sign
%       restriction of the slacks;
%     rho - the smallest residual norm under the bounds on the system
%       retained by the cutoff rcond (0 for constraints feasible within the
%       numerical rank; NaN if final is false);
%     residual - the residual norm of the returned z on the original rows;
%     status - the outcome of both steps: step1, rho, final, solver,
%       retry, polish, tol_v, kkt_error, bound_error, eq_error, scale;
%       retry is always ''. polish is true for a verified polished point,
%       false otherwise or [] if final is false.
%     fixed, fixed_at, rank, sv_discarded - the final working set of Step
%       1 over z (not the set of binding bounds), the pass of fixing, the
%       effective rank and the discarded singular values;
%     kappaC, kappaB, kappaA, nrmse, z_lower, ..., y_upper - condition
%       numbers, the NRMSE of the constraint rows and heuristic
%       sensitivity bands (nrmse_partial and r2_partial are NaN without
%       model rows).
%   clspl2_summary, clspl2_corr and clspl2_ttest of mclspl2 apply to the
%   model.
%
%   Errors:
%
%   An error with the identifier mlppinvl2:input (the counterpart of
%   lppinvError in rlppinv and LPPinvInputError in pylppinv) is raised if
%   no complete constraint set (A_ub, b_ub) or (A_eq, b_eq) is given; if a
%   matrix and its right-hand side have different numbers of rows, or
%   A_ub and A_eq different numbers of columns; if the number of bounds is
%   neither 1 nor the number of variables, or a bound is not a (low, high)
%   pair; for negative bounds with 'non_negative', true; for b_ub = -Inf
%   or an infinite b_eq; if no row with a finite right-hand side remains;
%   for a vector or cell array of alpha; and for malformed options or
%   data. Errors detected by mclspl2 (e.g. low > high in bounds, NaN
%   entries, an invalid scalar alpha or Z) have the identifier
%   mclspl2:input. The last example catches an LP error selectively.
%
%   Messages and causes:
%
%     At least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq)
%     must be provided.
%       Neither pair is given, or a matrix without its right-hand side (or
%       vice versa).
%     A_ub and b_ub must have the same number of rows: ... vs ....
%     / A_eq and b_eq must have the same number of rows: ... vs ....
%       Non-conformable right-hand side.
%     A_ub and A_eq must have the same number of columns: ... vs ....
%       Different numbers of variables.
%     b_ub must not contain -Inf (no x satisfies A_ub*x <= -Inf).
%     / b_eq must not contain Inf or -Inf.
%       An impossible constraint; it is not dropped, since that would hide
%       the infeasibility.
%     At least one constraint with a finite right-hand side must be
%     provided.
%       All rows have b_ub = Inf.
%     Bounds length ... does not match number of variables ....
%     / Each bounds element must be a (low, high) pair.
%       Malformed bounds, including empty values other than [] (e.g.
%       zeros(0, 2) or zeros(1, 0)) and non-numeric ones.
%     bounds must be real, not complex.
%       A complex endpoint in bounds.
%     Negative lower or upper bounds are not allowed in linear programs.
%       A negative bound (including -Inf) with 'non_negative', true; use
%       'non_negative', false.
%     alpha must be a single value in [0, 1]; selection by NRMSE was
%     removed in 5.0.0.
%       A vector or cell array of alpha (the version refers to
%       pylppinv/pyclsp 5.0.0, i.e. rlppinv 3.0.0).
%     non_negative must be true or false. / slack_sign must be true or
%     false. / replace_value must be empty, NaN or a number.
%       A vector, NaN as a logical option or a complex replace_value.
%     A_ub must be a numeric matrix. / b_ub must be a numeric vector.
%     (likewise A_eq, b_eq)
%       Data that cannot be read as a matrix or a vector, e.g. a char, a
%       cell, struct or N-D array. Numeric right-hand sides of at most
%       two dimensions are read in column order as b(:).
%     A_eq must be real, not complex. / A_eq must be numeric, not
%     categorical. (likewise A_ub, b_ub, b_eq)
%       A complex number, which would lose its imaginary part, or a
%       categorical array, which would become its category codes.
%     A_eq must be numeric, not a date or time (convert it to numbers
%     explicitly). (likewise A_ub, b_ub, b_eq)
%       A datetime, duration or calendarDuration array.
%     lppinv: options must be name-value pairs. / lppinv: option names
%     must be strings. / lppinv: unknown option '...'.
%       Malformed name-value arguments (the counterpart of "Arguments
%       passed in ... must be named." in rlppinv).
%
%   Warnings and troubleshooting:
%
%   lppinvl2 issues no warnings of its own. The warnings of a fit come from
%   mclspl2 (identifier mclspl2:warn):
%   - a bounded Step 1 that did not converge: its active set is then
%     continued with Bland's rule (status.step1 = 'bvls fallback'), or the
%     last feasible point is kept (status.step1 = 'not converged:
%     <reason>');
%   - a Step 2 that fell back to zhat (status.final = 'fallback:
%     <reason>');
%   - rows of a connected block of A that differ in scale by more than
%     1e12 (the supported range of mclspl2 1.1.0, as of rclsp 3.1.0): the
%     small rows are met only to the rounding of the large ones, also when
%     the status is 'optimal' (check them, e.g. A_eq*model.x - b_eq, or
%     measure the large and the small quantities in units closer to each
%     other).
%   See Warnings and Troubleshooting in the mclspl2 README for their
%   meaning and remedies (e.g. 'scale', true for columns of very different
%   magnitude, a larger 'iteration_limit' or 'rcond'). The reliable way to
%   check a fit programmatically is model.status; warning('error',
%   'mclspl2:warn') turns the warnings into errors and warning('off',
%   'mclspl2:warn') silences them.
%
%   Limitations:
%
%   - The objective is not optimized. c is accepted for API parity but is
%     not used. For constraints feasible within the numerical rank,
%     lppinvl2 returns the minimum-norm feasible point, not the optimum of
%     the LP. For the LP optimum, use an LP solver.
%   - Soft constraint rows. The inequality and equality rows are
%     least-squares rows: for infeasible constraints, they are traded off
%     against each other, and an individual row may still be met exactly.
%     A hard-constraint mode is not implemented in mclspl2. Only the bounds
%     on x and the signs of the slacks are enforced exactly. A large row
%     weight approximates a hard row at the cost of a larger kappa(A).
%   - The norm includes the slacks. The minimum-norm selection of Step 2
%     minimizes ||x||^2 + ||s||^2, not ||x||^2 alone, so the result depends
%     on how the inequality rows are scaled (with 'scale', true, it is made
%     in the scaled variables).
%   - Numerical rank. All steps use A_k, so a singular value below the
%     cutoff rcond is treated as an exact zero, and rho is the smallest
%     residual only within the numerical range of A. A feasible but
%     ill-conditioned system can therefore be returned with rho > 0: with
%     A_eq = diag([1 1e-9]) and b_eq = [1 2], x = (1, 0) and rho = 2 with
%     the status 'optimal', although x = (1, 2e9) is feasible ('rcond', 0
%     or 'scale', true recovers it here). Check the residuals of the
%     original rows.
%   - Rows of very different scales. Within a connected block of A, rows
%     are met in their own terms only while their scales differ by at most
%     1e12 (else a warning).
%   - Accuracy of Step 2. The second step is solved exactly by the dual
%     Newton method of mclspl2 and verified to the tolerance tol_v =
%     sqrt(tolerance)*s_u (feasibility, not optimality). A polished
%     solution (status.polish = true, with a diagonal Z) is exact up to
%     rounding within the supported range of row scales. If the anchor
%     exceeds the result in magnitude by about 1/eps, double precision
%     limits optimality to the selected face (see the mclspl2 README).
%   - No model rows. LPPinv has no model rows, so 'r' > 1, nrmse_partial,
%     r2_partial and clspl2_ttest(model, 'partial', true) have no effect
%     or are not informative.
%   - Dense linear algebra. All matrices are dense, and every solve
%     computes an SVD of the (i + j) x (p + i) canonical matrix and solves
%     the dual of Step 2 by Newton steps, so time and memory grow quickly
%     with the number of variables (see the mclspl2 README).
%
%   MATLAB-specific differences (see the README): alpha = 1 only (no
%   Lasso, Elastic Net or 'solver'); [] and NaN replace NULL/None and
%   NA/nan, so that [] means the default bounds and NaN a missing side of
%   a bound; 'bounds' are [low high] or a p x 2 matrix; the options are
%   name-value pairs matched exactly, and an unknown name is an error;
%   errors have the identifiers mlppinvl2:input and mclspl2:input, with
%   the messages of rlppinv (R and Python terms adapted to MATLAB).
%
%   References:
%
%   Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
%   Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
%   Mathematics, 13(21), 3476. https://doi.org/10.3390/math13213476
%
%   Examples:
%
%     % Underdetermined system: check the original rows and bounds.
%     rng(123456789);
%     Au = randn(50, 500); Ae = randn(25, 500);
%     bu = randn(50, 1); be = randn(25, 1);
%     m = lppinvl2('A_ub', Au, 'b_ub', bu, 'A_eq', Ae, 'b_eq', be);
%     [min(m.x), min(m.y), max(Au*m.x-bu), norm(Ae*m.x-be, Inf)]
%
%     % LP: maximize x1 + 2 x2 subject to x1 + x2 <= 4, x1 - x2 <= 1,
%     % x1 + 3 x2 <= 9, x >= 0 (the LP optimum is the vertex (1.5, 2.5))
%     m = lppinvl2('c', [-1 -2], 'A_ub', [1 1; 1 -1; 1 3], ...
%                  'b_ub', [4 1 9]);
%     m.x'                    % (2, 2): feasible, minimum-norm, not optimal
%     m.y'                    % slacks s = b_ub - A_ub*x: (0, 1, 1)
%
%     % infeasible constraints: x1 + x2 <= 1 and x1 + x2 = 3, x >= 0
%     m = lppinvl2('A_ub', [1 1], 'b_ub', 1, 'A_eq', [1 1], 'b_eq', 3);
%     [m.x', m.rho]           % (1, 1) and rho = sqrt(2): rows traded off
%     m = lppinvl2('A_ub', [1 1], 'b_ub', 1, ...
%                  'A_eq', 1e3*[1 1], 'b_eq', 3e3);
%     sum(m.x)                % nearly 3 after weighting the equality
%
%     % bounds and slack signs: x1 + x2 + x3 <= 2, x1 - x3 = 0.5, x2 = 2.5
%     A_ub = [1 1 1]; A_eq = [1 0 -1; 0 1 0]; b_eq = [0.5 2.5];
%     m = lppinvl2('A_ub', A_ub, 'b_ub', 2, 'A_eq', A_eq, 'b_eq', b_eq, ...
%                  'bounds', [0 Inf; 0 2; 0.25 0.25]);
%     m.x'                    % (0.25, 2, 0.25): x2 <= 2, x3 fixed
%     m = lppinvl2('A_ub', A_ub, 'b_ub', 2, 'A_eq', A_eq, 'b_eq', b_eq, ...
%                  'slack_sign', false);
%     m.y                     % -1: a free slack, the row imposes nothing
%
%     % A 3 x 3 table with inconsistent totals and a trace row.
%     Ae = [kron(eye(3), ones(1, 3)); kron(ones(1, 3), eye(3))];
%     m = lppinvl2('A_eq', Ae, 'b_eq', [1 10 10 1 10 11], ...
%                  'A_ub', reshape(eye(3), 1, []), 'b_ub', 5, 'm', 3);
%     m.x                     % 3 x 3 table filled row by row
%     m.rho                   % 0.4082: the totals sum to 21 and 22
%
%     % Reading the results: the status of both steps and the summary.
%     m = lppinvl2('A_eq', [1 2], 'b_eq', 5, 'bounds', [0 0.5; 0 Inf]);
%     m.status                % converged / optimal, polish = true
%     clspl2_summary(m)
%
%     % input errors
%     try
%         lppinvl2('A_ub', eye(2), 'b_ub', [1 -Inf]);
%     catch err
%         if ~strcmp(err.identifier, 'mlppinvl2:input'), rethrow(err); end
%         disp(err.message)
%     end
%
%   The README shows the output and a bootstrap test using clspl2_ttest.
%
%   See also CLSPL2, CLSPL2_SUMMARY, CLSPL2_CORR, CLSPL2_TTEST.

% (options) Parse the name-value pairs (names matched exactly); problem, C,
% S, M and b are ignored, since LPPinv builds the canonical form itself
d = struct('c', [], 'A_ub', [], 'b_ub', [], 'A_eq', [], 'b_eq', [], ...
           'non_negative', true, 'bounds', [], 'replace_value', NaN, ...
           'tolerance', sqrt(eps), 'cond_tolerance', [], ...
           'slack_sign', true, 'r', 1, 'Z', [], 'rcond', [], ...
            'iteration_limit', [], 'final', [], 'alpha', [], 'scale', [], ...
            'm', [], 'p', [], 'i', 1, 'j', 1, 'zero_diagonal', false);
o = d;
if mod(numel(varargin), 2) ~= 0
    error('mlppinvl2:input', 'lppinv: options must be name-value pairs.');
end
names = fieldnames(d);
for k = 1:2:numel(varargin)
    name = varargin{k};
    if isa(name, 'string') && isscalar(name), name = char(name); end
    if ~(ischar(name) && (isrow(name) || isempty(name)))
        error('mlppinvl2:input', 'lppinv: option names must be strings.');
    end
    if any(strcmp(name, {'problem', 'C', 'S', 'M', 'b'})), continue; end
    hit = find(strcmp(names, name), 1);
    if isempty(hit)
        error('mlppinvl2:input', 'lppinv: unknown option ''%s''.', name);
    end
    o.(names{hit}) = varargin{k + 1};
end
% [] is the default, also for the bound check of replace_value
if isempty(o.tolerance), o.tolerance = sqrt(eps); end
% (options) Scalar options, validated before any use
for f = {'non_negative', 'slack_sign'}
    v = o.(f{1});
    if ~(isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && ...
            (v == 0 || v == 1))))
        error('mlppinvl2:input', '%s must be true or false.', f{1});
    end
end
v = o.replace_value;
if ~isempty(v) && ~(isnumeric(v) && isreal(v) && isscalar(v))
    error('mlppinvl2:input', 'replace_value must be empty, NaN or a number.');
end
% (data) At least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq),
% and no matrix without its right-hand side (or vice versa)
has_ub = ~isempty(o.A_ub) || ~isempty(o.b_ub);
has_eq = ~isempty(o.A_eq) || ~isempty(o.b_eq);
if ~((~isempty(o.A_ub) && ~isempty(o.b_ub)) || ...
        (~isempty(o.A_eq) && ~isempty(o.b_eq))) || ...
        (has_ub && (isempty(o.A_ub) || isempty(o.b_ub))) || ...
        (has_eq && (isempty(o.A_eq) || isempty(o.b_eq)))
    error('mlppinvl2:input', ['At least one complete constraint set (A_ub, ' ...
          'b_ub) or (A_eq, b_eq) must be provided.']);
end
if has_ub
    A_ub = as_data_(o.A_ub, 'A_ub', true);
    b_ub = as_data_(o.b_ub, 'b_ub', false);
    if any(b_ub == -Inf)                               % A_ub*x <= -Inf
        error('mlppinvl2:input', ['b_ub must not contain -Inf (no x ' ...
              'satisfies A_ub*x <= -Inf).']);
    end
    if size(A_ub, 1) ~= numel(b_ub)
        error('mlppinvl2:input', ['A_ub and b_ub must have the same number ' ...
              'of rows: %d vs %d.'], size(A_ub, 1), numel(b_ub));
    end
    n_vars = size(A_ub, 2);                            % number of variables
end
if has_eq
    A_eq = as_data_(o.A_eq, 'A_eq', true);
    b_eq = as_data_(o.b_eq, 'b_eq', false);
    if any(isinf(b_eq))                                % A_eq*x = +-Inf
        error('mlppinvl2:input', 'b_eq must not contain Inf or -Inf.');
    end
    if size(A_eq, 1) ~= numel(b_eq)
        error('mlppinvl2:input', ['A_eq and b_eq must have the same number ' ...
              'of rows: %d vs %d.'], size(A_eq, 1), numel(b_eq));
    end
    n_vars = size(A_eq, 2);
end
% (bounds) Normalize the bounds (x >= 0 by default)
[lo, hi] = bounds_(o.bounds, n_vars, logical(o.non_negative));
% (C), (S), (b) Constraint rows [A_ub; A_eq], slack block [I; 0]
if has_ub && has_eq && size(A_ub, 2) ~= size(A_eq, 2)
    error('mlppinvl2:input', ['A_ub and A_eq must have the same number of ' ...
          'columns: %d vs %d.'], size(A_ub, 2), size(A_eq, 2));
end
% (alpha) A single value: candidates were evaluated by NRMSE before 5.0.0
a = o.alpha;
if iscell(a) || ((isnumeric(a) || islogical(a)) && numel(a) > 1)
    error('mlppinvl2:input', ['alpha must be a single value in [0, 1]; ' ...
          'selection by NRMSE was removed in 5.0.0.']);
end
% Drop unrestricted rows before allocating a slack column for each row.
% NaN stays in the system for clspl2's finite-data check.
if has_ub
    keep = b_ub ~= Inf;
    A_ub = A_ub(keep, :);
    b_ub = b_ub(keep);
else
    A_ub = zeros(0, n_vars);
    b_ub = zeros(0, 1);
end
if ~has_eq
    A_eq = zeros(0, n_vars);
    b_eq = zeros(0, 1);
end
b = [b_ub(:); b_eq];
if isempty(b)
    error('mlppinvl2:input', ['At least one constraint with a finite ' ...
          'right-hand side must be provided.']);
end
n_slack = numel(b_ub);
S = [eye(n_slack); zeros(size(A_eq, 1), n_slack)];
% clspl2 defaults to one output column when p is absent. Supply the
% inferred column count for a requested number of rows; clspl2 validates
% the dimensions against the number of variables.
if isempty(o.p) && isnumeric(o.m) && isscalar(o.m) && isreal(o.m) && o.m > 0
    o.p = n_vars / double(o.m);
end
model = clspl2('problem', 'general', 'C', [A_ub; A_eq], 'S', S, 'b', b, ...
               'bounds', [lo hi], 'slack_sign', logical(o.slack_sign), ...
               'tolerance', o.tolerance, 'cond_tolerance', o.cond_tolerance, ...
               'r', o.r, 'Z', o.Z, 'rcond', o.rcond, ...
               'iteration_limit', o.iteration_limit, 'final', o.final, ...
               'alpha', o.alpha, 'scale', o.scale, 'm', o.m, 'p', o.p, ...
               'i', o.i, 'j', o.j, 'zero_diagonal', o.zero_diagonal);
% (result) Replace out-of-bound values with replace_value ([]: none; x only)
if ~isempty(o.replace_value)
    % Transposing before linear indexing visits variables in row order.
    x = model.x.';
    out = (x(:) < model.x_lb - model.tolerance) | ...
          (x(:) > model.x_ub + model.tolerance);
    x(out) = o.replace_value;
    model.x = x.';
end
end

function v = as_data_(v, name, is_matrix)
% AS_DATA_ A real numeric matrix (one row for a row vector) or a column
% vector as a dense double; other data raise an mlppinvl2:input error
if isa(v, 'categorical')                % would become its category codes
    error('mlppinvl2:input', '%s must be numeric, not categorical.', name);
end
if isa(v, 'datetime') || isa(v, 'duration') || isa(v, 'calendarDuration')
    error('mlppinvl2:input', ['%s must be numeric, not a date or time ' ...
          '(convert it to numbers explicitly).'], name);
end
if (isnumeric(v) || islogical(v)) && ~isreal(v)
    error('mlppinvl2:input', '%s must be real, not complex.', name);
end
if is_matrix
    if ~((isnumeric(v) || islogical(v)) && ismatrix(v))
        error('mlppinvl2:input', '%s must be a numeric matrix.', name);
    end
    v = full(double(v));
else
    if ~((isnumeric(v) || islogical(v)) && ismatrix(v))
        error('mlppinvl2:input', '%s must be a numeric vector.', name);
    end
    v = full(double(v(:)));
end
end

function [lo, hi] = bounds_(bounds, n_vars, nn)
% BOUNDS_ Bounds as columns lo and hi of length n_vars: NaN is a missing
% side (lower: 0 if nn, else -Inf; upper: Inf), [] the default
msg = 'Each bounds element must be a (low, high) pair.';
if isnumeric(bounds) && isequal(size(bounds), [0 0])
    bounds = [NaN NaN];                                % x >= 0 if nn
end
if ~((isnumeric(bounds) || islogical(bounds)) && ismatrix(bounds) && ...
        size(bounds, 2) == 2)
    error('mlppinvl2:input', msg);
end
if ~isreal(bounds)
    error('mlppinvl2:input', 'bounds must be real, not complex.');
end
if size(bounds, 1) ~= 1 && size(bounds, 1) ~= n_vars
    error('mlppinvl2:input', ['Bounds length %d does not match number of ' ...
          'variables %d.'], size(bounds, 1), n_vars);
end
bounds = repmat(full(double(bounds)), n_vars / size(bounds, 1), 1);
if nn && any(bounds(~isnan(bounds)) < 0)
    error('mlppinvl2:input', ['Negative lower or upper bounds are not ' ...
          'allowed in linear programs.']);
end
lo = bounds(:, 1); hi = bounds(:, 2);
if nn, lo(isnan(lo)) = 0; else, lo(isnan(lo)) = -Inf; end
hi(isnan(hi)) = Inf;
end
