# sml-simplex

[![CI](https://github.com/sjqtentacles/sml-simplex/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-simplex/actions/workflows/ci.yml)

Linear programming in pure Standard ML — a two-phase primal **simplex** solver
for standard-form LPs (maximise/minimise `c·x` subject to mixed
`<=`/`=`/`>=` constraints and `x >= 0`) plus **branch-and-bound** for
mixed-integer programs (MILP). The solver returns the optimal value, the
optimal vertex, and a status (`Optimal` / `Unbounded` / `Infeasible`). No FFI,
no external dependencies, and **deterministic**, byte-identically under both
[MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/).

## Status

- 82 assertions, green on MLton and Poly/ML.
- Standard ML Basis library only — **dependency-free** (Layout A). The tableau
  is implemented directly over flat `real` arrays, so `sml-matrix` is *not*
  vendored. The code is real-arithmetic heavy, so CI uses Variant B (Poly/ML
  5.9.1 built from source).
- Anti-cycling: pivots use **Bland's rule**, so the method terminates on
  degenerate problems. If rounding still makes the pivots cycle, or makes
  the outcome doubtful, the problem is solved again in **exact arithmetic**.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-simplex
smlpkg sync
```

Include the MLB from your own:

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-simplex/... (via smlpkg)
in
  ...
end
```

This brings `structure Simplex` into scope.

## Quick start

```sml
(* maximize 3x + 5y  s.t.  x <= 4, 2y <= 12, 3x + 2y <= 18, x,y >= 0 *)
val lp : Simplex.problem =
  { direction = Simplex.Maximize
  , objective = [3.0, 5.0]
  , constraints =
      [ { coeffs = [1.0, 0.0], rel = Simplex.LE, rhs = 4.0 }
      , { coeffs = [0.0, 2.0], rel = Simplex.LE, rhs = 12.0 }
      , { coeffs = [3.0, 2.0], rel = Simplex.LE, rhs = 18.0 } ] }

val { status, value, point } = Simplex.solve lp
(* status = Optimal, value = 36.0, point = [2.0, 6.0] *)

(* 0/1 knapsack as a binary ILP: values (60,100,120), weights (10,20,30),
   capacity 50.  Binary = integer + an explicit x_i <= 1 row. *)
val knap : Simplex.problem =
  { direction = Simplex.Maximize
  , objective = [60.0, 100.0, 120.0]
  , constraints =
      [ { coeffs = [10.0, 20.0, 30.0], rel = Simplex.LE, rhs = 50.0 }
      , { coeffs = [1.0, 0.0, 0.0], rel = Simplex.LE, rhs = 1.0 }
      , { coeffs = [0.0, 1.0, 0.0], rel = Simplex.LE, rhs = 1.0 }
      , { coeffs = [0.0, 0.0, 1.0], rel = Simplex.LE, rhs = 1.0 } ] }

val sol = Simplex.solveMILP { problem = knap, integer = [0, 1, 2] }
(* sol = { status = Optimal, value = 220.0, point = [0.0, 1.0, 1.0] } *)
```

## API (`signature SIMPLEX`)

```sml
datatype direction = Maximize | Minimize
datatype relation  = LE | EQ | GE
type constraint = { coeffs : real list, rel : relation, rhs : real }
type problem =
  { direction : direction, objective : real list, constraints : constraint list }
datatype status = Optimal | Unbounded | Infeasible
type solution = { status : status, value : real, point : real list }

exception Simplex of string                          (* malformed problem *)
exception NodeLimit of (real * real list) option     (* best found so far *)

val eps         : real
val solve       : problem -> solution
val solveMILP   : { problem : problem, integer : int list } -> solution
val solveMILPLimit : int -> { problem : problem, integer : int list } -> solution
val statusToString : status -> string
```

### Conventions

- Every variable is implicitly non-negative (`x >= 0`); model free or bounded
  variables by adding explicit rows.
- A constraint is a coefficient row, a relation (`LE`/`EQ`/`GE`), and a
  right-hand side; rows with a negative `rhs` are normalised internally.
- `solve` runs a **two-phase** primal simplex: phase 1 minimises the sum of
  artificial variables to find a basic feasible solution (or proves
  infeasibility); phase 2 optimises the real objective. Entering/leaving
  pivots follow **Bland's rule**. Rounding can still mislead them on badly scaled
  problems. A tableau of up to 500 entries (slack and artificial columns
  included) that met numbers near `eps` or above 1e6, and one of any size whose
  pivots go round in a cycle, is therefore solved again over integers (a real is
  a whole number times a power of two), with the same rule and no rounding. That
  is much slower, so `solveMILP` does it for smaller tableaus only as the number
  of nodes grows.
- `solveMILP { problem, integer }` branches on the listed (zero-based) variable
  indices: it solves the LP relaxation, and if a chosen variable is fractional
  it branches `x_i <= floor` and `x_i >= ceil`, pruning subtrees whose
  relaxation bound cannot beat the incumbent. Binary variables are integer
  variables plus an explicit `x_i <= 1` row.
- `solveMILP` raises `NodeLimit` after 200000 nodes (`solveMILPLimit` sets the
  limit), carrying the best integer solution found so far. An integer program
  with an unbounded domain and no integer point usually ends this way too, unless
  the common divisor of one equality row rules it out (`2x - 2y = 1`).
- A row of the wrong width, a NaN or infinite number, or an integer index out of
  range raises `Simplex`.
- For `Unbounded`/`Infeasible`, `value` is `0.0` and `point` the zero vector.
- Real comparisons use the absolute tolerance `eps` (1e-9), after scaling up an
  objective whose coefficients are all below 1 in magnitude, and likewise a row
  if it has a coefficient no larger than `eps`; integrality
  is tested to 1e-6.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml (writes assets/lp-report.txt)
make clean
```

Both compilers run the same strict-TDD suite, pinned to hand-computed optima:
the textbook `max 3x+5y` LP (36 at `(2,6)`), a `>=`-constrained minimisation
(20 at `(10,0)`), an equality-constrained LP (6 at `(2,2)`), an unbounded ray,
an infeasible pair of bounds, a degenerate vertex where redundant rows meet,
and integer programs (a 0/1 knapsack with optimum 220 at `(0,1,1)`, and
rounding cases whose LP relaxation is fractional).

## Example

`make example` solves a battery of LPs and one MILP and prints a deterministic
report (byte-identical under MLton and Poly/ML), also written to
`assets/lp-report.txt`:

```
=== sml-simplex demo =========================================

LP 1: maximize 3x + 5y
  s.t. x <= 4 ; 2y <= 12 ; 3x + 2y <= 18 ; x,y >= 0
  status    = Optimal
  objective = 36.0000
  solution  = [2.0000, 6.0000]

LP 2: minimize 2x + 3y
  s.t. x + y >= 10 ; x,y >= 0
  status    = Optimal
  objective = 20.0000
  solution  = [10.0000, 0.0000]

LP 3: maximize 2x + y
  s.t. x + y = 4 ; x <= 2 ; x,y >= 0
  status    = Optimal
  objective = 6.0000
  solution  = [2.0000, 2.0000]

LP 4: maximize x + y
  s.t. x - y <= 1 ; x,y >= 0  (expect Unbounded)
  status    = Unbounded

LP 5: maximize x
  s.t. x <= 1 ; x >= 3 ; x >= 0  (expect Infeasible)
  status    = Infeasible

MILP 1: 0/1 knapsack, maximize 60a + 100b + 120c
  s.t. 10a + 20b + 30c <= 50 ; a,b,c in {0,1}
  status    = Optimal
  objective = 220.0000
  solution  = [0.0000, 1.0000, 1.0000]

=============================================================
```

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
