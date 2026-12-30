(* simplex.sig

   Linear programming and mixed-integer linear programming in pure Standard ML
   (Basis library only -- no vendored dependencies).

   A linear program is specified in the natural "row" form

       optimize  c . x
       subject to (A x) {<=, =, >=} b      (one relation per row)
                  x >= 0                   (all variables non-negative)

   where `objective` is the cost vector c (length n), and each `constraint`
   carries its own coefficient row (length n), relation, and right-hand side.

   The solver uses a two-phase primal simplex over a dense tableau with Bland's
   anti-cycling pivot rule, so it terminates on degenerate problems. When
   rounding makes the outcome doubtful, as on badly scaled problems, a small
   problem is solved again in exact arithmetic (see `solve`). The
   mixed-integer solver (`solveMILP`) wraps the LP relaxation in branch and
   bound on a chosen set of variables.

   Arithmetic is otherwise `real`, and comparisons internal to the solver use
   the tolerance `eps`. *)

signature SIMPLEX =
sig
  datatype direction = Maximize | Minimize

  (* The relation of a constraint row to its right-hand side. *)
  datatype relation = LE | EQ | GE

  type constraint = { coeffs : real list, rel : relation, rhs : real }

  type problem =
    { direction   : direction
    , objective   : real list      (* cost vector c, length n *)
    , constraints : constraint list }

  datatype status = Optimal | Unbounded | Infeasible

  (* For an Optimal solution, `value` is the optimal objective and `point` the
     optimal vertex (length n). For Unbounded/Infeasible, `value` is 0.0 and
     `point` the zero vector. *)
  type solution = { status : status, value : real, point : real list }

  (* Raised on a malformed problem: a row of the wrong width, a NaN or infinite
     number, or an integer index outside 0 .. n-1. *)
  exception Simplex of string

  (* Raised when branch and bound runs out of nodes before finishing, so that
     neither optimality nor infeasibility is proven. Carries the value and point
     of the best integer solution found so far, if any. *)
  exception NodeLimit of (real * real list) option

  (* Tolerance used for pivot / feasibility / integrality decisions. *)
  val eps : real

  (* Solve a linear program. A tableau (rows times columns, slack and artificial
     columns included) of up to 500 entries is solved again exactly if the first
     run met numbers near `eps` or above 1e6, and one of any size if its pivots
     go round in a cycle; both are much slower than an ordinary run. Constraints
     that can be met to within 1e-7 count as feasible either way. *)
  val solve : problem -> solution

  (* Solve a mixed-integer linear program: `integer` lists the (zero-based)
     indices of the variables constrained to take integer values. Binary
     variables are modelled as integer variables plus an explicit `x_i <= 1`
     constraint in the problem. Uses branch and bound on the LP relaxation,
     raising `NodeLimit` after 200000 nodes. That is also how an integer program
     with an unbounded domain and no integer point usually ends; the exception
     is an equality row ruled out by the common divisor of its whole-number
     coefficients, such as 2x - 2y = 1, which is reported as `Infeasible`. *)
  val solveMILP : { problem : problem, integer : int list } -> solution

  (* `solveMILP` with the given node limit. *)
  val solveMILPLimit : int -> { problem : problem, integer : int list } -> solution

  val statusToString : status -> string
end
