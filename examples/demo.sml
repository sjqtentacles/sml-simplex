(* demo.sml

   Solves a handful of linear and mixed-integer programs and prints a
   deterministic report: for each problem the optimal status, objective value,
   and solution vector. Output is byte-identical across MLton and Poly/ML
   (fixed-decimal formatting via fmtD).

   Build and run with `make example`. *)

structure S = Simplex

(* Negative zero is normalized first: the compilers disagree on whether a
   pivot result that rounds to zero keeps its sign bit. *)
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) (if Real.== (x, 0.0) then 0.0 else x)
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end
fun line s = print (s ^ "\n")

fun vecStr xs = "[" ^ String.concatWith ", " (List.map (fmtD 4) xs) ^ "]"

fun report (name, desc, sol : S.solution) =
  ( line name
  ; line ("  " ^ desc)
  ; line ("  status    = " ^ S.statusToString (#status sol))
  ; (case #status sol of
       S.Optimal =>
         ( line ("  objective = " ^ fmtD 4 (#value sol))
         ; line ("  solution  = " ^ vecStr (#point sol)) )
     | _ => ())
  ; line "" )

val () = line "=== sml-simplex demo ========================================="
val () = line ""

val lp1 : S.problem =
  { direction = S.Maximize
  , objective = [3.0, 5.0]
  , constraints =
      [ { coeffs = [1.0, 0.0], rel = S.LE, rhs = 4.0 }
      , { coeffs = [0.0, 2.0], rel = S.LE, rhs = 12.0 }
      , { coeffs = [3.0, 2.0], rel = S.LE, rhs = 18.0 } ] }
val () = report
  ( "LP 1: maximize 3x + 5y"
  , "s.t. x <= 4 ; 2y <= 12 ; 3x + 2y <= 18 ; x,y >= 0"
  , S.solve lp1 )

val lp2 : S.problem =
  { direction = S.Minimize
  , objective = [2.0, 3.0]
  , constraints = [ { coeffs = [1.0, 1.0], rel = S.GE, rhs = 10.0 } ] }
val () = report
  ( "LP 2: minimize 2x + 3y"
  , "s.t. x + y >= 10 ; x,y >= 0"
  , S.solve lp2 )

val lp3 : S.problem =
  { direction = S.Maximize
  , objective = [2.0, 1.0]
  , constraints =
      [ { coeffs = [1.0, 1.0], rel = S.EQ, rhs = 4.0 }
      , { coeffs = [1.0, 0.0], rel = S.LE, rhs = 2.0 } ] }
val () = report
  ( "LP 3: maximize 2x + y"
  , "s.t. x + y = 4 ; x <= 2 ; x,y >= 0"
  , S.solve lp3 )

val lp4 : S.problem =
  { direction = S.Maximize
  , objective = [1.0, 1.0]
  , constraints = [ { coeffs = [1.0, ~1.0], rel = S.LE, rhs = 1.0 } ] }
val () = report
  ( "LP 4: maximize x + y"
  , "s.t. x - y <= 1 ; x,y >= 0  (expect Unbounded)"
  , S.solve lp4 )

val lp5 : S.problem =
  { direction = S.Maximize
  , objective = [1.0]
  , constraints =
      [ { coeffs = [1.0], rel = S.LE, rhs = 1.0 }
      , { coeffs = [1.0], rel = S.GE, rhs = 3.0 } ] }
val () = report
  ( "LP 5: maximize x"
  , "s.t. x <= 1 ; x >= 3 ; x >= 0  (expect Infeasible)"
  , S.solve lp5 )

val knap : S.problem =
  { direction = S.Maximize
  , objective = [60.0, 100.0, 120.0]
  , constraints =
      [ { coeffs = [10.0, 20.0, 30.0], rel = S.LE, rhs = 50.0 }
      , { coeffs = [1.0, 0.0, 0.0], rel = S.LE, rhs = 1.0 }
      , { coeffs = [0.0, 1.0, 0.0], rel = S.LE, rhs = 1.0 }
      , { coeffs = [0.0, 0.0, 1.0], rel = S.LE, rhs = 1.0 } ] }
val () = report
  ( "MILP 1: 0/1 knapsack, maximize 60a + 100b + 120c"
  , "s.t. 10a + 20b + 30c <= 50 ; a,b,c in {0,1}"
  , S.solveMILP { problem = knap, integer = [0, 1, 2] } )

val () = line "============================================================="
