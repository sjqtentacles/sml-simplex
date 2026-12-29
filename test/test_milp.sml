(* test_milp.sml -- branch and bound on integer variables.

   1. 0/1 knapsack as a binary ILP: values (60,100,120), weights (10,20,30),
      capacity 50.  The LP relaxation is fractional; the integer optimum is 220
      by taking items 2 and 3 (weight 50), i.e. x = (0,1,1).
   2. A rounding ILP: max x s.t. 2x <= 7, x integer -> x = 3, value 3 (the LP
      relaxation gives x = 3.5).
   3. A 2-D ILP whose LP optimum is fractional and integer optimum differs. *)

structure MilpTests =
struct
  open Support

  fun run () =
    let
      val () = Harness.section "milp: 0/1 knapsack (-> 220 at (0,1,1))"
      val knap : S.problem =
        { direction = S.Maximize
        , objective = [60.0, 100.0, 120.0]
        , constraints =
            [ { coeffs = [10.0, 20.0, 30.0], rel = S.LE, rhs = 50.0 }
            , { coeffs = [1.0, 0.0, 0.0], rel = S.LE, rhs = 1.0 }
            , { coeffs = [0.0, 1.0, 0.0], rel = S.LE, rhs = 1.0 }
            , { coeffs = [0.0, 0.0, 1.0], rel = S.LE, rhs = 1.0 } ] }
      (* the LP relaxation alone overshoots the integer optimum *)
      val relax = S.solve knap
      val () = Harness.check "knapsack LP relaxation > 220" (#value relax > 220.0 + eps)
      val sol = S.solveMILP { problem = knap, integer = [0, 1, 2] }
      val () = checkStatus "knapsack ILP optimal" (S.Optimal, #status sol)
      val () = checkApprox "knapsack ILP value = 220" (220.0, #value sol)
      val () = checkVec 1E~6 "knapsack ILP pick = (0,1,1)" ([0.0, 1.0, 1.0], #point sol)

      val () = Harness.section "milp: rounding (max x, 2x<=7, integer -> 3)"
      val pr : S.problem =
        { direction = S.Maximize
        , objective = [1.0]
        , constraints = [ { coeffs = [2.0], rel = S.LE, rhs = 7.0 } ] }
      val relaxR = S.solve pr
      val () = checkApprox "rounding LP relaxation = 3.5" (3.5, #value relaxR)
      val sr = S.solveMILP { problem = pr, integer = [0] }
      val () = checkStatus "rounding ILP optimal" (S.Optimal, #status sr)
      val () = checkApprox "rounding ILP value = 3" (3.0, #value sr)
      val () = checkVec 1E~6 "rounding ILP x = 3" ([3.0], #point sr)

      val () = Harness.section "milp: 2-D ILP (fractional LP optimum)"
      (* max x + y  s.t.  x + 2y <= 3, 3x + 2y <= 6.  LP optimum at x=1.5,y=0.75
         (value 2.25); integer optimum is value 2 at (2,0) or (0,1)/(1,1)? Check
         (1,1): x+2y=3 ok, 3x+2y=5<=6 ok, value 2.  (2,0): 3x+2y=6 ok, value 2.
         Maximum integer value is 2. We pin the value (multiple optima). *)
      val p2 : S.problem =
        { direction = S.Maximize
        , objective = [1.0, 1.0]
        , constraints =
            [ { coeffs = [1.0, 2.0], rel = S.LE, rhs = 3.0 }
            , { coeffs = [3.0, 2.0], rel = S.LE, rhs = 6.0 } ] }
      val relax2 = S.solve p2
      val () = checkApprox "2-D LP relaxation = 2.25" (2.25, #value relax2)
      val s2 = S.solveMILP { problem = p2, integer = [0, 1] }
      val () = checkStatus "2-D ILP optimal" (S.Optimal, #status s2)
      val () = checkApprox "2-D ILP value = 2" (2.0, #value s2)
      (* solution components are integral *)
      val ix = List.nth (#point s2, 0)
      val iy = List.nth (#point s2, 1)
      val () = Harness.check "2-D ILP x integral"
                 (Real.abs (ix - Real.realRound ix) <= 1E~6)
      val () = Harness.check "2-D ILP y integral"
                 (Real.abs (iy - Real.realRound iy) <= 1E~6)

      (* An unexpected exception counts as a failed check, not an aborted run. *)
      fun outcome f =
        S.statusToString (#status (f () : S.solution))
        handle S.NodeLimit NONE => "NodeLimit, none found"
             | S.NodeLimit (SOME _) => "NodeLimit, one found"
             | S.Simplex _ => "Simplex"
             | e => "raised " ^ exnName e
      fun lp (dir, obj, rows) : S.problem =
        { direction = dir, objective = obj
        , constraints =
            List.map (fn (cs, rel, b) => { coeffs = cs, rel = rel, rhs = b }) rows }
      fun milp (p, ix) () = S.solveMILP { problem = p, integer = ix }

      val () = Harness.section "milp: unbounded relaxation"
      val () = Harness.checkString "max x+y, x-y<=1 is unbounded"
                 ("Unbounded", outcome (milp (lp (S.Maximize, [1.0, 1.0],
                    [([1.0, ~1.0], S.LE, 1.0)]), [0, 1])))
      val () = Harness.checkString "max x without rows is unbounded"
                 ("Unbounded", outcome (milp (lp (S.Maximize, [1.0], []), [0])))
      val () = Harness.checkString "unbounded relaxation, no integer point"
                 ("Infeasible", outcome (milp (lp (S.Maximize, [0.0, 1.0],
                    [([2.0, 0.0], S.EQ, 1.0)]), [0])))

      val () = Harness.section "milp: equality without an integer point"
      fun parity (dir, cs, b, ix) = outcome (milp (lp (dir, [1.0, 1.0], [(cs, S.EQ, b)]), ix))
      val () = Harness.checkString "max x+y, 2x-2y=1"
                 ("Infeasible", parity (S.Maximize, [2.0, ~2.0], 1.0, [0, 1]))
      val () = Harness.checkString "min x+y, 6x-4y=~3"
                 ("Infeasible", parity (S.Minimize, [6.0, ~4.0], ~3.0, [0, 1]))
      val () = Harness.checkString "min x+y, 6x-4y=2 has a point"
                 ("Optimal", parity (S.Minimize, [6.0, ~4.0], 2.0, [0, 1]))
      val () = Harness.checkString "a continuous variable absorbs the remainder"
                 ("Optimal", parity (S.Minimize, [2.0, 2.0], 1.0, [0]))
      val () = Harness.checkString "a wrong row width still raises"
                 ("Simplex", outcome (milp (lp (S.Maximize, [1.0, 1.0],
                    [([2.0, ~2.0], S.EQ, 1.0), ([1.0], S.LE, 1.0)]), [0, 1])))

      val () = Harness.section "milp: values beyond the int range"
      val big = lp (S.Maximize, [1.0], [([2.0], S.LE, 6000000001.0)])
      val () = Harness.check "max x, 2x<=6000000001 -> 3000000000"
                 (approx (3000000000.0, #value (milp (big, [0]) ()))
                  handle Overflow => false)
      val edge = lp (S.Maximize, [1.0], [([2.0], S.LE, 4294967295.0)])
      val () = Harness.check "max x, 2x<=2^32-1 -> 2^31-1"
                 (approx (2147483647.0, #value (milp (edge, [0]) ()))
                  handle Overflow => false)

      val () = Harness.section "milp: node limit"
      (* 1/3 <= x - y <= 2/3 has no integer point, but every branch stays feasible *)
      val dive = lp (S.Minimize, [1.0, 1.0],
                   [([3.0, ~3.0], S.GE, 1.0), ([3.0, ~3.0], S.LE, 2.0)])
      val () = Harness.checkString "endless dive stops at the limit"
                 ("NodeLimit, none found",
                  outcome (fn () => S.solveMILPLimit 20000 { problem = dive, integer = [0, 1] }))
      (* the knapsack needs several nodes and finds a first point on the way *)
      fun knapWith k =
        outcome (fn () => S.solveMILPLimit k { problem = knap, integer = [0, 1, 2] })
      val () = Harness.checkString "truncated search is not Infeasible"
                 ("NodeLimit, none found", knapWith 1)
      fun firstWith (want, k) =
        if k > 100 then false else knapWith k = want orelse firstWith (want, k + 1)
      val () = Harness.check "truncated search is not Optimal"
                 (firstWith ("NodeLimit, one found", 1))
      val () = Harness.checkString "limit large enough" ("Optimal", knapWith 100)

      (* x - y = 2.75 on 0..6; rounding on the small rows breaks a branch bound,
         which must not be branched on again and again *)
      val stuck = lp (S.Minimize, [~1.0, 3E~7],
                    [([0.04, ~0.04], S.EQ, 0.11), ([0.04, ~0.04], S.EQ, 0.11),
                     ([0.04, ~0.04], S.GE, 0.11), ([~2E~7, 3E~7], S.LE, ~4E~7),
                     ([1.0, 0.0], S.LE, 6.0), ([0.0, 1.0], S.LE, 6.0)])
      val () = Harness.checkString "a bound broken by rounding ends the branch"
                 ("Infeasible", outcome (milp (stuck, [0, 1])))

      val () = Harness.section "milp: integer indices are checked"
      val () = Harness.checkString "index past the end"
                 ("Simplex", outcome (milp (pr, [5])))
      val () = Harness.checkString "index n" ("Simplex", outcome (milp (pr, [1])))
      val () = Harness.checkString "negative index" ("Simplex", outcome (milp (pr, [~1])))
      val () = Harness.checkString "checked even if infeasible"
                 ("Simplex", outcome (milp (lp (S.Maximize, [1.0],
                    [([1.0], S.LE, 1.0), ([1.0], S.GE, 3.0)]), [5])))

      val () = Harness.section "milp: small objective"
      (* the 2-D ILP above with y worth more: optimum (1,1), value 3e-10 *)
      val tiny = milp (lp (S.Maximize, [1E~10, 2E~10],
                   [([1.0, 2.0], S.LE, 3.0), ([3.0, 2.0], S.LE, 6.0)]), [0, 1]) ()
      val () = checkApproxTol 1E~15 "tiny objective value" (3E~10, #value tiny)
      val () = checkVec 1E~6 "tiny objective point" ([1.0, 1.0], #point tiny)
    in
      ()
    end
end
