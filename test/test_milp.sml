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
    in
      ()
    end
end
