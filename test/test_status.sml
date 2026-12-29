(* test_status.sml -- the three solver outcomes and a degenerate vertex.

   - Unbounded: max x + y with only x - y <= 1 lets y grow without bound.
   - Infeasible: x <= 1 and x >= 3 cannot both hold.
   - Degenerate: more than n constraints meet at the optimal vertex; the
     two-phase / Bland pivots still terminate at the correct optimum. *)

structure StatusTests =
struct
  open Support

  fun run () =
    let
      val () = Harness.section "status: unbounded LP"
      val pu : S.problem =
        { direction = S.Maximize
        , objective = [1.0, 1.0]
        , constraints = [ { coeffs = [1.0, ~1.0], rel = S.LE, rhs = 1.0 } ] }
      val su = S.solve pu
      val () = checkStatus "max x+y, x-y<=1 is unbounded" (S.Unbounded, #status su)

      val () = Harness.section "status: infeasible LP"
      val pi : S.problem =
        { direction = S.Maximize
        , objective = [1.0]
        , constraints =
            [ { coeffs = [1.0], rel = S.LE, rhs = 1.0 }
            , { coeffs = [1.0], rel = S.GE, rhs = 3.0 } ] }
      val si = S.solve pi
      val () = checkStatus "x<=1 and x>=3 is infeasible" (S.Infeasible, #status si)

      val () = Harness.section "status: degenerate optimum (redundant binding rows)"
      (* All three rows pass through (2,6); the third is redundant there. *)
      val pd : S.problem =
        { direction = S.Maximize
        , objective = [3.0, 5.0]
        , constraints =
            [ { coeffs = [1.0, 0.0], rel = S.LE, rhs = 2.0 }
            , { coeffs = [0.0, 1.0], rel = S.LE, rhs = 6.0 }
            , { coeffs = [3.0, 2.0], rel = S.LE, rhs = 18.0 } ] }
      val sd = S.solve pd
      val () = checkStatus "degenerate LP optimal" (S.Optimal, #status sd)
      val () = checkApprox "degenerate objective = 36" (36.0, #value sd)
      val () = checkVec 1E~9 "degenerate vertex = (2,6)" ([2.0, 6.0], #point sd)

      val () = Harness.section "status: trivial single-variable bound"
      val pt : S.problem =
        { direction = S.Maximize
        , objective = [1.0]
        , constraints = [ { coeffs = [1.0], rel = S.LE, rhs = 7.0 } ] }
      val st = S.solve pt
      val () = checkStatus "max x, x<=7 optimal" (S.Optimal, #status st)
      val () = checkApprox "max x, x<=7 -> 7" (7.0, #value st)

      fun row (cs, rel, b) : S.constraint = { coeffs = cs, rel = rel, rhs = b }
      fun maxi (obj, rows) =
        S.solve { direction = S.Maximize, objective = obj
                , constraints = List.map row rows }

      val () = Harness.section "status: small coefficients"
      val c1 = maxi ([1.0], [([1E~10], S.LE, 1.0)])
      val () = checkStatus "1e-10 x <= 1 bounds x" (S.Optimal, #status c1)
      val () = checkApproxTol 1.0 "x = 1e10" (1E10, #value c1)
      val c2 = maxi ([1E~10], [([1.0], S.LE, 1.0)])
      val () = checkApproxTol 1E~15 "max 1e-10 x, x<=1 -> 1e-10" (1E~10, #value c2)
      val () = checkVec 1E~9 "at x = 1" ([1.0], #point c2)
      val c3 = maxi ([1.0], [([1E~10], S.EQ, 1.0)])
      val () = checkStatus "1e-10 x = 1 is feasible" (S.Optimal, #status c3)
      val c4 = maxi ([1.0], [([1E~10], S.GE, 1E~8), ([1.0], S.LE, 1.0)])
      val () = checkStatus "1e-10 x >= 1e-8 contradicts x <= 1" (S.Infeasible, #status c4)
      val c5 = maxi ([1.0], [([~1E~10], S.GE, ~1.0)])
      val () = checkApproxTol 1.0 "negative right-hand side" (1E10, #value c5)

      val c6 = maxi ([0.0, 1.0], [([0.01, 1E~10], S.LE, 1.0)])
      val () = checkApproxTol 1.0 "tiny entry beside a larger one" (1E10, #value c6)

      val () = Harness.section "status: near-duplicate rows within tolerance"
      fun nearDup name (a, b, b') =
        let val s = maxi ([1.0, 0.0], [([a, a], S.EQ, b), ([a, a], S.EQ, b')])
        in checkStatus name (S.Optimal, #status s);
           checkVec 1E~4 (name ^ ": point") ([1.0, 0.0], #point s) end
      val () = nearDup "0.01 rows, 1e-8 apart" (0.01, 0.01, 0.01000001)
      val () = nearDup "0.3 rows, 5e-8 apart" (0.3, 0.3, 0.30000005)
      val apart = maxi ([1.0, 0.0], [([0.3, 0.3], S.EQ, 0.3), ([0.3, 0.3], S.EQ, 0.300001)])
      val () = checkStatus "0.3 rows, 1e-6 apart" (S.Infeasible, #status apart)

      val () = Harness.section "status: pivots that cycle through rounding"
      (* Bland's rule never finishes here in floating point, so this is solved
         exactly; it is unbounded: x1 = t, x3 = 10000 t, all others 0. *)
      val cyclic =
        [ ([1E~5, 0.0, ~1.0, 2E~4, 0.0, 0.0], S.LE, 0.0)
        , ([0.0, ~20000.0, 0.0, ~1.0, 200000.0, ~1.0], S.LE, 0.0)
        , ([10000.0, 0.0, ~1.0, 0.0, 0.0, 1.0], S.LE, 200.0)
        , ([0.0, 1000.0, 0.0, 1E~4, 0.0, 1.0], S.LE, 0.0)
        , ([2E~5, ~20000.0, ~1.0, ~0.002, 200.0, ~2E~5], S.LE, 0.0) ]
      val cost = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
      val () = checkStatus "solve" (S.Unbounded, #status (maxi (cost, cyclic)))
      val () = checkStatus "solveMILP"
                 (S.Unbounded, #status (S.solveMILP
                    { problem = { direction = S.Maximize, objective = cost
                                , constraints = List.map row cyclic }
                    , integer = [0] }))
      (* with x1 <= 3 added, max x1 = 3 *)
      val capped = maxi (cost, cyclic @ [([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], S.LE, 3.0)])
      val () = checkStatus "the same with x1 <= 3" (S.Optimal, #status capped)
      val () = checkApproxTol 1E~9 "x1 = 3" (3.0, #value capped)

      val () = Harness.section "status: badly scaled rows"
      (* The first row alone forces x = 0. *)
      val z = maxi ([0.01], [([1E~5], S.LE, 0.0), ([1E4], S.GE, 0.0), ([0.0], S.EQ, 0.0)])
      val () = checkStatus "1e-5 x <= 0 beside 1e4 x >= 0" (S.Optimal, #status z)
      val () = checkVec 0.0 "at x = 0" ([0.0], #point z)
      (* The last row gives x >= y / 20, so the first gives
         y >= 2e-6 / (1e4 - 5e-7) and the cost is 0.1 x + 1e4 y at that point. *)
      val y = 2E~6 / (1E4 - 5E~7)
      val w = maxi ([~0.1, ~1E4], [ ([~1E~5, 1E4], S.GE, 2E~6), ([0.0, 1E~3], S.GE, 0.0)
                                  , ([~2E4, 1E3], S.LE, 0.0) ])
      val () = checkApproxTol 1E~15 "small right-hand side beside large entries"
                 (~ (0.005 * y + 1E4 * y), #value w)
      val () = checkVec 1E~19 "its point" ([y / 20.0, y], #point w)
      (* 1e-5 x <= -2e-8 fails by less than the feasibility tolerance at x = 0 *)
      val near = maxi ([0.0], [([1E~5], S.LE, ~2E~8)])
      val () = checkVec 0.0 "no negative variable" ([0.0], #point near)

      val () = Harness.section "status: non-finite numbers are rejected"
      val inf = Real.posInf
      fun rejects name args =
        Harness.check name
          ((ignore (maxi args); false) handle S.Simplex _ => true | _ => false)
      val () = rejects "NaN coefficient" ([1.0], [([inf - inf], S.LE, 7.0)])
      val () = rejects "infinite right-hand side" ([1.0], [([1.0], S.LE, inf)])
      val () = rejects "infinite objective" ([~inf], [([1.0], S.LE, 1.0)])
    in
      ()
    end
end
