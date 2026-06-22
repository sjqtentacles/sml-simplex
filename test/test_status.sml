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
    in
      ()
    end
end
