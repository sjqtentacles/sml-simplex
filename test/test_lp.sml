(* test_lp.sml -- linear programs with hand-computed optima.

   1. The textbook resource-allocation LP
        max 3x + 5y  s.t.  x <= 4, 2y <= 12, 3x + 2y <= 18
      has optimum 36 at the vertex (2, 6).
   2. A minimisation with a >= constraint (exercises phase 1 / artificials):
        min 2x + 3y  s.t.  x + y >= 10   ->  20 at (10, 0).
   3. An equality constraint:
        max 2x + y   s.t.  x + y = 4, x <= 2   ->  6 at (2, 2).
   4. A standard two-variable LP with three binding/non-binding rows. *)

structure LpTests =
struct
  open Support

  fun run () =
    let
      val () = Harness.section "lp: max 3x+5y resource allocation (-> 36 at (2,6))"
      val p1 : S.problem =
        { direction = S.Maximize
        , objective = [3.0, 5.0]
        , constraints =
            [ { coeffs = [1.0, 0.0], rel = S.LE, rhs = 4.0 }
            , { coeffs = [0.0, 2.0], rel = S.LE, rhs = 12.0 }
            , { coeffs = [3.0, 2.0], rel = S.LE, rhs = 18.0 } ] }
      val s1 = S.solve p1
      val () = checkStatus "lp1 optimal" (S.Optimal, #status s1)
      val () = checkApprox "lp1 objective = 36" (36.0, #value s1)
      val () = checkVec 1E~9 "lp1 vertex = (2,6)" ([2.0, 6.0], #point s1)

      val () = Harness.section "lp: min 2x+3y s.t. x+y>=10 (-> 20 at (10,0))"
      val p2 : S.problem =
        { direction = S.Minimize
        , objective = [2.0, 3.0]
        , constraints = [ { coeffs = [1.0, 1.0], rel = S.GE, rhs = 10.0 } ] }
      val s2 = S.solve p2
      val () = checkStatus "lp2 optimal" (S.Optimal, #status s2)
      val () = checkApprox "lp2 objective = 20" (20.0, #value s2)
      val () = checkVec 1E~9 "lp2 vertex = (10,0)" ([10.0, 0.0], #point s2)

      val () = Harness.section "lp: max 2x+y s.t. x+y=4, x<=2 (-> 6 at (2,2))"
      val p3 : S.problem =
        { direction = S.Maximize
        , objective = [2.0, 1.0]
        , constraints =
            [ { coeffs = [1.0, 1.0], rel = S.EQ, rhs = 4.0 }
            , { coeffs = [1.0, 0.0], rel = S.LE, rhs = 2.0 } ] }
      val s3 = S.solve p3
      val () = checkStatus "lp3 optimal" (S.Optimal, #status s3)
      val () = checkApprox "lp3 objective = 6" (6.0, #value s3)
      val () = checkVec 1E~9 "lp3 vertex = (2,2)" ([2.0, 2.0], #point s3)

      val () = Harness.section "lp: max x+2y s.t. x+y<=4, x+3y<=6 (-> 5 at (3,1))"
      (* corner of x+y<=4 and x+3y<=6 is (3,1); objective x+2y = 5 there. *)
      val p4 : S.problem =
        { direction = S.Maximize
        , objective = [1.0, 2.0]
        , constraints =
            [ { coeffs = [1.0, 1.0], rel = S.LE, rhs = 4.0 }
            , { coeffs = [1.0, 3.0], rel = S.LE, rhs = 6.0 } ] }
      val s4 = S.solve p4
      val () = checkStatus "lp4 optimal" (S.Optimal, #status s4)
      val () = checkApprox "lp4 objective = 5" (5.0, #value s4)
      val () = checkVec 1E~9 "lp4 vertex = (3,1)" ([3.0, 1.0], #point s4)

      val () = Harness.section "lp: feasibility of optimum (constraints satisfied)"
      val x = List.nth (#point s1, 0)
      val y = List.nth (#point s1, 1)
      val () = Harness.check "lp1 satisfies x<=4" (x <= 4.0 + eps)
      val () = Harness.check "lp1 satisfies 2y<=12" (2.0 * y <= 12.0 + eps)
      val () = Harness.check "lp1 satisfies 3x+2y<=18" (3.0 * x + 2.0 * y <= 18.0 + eps)
      val () = Harness.check "lp1 satisfies x,y>=0" (x >= ~eps andalso y >= ~eps)
    in
      ()
    end
end
