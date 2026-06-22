(* simplex.sml -- two-phase primal simplex (Bland's rule) + branch-and-bound.

   The tableau is a dense (m+1) x (ntot+1) array of reals: the first m rows are
   the constraint rows in canonical form, row m is the objective (reduced-cost)
   row, and the last column (index ntot) is the right-hand side. The objective
   row's last entry tracks the current objective value of the maximisation form
   that the core always solves; minimisation is handled by negating the cost
   vector going in and the value coming out. *)

structure Simplex :> SIMPLEX =
struct
  datatype direction = Maximize | Minimize
  datatype relation = LE | EQ | GE
  type constraint = { coeffs : real list, rel : relation, rhs : real }
  type problem =
    { direction : direction, objective : real list, constraints : constraint list }
  datatype status = Optimal | Unbounded | Infeasible
  type solution = { status : status, value : real, point : real list }

  exception Simplex of string

  val eps = 1E~9
  val epsFeas = 1E~7
  val epsInt = 1E~6

  fun statusToString Optimal = "Optimal"
    | statusToString Unbounded = "Unbounded"
    | statusToString Infeasible = "Infeasible"

  type rowinfo =
    { coeffs : real array, rhs : real, extras : (int * real) list
    , basic : int, art : int option }

  (* Pivot on entry (r, q): normalise row r, then eliminate column q from every
     other row (including the objective row m). *)
  fun pivot (tab, m, ntot, r, q) =
    let
      val prow = Array.sub (tab, r)
      val piv = Array.sub (prow, q)
      val ncol = ntot + 1
      val () = Array.modify (fn x => x / piv) prow
      fun reduce i =
        if i > m then ()
        else
          ( if i <> r then
              let
                val row = Array.sub (tab, i)
                val factor = Array.sub (row, q)
              in
                if Real.abs factor <= eps then ()
                else
                  let
                    fun go j =
                      if j >= ncol then ()
                      else
                        ( Array.update
                            (row, j, Array.sub (row, j) - factor * Array.sub (prow, j))
                        ; go (j + 1) )
                  in go 0 end
              end
            else ()
          ; reduce (i + 1) )
    in reduce 0 end

  (* Bland's rule entering variable: the smallest allowed index whose reduced
     cost is (strictly) negative. ~1 means optimal. *)
  fun chooseEntering (tab, m, ntot, allowed) =
    let
      val obj = Array.sub (tab, m)
      fun go j =
        if j >= ntot then ~1
        else if allowed j andalso Array.sub (obj, j) < ~eps then j
        else go (j + 1)
    in go 0 end

  (* Min-ratio leaving variable, ties broken by smallest basic index (Bland).
     ~1 means the column has no positive entry: unbounded. *)
  fun chooseLeaving (tab, m, ntot, q, basis) =
    let
      fun go (i, bestRow, bestRatio, bestBasis) =
        if i >= m then bestRow
        else
          let
            val row = Array.sub (tab, i)
            val aij = Array.sub (row, q)
          in
            if aij > eps then
              let val ratio = Array.sub (row, ntot) / aij in
                if bestRow < 0 orelse ratio < bestRatio - eps
                   orelse (Real.abs (ratio - bestRatio) <= eps
                           andalso Array.sub (basis, i) < bestBasis)
                then go (i + 1, i, ratio, Array.sub (basis, i))
                else go (i + 1, bestRow, bestRatio, bestBasis)
              end
            else go (i + 1, bestRow, bestRatio, bestBasis)
          end
    in go (0, ~1, 0.0, valOf Int.maxInt) end

  (* Run primal simplex to optimality. true = optimal, false = unbounded. *)
  fun runCore (tab, m, ntot, basis, allowed) =
    let
      fun loop () =
        let val q = chooseEntering (tab, m, ntot, allowed) in
          if q < 0 then true
          else
            let val r = chooseLeaving (tab, m, ntot, q, basis) in
              if r < 0 then false
              else (pivot (tab, m, ntot, r, q); Array.update (basis, r, q); loop ())
            end
        end
    in loop () end

  fun solve (prob : problem) : solution =
    let
      val { direction, objective, constraints } = prob
      val n = length objective
      val m = length constraints
      val zeros = List.tabulate (n, fn _ => 0.0)

      (* Flip a row so the right-hand side is non-negative. *)
      fun normCon ({ coeffs, rel, rhs } : constraint) =
        let
          val c = Array.fromList coeffs
          val () = if Array.length c <> n
                   then raise Simplex "constraint width mismatch" else ()
        in
          if rhs < 0.0 then
            let val rel' = case rel of LE => GE | GE => LE | EQ => EQ in
              (Array.tabulate (n, fn j => ~ (Array.sub (c, j))), rel', ~rhs)
            end
          else (c, rel, rhs)
        end
      val ncons = List.map normCon constraints

      (* Assign slack / surplus / artificial columns after the n originals. *)
      val ntotRef = ref n
      fun fresh () = let val k = !ntotRef in ntotRef := k + 1; k end
      val info : rowinfo list =
        List.map
          (fn (c, rel, rhs) =>
             case rel of
               LE => let val s = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(s, 1.0)]
                       , basic = s, art = NONE } end
             | EQ => let val a = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(a, 1.0)]
                       , basic = a, art = SOME a } end
             | GE => let val su = fresh () val a = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(su, ~1.0), (a, 1.0)]
                       , basic = a, art = SOME a } end)
          ncons
      val ntot = !ntotRef

      val tab = Array.tabulate (m + 1, fn _ => Array.array (ntot + 1, 0.0))
      val basis = Array.array (Int.max (m, 1), 0)
      val infoVec = Vector.fromList info
      val () =
        Vector.appi
          (fn (i, { coeffs, rhs, extras, basic, art = _ }) =>
             let val row = Array.sub (tab, i) in
               Array.appi (fn (j, v) => Array.update (row, j, v)) coeffs;
               List.app (fn (col, v) => Array.update (row, col, v)) extras;
               Array.update (row, ntot, rhs);
               Array.update (basis, i, basic)
             end)
          infoVec
      val artificials =
        Vector.foldr (fn (r, acc) => case #art r of SOME a => a :: acc | NONE => acc)
          [] infoVec
      fun artSet j = List.exists (fn a => a = j) artificials
      val hasArt = not (null artificials)

      (* Make the objective row the canonical reduced-cost row for `cost`. *)
      fun setupObjRow (cost : int -> real) =
        let
          val obj = Array.sub (tab, m)
          fun col j =
            let fun go (i, s) =
                  if i >= m then s
                  else go (i + 1, s + cost (Array.sub (basis, i))
                                        * Array.sub (Array.sub (tab, i), j))
            in go (0, 0.0) end
          fun fill j =
            if j > ntot then ()
            else ( Array.update
                     (obj, j, col j - (if j < ntot then cost j else 0.0))
                 ; fill (j + 1) )
        in fill 0 end

      (* Pivot any artificial that is still basic out of the basis. *)
      fun driveOutArtificials () =
        let
          fun rowLoop i =
            if i >= m then ()
            else
              ( if artSet (Array.sub (basis, i)) then
                  let
                    val row = Array.sub (tab, i)
                    fun findq j =
                      if j >= ntot then ~1
                      else if (not (artSet j))
                              andalso Real.abs (Array.sub (row, j)) > eps then j
                      else findq (j + 1)
                    val q = findq 0
                  in
                    if q >= 0
                    then (pivot (tab, m, ntot, i, q); Array.update (basis, i, q))
                    else ()
                  end
                else ()
              ; rowLoop (i + 1) )
        in rowLoop 0 end

      val objArr = Array.fromList objective
      fun objc j = if j < n then Array.sub (objArr, j) else 0.0
      val sign = case direction of Maximize => 1.0 | Minimize => ~1.0
      fun cost2 j = sign * objc j

      fun valueOfVar j =
        let fun go i =
              if i >= m then 0.0
              else if Array.sub (basis, i) = j
                   then Array.sub (Array.sub (tab, i), ntot)
                   else go (i + 1)
        in go 0 end

      val feasible =
        if not hasArt then true
        else
          ( setupObjRow (fn j => if artSet j then ~1.0 else 0.0)
          ; ignore (runCore (tab, m, ntot, basis, fn _ => true))
          ; let val w = Array.sub (Array.sub (tab, m), ntot) in
              if w < ~epsFeas then false
              else (driveOutArtificials (); true)
            end )
    in
      if not feasible then
        { status = Infeasible, value = 0.0, point = zeros }
      else
        ( setupObjRow cost2
        ; if runCore (tab, m, ntot, basis, fn j => not (artSet j)) then
            let
              val z = Array.sub (Array.sub (tab, m), ntot)
            in
              { status = Optimal, value = sign * z
              , point = List.tabulate (n, valueOfVar) }
            end
          else { status = Unbounded, value = 0.0, point = zeros } )
    end

  fun solveMILP { problem : problem, integer : int list } =
    let
      val dir = #direction problem
      val n = length (#objective problem)
      val zeros = List.tabulate (n, fn _ => 0.0)

      fun firstFractional point =
        let
          fun go [] = NONE
            | go (i :: rest) =
                let
                  val v = List.nth (point, i)
                  val r = Real.realRound v
                in
                  if Real.abs (v - r) > epsInt then SOME (i, v) else go rest
                end
        in go integer end

      fun unitCon (i, rel, rhs) : constraint =
        { coeffs = List.tabulate (n, fn j => if j = i then 1.0 else 0.0)
        , rel = rel, rhs = rhs }

      val best = ref (NONE : (real * real list) option)
      val better =
        case dir of Maximize => (fn (a, b) => a > b)
                  | Minimize => (fn (a, b) => a < b)
      val nodeLimit = 200000
      val nodes = ref 0

      fun bb extra =
        if !nodes > nodeLimit then ()
        else
          ( nodes := !nodes + 1
          ; let
              val p = { direction = dir, objective = #objective problem
                      , constraints = (#constraints problem) @ extra }
              val sol = solve p
            in
              case #status sol of
                Optimal =>
                  let
                    val v = #value sol
                    (* prune: the relaxation bound cannot beat the incumbent *)
                    val prune =
                      case !best of
                        NONE => false
                      | SOME (bv, _) =>
                          (case dir of
                             Maximize => v <= bv + eps
                           | Minimize => v >= bv - eps)
                  in
                    if prune then ()
                    else
                      case firstFractional (#point sol) of
                        NONE =>
                          (case !best of
                             NONE => best := SOME (v, #point sol)
                           | SOME (bv, _) =>
                               if better (v, bv) then best := SOME (v, #point sol)
                               else ())
                      | SOME (i, xv) =>
                          let
                            val f = Real.floor xv
                          in
                            bb (extra @ [unitCon (i, LE, Real.fromInt f)]);
                            bb (extra @ [unitCon (i, GE, Real.fromInt (f + 1))])
                          end
                  end
              | _ => ()
            end )
    in
      bb [];
      case !best of
        NONE => { status = Infeasible, value = 0.0, point = zeros }
      | SOME (v, p) => { status = Optimal, value = v, point = p }
    end
end
