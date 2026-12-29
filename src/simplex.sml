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
  exception NodeLimit of (real * real list) option
  exception PivotLimit

  val eps = 1E~9
  val epsFeas = 1E~7
  val epsInt = 1E~6

  fun statusToString Optimal = "Optimal"
    | statusToString Unbounded = "Unbounded"
    | statusToString Infeasible = "Infeasible"

  type rowinfo =
    { coeffs : real array, rhs : real, extras : (int * real) list
    , basic : int, art : int option
    , scale : real, tiny : bool }

  fun maxAbs xs = List.foldl (fn (x, m) => Real.max (Real.abs x, m)) 0.0 xs

  (* The tolerances are absolute, so a row or cost vector whose entries are all
     small would be read as zero. This is the smallest power of two, at least
     1, that brings the largest entry `big` up to 1; multiplying by it is
     exact. `other` is a further number to be multiplied (the right-hand side),
     which must not overflow. *)
  fun scaleFor (big, other) =
    let
      val cap = 1E290
      fun go s =
        if big * s >= 1.0 orelse s > cap orelse Real.abs other * s > cap then s
        else go (s * 2.0)
    in if big > 0.0 then go 1.0 else 1.0 end

  fun checkFinite ({ objective, constraints, ... } : problem) =
    let
      fun ok x = Real.isFinite x orelse raise Simplex "non-finite coefficient"
      fun okRow ({ coeffs, rhs, ... } : constraint) =
        List.all ok coeffs andalso ok rhs
    in ignore (List.all ok objective andalso List.all okRow constraints) end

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
    in go (0, ~1, 0.0, 0) end

  (* Run primal simplex to optimality. true = optimal, false = unbounded.
     Bland's rule ends in exact arithmetic, but rounding, or treating nearly
     equal ratios as ties, can still make the pivots cycle, so give up after far
     more pivots than a problem of this size should need. *)
  fun runCore (tab, m, ntot, basis, allowed) =
    let
      val limit = 100000 + 100 * ntot
      fun loop count =
        let val q = chooseEntering (tab, m, ntot, allowed) in
          if q < 0 then true
          else
            let val r = chooseLeaving (tab, m, ntot, q, basis) in
              if r < 0 then false
              else
                ( pivot (tab, m, ntot, r, q)
                ; Array.update (basis, r, q)
                ; if count < limit then loop (count + 1) else raise PivotLimit )
            end
        end
    in loop 1 end

  fun solve (prob : problem) : solution =
    let
      val () = checkFinite prob
      val { direction, objective, constraints } = prob
      val n = length objective
      val m = length constraints
      val zeros = List.tabulate (n, fn _ => 0.0)

      (* Scale a row up if its coefficients are small, and flip it so the
         right-hand side is non-negative. *)
      fun normCon ({ coeffs, rel, rhs } : constraint) =
        let
          (* only a row with an entry the pivots would read as zero is scaled *)
          fun lost a = Real.abs a <= eps andalso Real.abs a > 0.0
          val big = maxAbs coeffs
          val tiny = big <= eps andalso big > 0.0
          val scale = if List.exists lost coeffs then scaleFor (big, rhs) else 1.0
          val rhs = rhs * scale
          val c = Array.fromList (List.map (fn a => a * scale) coeffs)
          val () = if Array.length c <> n
                   then raise Simplex "constraint width mismatch" else ()
        in
          if rhs < 0.0 then
            let val rel' = case rel of LE => GE | GE => LE | EQ => EQ in
              (Array.tabulate (n, fn j => ~ (Array.sub (c, j))), rel', ~rhs, scale, tiny)
            end
          else (c, rel, rhs, scale, tiny)
        end
      val ncons = List.map normCon constraints

      (* Assign slack / surplus / artificial columns after the n originals. *)
      val ntotRef = ref n
      fun fresh () = let val k = !ntotRef in ntotRef := k + 1; k end
      val info : rowinfo list =
        List.map
          (fn (c, rel, rhs, scale, tiny) =>
             case rel of
               LE => let val s = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(s, 1.0)]
                       , basic = s, art = NONE, scale = scale, tiny = tiny } end
             | EQ => let val a = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(a, 1.0)]
                       , basic = a, art = SOME a, scale = scale, tiny = tiny } end
             | GE => let val su = fresh () val a = fresh () in
                       { coeffs = c, rhs = rhs, extras = [(su, ~1.0), (a, 1.0)]
                       , basic = a, art = SOME a, scale = scale, tiny = tiny } end)
          ncons
      val ntot = !ntotRef

      val tab = Array.tabulate (m + 1, fn _ => Array.array (ntot + 1, 0.0))
      val basis = Array.array (Int.max (m, 1), 0)
      val infoVec = Vector.fromList info
      val () =
        Vector.appi
          (fn (i, { coeffs, rhs, extras, basic, art = _, scale = _, tiny = _ }) =>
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

      val objScale = scaleFor (maxAbs objective, 0.0)
      val objArr = Array.fromList (List.map (fn c => c * objScale) objective)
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

      (* Phase 1 minimises the artificials in the caller's units, except that a
         tiny row counts as scaled so that it is not ignored. *)
      val artCosts =
        Vector.foldr
          (fn ({ art = SOME a, scale, tiny, ... } : rowinfo, acc) =>
                (a, if tiny then ~1.0 else ~1.0 / scale) :: acc
            | (_, acc) => acc)
          [] infoVec
      fun artCost j =
        case List.find (fn (a, _) => a = j) artCosts of
          SOME (_, c) => c
        | NONE => 0.0

      (* Phase 1 succeeds if what is left on the artificials is negligible in the
         units of the caller's rows. Where that says nothing, for a row whose
         coefficients are all tiny, compare with its scaled right-hand side. *)
      fun artificialsVanish () =
        if not (Vector.exists #tiny infoVec) then
          Array.sub (Array.sub (tab, m), ntot) >= ~epsFeas
        else
          let
            fun left ({ art = SOME a, rhs, scale, tiny, ... } : rowinfo, (sum, ok)) =
                  let val v = valueOfVar a
                  in ( sum + v / scale
                     , ok andalso (not tiny
                                   orelse v <= Real.max (epsFeas, 1E~12 * rhs)) )
                  end
              | left (_, acc) = acc
            val (sum, ok) = Vector.foldl left (0.0, true) infoVec
          in ok andalso sum <= epsFeas end

      val feasible =
        if not hasArt then true
        else
          ( setupObjRow artCost
          ; ignore (runCore (tab, m, ntot, basis, fn _ => true))
          ; artificialsVanish () andalso (driveOutArtificials (); true) )
    in
      if not feasible then
        { status = Infeasible, value = 0.0, point = zeros }
      else
        ( setupObjRow cost2
        ; if runCore (tab, m, ntot, basis, fn j => not (artSet j)) then
            let
              val z = Array.sub (Array.sub (tab, m), ntot)
            in
              { status = Optimal, value = sign * z / objScale
              , point = List.tabulate (n, valueOfVar) }
            end
          else { status = Unbounded, value = 0.0, point = zeros } )
    end

  (* True if an equality over integer variables only, with whole coefficients,
     has a right-hand side that no integer point reaches: it must be a multiple
     of their greatest common divisor. Branching cannot prove this when the
     variables are unbounded. The margin covers the solver's own tolerances. *)
  fun noIntegerPoint ({ constraints, ... } : problem, integer) =
    let
      val limit = 1E15
      fun gcd (a : LargeInt.int, b) = if b = 0 then a else gcd (b, a mod b)
      fun impossible ({ coeffs, rel, rhs } : constraint) =
        let
          val cols = ListPair.zip (coeffs, List.tabulate (length coeffs, fn j => j))
          fun usable (a, j) =
            Real.== (a, 0.0)
            orelse (Real.== (a, Real.realRound a) andalso Real.abs a <= limit
                    andalso List.exists (fn i => i = j) integer)
          fun toLarge a = Real.toLargeInt IEEEReal.TO_NEAREST (Real.abs a)
        in
          rel = EQ andalso Real.abs rhs <= limit andalso List.all usable cols
          andalso
            let
              val g = Real.fromLargeInt
                        (List.foldl (fn (a, d) => gcd (toLarge a, d)) 0 coeffs)
              val sum = List.foldl (fn (a, t) => t + Real.abs a) 0.0 coeffs
            in
              g > 0.0
              andalso Real.abs (rhs - g * Real.realRound (rhs / g))
                        > epsFeas + epsInt * sum
            end
        end
    in List.exists impossible constraints end

  fun solveMILPLimit maxNodes { problem : problem, integer : int list } =
    let
      val () = checkFinite problem
      val dir = #direction problem
      val n = length (#objective problem)
      val zeros = List.tabulate (n, fn _ => 0.0)
      val () =
        if List.all (fn i => i >= 0 andalso i < n) integer then ()
        else raise Simplex "integer index out of range"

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

      (* Branch bounds are kept as (variable, relation, bound), at most one per
         variable and relation: a deeper branch is always tighter, so it
         replaces the earlier row instead of growing the tableau. *)
      fun tighten (bounds, b as (i, rel, _)) =
        List.filter (fn (i', rel', _) => not (i' = i andalso rel' = rel)) bounds @ [b]
      fun unitCon (i, rel, rhs) : constraint =
        { coeffs = List.tabulate (n, fn j => if j = i then 1.0 else 0.0)
        , rel = rel, rhs = rhs }

      val better =
        case dir of Maximize => (fn (a, b) => a > b)
                  | Minimize => (fn (a, b) => a < b)

      (* Search for the best integer point under `objective`. *)
      fun search objective =
        let
          val best = ref (NONE : (real * real list) option)
          val unbounded = ref false
          val nodes = ref 0
          val tol = eps / scaleFor (maxAbs objective, 0.0)

          fun bb bounds =
            if !nodes >= maxNodes then raise NodeLimit (!best)
            else
              ( nodes := !nodes + 1
              ; let
                  val p = { direction = dir, objective = objective
                          , constraints =
                              (#constraints problem) @ List.map unitCon bounds }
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
                                 Maximize => v <= bv + tol
                               | Minimize => v >= bv - tol)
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
                              (* real arithmetic: xv can exceed the int range *)
                              let
                                val f = Real.realFloor xv
                                (* A bound that is already there was broken by
                                   rounding: the child would be this very node. *)
                                fun branch (b as (_, rel, k)) =
                                  if List.exists
                                       (fn (i', rel', k') =>
                                          i' = i andalso rel' = rel andalso Real.== (k', k))
                                       bounds
                                  then ()
                                  else bb (tighten (bounds, b))
                              in
                                branch (i, LE, f);
                                branch (i, GE, f + 1.0)
                              end
                      end
                    (* branching only adds rows, so only the root can be unbounded *)
                  | Unbounded => unbounded := true
                  | Infeasible => ()
                end )
        in
          bb [];
          (!unbounded, !best)
        end
      fun without status = { status = status, value = 0.0, point = zeros }
    in
      if List.all (fn { coeffs, ... } => length coeffs = n) (#constraints problem)
         andalso noIntegerPoint (problem, integer)
      then without Infeasible
      else
      case search (#objective problem) of
        (false, NONE) => without Infeasible
      | (false, SOME (v, p)) => { status = Optimal, value = v, point = p }
      | (true, _) =>
          (* The relaxation is unbounded, so the integer program is too, unless
             it has no integer point at all: look for one under a zero cost. *)
          let
            val feasible =
              isSome (#2 (search zeros)) handle NodeLimit (SOME _) => true
          in without (if feasible then Unbounded else Infeasible) end
    end

  val solveMILP = solveMILPLimit 200000
end
