(* simplex.sml -- two-phase primal simplex (Bland's rule) + branch-and-bound,
   with an exact solver for the problems that rounding makes doubtful.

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

  val eps = 1E~9
  val epsFeas = 1E~7
  val epsInt = 1E~6

  fun statusToString Optimal = "Optimal"
    | statusToString Unbounded = "Unbounded"
    | statusToString Infeasible = "Infeasible"

  (* Raised inside `solve` when the pivots seem to go round in a cycle. *)
  exception Cycle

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

  (* The solver reads a number within `eps` of zero as zero. That is right for
     rounding noise, which stays far below `eps` while the tableau entries are
     of ordinary size, but not for a small number that is really there. These
     two tests tell when the outcome may be wrong for either reason. *)
  fun unclear x = let val a = Real.abs x in a <= 2.0 * eps andalso a > 1E~12 end
  val large = 1E6

  (* Pivot on entry (r, q): normalise row r, then eliminate column q from every
     other row (including the objective row m). *)
  fun pivot (tab, m, ntot, doubt, r, q) =
    let
      val prow = Array.sub (tab, r)
      val piv = Array.sub (prow, q)
      val ncol = ntot + 1
      val () = Array.modify (fn x => x / piv) prow
      val biggest = Array.foldl (fn (x, b) => Real.max (Real.abs x, b)) 0.0 prow
      val () = if biggest > large then doubt := true else ()
      fun reduce i =
        if i > m then ()
        else
          ( if i <> r then
              let
                val row = Array.sub (tab, i)
                val factor = Array.sub (row, q)
              in
                if Real.abs factor * biggest > large orelse unclear factor
                then doubt := true else ();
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
  fun chooseEntering (tab, m, ntot, doubt, allowed) =
    let
      val obj = Array.sub (tab, m)
      fun go j =
        if j >= ntot then ~1
        else if not (allowed j) then go (j + 1)
        else
          let val x = Array.sub (obj, j) in
            if unclear x then doubt := true else ();
            if x < ~eps then j else go (j + 1)
          end
    in go 0 end

  (* Min-ratio leaving variable, ties broken by smallest basic index (Bland).
     ~1 means the column has no positive entry: unbounded. *)
  fun chooseLeaving (tab, m, ntot, doubt, q, basis) =
    let
      fun go (i, bestRow, bestRatio, bestBasis) =
        if i >= m then bestRow
        else
          let
            val row = Array.sub (tab, i)
            val aij = Array.sub (row, q)
          in
            if unclear aij then doubt := true else ();
            if aij > eps then
              let val ratio = Array.sub (row, ntot) / aij in
                if bestRow >= 0 andalso unclear (ratio - bestRatio)
                then doubt := true else ();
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
     equal ratios as ties, can still make the pivots cycle, so raise Cycle after
     far more pivots than a problem of this size should need. *)
  fun runCore (tab, m, ntot, doubt, basis, allowed) =
    let
      val limit = 10000 + 100 * ntot
      fun loop count =
        let val q = chooseEntering (tab, m, ntot, doubt, allowed) in
          if q < 0 then true
          else
            let val r = chooseLeaving (tab, m, ntot, doubt, q, basis) in
              if r < 0 then false
              else
                ( pivot (tab, m, ntot, doubt, r, q)
                ; Array.update (basis, r, q)
                ; if count < limit then loop (count + 1) else raise Cycle )
            end
        end
    in loop 1 end

  (* ---- The same method in exact arithmetic ----

     A real is a whole number times a power of two, so scaling every row by a
     power of two gives a tableau of integers. It stays one: the entries are
     kept multiplied by a common denominator `den`, the previous pivot, which
     divides every update exactly. *)

  (* x = whole * 2^exp, with the exponent as large as it can be *)
  fun decompose x =
    let
      val { man, exp } = Real.toManExp x
      fun go (y, e) =
        if Real.== (y, Real.realRound y)
        then (Real.toLargeInt IEEEReal.TO_NEAREST y, e)
        else go (y * 2.0, e - 1)
    in go (man, exp) end

  fun shiftLeft (a, k) = IntInf.<< (a, Word.fromInt k)

  (* The integers xs * 2^k for the least k >= 0 that makes them whole, and k. *)
  fun wholeNumbers xs =
    let
      val parts = List.map decompose xs
      val low = List.foldl (fn ((a, e), l) => if a = 0 then l else Int.min (e, l))
                  0 parts
    in (List.map (fn (a, e) => if a = 0 then a else shiftLeft (a, e - low)) parts, ~low) end

  (* The real nearest to a / b * 2^k, for b > 0. *)
  fun quotient (a : IntInf.int, b, k) =
    if a = 0 then 0.0
    else if a < 0 then ~ (quotient (~a, b, k))
    else
      let
        val s = 54 - (IntInf.log2 a - IntInf.log2 b)
        (* 2^53 < q < 2^55; keep at most 53 bits, so that converting is exact *)
        val q = if s >= 0 then shiftLeft (a, s) div b else a div shiftLeft (b, ~s)
        val (q, s) = if q < 18014398509481984 then ((q + 1) div 2, s - 1)
                     else ((q + 2) div 4, s - 2)
      in Real.fromManExp { man = Real.fromLargeInt q, exp = k - s } end

  (* Solve the tableau described by `info`. cost1 and cost2 are the costs of the
     two phases, to be maximised; `vanish` judges the values that phase 1 leaves
     on the artificials. *)
  fun solveExact (info : rowinfo vector, n, ntot, artSet, cost1, cost2, vanish) =
    let
      val m = Vector.length info
      val den = ref (1 : IntInf.int)
      val basis = Array.tabulate (m, fn i => #basic (Vector.sub (info, i)))
      (* a slack or artificial is measured in its row's scaled unit *)
      val unitOf = Array.array (ntot, 0)
      val rows =
        Array.tabulate (m, fn i =>
          let
            val { coeffs, rhs, extras, ... } = Vector.sub (info, i)
            val (whole, k) = wholeNumbers (rhs :: Array.foldr (op ::) [] coeffs)
            val row = Array.array (ntot + 1, 0 : IntInf.int)
          in
            List.app (fn (j, v) => ( Array.update (row, j, if v > 0.0 then 1 else ~1)
                                   ; Array.update (unitOf, j, k) )) extras;
            Array.update (row, ntot, hd whole);
            ignore (List.foldl (fn (a, j) => (Array.update (row, j, a); j + 1)) 0 (tl whole));
            row
          end)
      val none = Array.fromList []
      val obj = ref (none : IntInf.int array)

      fun pivot (r, q) =
        let
          val prow = Array.sub (rows, r)
          val piv = Array.sub (prow, q)
          val sign = if piv < 0 then ~1 else 1
          val divisor = sign * !den
          fun reduce row =
            let val factor = Array.sub (row, q) in
              Array.modifyi
                (fn (j, x) => IntInf.quot (x * piv - factor * Array.sub (prow, j), divisor))
                row
            end
        in
          Array.appi (fn (i, row) => if i = r then () else reduce row) rows;
          reduce (!obj);
          if sign < 0 then Array.modify (fn x => ~x) prow else ();
          den := sign * piv;
          Array.update (basis, r, q)
        end

      (* Bland's rule. The objective value reached, or NONE if unbounded. *)
      fun run (cost, allowed) =
        let
          val scaled = List.tabulate (ntot, fn j => (cost j, Array.sub (unitOf, j)))
          val (whole, k) =
            wholeNumbers (List.map (fn (c, u) => Real.fromManExp { man = c, exp = ~u }) scaled)
          val c = Vector.fromList whole
          fun reduced j =
            Array.foldli
              (fn (i, row, t) => t + Vector.sub (c, Array.sub (basis, i)) * Array.sub (row, j))
              (if j < ntot then ~ (Vector.sub (c, j)) * !den else 0) rows
          val () = obj := Array.tabulate (ntot + 1, reduced)
          fun entering j =
            if j >= ntot then NONE
            else if allowed j andalso Array.sub (!obj, j) < 0 then SOME j
            else entering (j + 1)
          fun leaving q =
            Array.foldli
              (fn (i, row, best) =>
                 let val a = Array.sub (row, q) in
                   if a <= 0 then best
                   else
                     case best of
                       NONE => SOME i
                     | SOME b =>
                         let
                           val brow = Array.sub (rows, b)
                           val d = Array.sub (row, ntot) * Array.sub (brow, q)
                                   - Array.sub (brow, ntot) * a
                         in
                           if d < 0 orelse (d = 0 andalso Array.sub (basis, i)
                                                          < Array.sub (basis, b))
                           then SOME i else best
                         end
                 end)
              NONE rows
          fun loop () =
            case entering 0 of
              NONE => SOME (quotient (Array.sub (!obj, ntot), !den, ~k))
            | SOME q =>
                case leaving q of
                  NONE => NONE
                | SOME r => (pivot (r, q); loop ())
        in loop () end

      fun valueOf j =
        Array.foldli
          (fn (i, row, v) =>
             if Array.sub (basis, i) = j
             then quotient (Array.sub (row, ntot), !den, ~ (Array.sub (unitOf, j)))
             else v)
          0.0 rows

      (* What is left on an artificial is negligible: drop it, then swap the
         artificial for another variable of its row, if there is one. *)
      fun driveOut i =
        if i >= m then ()
        else
          ( if artSet (Array.sub (basis, i)) then
              let
                val row = Array.sub (rows, i)
                fun find j =
                  if j >= ntot then ()
                  else if not (artSet j) andalso Array.sub (row, j) <> 0 then pivot (i, j)
                  else find (j + 1)
              in Array.update (row, ntot, 0); find 0 end
            else ()
          ; driveOut (i + 1) )
      val hasArt = Vector.exists (isSome o #art) info
    in
      if hasArt andalso (ignore (run (cost1, fn _ => true)); not (vanish valueOf))
      then (Infeasible, 0.0, valueOf)
      else
        ( if hasArt then driveOut 0 else ()
        ; case run (cost2, not o artSet) of
            NONE => (Unbounded, 0.0, valueOf)
          | SOME z => (Optimal, z, valueOf) )
    end

  (* `exactSize` is the largest tableau for which a doubtful outcome is worked
     out again exactly, which is far slower. *)
  fun solveWith exactSize (prob : problem) : solution =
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
      val doubt = ref false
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
                    (* what is left there is negligible *)
                    val () = Array.update (row, ntot, 0.0)
                    fun findq j =
                      if j >= ntot then ~1
                      else if (not (artSet j))
                              andalso ( if unclear (Array.sub (row, j)) then doubt := true else ()
                                      ; Real.abs (Array.sub (row, j)) > eps ) then j
                      else findq (j + 1)
                    val q = findq 0
                  in
                    if q >= 0
                    then (pivot (tab, m, ntot, doubt, i, q); Array.update (basis, i, q))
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
      fun artificialsVanish value =
        let
          fun left ({ art = SOME a, rhs, scale, tiny, ... } : rowinfo, (sum, ok)) =
                let val v = value a
                in ( sum + v / scale
                   , ok andalso (not tiny
                                 orelse v <= Real.max (epsFeas, 1E~12 * rhs)) )
                end
            | left (_, acc) = acc
          val (sum, ok) = Vector.foldl left (0.0, true) infoVec
        in ok andalso sum <= epsFeas end

      fun solveReal () =
        if hasArt
           andalso ( setupObjRow artCost
                   ; ignore (runCore (tab, m, ntot, doubt, basis, fn _ => true))
                   ; not (artificialsVanish valueOfVar) )
        then (Infeasible, 0.0, valueOfVar)
        else
          ( if hasArt then driveOutArtificials () else ()
          ; setupObjRow cost2
          ; if runCore (tab, m, ntot, doubt, basis, fn j => not (artSet j))
            then (Optimal, Array.sub (Array.sub (tab, m), ntot), valueOfVar)
            else (Unbounded, 0.0, valueOfVar) )
      fun exact () = (solveExact (infoVec, n, ntot, artSet, artCost, cost2, artificialsVanish))
      val (status, z, value) =
        (let val s = solveReal ()
         in if !doubt andalso m * ntot <= exactSize then exact () else s end)
        handle Cycle => exact ()
    in
      case status of
        Optimal => { status = Optimal, value = sign * z / objScale
                   , point = List.tabulate (n, value) }
      | _ => { status = status, value = 0.0, point = zeros }
    end

  val solve = solveWith 500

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
                  (* keep the total cost of exact solving small *)
                  val sol = solveWith (Int.min (500, 5000 div !nodes)) p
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
