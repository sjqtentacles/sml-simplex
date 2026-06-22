(* support.sml -- shared helpers for the sml-simplex tests.

   Optimal objective values and vertices are floating point, so the suite
   compares against hand-computed optima through an explicit epsilon (`approx`)
   rather than string or structural equality (`Real.toString` differs between
   MLton and Poly/ML). A LP whose optimum is an exact vertex of an
   integer-coefficient polytope is recovered to a tight tolerance, so `eps`
   (1e-9) pins the reference vectors; looser checks pass their own tolerance. *)

structure Support =
struct
  structure S = Simplex

  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* Compare two real vectors elementwise to a tolerance. *)
  fun vecApprox tol (xs, ys) =
    length xs = length ys
    andalso ListPair.all (fn (a, b) => Real.abs (a - b) <= tol) (xs, ys)

  fun checkVec tol name (expected, actual) =
    Harness.check name (vecApprox tol (expected, actual))

  fun checkStatus name (expected : S.status, actual : S.status) =
    Harness.checkString name (S.statusToString expected, S.statusToString actual)
end
