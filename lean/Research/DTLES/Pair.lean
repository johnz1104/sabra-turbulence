import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Exact midpoint pair in `sabra::dtles::implicit_pair` (Mailybaev, Eqs. 22 and 57).
The adjacent states are `u`, `v`. The two outer shells enter only through the
coefficients `al = 2 k_{n+1} u_{n+2}` and `be = k_n u_{n-1}`. -/

noncomputable section
namespace Research.DTLES
open Complex
open scoped ComplexConjugate

/-- Imaginary step factor in the two midpoint equations. -/
def pairA (dt : ℝ) : ℂ := I * dt / 4

/-- Real coefficient of the first midpoint sum after eliminating the second. -/
def pairS (dt : ℝ) (al be : ℂ) : ℝ :=
  1 + dt ^ 2 * (normSq al + normSq be) / 16

/-- Coefficient of the conjugated midpoint sum in the reduced equation. -/
def pairW (dt : ℝ) (al be : ℂ) : ℂ :=
  (dt : ℂ) ^ 2 * al * conj be / 8

/-- Right-hand side of the reduced equation for the first midpoint sum. -/
def pairC₀ (dt : ℝ) (al be u v : ℂ) : ℂ :=
  2 * u + 2 * pairA dt * (al * conj v + conj be * v)

/-- The determinant is strictly positive even with zero step or vanishing outer shells. -/
theorem pair_denominator_pos (dt : ℝ) (al be : ℂ) :
    0 < pairS dt al be ^ 2 - normSq (pairW dt al be) := by
  have ha := normSq_nonneg al
  have hb := normSq_nonneg be
  calc
    0 < 1 + dt ^ 2 * (normSq al + normSq be) / 8 +
        (dt ^ 2 * (normSq al - normSq be) / 16) ^ 2 := by positivity
    _ = _ := by
      simp only [pairS, pairW, normSq_div, normSq_mul, normSq_conj, map_pow,
        normSq_ofReal, normSq_ofNat]
      ring

/-- Invert the real-linear equation coupling a midpoint sum to its conjugate. -/
def solveConjugate (s : ℝ) (w c : ℂ) : ℂ :=
  (s * c + w * conj c) / ((s ^ 2 - normSq w : ℝ) : ℂ)

private theorem solveConjugate_spec (s : ℝ) (w c : ℂ) (h : 0 < s ^ 2 - normSq w) :
    s * solveConjugate s w c - w * conj (solveConjugate s w c) = c := by
  simp only [solveConjugate, map_div₀, map_add, map_mul, conj_ofReal, conj_conj,
    ← mul_div_assoc, ← sub_div]
  apply (div_eq_iff (ofReal_ne_zero.mpr h.ne')).mpr
  rw [ofReal_sub, ofReal_pow, normSq_eq_conj_mul_self]
  ring

/-- Sum of the old and updated values of shell n. -/
def pairP (dt : ℝ) (al be u v : ℂ) : ℂ :=
  solveConjugate (pairS dt al be) (pairW dt al be) (pairC₀ dt al be u v)

/-- Sum of the old and updated values of shell n+1, given the first sum p. -/
def pairR (dt : ℝ) (al be v p : ℂ) : ℂ :=
  2 * v + pairA dt * (be * p - al * conj p)

/-- Recover the two updated shells by subtracting the old states from the midpoint sums. -/
def implicitPair (dt : ℝ) (al be u v : ℂ) : ℂ × ℂ :=
  let p := pairP dt al be u v
  (p - u, pairR dt al be v p - v)

private theorem eliminate_second (dt : ℝ) (al be u v p : ℂ) :
    p - (2 * u + pairA dt * (al * conj (pairR dt al be v p) +
      conj be * pairR dt al be v p)) =
    pairS dt al be * p - pairW dt al be * conj p - pairC₀ dt al be u v := by
  simp only [pairR, pairS, pairW, pairC₀, pairA, map_add, map_mul, map_sub, map_div₀,
    map_ofNat, conj_I, conj_ofReal, conj_conj, ofReal_add, ofReal_div, ofReal_mul,
    ofReal_pow, ofReal_one, ofReal_ofNat, normSq_eq_conj_mul_self]
  ring_nf
  rw [I_sq]
  ring

/-- The closed form satisfies both implicit midpoint equations (Eq. 22). -/
theorem implicitPair_midpoint (dt : ℝ) (al be u v : ℂ) :
    let out := implicitPair dt al be u v
    let p := u + out.1
    let r := v + out.2
    p = 2 * u + pairA dt * (al * conj r + conj be * r) ∧
    r = 2 * v + pairA dt * (be * p - al * conj p) := by
  simp only [implicitPair, add_sub_cancel]
  refine ⟨?_, rfl⟩
  rw [← sub_eq_zero, eliminate_second, sub_eq_zero]
  exact solveConjugate_spec _ _ _ (pair_denominator_pos dt al be)

end Research.DTLES
