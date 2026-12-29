import Research.DTLES.Pair

noncomputable section
namespace Research.DTLES
open Complex
open scoped ComplexConjugate

private theorem normSq_change (x y : ℂ) :
    normSq y - normSq x = (conj (x + y) * ((x + y) - 2 * x)).re := by
  simp [normSq_apply, mul_re, mul_im]
  ring

private theorem midpoint_cancellation (dt : ℝ) (al be p r : ℂ) :
    (conj p * (pairA dt * (al * conj r + conj be * r)) +
      conj r * (pairA dt * (be * p - al * conj p))).re = 0 := by
  -- The al terms cancel, leaving the imaginary pairA times the real sum z + conj z.
  let z := conj r * be * p
  calc
    _ = (pairA dt * (z + conj z)).re := by
      apply congrArg Complex.re
      simp only [z, map_mul, conj_conj]
      ring
    _ = 0 := by simp [pairA, mul_re]

/-- The implicit pair step preserves the sum of squared moduli before damping or noise. -/
theorem implicitPair_energy (dt : ℝ) (al be u v : ℂ) :
    let out := implicitPair dt al be u v
    normSq out.1 + normSq out.2 = normSq u + normSq v := by
  let out := implicitPair dt al be u v
  let p := u + out.1
  let r := v + out.2
  obtain ⟨hp, hr⟩ := implicitPair_midpoint dt al be u v
  have h : normSq out.1 - normSq u + (normSq out.2 - normSq v) = 0 := by
    rw [normSq_change, normSq_change, ← add_re]
    change (conj p * (p - 2 * u) + conj r * (r - 2 * v)).re = 0
    rw [show p - 2 * u = pairA dt * (al * conj r + conj be * r) from
          sub_eq_iff_eq_add'.mpr hp,
        show r - 2 * v = pairA dt * (be * p - al * conj p) from
          sub_eq_iff_eq_add'.mpr hr]
    exact midpoint_cancellation dt al be p r
  apply sub_eq_zero.mp
  rw [add_sub_add_comm]
  exact h

/-- The boundary check in `sabra::dtles::implicit_pair` skips a nonexistent upper neighbor. -/
def pairStep (n N : ℕ) (dt : ℝ) (al be u v : ℂ) : ℂ × ℂ :=
  if n = N then (u, v) else implicitPair dt al be u v

/-- At the cutoff the implicit update leaves the final physical shell unchanged. -/
theorem pairStep_last (N : ℕ) (dt : ℝ) (al be u v : ℂ) :
    (pairStep N N dt al be u v).1 = u := by
  simp [pairStep]

end Research.DTLES
