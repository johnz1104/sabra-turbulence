import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Basic

/-! One exact time-lattice step of the DT-LES solver (Eqs. 19–21).
This models the shell selection in `run_one` and the clock update in `advance_time`
from `solver/include/sabra/dtles.hpp`.
Index 0 represents shell 1. The proposed duration is independent of how
the turnover time was computed. These invariants do not imply termination. -/

noncomputable section
namespace Research.DTLES

variable {N : ℕ} (τ : Fin (N + 1) → ℝ) (T h : ℝ)

/-- Select the first shell synchronized with the last one. The last shell
itself is always a candidate. -/
def firstShell : Fin (N + 1) :=
  (Finset.univ.filter fun i ↦ τ i = τ (Fin.last N)).min' ⟨Fin.last N, by simp⟩

theorem firstShell_time : τ (firstShell τ) = τ (Fin.last N) := by
  have hm : firstShell τ ∈ Finset.univ.filter (fun i ↦ τ i = τ (Fin.last N)) :=
    Finset.min'_mem _ ⟨Fin.last N, by simp⟩
  exact (Finset.mem_filter.mp hm).2

theorem firstShell_le {j : Fin (N + 1)} (hj : τ j = τ (Fin.last N)) :
    firstShell τ ≤ j := by
  unfold firstShell
  apply Finset.min'_le
  simp [hj]

/-- On an ordered lattice the selected time is minimal, with strict inequality
at every earlier index. This is the tie rule used by the backward scan. -/
theorem firstShell_minimum (hτ : Antitone τ) (j : Fin (N + 1)) :
    τ (firstShell τ) ≤ τ j ∧ (j < firstShell τ → τ (firstShell τ) < τ j) := by
  rw [firstShell_time τ]
  have hmin := hτ (Fin.le_last j)
  exact ⟨hmin, fun hj ↦ lt_of_le_of_ne hmin fun he ↦ hj.not_ge (firstShell_le τ he.symm)⟩

/-- The first shell can advance up to T. Each later shell can advance up
to its predecessor's time. -/
def timeCap (i : Fin (N + 1)) : ℝ :=
  if hi : 0 < i.val then τ ⟨i.val - 1, by omega⟩ else T

/-- Update only the selected time, truncating the proposed duration at the cap. -/
def latticeStep : Fin (N + 1) → ℝ :=
  let i := firstShell τ
  Function.update τ i (min (τ i + h) (timeCap τ T i))

theorem latticeStep_other {j : Fin (N + 1)} (hj : j ≠ firstShell τ) :
    latticeStep τ T h j = τ j :=
  Function.update_of_ne hj _ _

theorem latticeStep_capped (hc : timeCap τ T (firstShell τ) - τ (firstShell τ) ≤ h) :
    latticeStep τ T h (firstShell τ) = timeCap τ T (firstShell τ) := by
  simp [latticeStep, min_eq_right (sub_le_iff_le_add'.mp hc)]

theorem latticeStep_uncapped (hc : h ≤ timeCap τ T (firstShell τ) - τ (firstShell τ)) :
    latticeStep τ T h (firstShell τ) = τ (firstShell τ) + h := by
  simp [latticeStep, min_eq_left (le_sub_iff_add_le'.mp hc)]

/-- A nonnegative proposal preserves both lattice invariants, including
when several neighboring shells share the minimum time. -/
theorem latticeStep_invariants (hτ : Antitone τ) (hT : ∀ i, τ i ≤ T) (hh : 0 ≤ h) :
    Antitone (latticeStep τ T h) ∧ ∀ i, latticeStep τ T h i ≤ T := by
  have progress (i) : τ i ≤ latticeStep τ T h i := by
    by_cases hi : i = firstShell τ
    · subst i
      unfold latticeStep
      simp only [Function.update_self]
      refine le_min (le_add_of_nonneg_right hh) ?_
      unfold timeCap
      split
      · exact hτ (Fin.le_def.mpr (Nat.sub_le _ _))
      · exact hT _
    · exact (latticeStep_other τ T h hi).symm.le
  have bounded : latticeStep τ T h (firstShell τ) ≤ timeCap τ T (firstShell τ) := by
    simp only [latticeStep, Function.update_self]
    exact min_le_right _ _
  constructor
  · intro i j hij
    by_cases hj : j = firstShell τ
    · subst j
      rcases hij.eq_or_lt with he | hl
      · rw [he]
      refine bounded.trans (le_trans ?_ (progress i))
      unfold timeCap
      split
      · exact hτ (Fin.le_def.mpr (Nat.le_sub_one_of_lt (Fin.lt_def.mp hl)))
      · omega
    · rw [latticeStep_other τ T h hj]
      exact (hτ hij).trans (progress i)
  · intro i
    by_cases hi : i = firstShell τ
    · subst i
      apply bounded.trans
      unfold timeCap
      split
      · exact hT _
      · exact le_rfl
    · rw [latticeStep_other τ T h hi]
      exact hT _

end Research.DTLES
