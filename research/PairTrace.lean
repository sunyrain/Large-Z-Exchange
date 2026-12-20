import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite algebra in Pair-Trace.tex. The strict sign calculation below
checks a finite symmetric projection model. It does not formalize the
regularity, trace norm limit or measure argument for the atomic kernel. -/

noncomputable section
namespace PairTrace
open Finset

variable {ι : Type*} [Fintype ι]

def flow (p : ι → ι → ℝ) (g : ι → ℝ) (i j : ι) : ℝ :=
  (p i j)^2 * (g i - g j) * g i

omit [Fintype ι] in
theorem edge (p : ι → ι → ℝ) (g : ι → ℝ)
    (sym : ∀ i j, p i j = p j i) (i j : ι) :
    (p i j)^2 * (g i - g j)^2 = flow p g i j + flow p g j i := by
  unfold flow
  rw [sym j i]
  ring

theorem row (p : ι → ι → ℝ) (g : ι → ℝ)
    (proj : ∀ i, ∑ j, (p i j)^2 = p i i) (i : ι) :
    ∑ j, flow p g i j =
      (p i i * g i - ∑ j, (p i j)^2 * g j) * g i := by
  unfold flow
  rw [← sum_mul, ← proj i]
  congr 1
  rw [sum_mul, ← sum_sub_distrib]
  apply sum_congr rfl
  intro j _
  ring

theorem dirichlet (p : ι → ι → ℝ) (g : ι → ℝ)
    (sym : ∀ i j, p i j = p j i)
    (proj : ∀ i, ∑ j, (p i j)^2 = p i i) :
    ∑ i, ∑ j, (p i j)^2 * (g i - g j)^2 =
      2 * ∑ i, (p i i * g i - ∑ j, (p i j)^2 * g j) * g i := by
  have flip : (∑ i, ∑ j, flow p g j i) = ∑ i, ∑ j, flow p g i j :=
    sum_comm
  simp_rw [edge p g sym, sum_add_distrib]
  rw [flip, ← two_mul]
  simp_rw [row p g proj]

theorem strict_edge (p : ι → ι → ℝ) (g : ι → ℝ)
    (i j : ι) (hp : p i j ≠ 0) (hg : g i ≠ g j) :
    0 < ∑ k, ∑ l, (p k l)^2 * (g k - g l)^2 := by
  apply sum_pos'
  · intro k _
    exact sum_nonneg fun l _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)
  · refine ⟨i, mem_univ _, ?_⟩
    apply sum_pos'
    · intro l _
      exact mul_nonneg (sq_nonneg _) (sq_nonneg _)
    · exact ⟨j, mem_univ _, mul_pos (sq_pos_of_ne_zero hp)
        (sq_pos_of_ne_zero (sub_ne_zero.mpr hg))⟩

theorem generator_nonzero (p : ι → ι → ℝ) (g : ι → ℝ)
    (sym : ∀ i j, p i j = p j i)
    (proj : ∀ i, ∑ j, (p i j)^2 = p i i)
    (i j : ι) (hp : p i j ≠ 0) (hg : g i ≠ g j) :
    ¬ ∀ k, p k k * g k = ∑ l, (p k l)^2 * g l := by
  intro h
  have hh := strict_edge p g i j hp hg
  rw [dirichlet p g sym proj] at hh
  simp [h] at hh

theorem gram_square (g h : ι → ℝ) :
    ∑ i, ∑ j, g i * (-2 * h i * h j) * g j =
      -2 * (∑ i, g i * h i)^2 := by
  rw [pow_two, ← mul_assoc, mul_sum]
  apply sum_congr rfl
  intro i _
  rw [mul_sum, sum_mul]
  apply sum_congr rfl
  intro j _
  ring

theorem gram_negative (g h : ι → ℝ) (ne : ∑ i, g i * h i ≠ 0) :
    ∑ i, ∑ j, g i * (-2 * h i * h j) * g j < 0 := by
  rw [gram_square]
  exact mul_neg_of_neg_of_pos (by norm_num) (sq_pos_of_ne_zero ne)

theorem contact_sign {x y e d : ℝ} (herr : x - y ≤ e)
    (hy : y ≤ -2*d) (he : e ≤ d) : x ≤ -d := by
  linarith

/-- Powers use h = Z^(-1/18), before harmless logarithms. -/
theorem three_fields (h : ℝ) : h^6 * h^15 = h^18 * h^3 := by
  ring

theorem low_triple {h : ℝ} (hh : h ≠ 0) :
    h^18 / h^3 = h^15 := by
  field_simp

theorem high_count {h : ℝ} (hh : h ≠ 0) :
    h^6 * (1 / h^6) = 1 := by
  field_simp

theorem trace_middle {h : ℝ} (hh : h ≠ 0) :
    h^2 * h + h^4 / h = 2*h^3 := by
  field_simp
  ring

theorem kernel_balance {h : ℝ} (hh : h ≠ 0) :
    h^3 + (1 / h^3)*h^6 + (1 / h^3)^2*h^12 =
      2*h^3 + h^6 := by
  field_simp
  ring

theorem neglected_square {h : ℝ} (hh : h ≠ 0) :
    (h^12)^2 / h^18 = h^6 := by
  field_simp

/-- Double contractions give exactly the determinant. Every other
summand ends with one or both hole annihilators. -/
theorem two_contractions {A : Type*} [Ring A] (P Q G F α β γ δ : A)
    (qg : Q*G+G*Q=α) (pg : P*G+G*P=β) (qf : Q*F+F*Q=γ)
    (pf : P*F+F*P=δ) (ca : P*α=α*P) (cg : P*γ=γ*P) :
    P*Q*G*F = α*δ-β*γ - α*F*P + β*F*Q + G*γ*P - G*δ*Q + G*F*P*Q := by
  calc
    P*Q*G*F = P*(Q*G+G*Q)*F - (P*G+G*P)*Q*F + G*P*(Q*F+F*Q)
          - G*(P*F+F*P)*Q + G*F*P*Q := by noncomm_ring
    _ = α*P*F - β*Q*F + G*γ*P - G*δ*Q + G*F*P*Q := by
      rw [qg, pg, qf, pf, ca, mul_assoc G P γ, cg, ← mul_assoc G γ P]
    _ = _ := by
      rw [← pf, ← qf]
      noncomm_ring

end PairTrace
#print axioms PairTrace.edge
#print axioms PairTrace.row
#print axioms PairTrace.dirichlet
#print axioms PairTrace.strict_edge
#print axioms PairTrace.generator_nonzero
#print axioms PairTrace.gram_square
#print axioms PairTrace.gram_negative
#print axioms PairTrace.contact_sign
#print axioms PairTrace.three_fields
#print axioms PairTrace.low_triple
#print axioms PairTrace.high_count
#print axioms PairTrace.trace_middle
#print axioms PairTrace.kernel_balance
#print axioms PairTrace.neglected_square
#print axioms PairTrace.two_contractions
