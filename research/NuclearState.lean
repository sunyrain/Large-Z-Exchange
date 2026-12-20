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

/-! Selected steps from Nuclear-State.tex. The trace inequality for CAR
states, spectral representation, variational bounds and local regularity
are analytic arguments outside these implications. -/

noncomputable section
namespace NuclearState
open Finset

/-- Both positive terms of the local occupation defect. -/
theorem defect {A : Type*} [Ring A] (G P : A) :
    P*(1-G)*P+(1-P)*G*(1-P) = (G-P)^2+G*(1-G) := by
  noncomm_ring

/-- Simultaneous particle-hole interchange on a pair of modes. -/
theorem reverse_pair (p u v : ℝ) :
    p*(1-u)+(1-p)*v = (1-p)*(1-(1-v))+(1-(1-p))*(1-u) := by
  ring

/-- Conditioning on two commuting number events. -/
theorem clipped {t z x : ℝ} (ht : t ≤ 1/6)
    (hz : 1-3*t ≤ z) (hx : 0 ≤ x) (h : x ≤ t) :
    0 < z ∧ x/z ≤ 2*t := by
  have hp : 0 < z := by linarith
  refine ⟨hp, (div_le_iff₀ hp).mpr ?_⟩
  nlinarith

/-- After the weight cutoff the elementary symmetric functions satisfy
(k+1) a_{k+1} ≤ 2 a_k. Here x_k = √a_k. -/
theorem order_drop (x : ℕ → ℝ) (hx : ∀ i, 0 ≤ x i)
    (h : ∀ i : ℕ, ((i:ℝ)+1)*(x (i+1))^2 ≤ 2*(x i)^2)
    (i : ℕ) : x (i+2) ≤ 6*(x (i+2)-x (i+3)) := by
  have hh := h (i+2)
  push_cast at hh
  have hsq := mul_nonneg (show (0:ℝ) ≤ i by positivity) (sq_nonneg (x (i+3)))
  nlinarith [hx (i+2), hx (i+3), sq_nonneg (6*x (i+3)-5*x (i+2))]

/-- The positive orders of the normal expansion cost at most 7√a₁.
The bound is simultaneous for every finite choice of the mode count. -/
theorem order_sum (x : ℕ → ℝ) (hx : ∀ i, 0 ≤ x i)
    (h : ∀ i : ℕ, ((i:ℝ)+1)*(x (i+1))^2 ≤ 2*(x i)^2)
    (N : ℕ) :
    ∑ i ∈ range (N+1), x (i+1) ≤ 7*x 1 := by
  have h₁ : x 2 ≤ x 1 := by
    have h₂ := h 1
    norm_num at h₂
    nlinarith [hx 1, hx 2]
  have h₃ : ∑ i ∈ range N, x (i+2) ≤
      6*∑ i ∈ range N, (x ((i+1)+2)-x (i+2)) * (-1) := by
    simp only [mul_neg_one, neg_sub]
    rw [mul_sum]
    exact sum_le_sum fun i _ => order_drop x hx h i
  have h₄ : ∑ i ∈ range N, x (i+2) ≤ 6*(x 2-x (N+2)) := by
    simp only [mul_neg_one, sum_neg_distrib] at h₃
    rw [sum_range_sub (fun i => x (i+2))] at h₃
    simpa only [neg_sub, Nat.zero_add] using h₃
  rw [sum_range_succ']
  have h₅ : (∑ i ∈ range N, x (i+1+1)) = ∑ i ∈ range N, x (i+2) := rfl
  rw [h₅]
  norm_num
  linarith [hx (N+2)]

/-- Every pair of orders except the reference scalar, including the
off-diagonal blocks between different number sectors. -/
theorem gram_sum (x : ℕ → ℝ) (hx : ∀ i, 0 ≤ x i)
    (h : ∀ i : ℕ, ((i:ℝ)+1)*(x (i+1))^2 ≤ 2*(x i)^2)
    (N : ℕ) :
    (∑ i ∈ range (N+2), ∑ j ∈ range (N+2), x i * x j) - (x 0)^2 ≤
      14*x 0*x 1+49*(x 1)^2 := by
  simp_rw [← mul_sum, ← sum_mul]
  have h₁ : (∑ i ∈ range (N+2), x i) ≤ x 0 + 7*x 1 := by
    rw [sum_range_succ']
    linarith [order_sum x hx h N]
  have h₂ : 0 ≤ ∑ i ∈ range (N+2), x i := sum_nonneg fun i _ => hx i
  nlinarith [mul_self_le_mul_self h₂ h₁]

/-- Cancellation of the two adjacent first-order radial factor identities. -/
theorem radial_step {r l : ℝ} (hr : 0 < r) (hl : 0 < l) (u a b : ℝ) :
    (l+1)*(((l+1)/r-1/(l+1))*u+b)+l*((-l/r+1/l)*u-a) =
      (2*l+1)*u/r+(l+1)*b-l*a := by
  field_simp
  ring

/-- The remaining term is the contribution of the s-wave. -/
theorem radial_sum (A B : ℕ → ℝ) (u : ℝ)
    (h₀ : A 0 = B 1 - u)
    (h : ∀ i : ℕ, 0 < i → A i = B (i+1) - B i) (N : ℕ) :
    ∑ i ∈ range (N+1), A i = B (N+1)-u := by
  induction N with
  | zero => simp [h₀]
  | succ n =>
    rw [sum_range_succ, ‹∑ i ∈ range (n+1), A i = B (n+1)-u›,
        h (n+1) (by omega)]
    linarith

/-- Derivative of the radial flux for each spectral parameter. -/
theorem radial_flux {r E : ℝ} (hr : 0 < r) {v w : ℝ → ℝ}
    (hv : HasDerivAt v (w r) r)
    (hw : HasDerivAt w (-2*(E+1/r)*v r) r) :
    HasDerivAt (fun s => (w s)^2+2*(E+1/s)*(v s)^2) (-2*(v r)^2/r^2) r := by
  have hd := ((hasDerivAt_const r E).add
    ((hasDerivAt_const r (1:ℝ)).div (hasDerivAt_id' r) hr.ne')).const_mul 2
  convert (hw.pow 2).add (hd.mul (hv.pow 2)) using 1
  simp only [Pi.pow_apply, Pi.add_apply, Pi.div_apply]
  field_simp
  ring

/-- Eigenvalue sign and the allowed loss of mass in the comparison. -/
theorem chemical {mu n z L : ℝ} (h : mu*(n-z) = 0) :
    L-mu*(z-n) = L := by
  linarith

/-- Schur complement projection for the state after detection. The
operator U is the projection onto the span of the evaluation vectors. -/
theorem conditioning {A : Type*} [Ring A] (P U : A)
    (hp : P*P = P) (hu : U*U = U) (hl : P*U = U) (hr : U*P = U) :
    (P-U)*(P-U) = P-U ∧ (P-U)*U = 0 := by
  constructor
  · rw [sub_mul,mul_sub,mul_sub,hp,hu,hl,hr]
    noncomm_ring
  rw [sub_mul,hl,hu,sub_self]

/-- Occupation fluctuation of an integer-valued count, using its ordered
second moment, its mean and a nonnegative variance. -/
theorem ball_deficit {m p : ℝ} (hp : 0 ≤ p) (hv : 0 ≤ p+m-m^2) :
    m^2-p ≤ min m (m^2) := by
  exact le_min (by linarith) (by linarith)

end NuclearState
#print axioms NuclearState.defect
#print axioms NuclearState.reverse_pair
#print axioms NuclearState.clipped
#print axioms NuclearState.order_drop
#print axioms NuclearState.order_sum
#print axioms NuclearState.gram_sum
#print axioms NuclearState.radial_step
#print axioms NuclearState.radial_sum
#print axioms NuclearState.radial_flux
#print axioms NuclearState.chemical
#print axioms NuclearState.conditioning
#print axioms NuclearState.ball_deficit
