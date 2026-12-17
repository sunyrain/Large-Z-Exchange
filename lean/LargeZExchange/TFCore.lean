import LargeZExchange.Neutral
import LargeZExchange.Expansion
import Mathlib.Analysis.Calculus.MeanValue

/-! From the neutral TF screening estimates to the order-Z term. It
suffices to bound the curvature of H by a multiple of 1/√x. -/

noncomputable section
namespace LargeZExchange.GGA.Neutral
open Set Real MeasureTheory Filter
open scoped Topology

variable (P : Neutral)

theorem lower_on_unit {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) : P.H 1 ≤ P.H x := by
  have ha : AntitoneOn P.H (Ici 0) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := P.D) (convex_Ici _) P.cont_H
    · rw [interior_Ici]
      exact fun r hr => (P.first _ hr).hasDerivWithinAt
    rw [interior_Ici]
    exact fun r hr => P.decreasing _ hr
  exact ha hx.le (mem_Ici.mpr zero_le_one) hx'

/-- At positive radius the neutral TF equation implies the hypothesis
with C = a^(-3/2), since H is at most one. -/
theorem slope_on_unit {C : ℝ} (hc : 0 < C)
    (he : ∀ x : ℝ, 0 < x → P.DD x ≤ C / √x) {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) :
    -P.D x ≤ 2*C - P.D 1 := by
  let f := fun r : ℝ => P.D r - 2*C*√r
  have hd : ∀ r ∈ Ioi (0:ℝ), HasDerivAt f (P.DD r - C/√r) r := by
    intro r hr
    have hr' : 0 < r := hr
    have hp := Real.sqrt_pos.2 hr'
    convert (P.second _ hr').sub ((Real.hasDerivAt_sqrt hr'.ne').const_mul (2*C)) using 1
    field_simp
  have ha : AntitoneOn f (Ioi 0) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun r => P.DD r - C/√r)
      (convex_Ioi _) (fun r hr => (hd r hr).continuousAt.continuousWithinAt)
    · rw [isOpen_Ioi.interior_eq]
      exact fun r hr => (hd r hr).hasDerivWithinAt
    rw [isOpen_Ioi.interior_eq]
    exact fun r hr => sub_nonpos.mpr (he r hr)
  have h := ha hx (mem_Ioi.mpr zero_lt_one) hx'
  simp only [f, sqrt_one] at h
  linarith [show 0 ≤ 2*C*√x by positivity]

variable {P}

theorem origin_bound {B : ℝ} (hb : ∀ x : ℝ, 0 < x → x ≤ 1 → -P.D x ≤ B)
    {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) :
    1 - P.H x ≤ B*x := by
  obtain ⟨c, hc, he⟩ := exists_hasDerivAt_eq_slope P.H P.D hx
    (P.cont_H.mono Icc_subset_Ici_self) (fun t ht => P.first t ht.1)
  rw [P.atZero, sub_zero, eq_div_iff hx.ne'] at he
  linarith only [he, mul_le_mul_of_nonneg_right (hb c hc.1 (hc.2.le.trans hx')) hx.le]

theorem reduced_bound {B : ℝ} (hB : 0 < B) (hb : ∀ x : ℝ, 0 < x → x ≤ 1 → -P.D x ≤ B)
    {x : ℝ} (hx : 0 < x) (hx' : x ≤ 1) :
    P.s x - 1 ≤ ((5*B/P.H 1 + B)/P.H 1)*x := by
  have h := (P.values x hx).1
  have h₁ := (P.values 1 one_pos).1
  have hm := P.lower_on_unit hx hx'
  have hd : P.shape x - 1 ≤ (B/P.H 1)*x := by
    rw [shape, sub_right_comm, sub_self, zero_sub, ← neg_div, div_le_iff₀' h, ← mul_neg]
    exact (mul_le_mul_of_nonneg_left (hb x hx hx') hx.le).trans
      ((le_of_eq (by field_simp : x * B = P.H 1 * (B/P.H 1*x))).trans
        (mul_le_mul_of_nonneg_right hm (by positivity)))
  obtain ⟨hl, hu⟩ := P.shape_range hx
  have hq : P.shape x ^ 2 - 1 ≤ (5*B/P.H 1)*x := by
    have e : P.shape x ^ 2 - 1 ≤ 5*(P.shape x - 1) := by nlinarith
    exact e.trans ((mul_le_mul_of_nonneg_left hd (by norm_num : (0:ℝ) ≤ 5)).trans_eq (by ring))
  rw [s, sub_le_iff_le_add, div_le_iff₀ h]
  have hs := mul_le_mul_of_nonneg_left hm
    (show 0 ≤ ((5*B/P.H 1 + B)/P.H 1)*x by positivity)
  rw [show ((5*B/P.H 1 + B)/P.H 1)*x*P.H 1 = (5*B/P.H 1+B)*x by field_simp] at hs
  linarith only [hs, hq, origin_bound hb hx hx']

/-- No assumption about W or S near zero is needed once the curvature
of H and the neutral profile bounds are given. -/
def tfCore {C : ℝ} (hc : 0 < C) (he : ∀ x : ℝ, 0 < x → P.DD x ≤ C / √x) :
    Core P.profile := by
  let B := 2*C - P.D 1
  have hB : 0 < B := by unfold B; linarith [P.decreasing 1 one_pos]
  have hb : ∀ x : ℝ, 0 < x → x ≤ 1 → -P.D x ≤ B :=
    fun _ hx hx' => P.slope_on_unit hc he hx hx'
  let K := (5*B/P.H 1+B)/P.H 1
  have hh := (P.values 1 one_pos).1
  have hk : 0 < K := by unfold K; positivity
  refine ⟨K+B+256, by positivity, ?_, ?_, ?_⟩
  · intro x hx hx'
    have h := P.profile.screen x hx
    simp only [profile, max_eq_left hx.le] at h ⊢
    have h₁ : P.H x ≤ P.w x := by
      have := (P.shape_range hx).1
      exact le_mul_of_one_le_right (P.values _ hx).1.le (show 1 ≤ P.shape x^2 by nlinarith)
    have h₂ : P.s x - 1 ≤ K*x := reduced_bound hB hb hx hx'
    rw [abs_le]
    constructor <;> linarith [origin_bound hb hx hx', mul_pos hk hx, mul_pos hB hx]
  · intro x hx hx'
    simp only [profile, max_eq_left hx.le]
    have h := (P.shape_range hx).1
    have h₂ : P.s x - 1 ≤ K*x := reduced_bound hB hb hx hx'
    constructor
    · rw [s, le_div_iff₀ (P.values x hx).1]
      nlinarith [(P.values x hx).2]
    linarith [mul_pos hB hx]
  intro x hx
  have hx' := zero_lt_one.trans hx
  have hp := (P.values x hx').1
  simp only [profile, max_eq_left hx'.le, w, s]
  rw [show P.H x * P.shape x ^ 2 * (P.shape x ^ 2 / P.H x) = (P.shape x ^ 2)^2 by field_simp]
  nlinarith [P.shape_sq hx', sq_nonneg (P.shape x)]

/-- The TF equation is used only through the curvature upper bound. -/
theorem curvature {C : ℝ} (hc : 0 < C)
    (h : ∀ x : ℝ, 0 < x → P.DD x = C*P.H x*√(P.H x)/√x) (x : ℝ) (hx : 0 < x) :
    P.DD x ≤ C/√x := by
  have h₁ := (P.values x hx).2
  have h₂ : √(P.H x) ≤ 1 := by simpa using Real.sqrt_le_sqrt h₁
  rw [h x hx]
  exact div_le_div_of_nonneg_right (mul_le_of_le_one_right
    (mul_pos hc (P.values x hx).1).le h₂ |>.trans
      (mul_le_of_le_one_right hc.le h₁)) (by positivity)

theorem energy_expansion {C μ κ b : ℝ} (hc : 0 < C)
    (h : ∀ x : ℝ, 0 < x → P.DD x = C*P.H x*√(P.H x)/√x)
    (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) {Z : ℝ} (hz : 1 ≤ Z) :
    |P.energy μ κ b Z - 81*μ*log Z - offset P.profile (pade hm hk hb)| ≤
      budget (tfCore hc (curvature hc h)) (regularPade hm hk hb) (2*log Z/3) := by
  rw [P.energy_eq hm hk hb]
  simpa only [pade, response_zero] using
    two_term_bound (tfCore hc (curvature hc h)) (regularPade hm hk hb) hz

theorem energy_constant {C μ κ b : ℝ} (hc : 0 < C)
    (h : ∀ x : ℝ, 0 < x → P.DD x = C*P.H x*√(P.H x)/√x)
    (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun Z => P.energy μ κ b Z - 81*μ*log Z) atTop
      (𝓝 (offset P.profile (pade hm hk hb))) := by
  simp_rw [P.energy_eq hm hk hb]
  exact pade_constant (tfCore hc (curvature hc h)) hm hk hb

end LargeZExchange.GGA.Neutral
