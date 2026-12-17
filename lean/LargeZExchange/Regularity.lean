import LargeZExchange.Radial

/-! Two moduli of continuity for the response. The first controls small
absolute displacements. The second is uniform under a relative change of
the argument, including the saturation region. -/

noncomputable section
namespace LargeZExchange.GGA
open Real

structure Regular (R : Response) where
  K : ℝ
  pos : 0 < K
  absolute : ∀ p q, 0 ≤ p → p ≤ q → |R.g q - R.g p| ≤ K*(q-p)
  relative : ∀ p s, 0 ≤ p → 1 ≤ s → |R.g (p*s) - R.g p| ≤ K*(s-1)

theorem Regular.origin {R : Response} (T : Regular R) {p : ℝ} (hp : 0 ≤ p) :
    |R.g p - R.g 0| ≤ T.K * p := by
  simpa using T.absolute 0 p le_rfl hp

def rat (μ b t : ℝ) := μ*(1+b*t)/(1+t+b*t^2)

variable {μ κ b t u : ℝ}

theorem rat_diff (hb : 0 ≤ b) (ht : 0 ≤ t) (hu : 0 ≤ u) :
    rat μ b u - rat μ b t =
      (μ*b*(u-t) - rat μ b t*((u-t)*(1+b*(t+u))))/(1+u+b*u^2) := by
  unfold rat
  have ht' : 0 < 1+t+b*t^2 := by positivity
  have hu' : 0 < 1+u+b*u^2 := by positivity
  field_simp
  ring

theorem rat_range (hm : 0 < μ) (hb : 0 ≤ b) (ht : 0 ≤ t) :
    0 ≤ rat μ b t ∧ rat μ b t ≤ μ*(1+b) := by
  unfold rat
  refine ⟨by positivity, ?_⟩
  rw [div_le_iff₀ (by positivity)]
  have h : 0 ≤ μ*(b+t+(1+b)*b*t^2) := by positivity
  linarith

def modulus (μ b : ℝ) := μ*b + μ*(1+b)*(2+2*b)

theorem rat_absolute (hm : 0 < μ) (hb : 0 ≤ b) (ht : 0 ≤ t) (hu : t ≤ u) :
    |rat μ b u - rat μ b t| ≤ modulus μ b*(u-t) := by
  have hu' := ht.trans hu
  have hd : 0 < 1+u+b*u^2 := by positivity
  have h₁ : 1 ≤ 1+u+b*u^2 := by nlinarith [show 0 ≤ b*u^2 by positivity]
  have h₂ : 1+b*(t+u) ≤ (2+2*b)*(1+u+b*u^2) := by
    nlinarith [mul_le_mul_of_nonneg_left hu hb, show 0 ≤ (2+2*b)*(b*u^2) by positivity]
  have h₃ := (rat_range hm hb ht).2
  have h₄ := (rat_range hm hb ht).1
  have hd' := sub_nonneg.mpr hu
  rw [rat_diff hb ht hu', abs_div, abs_of_pos hd, div_le_iff₀ hd]
  apply (abs_sub _ _).trans
  rw [abs_of_nonneg (by positivity : 0 ≤ μ*b*(u-t)),
    abs_of_nonneg (by positivity : 0 ≤ rat μ b t*((u-t)*(1+b*(t+u))))]
  have h := mul_le_mul h₃ (mul_le_mul_of_nonneg_left h₂ hd') (by positivity) (by positivity)
  unfold modulus
  linarith only [h, mul_le_mul_of_nonneg_left h₁ (show 0 ≤ μ*b*(u-t) by positivity)]

theorem rat_relative (hm : 0 < μ) (hb : 0 ≤ b) (ht : 0 ≤ t) {s : ℝ} (hs : 1 ≤ s) :
    |rat μ b (t*s) - rat μ b t| ≤ modulus μ b*(s-1) := by
  let u := t*s
  have hu : t ≤ u := le_mul_of_one_le_right ht hs
  have hu' := ht.trans hu
  have hd : 0 < 1+u+b*u^2 := by positivity
  have h₁ : t ≤ 1+u+b*u^2 := by nlinarith [show 0 ≤ b*u^2 by positivity]
  have h₂ : t*(1+b*(t+u)) ≤ (2+2*b)*(1+u+b*u^2) := by
    have h := mul_le_mul_of_nonneg_left (mul_le_mul hu (show t+u ≤ 2*u by linarith)
      (by positivity) hu') hb
    linarith only [h, hu, hu', show 0 ≤ 2*b*(1+u+b*u^2) by positivity]
  obtain ⟨h₃, h₄⟩ := rat_range hm hb ht
  have hd' := sub_nonneg.mpr hs
  change |rat μ b u - _| ≤ _
  rw [rat_diff hb ht hu', show u-t = (s-1)*t by unfold u; ring, abs_div, abs_of_pos hd,
    div_le_iff₀ hd]
  apply (abs_sub _ _).trans
  rw [abs_of_nonneg (by positivity : 0 ≤ μ*b*((s-1)*t)),
    abs_of_nonneg (by positivity : 0 ≤ rat μ b t*((s-1)*t*(1+b*(t+u))))]
  have h := mul_le_mul h₄ (mul_le_mul_of_nonneg_left h₂ hd') (by positivity) (by positivity)
  unfold modulus
  linarith only [h, mul_le_mul_of_nonneg_left h₁ (show 0 ≤ μ*b*(s-1) by positivity)]

def regularPade (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) : Regular (pade hm hk hb) where
  K := modulus μ b*(1+μ/κ)
  pos := by unfold modulus; positivity
  absolute := by
    intro p q hp hpq
    have hq := hp.trans hpq
    have h := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hpq hm.le) hk.le
    have h' := rat_absolute hm hb (by positivity) h
    change |response μ κ b q - response μ κ b p| ≤ _
    rw [response_eq hq, response_eq hp]
    apply h'.trans
    rw [show μ*q/κ-μ*p/κ = μ/κ*(q-p) by ring]
    linarith only [show 0 ≤ modulus μ b*(q-p) by unfold modulus; have := sub_nonneg.mpr hpq; positivity]
  relative := by
    intro p s hp hs
    have hs' : 0 ≤ s := by linarith
    change |response μ κ b (p*s) - response μ κ b p| ≤ _
    rw [response_eq (by positivity), response_eq hp, show μ*(p*s)/κ = μ*p/κ*s by ring]
    apply (rat_relative hm hb (by positivity) hs).trans
    have := sub_nonneg.mpr hs
    linarith only [show 0 ≤ modulus μ b*(μ/κ)*(s-1) by unfold modulus; positivity]

end LargeZExchange.GGA
