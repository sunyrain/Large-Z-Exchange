import LargeZExchange.Constants

/-! Pointwise estimates for the difference between the screened response
and the two separated contributions in the expansion. -/

noncomputable section
namespace LargeZExchange.GGA
open Real Set MeasureTheory

def distortion (P : Profile) (R : Response) (x p : ℝ) :=
  P.W x * (R.g (p * P.S x) - R.g 0) - (R.g p - R.g 0)

variable {P : Profile} {R : Response}

def innerBound (H : Core P) (T : Regular R) := H.K * (R.M + P.C*T.K)
def middleBound (H : Core P) (T : Regular R) := H.K * (T.K + P.C*T.K) * A
def outerBound (H : Core P) (T : Regular R) := (H.K + 1) * T.K * A

theorem distortion_split (P : Profile) (R : Response) (x p : ℝ) (hx : 0 < x) :
    |distortion P R x p| ≤ |P.W x-1| * |R.g p-R.g 0| +
      P.W x * |R.g (p*P.S x)-R.g p| := by
  rw [show distortion P R x p = (P.W x-1)*(R.g p-R.g 0) +
    P.W x*(R.g (p*P.S x)-R.g p) by unfold distortion; ring]
  apply (abs_add_le _ _).trans_eq
  rw [abs_mul, abs_mul, abs_of_nonneg (P.positive _ hx)]

theorem distortion_inner (H : Core P) (T : Regular R) {x p : ℝ}
    (hx : 0 < x) (h : x ≤ 1) (hp : 0 ≤ p) :
    |distortion P R x p| ≤ innerBound H T * x := by
  have hg : |R.g p-R.g 0| ≤ R.M := by
    rw [abs_le]
    constructor <;> linarith [R.bounded p hp, R.bounded 0 le_rfl,
      R.positive p hp, R.positive 0 le_rfl]
  obtain ⟨hs, hu⟩ := H.S x hx h
  have h₁ := mul_le_mul (H.W x hx h) hg (abs_nonneg _) (mul_nonneg H.pos.le hx.le)
  have h₂ := mul_le_mul (P.bound x hx) ((T.relative p _ hp hs).trans
    (mul_le_mul_of_nonneg_left hu T.pos.le)) (abs_nonneg _) P.Cpos.le
  apply (distortion_split P R x p hx).trans
  exact (add_le_add h₁ h₂).trans_eq (by unfold innerBound; ring)

theorem distortion_middle (H : Core P) (T : Regular R) {x p : ℝ}
    (hx : 0 < x) (h : x ≤ 1) (hp : 0 ≤ p) :
    |distortion P R x p| ≤ H.K * (T.K + P.C*T.K) * (x*p) := by
  obtain ⟨hs, hu⟩ := H.S x hx h
  have hg := T.absolute p _ hp (le_mul_of_one_le_right hp hs)
  rw [show p * P.S x - p = p * (P.S x-1) by ring] at hg
  have h₁ := mul_le_mul (H.W x hx h) (T.origin hp) (abs_nonneg _) (mul_nonneg H.pos.le hx.le)
  have h₂ := mul_le_mul (P.bound x hx) (hg.trans
    (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hu hp) T.pos.le))
    (abs_nonneg _) P.Cpos.le
  apply (distortion_split P R x p hx).trans
  exact (add_le_add h₁ h₂).trans_eq (by ring)

theorem distortion_outer (H : Core P) (T : Regular R) {x p : ℝ}
    (hx : 1 < x) (hp : 0 ≤ p) :
    |distortion P R x p| ≤ (H.K+1)*T.K*p := by
  have hx' : 0 < x := zero_lt_one.trans hx
  have hw := P.positive x hx'
  have hs := hw.trans (P.screen x hx')
  unfold distortion
  apply (abs_sub _ _).trans
  rw [abs_mul, abs_of_nonneg hw]
  have h₁ := mul_le_mul_of_nonneg_left (T.origin (mul_nonneg hp hs)) hw
  have h₂ := mul_le_mul_of_nonneg_right (H.tail x hx) (mul_nonneg T.pos.le hp)
  linarith only [h₁, h₂, T.origin hp]

/-- The envelope has a flat part of length L and two integrable tails. -/
def cap (a b c L v : ℝ) :=
  a * (Iic (-L)).indicator exp v +
  (Ioc (-L) 0).indicator (fun _ => b*exp (-L)) v +
  (c*exp (-L)) * (Ioi (0:ℝ)).indicator (fun u => exp (-u)) v

theorem cap_integrable (a b c L : ℝ) : Integrable (cap a b c L) := by
  have h₁ := (integrable_indicator_iff measurableSet_Iic).mpr (integrableOn_exp_Iic (-L))
  have h₂ := (integrable_indicator_iff measurableSet_Ioc).mpr
    (show IntegrableOn (fun _ => b*exp (-L)) (Ioc (-L) 0) from
      integrableOn_const (hs := measure_Ioc_lt_top.ne))
  have h₃ := (integrable_indicator_iff measurableSet_Ioi).mpr (integrableOn_exp_neg_Ioi 0)
  exact ((h₁.const_mul a).add h₂).add (h₃.const_mul _)

theorem cap_mass (a b c : ℝ) {L : ℝ} (hL : 0 ≤ L) :
    (∫ v, cap a b c L v) = (a+b*L+c)*exp (-L) := by
  have h₁ := (integrable_indicator_iff measurableSet_Iic).mpr (integrableOn_exp_Iic (-L))
  have h₂ := (integrable_indicator_iff measurableSet_Ioc).mpr
    (show IntegrableOn (fun _ => b*exp (-L)) (Ioc (-L) 0) from
      integrableOn_const (hs := measure_Ioc_lt_top.ne))
  have h₃ := (integrable_indicator_iff measurableSet_Ioi).mpr (integrableOn_exp_neg_Ioi 0)
  unfold cap
  rw [integral_add (by exact (h₁.const_mul a).add h₂) (h₃.const_mul (c*exp (-L))),
    integral_add (h₁.const_mul a) h₂, integral_const_mul, integral_indicator measurableSet_Iic,
    integral_exp_Iic, integral_indicator_const _ measurableSet_Ioc,
    Real.volume_real_Ioc, zero_sub, neg_neg, max_eq_left hL, smul_eq_mul,
    integral_const_mul, integral_indicator measurableSet_Ioi, integral_exp_neg_Ioi_zero]
  ring

theorem distortion_bound (H : Core P) (T : Regular R) {L : ℝ} (hL : 0 ≤ L) (v : ℝ) :
    |distortion P R (exp v) (kernel (v+L))| ≤
      cap (innerBound H T) (middleBound H T) (outerBound H T) L v := by
  have hp := (kernel_pos (v+L)).le
  unfold cap
  rcases le_or_gt v (-L) with h | h
  · have hv : v ≤ 0 := by linarith
    rw [indicator_of_mem (mem_Iic.mpr h), indicator_of_notMem
        (show v ∉ Ioc (-L) 0 from fun e => not_lt.mpr h e.1),
      indicator_of_notMem (show v ∉ Ioi 0 from not_lt.mpr hv), add_zero, mul_zero, add_zero]
    exact distortion_inner H T (exp_pos _) (exp_le_one_iff.mpr hv) hp
  rw [indicator_of_notMem (show v ∉ Iic (-L) from not_le.mpr h), mul_zero, zero_add]
  rcases le_or_gt v 0 with hv | hv
  · rw [indicator_of_mem (show v ∈ Ioc (-L) 0 from ⟨h,hv⟩),
      indicator_of_notMem (show v ∉ Ioi 0 from not_lt.mpr hv), mul_zero, add_zero]
    apply (distortion_middle H T (exp_pos _) (exp_le_one_iff.mpr hv) hp).trans_eq
    rw [kernel, mul_left_comm (exp v), ← exp_add, show v + -(v+L) = -L by ring, middleBound]
    ring
  rw [indicator_of_notMem (show v ∉ Ioc (-L) 0 from fun e => not_le.mpr hv e.2),
    indicator_of_mem (mem_Ioi.mpr hv), zero_add]
  apply (distortion_outer H T (one_lt_exp_iff.mpr hv) hp).trans_eq
  rw [outerBound, kernel, neg_add, exp_add]
  ring

end LargeZExchange.GGA
