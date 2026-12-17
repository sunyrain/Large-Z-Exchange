import LargeZExchange.Distortion

/-! A quantitative form of (F), including the constant term. The error
is bounded by an explicit affine function of L times exp(-L). -/

noncomputable section
namespace LargeZExchange.GGA
open Set Real MeasureTheory Filter
open scoped Topology

variable {P : Profile} {R : Response}

theorem density_split (P : Profile) (R : Response) {L : ℝ} (hL : 0 ≤ L) :
    densityRow P R L = fun v =>
      R.g 0 * shape P v + remainder R (v+L) +
      (Ioc (-L) 0).indicator (fun _ => R.g 0) v +
      distortion P R (exp v) (kernel (v+L)) := by
  funext v
  unfold densityRow shape remainder distortion
  rcases le_or_gt v (-L) with h | h
  · rw [indicator_of_mem (show v ∈ Iic 0 by exact show v ≤ 0 by linarith),
      indicator_of_notMem (show v+L ∉ Ioi 0 from not_lt.mpr (show v+L ≤ 0 by linarith)),
      indicator_of_notMem (show v ∉ Ioc (-L) 0 from fun e => not_lt.mpr h e.1)]
    ring
  rw [indicator_of_mem (show v+L ∈ Ioi 0 by exact show 0 < v+L by linarith)]
  rcases le_or_gt v 0 with hv | hv
  · rw [indicator_of_mem (mem_Iic.mpr hv),
      indicator_of_mem (show v ∈ Ioc (-L) 0 from ⟨h,hv⟩)]
    ring
  rw [indicator_of_notMem (show v ∉ Iic 0 from not_le.mpr hv),
    indicator_of_notMem (show v ∉ Ioc (-L) 0 from fun e => not_le.mpr hv e.2)]
  ring

theorem integral_split (H : Core P) (T : Regular R) {L : ℝ} (hL : 0 ≤ L) :
    |(∫ v, densityRow P R L v) -
      (R.g 0 * shapeConstant P + responseConstant R + L*R.g 0)| ≤
      (innerBound H T + middleBound H T * L + outerBound H T) * exp (-L) := by
  have h₁ := (shape_integrable H).const_mul (R.g 0)
  have h₂ := (remainder_integrable T).comp_add_right L
  have h₃ := (integrable_indicator_iff measurableSet_Ioc).mpr
    (show IntegrableOn (fun _ => R.g 0) (Ioc (-L) 0) from
      integrableOn_const (hs := measure_Ioc_lt_top.ne))
  have h₄ := cap_integrable (innerBound H T) (middleBound H T) (outerBound H T) L
  let d (v : ℝ) := distortion P R (exp v) (kernel (v+L))
  have hd : Continuous d := by
    have hw := P.continuousW
    have hs := P.continuousS
    have hg := R.continuous
    unfold d distortion kernel
    fun_prop
  have hi : Integrable d := h₄.mono' hd.aestronglyMeasurable
    (Eventually.of_forall fun v => by
      rw [Real.norm_eq_abs]
      exact distortion_bound H T hL v)
  have h : |∫ v, d v| ≤ (innerBound H T + middleBound H T * L + outerBound H T) * exp (-L) := by
    rw [← cap_mass _ _ _ hL]
    exact (abs_integral_le_integral_abs).trans (integral_mono hi.abs h₄ (distortion_bound H T hL))
  rw [density_split _ _ hL, integral_add ((h₁.add'' h₂).add'' h₃) hi,
    integral_add (h₁.add'' h₂) h₃, integral_add h₁ h₂, integral_const_mul,
    integral_add_right_eq_self, integral_indicator_const _ measurableSet_Ioc,
    Real.volume_real_Ioc, zero_sub, neg_neg, max_eq_left hL, smul_eq_mul,
    shapeConstant, responseConstant, add_sub_cancel_left]
  exact h

def budget (H : Core P) (T : Regular R) (L : ℝ) :=
  (243/2:ℝ) * ((innerBound H T + middleBound H T * L + outerBound H T) * exp (-L))

theorem two_term_bound (H : Core P) (T : Regular R) {Z : ℝ} (hZ : 1 ≤ Z) :
    |correction P R Z - 81*R.g 0*log Z - offset P R| ≤ budget H T (2*log Z/3) := by
  have hL : 0 ≤ 2*log Z/3 := by have := Real.log_nonneg hZ; positivity
  have he := integral_split H T hL
  rw [correction, log_integral, offset, budget]
  convert mul_le_mul_of_nonneg_left he (show (0:ℝ) ≤ 243/2 by norm_num) using 1
  have hc : ∀ t : ℝ, (243/2:ℝ)*|t| = |(243/2:ℝ)*t| := fun t => by
    rw [abs_mul, abs_of_pos (show (0:ℝ) < 243/2 by norm_num)]
  rw [hc]
  congr 1
  ring

theorem budget_decay (H : Core P) (T : Regular R) :
    Tendsto (budget H T) atTop (𝓝 0) := by
  have he := tendsto_exp_neg_atTop_nhds_zero
  have hl : Tendsto (fun L : ℝ => L*exp (-L)) atTop (𝓝 0) := by
    simpa only [pow_one] using tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have h := (((he.const_mul (innerBound H T)).add (hl.const_mul (middleBound H T))).add
    (he.const_mul (outerBound H T))).const_mul (243/2)
  simp only [mul_zero, add_zero] at h
  apply h.congr'
  exact Eventually.of_forall fun L => by unfold budget; ring

theorem two_term_limit (H : Core P) (T : Regular R) :
    Tendsto (fun Z => correction P R Z - 81*R.g 0*log Z) atTop (𝓝 (offset P R)) := by
  have hl : Tendsto (fun Z => 2*log Z/3) atTop atTop :=
    (tendsto_log_atTop.const_mul_atTop (by norm_num : (0:ℝ) < 2)).atTop_div_const (by norm_num)
  apply tendsto_iff_dist_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ ((budget_decay H T).comp hl)
  filter_upwards [eventually_ge_atTop (1:ℝ)] with Z hZ
  rw [Real.dist_eq]
  exact two_term_bound H T hZ

theorem pade_constant (H : Core P) {μ κ b : ℝ} (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun Z => correction P (pade hm hk hb) Z - 81*μ*log Z) atTop
      (𝓝 (offset P (pade hm hk hb))) := by
  have h := two_term_limit H (regularPade hm hk hb)
  simpa only [pade, response_zero] using h

end LargeZExchange.GGA
