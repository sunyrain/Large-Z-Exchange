import LargeZExchange.Near

/-! The coefficient of the Laplacian in B1 §5.3, in units of π⁻³.
The lower end of the logarithmic integral is fixed at one. -/

noncomputable section
namespace LargeZExchange.Screening
open Filter Set Real MeasureTheory
open scoped Topology

def density (u : ℝ) :=
  -2*u*((sin u-u*cos u)/u^3)*(u*sin u/18 + cos u/12)

def main (u : ℝ) := log u/36 - cos (2*u)/36 + 5*sin (2*u)/(72*u)

def residual (u : ℝ) := -sin (2*u)/(72*u^2)

def accumulated (L : ℝ) := ∫ u in (1:ℝ)..L, density u

theorem density_split {u : ℝ} (hu : 0 < u) :
    density u = 1/(36*u) + sin (2*u)/18 + 5*cos (2*u)/(36*u)
      - sin (2*u)/(12*u^2) := by
  rw [density, sin_two_mul, cos_two_mul']
  field_simp
  linear_combination 216 * u * (sin_sq_add_cos_sq u)

theorem main_deriv {u : ℝ} (hu : 0 < u) :
    HasDerivAt main (density u - residual u) u := by
  have h := hasDerivAt_id' u
  have hd := h.const_mul 2
  convert (((Real.hasDerivAt_log hu.ne').div_const 36).sub (hd.cos.div_const 36)).add
    ((hd.sin.const_mul 5).div (h.const_mul 72) (by positivity)) using 1
  rw [density_split hu, residual]
  field_simp
  ring

theorem tail_bound {L : ℝ} (hL : 1 ≤ L) :
    |∫ u in (1:ℝ)..L, residual u| ≤ 1/72 := by
  let g (u : ℝ) := 1/(72*u^2)
  have hc : ContinuousOn g (Icc 1 L) := by
    intro u hu
    have hp : 0 < u := by linarith [hu.1]
    unfold g
    apply ContinuousAt.continuousWithinAt
    fun_prop (disch := positivity)
  have hd (u : ℝ) (hu : u ∈ uIcc 1 L) :
      HasDerivAt (fun t : ℝ => -1/(72*t)) (g u) u := by
    rw [uIcc_of_le hL] at hu
    have hp : 0 < u := by linarith [hu.1]
    convert (hasDerivAt_const u (-1:ℝ)).div ((hasDerivAt_id' u).const_mul 72)
      (by positivity) using 1
    unfold g
    field_simp
    ring
  have hi := hc.intervalIntegrable_of_Icc hL (μ := volume)
  rw [← Real.norm_eq_abs]
  refine (intervalIntegral.norm_integral_le_of_norm_le hL ?_ hi).trans ?_
  · apply Eventually.of_forall
    intro u hu
    have hp : 0 < u := by linarith [hu.1]
    rw [residual, Real.norm_eq_abs, abs_div, abs_neg, abs_of_pos (by positivity : 0 < 72*u^2)]
    exact div_le_div_of_nonneg_right (abs_sin_le_one _) (by positivity)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hi]
  have hp : 0 < L := by linarith
  linarith [show -1/(72*L) ≤ 0 from div_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)]

theorem endpoint_bound {u : ℝ} (hu : 1 ≤ u) :
    |main u - log u/36| ≤ 7/72 := by
  have hp : 0 < u := by linarith
  have h : |5*sin (2*u)/(72*u)| ≤ 5/72 := by
    rw [abs_div, abs_mul, abs_of_pos (by positivity : 0 < 72*u),
      abs_of_pos (by norm_num : (0:ℝ) < 5), div_le_div_iff₀ (by positivity) (by norm_num)]
    linarith [abs_sin_le_one (2*u)]
  rw [main, abs_le]
  constructor <;> linarith [cos_le_one (2*u), neg_one_le_cos (2*u),
    (abs_le.mp h).1, (abs_le.mp h).2]

theorem accumulated_error {L : ℝ} (hL : 1 ≤ L) :
    |accumulated L - log L/36| ≤ 5/24 := by
  have hf : ContinuousOn density (Icc 1 L) := by
    intro u hu
    have hp : 0 < u := by linarith [hu.1]
    unfold density
    apply ContinuousAt.continuousWithinAt
    fun_prop (disch := positivity)
  have hg : ContinuousOn residual (Icc 1 L) := by
    intro u hu
    have hp : 0 < u := by linarith [hu.1]
    unfold residual
    apply ContinuousAt.continuousWithinAt
    fun_prop (disch := positivity)
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := main)
    (fun u hu => main_deriv (show 0 < u by
      rw [uIcc_of_le hL] at hu
      linarith [hu.1]))
    ((hf.sub hg).intervalIntegrable_of_Icc hL)
  rw [intervalIntegral.integral_sub (hf.intervalIntegrable_of_Icc hL)
    (hg.intervalIntegrable_of_Icc hL)] at h
  have ha := abs_le.mp (endpoint_bound (le_refl (1:ℝ)))
  rw [log_one] at ha
  have hb := abs_le.mp (endpoint_bound hL)
  have hc := abs_le.mp (tail_bound hL)
  rw [accumulated, abs_le]
  constructor <;> linarith [ha.1, ha.2, hb.1, hb.2, hc.1, hc.2]

/-- Any sharp cutoff in the transition band has a uniformly bounded remainder. -/
theorem band_error {L a : ℝ} (hL : 1 ≤ L) (ha : a ∈ Icc (1:ℝ) 2) :
    |accumulated (a*L) - log L/36| ≤ 5/24 + log 2/36 := by
  have hp : 0 < a := by linarith [ha.1]
  have hL' : 0 < L := by linarith
  have h := abs_le.mp (accumulated_error (one_le_mul_of_one_le_of_one_le ha.1 hL))
  rw [log_mul hp.ne' hL'.ne'] at h
  have hb := Real.log_le_log hp ha.2
  have hn := Real.log_nonneg ha.1
  rw [abs_le]
  constructor <;> linarith [h.1, h.2]

theorem log_coefficient :
    Tendsto (fun L => accumulated L / log L) atTop (𝓝 (1/36)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (g := fun L => (5/24) / log L) _ (tendsto_const_nhds.div_atTop Real.tendsto_log_atTop)
  filter_upwards [eventually_gt_atTop (1:ℝ)] with L hL
  have hp := Real.log_pos hL
  rw [Real.norm_eq_abs, show accumulated L / log L - 1/36 =
    (accumulated L - log L/36)/log L by field_simp, abs_div, abs_of_pos hp]
  exact div_le_div_of_nonneg_right (accumulated_error hL.le) hp.le

def smooth (W : Near.Window) (L : ℝ) :=
  ∫ a in (1:ℝ)..2, W.w a * accumulated (a*L)

theorem smooth_error (W : Near.Window) {L : ℝ} (hL : 1 ≤ L) :
    |smooth W L - log L/36| ≤ 5/24 + log 2/36 := by
  let c := 5/24 + log 2/36
  have hi : IntegrableOn density (uIcc 1 (2*L)) := by
    rw [uIcc_of_le (by linarith : 1 ≤ 2*L)]
    apply ContinuousOn.integrableOn_Icc
    intro u hu
    have hp : 0 < u := by linarith [hu.1]
    unfold density
    apply ContinuousAt.continuousWithinAt
    fun_prop (disch := positivity)
  have hf : ContinuousOn (fun a => accumulated (a*L)) (Icc (1:ℝ) 2) := by
    refine (intervalIntegral.continuousOn_primitive_interval hi).comp
      (show ContinuousOn (fun a => a*L) (Icc (1:ℝ) 2) by fun_prop) ?_
    intro a ha
    rw [uIcc_of_le (by linarith : 1 ≤ 2*L)]
    exact ⟨one_le_mul_of_one_le_of_one_le ha.1 hL, mul_le_mul_of_nonneg_right ha.2 (by linarith)⟩
  have hw := W.cont.intervalIntegrable 1 2 (μ := volume)
  have h : ‖∫ a in (1:ℝ)..2, W.w a * accumulated (a*L) - W.w a * (log L/36)‖ ≤
      ∫ a in (1:ℝ)..2, W.w a * c := by
    apply intervalIntegral.norm_integral_le_of_norm_le (by norm_num) _ (hw.mul_const c)
    apply Eventually.of_forall
    intro a ha
    have ha' : a ∈ Icc (1:ℝ) 2 := ⟨ha.1.le, ha.2⟩
    rw [Real.norm_eq_abs, ← mul_sub, abs_mul, abs_of_nonneg (W.positive a ha')]
    exact mul_le_mul_of_nonneg_left (band_error hL ha') (W.positive a ha')
  rw [intervalIntegral.integral_sub
    ((W.cont.continuousOn.mul hf).intervalIntegrable_of_Icc (by norm_num)) (hw.mul_const _),
    intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const, W.mass, one_mul,
    one_mul, Real.norm_eq_abs] at h
  exact h

theorem smooth_log_coefficient (W : Near.Window) :
    Tendsto (fun L => smooth W L / log L) atTop (𝓝 (1/36)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (g := fun L => (5/24+log 2/36) / log L) _ (tendsto_const_nhds.div_atTop Real.tendsto_log_atTop)
  filter_upwards [eventually_gt_atTop (1:ℝ)] with L hL
  have hp := Real.log_pos hL
  rw [Real.norm_eq_abs, show smooth W L / log L - 1/36 =
    (smooth W L - log L/36)/log L by field_simp, abs_div, abs_of_pos hp]
  exact div_le_div_of_nonneg_right (smooth_error W hL.le) hp.le

end LargeZExchange.Screening
