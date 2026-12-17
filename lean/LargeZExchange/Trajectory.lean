import LargeZExchange.Chart
import LargeZExchange.Smoothing
import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! B3 §§3–3.1. Finite nonnegative Kepler integral, subtraction of the
straight path at the same displacement, and convergence before smoothing. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set Filter MeasureTheory
open scoped ENNReal Topology

private theorem interval_positive {a b : ℝ} (hab : a ≤ b) {f : ℝ → ℝ}
    (hc : Continuous f) (hp : ∀ x ∈ Icc a b, 0 ≤ f x) :
    (∫⁻ x in Ioo a b, ENNReal.ofReal (f x)) = ENNReal.ofReal (∫ x in a..b, f x) := by
  rw [intervalIntegral.integral_of_le hab, integral_Ioc_eq_integral_Ioo]
  have hi : IntegrableOn f (Ioo a b) :=
    hc.continuousOn.integrableOn_Icc.mono_set Ioo_subset_Icc_self
  refine (ofReal_integral_eq_lintegral_ofReal hi ?_).symm
  filter_upwards [ae_restrict_mem measurableSet_Ioo] with x hx
  exact hp x (Ioo_subset_Icc_self hx)

theorem kernel_nonneg {z w : ℝ} (hz : z ∈ Icc (-1:ℝ) 1) (hw : 0 ≤ w) :
    0 ≤ kernel w z := by
  have hz2 : z^2 ≤ 1 := (sq_le_one_iff_abs_le_one z).mpr (abs_le.mpr hz)
  have h : 0 ≤ (1+w^2)^2-4*w^2*z^2 := by
    nlinarith [sq_nonneg (1-w^2), mul_le_mul_of_nonneg_left hz2 (sq_nonneg w)]
  unfold kernel
  positivity

theorem root_order {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1:ℝ) 1) :
    0 ≤ lower W z ∧ lower W z ≤ upper W z := by
  refine ⟨(root_bounds hW hz).1, ?_⟩
  unfold lower upper
  linarith [Real.sqrt_nonneg ((W-2*z)^2-4)]

theorem strip_integral {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1:ℝ) 1) :
    (∫⁻ w in Ioi (0:ℝ), strip W w z) = ENNReal.ofReal (slice W z) := by
  obtain ⟨hl, hb⟩ := root_order hW hz
  have hs : Ioo (lower W z) (upper W z) ⊆ Ioi 0 := fun _ hx => hl.trans_lt hx.1
  have hstrip : (fun w => strip W w z) =
      (Ioo (lower W z) (upper W z)).indicator (fun w => ENNReal.ofReal (kernel w z)) := by
    funext w
    simp only [strip, indicator, mem_Ioo]
  rw [hstrip, setLIntegral_indicator measurableSet_Ioo, inter_eq_self_of_subset_left hs]
  exact interval_positive hb (kernel_continuous z)
    (fun _ hx => kernel_nonneg hz (hl.trans hx.1))

theorem slice_nonneg {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1:ℝ) 1) :
    0 ≤ slice W z := by
  obtain ⟨hl, hb⟩ := root_order hW hz
  exact intervalIntegral.integral_nonneg hb (fun _ hx => kernel_nonneg hz (hl.trans hx.1))

/-- Equality of the full time-angle integral and the finite moving strip.
In particular there can be no hidden infinite integral at a chart boundary. -/
theorem orbit_eq_band {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) :
    orbit e = ENNReal.ofReal (band (4/e)) := by
  have hW : 6 ≤ 4/e := (le_div_iff₀ he).mpr (by linarith)
  rw [orbit_strip he he']
  refine (setLIntegral_congr_fun measurableSet_Ioo
    (fun _ hz => strip_integral hW (Ioo_subset_Icc_self hz))).trans ?_
  exact interval_positive (by norm_num) (slice_continuous _) (fun _ hz => slice_nonneg hW hz)

theorem orbit_finite {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) : orbit e ≠ ∞ := by
  rw [orbit_eq_band he he']
  exact ENNReal.ofReal_ne_top

theorem free_path {e : ℝ} (he : 0 < e) :
    (∫ t in Ioi e, (1:ℝ)/t^3) = 1/(2*e^2) := by
  let f := fun t : ℝ => -1/(2*t^2)
  have hd : ∀ t ∈ Ici e, HasDerivAt f (1/t^3) t := by
    intro t ht
    have ht' : 0 < t := he.trans_le ht
    convert (hasDerivAt_const t (-1:ℝ)).div (((hasDerivAt_id' t).pow 2).const_mul 2)
      (by simp only [Pi.pow_apply]; positivity) using 1
    simp only [Pi.pow_apply]
    field_simp
    ring
  have ht : Tendsto f atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop ((tendsto_pow_atTop (by norm_num : 2 ≠ 0)).const_mul_atTop
      (by norm_num : (0:ℝ) < 2))
  have hp : ∀ t ∈ Ioi e, 0 ≤ (1:ℝ)/t^3 := fun _ h =>
    div_nonneg zero_le_one (pow_nonneg (he.trans h).le _)
  rw [integral_Ioi_of_hasDerivAt_of_nonneg' hd hp ht]
  dsimp [f]
  ring

def finitePart (e : ℝ) := (orbit e).toReal - ∫ t in Ioi e, (1:ℝ)/t^3

theorem finitePart_eq {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) :
    finitePart e = sharp e := by
  have hW : 6 ≤ 4/e := (le_div_iff₀ he).mpr (by linarith)
  have hb : 0 ≤ band (4/e) :=
    intervalIntegral.integral_nonneg (by norm_num) (fun _ hz => slice_nonneg hW hz)
  rw [finitePart, orbit_eq_band he he', ENNReal.toReal_ofReal hb, free_path he, sharp]

theorem trajectory_error {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) :
    |finitePart e - 1/16| ≤ 13*e/4 := by
  rw [finitePart_eq he he']
  exact sharp_error he he'

theorem trajectory_limit : Tendsto finitePart (𝓝[>] 0) (𝓝 (1/16)) := by
  apply sharp_limit.congr'
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (by norm_num : (0:ℝ) < 2/3))] with e he he'
  exact (finitePart_eq he (le_of_lt he')).symm

theorem trajectory_smooth_limit {weight : ℝ → ℝ} (hc : Continuous weight)
    (hn : ∀ a ∈ Icc (1:ℝ) 2, 0 ≤ weight a) (hm : (∫ a in (1:ℝ)..2, weight a) = 1) :
    Tendsto (fun d => ∫ a in (1:ℝ)..2, weight a * finitePart (a*d))
      (𝓝[>] 0) (𝓝 (1/16)) := by
  apply (averaged_limit hc hn hm).congr'
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (by norm_num : (0:ℝ) < 1/3))] with d hd hd'
  apply intervalIntegral.integral_congr
  intro a ha
  rw [uIcc_of_le (by norm_num : (1:ℝ) ≤ 2)] at ha
  have h₀ : 0 < a := by linarith [ha.1]
  have h₁ : 0 < d := hd
  have h₂ : d < 1/3 := hd'
  dsimp only
  rw [finitePart_eq (mul_pos h₀ h₁) (by nlinarith [ha.2])]

end LargeZExchange.Kepler
