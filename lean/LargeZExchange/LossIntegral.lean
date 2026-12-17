import LargeZExchange.ShellLoss
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

/-! The loss integral after reflection to the half rectangle. We prove
existence and strict positivity for every positive integer gap and the
sign of its quadratic form on changes of total occupation zero. -/

noncomputable section
namespace LargeZExchange.Shells
open Real Set MeasureTheory Filter

def panel := Ioo (0:ℝ) (π/2) ×ˢ Ioo (-1:ℝ) 1
def wave (z : ℝ × ℝ) := 2*(z.1-z.2*sin z.1)
def lossDensity (d : ℝ) (z : ℝ × ℝ) :=
  weight z.1 z.2 / (8*sin z.1) * (1-cos (d*wave z))
def loss (d : ℝ) := ∫ z in panel, lossDensity d z

theorem panel_open : IsOpen panel := isOpen_Ioo.prod isOpen_Ioo

theorem panel_finite : volume panel < ⊤ := by
  refine lt_of_le_of_lt (measure_mono (prod_mono Ioo_subset_Icc_self Ioo_subset_Icc_self))
    (IsCompact.measure_lt_top (isCompact_Icc.prod isCompact_Icc))

theorem panel_sine {z : ℝ × ℝ} (hz : z ∈ panel) : 0 < sin z.1 :=
  sin_pos_of_pos_of_lt_pi hz.1.1 (by linarith [hz.1.2, Real.pi_pos])

theorem loss_density_nonnegative (d : ℝ) {z : ℝ × ℝ} (hz : z ∈ panel) :
    0 ≤ lossDensity d z :=
  mul_nonneg (div_nonneg (weight_nonneg _ _) (mul_nonneg (by norm_num) (panel_sine hz).le))
    (sub_nonneg.mpr (cos_le_one _))

theorem wave_bound {z : ℝ × ℝ} (hz : z ∈ panel) : |wave z| ≤ 4*z.1 := by
  have h : |z.2| ≤ 1 := abs_le.mpr ⟨hz.2.1.le, hz.2.2.le⟩
  rw [wave, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  have ha := abs_sub z.1 (z.2*sin z.1)
  rw [abs_mul, abs_of_pos hz.1.1, abs_of_pos (panel_sine hz)] at ha
  linarith [mul_le_of_le_one_left (panel_sine hz).le h, sin_le hz.1.1.le]

theorem loss_density_bound (d : ℝ) {z : ℝ × ℝ} (hz : z ∈ panel) :
    ‖lossDensity d z‖ ≤ 3*π*|d| := by
  have h : |z.2| ≤ 1 := abs_le.mpr ⟨hz.2.1.le, hz.2.2.le⟩
  have hu : |z.2*cos z.1| ≤ 1 := by
    rw [abs_mul]
    exact (mul_le_mul h (abs_cos_le_one _) (abs_nonneg _) zero_le_one).trans_eq (by norm_num)
  have hw : weight z.1 z.2 ≤ 12 := by
    have h₁ := abs_le.mp hu
    have h₂ : 0 ≤ 1-z.2^2 := by nlinarith [abs_le.mp h]
    unfold weight
    nlinarith [mul_nonneg h₂ (sq_nonneg (sin z.1))]
  have he (a : ℝ) : 1-cos a ≤ |a| := by
    have h₁ : sin (a/2)^2 ≤ |a/2| := by
      rw [← sq_abs]
      exact (mul_le_of_le_one_left (abs_nonneg _) (abs_sin_le_one _)).trans
        (abs_sin_le_abs (x := a/2)) |>.trans' (le_of_eq (by ring))
    rw [abs_div, abs_of_pos (by norm_num : (0:ℝ) < 2)] at h₁
    have h₂ := cos_two_mul' (a/2)
    rw [mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)] at h₂
    linarith [sin_sq_add_cos_sq (a/2)]
  have hp := panel_sine hz
  have hk := mul_le_sin hz.1.1.le hz.1.2.le
  rw [div_mul_eq_mul_div, div_le_iff₀ pi_pos] at hk
  have hv := he (d*wave z)
  rw [abs_mul] at hv
  have hd := hv.trans (mul_le_mul_of_nonneg_left (wave_bound hz) (abs_nonneg d))
  rw [Real.norm_eq_abs, abs_of_nonneg (loss_density_nonnegative d hz), lossDensity,
    div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  have hx := mul_le_mul hw hd (sub_nonneg.mpr (cos_le_one _)) (by norm_num)
  linarith only [hx, mul_le_mul_of_nonneg_right hk (abs_nonneg d)]

theorem loss_continuous (d : ℝ) : ContinuousOn (lossDensity d) panel := by
  apply ContinuousOn.mul
  · apply ContinuousOn.div (by unfold weight; fun_prop) (by fun_prop)
    intro z hz
    exact (mul_pos (by norm_num) (panel_sine hz)).ne'
  unfold wave
  fun_prop

theorem loss_integrable (d : ℝ) : IntegrableOn (lossDensity d) panel := by
  refine IntegrableOn.of_bound panel_finite
    ((loss_continuous d).aestronglyMeasurable panel_open.measurableSet) (3*π*|d|) ?_
  filter_upwards [ae_restrict_mem panel_open.measurableSet] with z hz
  exact loss_density_bound d hz

theorem loss_nonnegative (d : ℝ) : 0 ≤ loss d :=
  setIntegral_nonneg panel_open.measurableSet (fun _ hz => loss_density_nonnegative d hz)

theorem loss_zero : loss 0 = 0 := by simp [loss, lossDensity]

theorem loss_even (d : ℝ) : loss (-d) = loss d := by simp [loss, lossDensity]

theorem loss_positive {d : ℝ} (hd : 1 ≤ d) : 0 < loss d := by
  have h : 0 ≤ᶠ[ae (volume.restrict panel)] lossDensity d := by
    filter_upwards [ae_restrict_mem panel_open.measurableSet] with z hz
    exact loss_density_nonnegative d hz
  rw [loss, setIntegral_pos_iff_support_of_nonneg_ae h (loss_integrable d)]
  let t := π/(4*d)
  have hp : 0 < d := by linarith
  have hz : (t,(0:ℝ)) ∈ panel := by
    refine ⟨⟨by unfold t; positivity, ?_⟩, by norm_num⟩
    change π/(4*d) < π/2
    rw [div_lt_div_iff₀ (by positivity) (by positivity)]
    nlinarith [pi_pos]
  have hv : 0 < lossDensity d (t,0) := by
    have he : d * wave (t,0) = π/2 := by
      simp only [wave, t, zero_mul, sub_zero]
      field_simp
      norm_num
    have hw : 0 < weight t 0 := by
      rw [weight_decomposition]
      simp only [zero_mul, sub_zero]
      positivity
    rw [lossDensity, he, cos_pi_div_two, sub_zero, mul_one]
    exact div_pos hw (mul_pos (by norm_num) (panel_sine hz))
  have ho := (loss_continuous d).isOpen_inter_preimage panel_open (isOpen_Ioi (a := 0))
  apply lt_of_lt_of_le (ho.measure_pos volume ⟨(t,0),hz,hv⟩)
  exact measure_mono fun z h' => ⟨(show 0 < lossDensity d z from h'.2).ne',h'.1⟩

theorem sign_integral {ι : Type} [Fintype ι] {a : ι → ℝ} (x : ι → ℝ)
    (ha : ∑ i, a i = 0) :
    ∑ i, ∑ j, a i*a j*loss (x i-x j) ≤ 0 := by
  let μ := (volume : Measure (ℝ × ℝ)).restrict panel
  let f (i j : ι) (z : ℝ × ℝ) := a i*a j*lossDensity (x i-x j) z
  have hf (i j : ι) : Integrable (f i j) μ :=
    (show Integrable (lossDensity (x i-x j)) μ from loss_integrable _).const_mul _
  have he : (∫ z, ∑ i, ∑ j, f i j z ∂μ) = ∑ i, ∑ j, a i*a j*loss (x i-x j) := by
    rw [integral_finset_sum _ (fun i _ => integrable_finset_sum _ (fun j _ => hf i j))]
    refine Finset.sum_congr rfl ?_
    intro i _
    rw [integral_finset_sum _ (fun j _ => hf i j)]
    exact Finset.sum_congr rfl fun j _ => integral_const_mul _ _
  rw [← he]
  apply integral_nonpos_of_ae
  filter_upwards [ae_restrict_mem panel_open.measurableSet] with z hz
  have hp := panel_sine hz
  have hn : 0 ≤ weight z.1 z.2 / (8*sin z.1) :=
    div_nonneg (weight_nonneg _ _) (by positivity)
  apply le_trans (le_of_eq ?_) (mul_nonpos_of_nonneg_of_nonpos hn (zero_mass_sign x (wave z) ha))
  unfold f lossDensity quadratic
  simp only [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

theorem positive_interpolation_gain :
    0 < 47*loss 1 + 2*loss 2 + loss 3 := by
  linarith [loss_positive (show (1:ℝ) ≤ 1 from le_rfl), loss_nonnegative 2, loss_nonnegative 3]

end LargeZExchange.Shells
