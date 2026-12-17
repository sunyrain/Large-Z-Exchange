import LargeZExchange.ShellLaw
import LargeZExchange.Trajectory
import Mathlib.MeasureTheory.Function.Floor

/-! Shifted comb identities and the closed critical-scale angular
integral. The semiclassical reduction is in Weak-Screening.tex. -/

noncomputable section
namespace LargeZExchange.Returns
open Real Set Filter MeasureTheory
open scoped Topology

def centered (x : ℝ) := x - ⌊x+1/2⌋
def primitive (x : ℝ) := centered x ^ 3 / 3 - centered x / 12

theorem centered_range (x : ℝ) : centered x ∈ Ico (-1/2:ℝ) (1/2) := by
  unfold centered
  constructor <;> linarith [Int.floor_le (x+1/2), Int.lt_floor_add_one (x+1/2)]

theorem shifted_identity (u m m₂ : ℝ) :
    (u+m)^2-2*(u^2/2-1/24+u*m+m₂/2) = 1/12-(m₂-m^2) := by ring

theorem occupation_average {ι : Type} [Fintype ι] (p : Shells.Law ι) (u : ℝ) :
    20 + 192*((u+p.mean)^2-2*(u^2/2-1/24+u*p.mean+p.second/2)) = p.coefficient := by
  rw [shifted_identity, Shells.Law.coefficient, Shells.value, Shells.Law.variance]
  ring

theorem cell_values (n : ℤ) {x : ℝ} (h : x ∈ Icc ((n:ℝ)-1/2) (n+1/2)) :
    primitive x = (x-n)^3/3-(x-n)/12 ∧ centered x ^ 2 = (x-n)^2 := by
  unfold primitive centered
  rcases h.2.eq_or_lt with he | he
  · have hf : ⌊x+1/2⌋ = n+1 := Int.floor_eq_iff.mpr (by
      rw [Int.cast_add, Int.cast_one]; constructor <;> linarith)
    rw [hf, Int.cast_add, Int.cast_one, he]
    constructor <;> ring
  have hf : ⌊x+1/2⌋ = n := Int.floor_eq_iff.mpr (by constructor <;> linarith [h.1])
  rw [hf]
  exact ⟨rfl,rfl⟩

theorem derivative_on_cell (n : ℤ) {x : ℝ} (h : x ∈ Icc ((n:ℝ)-1/2) (n+1/2)) :
    HasDerivWithinAt primitive (centered x ^ 2-1/12) (Icc ((n:ℝ)-1/2) (n+1/2)) x := by
  have hd := (hasDerivAt_id' x).sub_const (n:ℝ)
  have hx : HasDerivAt (fun y : ℝ => (y-n)^3/3-(y-n)/12) (centered x ^ 2-1/12) x := by
    apply (((hd.pow 3).div_const 3).sub (hd.div_const 12)).congr_deriv
    rw [(cell_values n h).2]
    norm_num
  exact hx.hasDerivWithinAt.congr (fun _ hy => (cell_values n hy).1) (cell_values n h).1

theorem primitive_derivative (x : ℝ) :
    HasDerivAt primitive (centered x ^ 2-1/12) x := by
  let n := ⌊x+1/2⌋
  have hx : (n:ℝ)-1/2 ≤ x := by unfold n; linarith [Int.floor_le (x+1/2)]
  have hy : x < (n:ℝ)+1/2 := by unfold n; linarith [Int.lt_floor_add_one (x+1/2)]
  have hh := derivative_on_cell n (x := x) ⟨hx,hy.le⟩
  rcases hx.eq_or_lt with he | he
  · have hg : x ∈ Icc (((n-1:ℤ):ℝ)-1/2) (↑(n-1:ℤ)+1/2) := by
      rw [Int.cast_sub, Int.cast_one]
      constructor <;> linarith
    have hl := derivative_on_cell (n-1) hg
    rw [Int.cast_sub, Int.cast_one, show (n:ℝ)-1+1/2 = n-1/2 by ring] at hl
    apply (hl.union hh).hasDerivAt
    rw [Icc_union_Icc_eq_Icc (by linarith) (by linarith)]
    exact Icc_mem_nhds (by linarith) hy
  exact hh.hasDerivAt (Icc_mem_nhds he hy)

theorem centered_integrable (a b : ℝ) :
    IntervalIntegrable (fun x => centered x ^ 2) volume a b := by
  rw [intervalIntegrable_iff]
  have hm : Measurable (fun x => centered x ^ 2) := by
    unfold centered
    fun_prop
  apply IntegrableOn.of_bound measure_Ioc_lt_top hm.aestronglyMeasurable (1/4)
  apply Eventually.of_forall
  intro x
  obtain ⟨hl, hu⟩ := centered_range x
  rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
  nlinarith

theorem centered_integral (a b : ℝ) :
    (∫ t in a..b, centered t ^ 2) = (b-a)/12 + primitive b - primitive a := by
  have h := centered_integrable a b
  have hc : IntervalIntegrable (fun _ => (1/12:ℝ)) volume a b := intervalIntegrable_const
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => primitive_derivative x) (h.sub hc)
  rw [intervalIntegral.integral_sub h hc, intervalIntegral.integral_const, smul_eq_mul] at he
  linarith

def curve (r : ℝ) := 1536/r * ∫ t in r/8..r/4, centered t^2

theorem curve_closed {r : ℝ} (h : 0 < r) :
    curve r = 16 + 1536/r*(primitive (r/4)-primitive (r/8)) := by
  rw [curve, centered_integral]
  field_simp
  ring

theorem curve_start {r : ℝ} (hl : 0 ≤ r) (hu : r ≤ 2) :
    curve r = 7*r^2 := by
  rcases hl.eq_or_lt with h | h
  · simp [curve, ← h]
  have hp {x : ℝ} (ha : 0 ≤ x) (hb : x ≤ 1/2) : primitive x = x^3/3-x/12 := by
    simpa using (cell_values 0 (x := x) (by norm_num; constructor <;> linarith)).1
  rw [curve_closed h, hp (by positivity) (by linarith), hp (by positivity) (by linarith)]
  field_simp
  ring

theorem primitive_estimate (x : ℝ) : |primitive x| ≤ 1/12 := by
  obtain ⟨hl,hu⟩ := centered_range x
  have h : |centered x| ≤ 1/2 := abs_le.mpr ⟨by linarith,hu.le⟩
  rw [primitive]
  apply (abs_sub _ _).trans
  rw [abs_div, abs_pow, abs_div, abs_of_pos (by norm_num : (0:ℝ) < 3),
    abs_of_pos (by norm_num : (0:ℝ) < 12)]
  linarith [pow_le_pow_left₀ (abs_nonneg _) h 3]

theorem curve_limit : Tendsto curve atTop (𝓝 16) := by
  apply tendsto_iff_dist_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_
    ((tendsto_const_nhds (x := (256:ℝ))).div_atTop tendsto_id)
  filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
  rw [Real.dist_eq, curve_closed hr, add_sub_cancel_left, abs_mul,
      abs_of_pos (by positivity : 0 < (1536:ℝ)/r)]
  have h : |primitive (r/4)-primitive (r/8)| ≤ 1/6 := by
    apply (abs_sub _ _).trans
    linarith [primitive_estimate (r/4), primitive_estimate (r/8)]
  exact (mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ (1536:ℝ)/r)).trans_eq (by
    simp only [id_eq]
    ring)

/-- Fraction of the logarithmic distance interval left above b². -/
def fraction (h b : ℝ) := log (1/max h (b^2)) / log (1/h)

theorem fraction_unscreened {h : ℝ} (hp : 0 < h) (hu : h < 1) :
    fraction h 0 = 1 := by
  have hh := log_neg hp hu
  simp [fraction, max_eq_left hp.le, one_div, hh.ne]

theorem fraction_power {h : ℝ} (hp : 0 < h) (hu : h < 1) (a : ℝ) :
    fraction h (h^a) = min (2*a) 1 := by
  have hn := (log_neg hp hu).ne
  have he : (h^a)^2 = h^(2*a) := by
    rw [mul_comm, Real.rpow_mul hp.le, Real.rpow_two]
  rw [fraction, he, one_div, one_div, log_inv, log_inv, neg_div_neg_eq]
  rcases le_total (2*a) 1 with hle | hle
  · have h₁ : h ≤ h^(2*a) := by
      simpa using Real.rpow_le_rpow_of_exponent_ge hp hu.le hle
    rw [max_eq_right h₁, min_eq_left hle, Real.log_rpow hp, mul_div_cancel_right₀ _ hn]
  have h₁ : h^(2*a) ≤ h := by
    simpa using Real.rpow_le_rpow_of_exponent_ge hp hu.le hle
  rw [max_eq_left h₁, min_eq_right hle, div_self hn]

/-- All estimates entering this implication must be supplied by analysis. -/
theorem power_law {a : ℝ} {B h : ℕ → ℝ} (hp : ∀ᶠ n in atTop, 0 < h n ∧ h n < 1)
    (estimate : Tendsto (fun n => B n - (20+16*fraction (h n) (h n ^ a))) atTop (𝓝 0)) :
    Tendsto B atTop (𝓝 (20 + 16*min (2*a) 1)) := by
  have g := estimate.add_const (20+16*min (2*a) 1)
  rw [zero_add] at g
  apply g.congr'
  filter_upwards [hp] with n hn
  rw [fraction_power hn.1 hn.2, sub_add_cancel]

end LargeZExchange.Returns
