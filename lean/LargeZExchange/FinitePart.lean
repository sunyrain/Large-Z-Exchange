import LargeZExchange.Boundary

/-!
Section B3 §3.1. Exact evaluation of the rectangle and moving-boundary
correction, followed by a quantitative estimate for the flattened integral.
-/

noncomputable section
namespace LargeZExchange.Kepler
open Set Filter MeasureTheory
open scoped Topology

def rectangle (W : ℝ) : ℝ := ∫ z in (-1 : ℝ)..1, ∫ w in (0 : ℝ)..W, kernel w z
def band (W : ℝ) : ℝ := ∫ z in (-1 : ℝ)..1, slice W z
def sharp (e : ℝ) : ℝ := band (4/e) - 1/(2*e^2)

private theorem quadratic (a b c : ℝ) :
    (∫ z in (-1 : ℝ)..1, a + b*z + c*z^2) = 2*a + 2*c/3 := by
  let p : ℝ → ℝ := fun z => a*z + b*z^2/2 + c*z^3/3
  have hp (z : ℝ) : HasDerivAt p (a + b*z + c*z^2) z := by
    have h := hasDerivAt_id' z
    convert ((h.const_mul a).add (((h.pow 2).const_mul b).div_const 2)).add
      (((h.pow 3).const_mul c).div_const 3) using 1
    ring
  have hc : Continuous (fun z : ℝ => a + b*z + c*z^2) := by fun_prop
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => hp z)
    (hc.intervalIntegrable _ _)]
  dsimp [p]
  ring

theorem integrate_primitive (W : ℝ) :
    (∫ z in (-1 : ℝ)..1, primitive W z) =
      W^2/32 + (1 - 1/(1 + 3*W^2))/12 := by
  let l := Real.log (1 + 3*W^2)
  let t := 1 - 1/(1 + 3*W^2)
  have he : primitive W = fun z : ℝ =>
      (W^2/64 + (l+t)/48) + 0*z + ((t-l)/16)*z^2 := by
    funext z
    unfold primitive remainder l t
    ring
  rw [he, quadratic]
  unfold t
  ring

theorem rectangle_exact (W : ℝ) :
    rectangle W = W^2/32 + (1 - 1/(1 + 3*W^2))/12 := by
  have h (z : ℝ) : primitive 0 z = 0 := by simp [primitive, remainder]
  simp only [rectangle, integral_kernel, h, sub_zero]
  exact integrate_primitive W

theorem boundary_exact (W : ℝ) :
    (∫ z in (-1 : ℝ)..1, boundary W z) = -1/48 := by
  have he : boundary W = fun z : ℝ => -1/32 + (-W/16)*z + (1/16)*z^2 := by
    funext z
    unfold boundary
    ring
  rw [he, quadratic]
  ring

/-- Quantitative moving-boundary correction, after both integrations. -/
theorem boundary_error {W : ℝ} (hW : 6 ≤ W) :
    |band W - (rectangle W - 1/48)| ≤ 12/W := by
  have hp : Continuous (primitive W) := primitive_continuous (f := fun _ => W) continuous_const
  have hc : Continuous (boundary W) := by unfold boundary; fun_prop
  have he : ‖∫ z in (-1 : ℝ)..1, slice W z - (primitive W z + boundary W z)‖ ≤
      (6/W)*|(1:ℝ) - (-1)| := by
    apply intervalIntegral.norm_integral_le_of_norm_le_const
    intro z hz
    rw [Real.norm_eq_abs]
    apply slice_error hW
    exact (show z ∈ Icc (-1 : ℝ) 1 by
      rw [← uIcc_of_le (by norm_num : (-1:ℝ) ≤ 1)]
      exact uIoc_subset_uIcc hz)
  rw [intervalIntegral.integral_sub ((slice_continuous W).intervalIntegrable _ _)
      ((hp.add hc).intervalIntegrable _ _),
    intervalIntegral.integral_add (hp.intervalIntegrable _ _) (hc.intervalIntegrable _ _),
    boundary_exact, integrate_primitive, Real.norm_eq_abs, abs_of_pos (by norm_num : (0:ℝ) < 1 - (-1))] at he
  rw [band, rectangle_exact, sub_eq_add_neg _ (1/48), neg_div] at *
  exact he.trans_eq (by ring)

theorem boundary_limit :
    Tendsto (fun W => band W - rectangle W) atTop (𝓝 (-1/48)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (g := fun W : ℝ => 12/W) _ (tendsto_const_nhds.div_atTop tendsto_id)
  filter_upwards [eventually_ge_atTop (6:ℝ)] with W hW
  rw [Real.norm_eq_abs, show band W - rectangle W - -1/48 =
    band W - (rectangle W - 1/48) by ring]
  exact boundary_error hW

theorem band_error {W : ℝ} (hW : 6 ≤ W) :
    |band W - W^2/32 - 1/16| ≤ 13/W := by
  have he := boundary_error hW
  rw [rectangle_exact, abs_le] at he
  have ht : 1/(1 + 3*W^2) ≤ 1/W :=
    one_div_le_one_div_of_le (by linarith) (by nlinarith)
  have hs : 13/W = 12/W + 1/W := by ring
  have h₀ : 0 < 1/(1 + 3*W^2) := by positivity
  rw [abs_le]
  constructor <;> linarith [he.1, he.2]

theorem sharp_error {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) :
    |sharp e - 1/16| ≤ 13*e/4 := by
  have hW : 6 ≤ 4/e := (le_div_iff₀ he).mpr (by linarith)
  have h := band_error hW
  rw [show (4/e)^2 / 32 = 1/(2*e^2) by ring, show 13/(4/e) = 13*e/4 by field_simp] at h
  exact h

/-- The finite part as the dimensionless displacement cutoff tends to zero from above. -/
theorem sharp_limit : Tendsto sharp (𝓝[>] 0) (𝓝 (1/16)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have ht : Tendsto (fun e : ℝ => 13*e/4) (𝓝[>] 0) (𝓝 0) := by
    have h : Continuous (fun e : ℝ => 13*e/4) := by fun_prop
    simpa using h.continuousWithinAt (s := Ioi 0) (x := 0) |>.tendsto
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _ ht
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (by norm_num : (0:ℝ) < 2/3))] with e he he'
  rw [Real.norm_eq_abs]
  exact sharp_error he (le_of_lt he')

end LargeZExchange.Kepler
