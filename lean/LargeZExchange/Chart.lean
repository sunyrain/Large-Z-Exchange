import LargeZExchange.Orbit

/-! B3 §3.1. Ranges, injectivity and the two consecutive substitutions.
For w = 1 the inverse chart has a singularity at z = -1. The open
angular interval removes this endpoint before either use of Tonelli. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set MeasureTheory
open scoped ENNReal Classical

def angles : Set ℝ := Ioo (-1) 1

theorem angle_image {u : ℝ} (hu : 0 < u) :
    angle u '' (angle u ⁻¹' angles ∩ Ioi 0) = angles := by
  ext m
  constructor
  · rintro ⟨w, hw, rfl⟩
    exact hw.1
  intro hm
  have hl : -1 < m := hm.1
  have hp : 0 < 1 + 4*m/u + 4/u^2 := by
    field_simp
    nlinarith [sq_nonneg (u-2), mul_pos (sub_pos.mpr hl) hu]
  let w := Real.sqrt (1 + 4*m/u + 4/u^2)
  have he : angle u w = m := by
    unfold angle w
    rw [Real.sq_sqrt hp.le]
    field_simp
    ring
  exact ⟨w, ⟨show angle u w ∈ angles by rwa [he], Real.sqrt_pos.mpr hp⟩, he⟩

theorem angle_injective {u : ℝ} (hu : 0 < u) :
    InjOn (angle u) (angle u ⁻¹' angles ∩ Ioi 0) := by
  intro w hw v hv he
  have hs : w^2 = v^2 := by
    unfold angle at he
    exact mul_left_cancel₀ hu.ne' (by linarith : u*w^2 = u*v^2)
  exact (sq_eq_sq₀ (le_of_lt hw.2) (le_of_lt hv.2)).mp hs

theorem denom_pos {w z : ℝ} (hw : 0 < w) (hz : z ∈ angles) : 0 < denom w z := by
  unfold denom
  nlinarith [sq_nonneg (w-1), mul_pos hw (sub_pos.mpr hz.1)]

theorem open_angle_iff {u w z : ℝ} (hu : 0 < u) (hw : 0 < w)
    (hr : u^2 * denom w z = 4) : angle u w ∈ angles ↔ z ∈ angles := by
  have he : angle u w = -u*(1 + w*z)/2 := by
    unfold angle
    unfold denom at hr
    field_simp
    linarith
  have hg : 1 - (angle u w)^2 = (u^2*w^2/4) * (1 - z^2) := by
    rw [he]
    unfold denom at hr
    linarith
  rw [angles, mem_Ioo, mem_Ioo, ← abs_lt, ← abs_lt, ← sq_lt_one_iff_abs_lt_one,
    ← sq_lt_one_iff_abs_lt_one, ← sub_pos, hg, mul_pos_iff_of_pos_left (by positivity),
    sub_pos]

theorem radius_image {w : ℝ} (hw : 0 < w) :
    radius w '' angles = (fun u => angle u w) ⁻¹' angles ∩ Ioi 0 := by
  ext u
  constructor
  · rintro ⟨z, hz, rfl⟩
    have hd := denom_pos hw hz
    have hu : 0 < radius w z := by unfold radius; positivity
    exact ⟨(open_angle_iff hu hw (radius_relation hd)).mpr hz, hu⟩
  rintro ⟨hm, hu⟩
  change 0 < u at hu
  let z := (4/u^2 - 1 - w^2)/(2*w)
  have hd : denom w z = 4/u^2 := by
    unfold denom z
    field_simp
    ring
  have hr : u^2 * denom w z = 4 := by rw [hd]; field_simp
  refine ⟨z, (open_angle_iff hu hw hr).mp hm, ?_⟩
  rw [radius, hd, Real.sqrt_div (by norm_num), Real.sqrt_sq hu.le,
    show Real.sqrt 4 = 2 by rw [show (4:ℝ) = 2^2 by norm_num, Real.sqrt_sq (by norm_num)]]
  field_simp

theorem radius_injective {w : ℝ} (hw : 0 < w) :
    InjOn (radius w) angles := by
  intro a ha b hb he
  have hd := denom_pos hw hb
  have hp : 0 < radius w b := by unfold radius; positivity
  have h := radius_relation (denom_pos hw ha)
  rw [he] at h
  have he' := mul_left_cancel₀ (pow_ne_zero 2 hp.ne') (h.trans (radius_relation hd).symm)
  unfold denom at he'
  exact mul_left_cancel₀ (show 2*w ≠ 0 by positivity) (by linarith : 2*w*a = 2*w*b)

def chart (e u w : ℝ) : ℝ≥0∞ :=
  if angle u w ∈ angles then
    ENNReal.ofReal |u*w/2| * flight e (angle u w) u else 0

theorem angle_integral (e : ℝ) {u : ℝ} (hu : 0 < u) :
    (∫⁻ m in angles, flight e m u) = ∫⁻ w in Ioi (0:ℝ), chart e u w := by
  have hs : MeasurableSet (angle u ⁻¹' angles) :=
    (show Continuous (angle u) by unfold angle; fun_prop).measurable measurableSet_Ioo
  have h := lintegral_image_eq_lintegral_abs_deriv_mul (hs.inter measurableSet_Ioi)
    (f' := fun w => u*w/2) (fun w _ => (angle_deriv u w).hasDerivWithinAt)
    (angle_injective hu) (fun m => flight e m u)
  rw [angle_image hu, ← setLIntegral_indicator hs] at h
  exact h

theorem chart_swap (e : ℝ) :
    orbit e = ∫⁻ w in Ioi (0:ℝ), ∫⁻ u in Ioi (0:ℝ), chart e u w := by
  rw [flight_swap]
  refine (setLIntegral_congr_fun measurableSet_Ioi (fun u hu => angle_integral e hu)).trans ?_
  apply lintegral_lintegral_swap
  apply Measurable.aemeasurable
  unfold Function.uncurry chart
  apply Measurable.ite
  · exact (show Measurable (fun p : ℝ × ℝ => angle p.1 p.2) by
      unfold angle; fun_prop) measurableSet_Ioo
  · apply Measurable.mul
    · fun_prop
    unfold flight distance time angle
    refine Measurable.ite (measurableSet_lt measurable_const ?_) ?_ measurable_const
    · fun_prop
    · fun_prop
  · exact measurable_const

def strip (W w z : ℝ) : ℝ≥0∞ :=
  if lower W z < w ∧ w < upper W z then ENNReal.ofReal (kernel w z) else 0

theorem radius_integral {e w : ℝ} (he : 0 < e) (he' : e ≤ 2/3) (hw : 0 < w) :
    (∫⁻ u in Ioi (0:ℝ), chart e u w) = ∫⁻ z in angles, strip (4/e) w z := by
  have hs : MeasurableSet ((fun u => angle u w) ⁻¹' angles) :=
    (show Measurable (fun u => angle u w) by unfold angle; fun_prop) measurableSet_Ioo
  have h := lintegral_image_eq_lintegral_abs_deriv_mul (show MeasurableSet angles from
      measurableSet_Ioo) (f' := fun z => -w*(radius w z)^3/4)
    (fun z hz => (radius_deriv (denom_pos hw hz)).hasDerivWithinAt) (radius_injective hw)
    (fun u => ENNReal.ofReal |u*w/2| * flight e (angle u w) u)
  rw [radius_image hw, ← setLIntegral_indicator hs] at h
  refine h.trans (setLIntegral_congr_fun measurableSet_Ioo ?_)
  intro z hz
  have hd := denom_pos hw hz
  have hj := jacobian hw hd
  dsimp only at hj ⊢
  rw [(time_deriv _ _).deriv, (angle_deriv _ _).deriv, (radius_deriv hd).deriv] at hj
  simp only [flight, distance_cutoff he he' hw (Ioo_subset_Icc_self hz) hd, strip]
  split
  · rw [← ENNReal.ofReal_mul (abs_nonneg _), ← ENNReal.ofReal_mul (abs_nonneg _), ← hj]
    congr 1
    ring
  · simp

theorem orbit_strip {e : ℝ} (he : 0 < e) (he' : e ≤ 2/3) :
    orbit e = ∫⁻ z in angles, ∫⁻ w in Ioi (0:ℝ), strip (4/e) w z := by
  rw [chart_swap]
  refine (setLIntegral_congr_fun measurableSet_Ioi
    (fun _ hw => radius_integral he he' hw)).trans ?_
  apply lintegral_lintegral_swap
  apply Measurable.aemeasurable
  unfold Function.uncurry strip
  have hl := measurableSet_lt (show Measurable (fun p : ℝ × ℝ => lower (4/e) p.2)
    by unfold lower; fun_prop) measurable_fst
  have hr := measurableSet_lt measurable_fst (show Measurable
    (fun p : ℝ × ℝ => upper (4/e) p.2) by unfold upper; fun_prop)
  refine Measurable.ite (hl.inter hr) ?_ measurable_const
  unfold kernel
  fun_prop

end LargeZExchange.Kepler
