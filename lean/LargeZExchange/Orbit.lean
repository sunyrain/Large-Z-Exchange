import LargeZExchange.Coordinates
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.MeasureTheory.Integral.Prod

/-! B3 §3. The positive-time Kepler integral with a displacement cutoff.
We omit the two radial directions. All positive integrals use the extended
nonnegative reals, so the substitutions do not presume finiteness. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set MeasureTheory
open scoped ENNReal

theorem time_strict {m : ℝ} (hm : m ∈ Ioo (-1 : ℝ) 1) :
    StrictMono (fun u => time u m) := by
  intro a b hab
  have hp : 0 < 1 - m^2 :=
    sub_pos.mpr ((sq_lt_one_iff_abs_lt_one m).mpr (abs_lt.mpr hm))
  have he : time b m - time a m =
      2*(b-a)*((1-m^2) + ((a+b)/2+m)^2 + (b-a)^2/12) := by
    unfold time
    ring
  apply sub_pos.mp
  rw [he]
  have : 0 < b-a := sub_pos.mpr hab
  positivity

theorem time_image {m : ℝ} (hm : m ∈ Ioo (-1 : ℝ) 1) :
    (fun u => time u m) '' Ioi (0:ℝ) = Ioi 0 := by
  have h0 : time 0 m = 0 := by simp [time]
  ext t
  constructor
  · rintro ⟨u, hu, rfl⟩
    exact h0 ▸ (show time 0 m < time u m from time_strict hm hu)
  intro ht
  change 0 < t at ht
  have hc : Continuous (fun u => time u m) := by unfold time; fun_prop
  have hlast : t ≤ time (2*t) m := by
    have h : 1/4 ≤ 1 + m*(2*t) + (2*t)^2/3 := by
      nlinarith [sq_nonneg (2*t-3/2), mul_pos (sub_pos.mpr hm.1) ht]
    unfold time
    nlinarith [mul_le_mul_of_nonneg_left h ht.le]
  obtain ⟨u, hu, he⟩ := intermediate_value_Icc (show 0 ≤ 2*t by positivity)
    hc.continuousOn (show t ∈ Icc (time 0 m) (time (2*t) m) by rw [h0]; exact ⟨ht.le, hlast⟩)
  refine ⟨u, lt_of_le_of_ne hu.1 ?_, he⟩
  rintro rfl
  exact ht.ne (h0.symm.trans he)

def displacement (m t : ℝ) := distance (Function.invFun (fun u => time u m) t) m

theorem displacement_at {m : ℝ} (hm : m ∈ Ioo (-1 : ℝ) 1) (u : ℝ) :
    displacement m (time u m) = distance u m := by
  unfold displacement
  rw [Function.leftInverse_invFun (time_strict hm).injective u]

def orbit (e : ℝ) : ℝ≥0∞ :=
  ∫⁻ m in Ioo (-1:ℝ) 1, ∫⁻ t in Ioi (0:ℝ),
    if e < displacement m t then
      ENNReal.ofReal ((1/2:ℝ) / (t^2 * displacement m t)) else 0

def flight (e m u : ℝ) : ℝ≥0∞ :=
  if e < distance u m then
    ENNReal.ofReal ((1/2:ℝ) * (2*(1+2*m*u+u^2)) / (time u m ^ 2 * distance u m)) else 0

theorem orbit_time_substitution (e : ℝ) :
    orbit e = ∫⁻ m in Ioo (-1:ℝ) 1, ∫⁻ u in Ioi (0:ℝ), flight e m u := by
  apply setLIntegral_congr_fun measurableSet_Ioo
  intro m hm
  have h := lintegral_image_eq_lintegral_abs_deriv_mul (s := Ioi (0:ℝ))
    (f := fun u => time u m) (f' := fun u => 2*(1+2*m*u+u^2)) measurableSet_Ioi
    (fun u _ => (time_deriv u m).hasDerivWithinAt) (time_strict hm).injective.injOn
    (fun t => if e < displacement m t then
      ENNReal.ofReal ((1/2:ℝ) / (t^2 * displacement m t)) else 0)
  rw [time_image hm] at h
  refine h.trans (setLIntegral_congr_fun measurableSet_Ioi ?_)
  intro u _
  have hp : 0 ≤ 2*(1+2*m*u+u^2) := by
    nlinarith [sq_nonneg (u+m), (sq_lt_one_iff_abs_lt_one m).mpr (abs_lt.mpr hm)]
  dsimp only
  rw [displacement_at hm, abs_of_nonneg hp, flight]
  split
  · rw [← ENNReal.ofReal_mul hp]
    congr 1
    ring
  · exact mul_zero _

theorem flight_swap (e : ℝ) :
    orbit e = ∫⁻ u in Ioi (0:ℝ), ∫⁻ m in Ioo (-1:ℝ) 1, flight e m u := by
  rw [orbit_time_substitution]
  apply lintegral_lintegral_swap
  apply Measurable.aemeasurable
  unfold Function.uncurry flight distance time
  refine Measurable.ite (measurableSet_lt measurable_const ?_) ?_ measurable_const
  · fun_prop
  · fun_prop

end LargeZExchange.Kepler
