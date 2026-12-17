import LargeZExchange.Returns

/-! A rational certificate for the angular first absolute moment. The
coordinate s is r-1, and z is the absolute cosine of the polar angle. -/

namespace LargeZExchange.Angular
noncomputable section
open MeasureTheory Set

def weight (s : ℝ) := 3/8*(1+s)^2
def displacement (s z : ℝ) := 1-2*(1-s^2)*(1-z^2)
def cap (s : ℝ) := 7/10*(1-(4*s/3)^4)
def primitive (s z : ℝ) := (1-2*(1-s^2))*z + 2/3*(1-s^2)*z^3

def average (f : ℝ → ℝ) : ℝ :=
  ∫ s in (-1:ℝ)..1, weight s * ∫ z in (0:ℝ)..1, f (displacement s z)

theorem angular_continuous {f : ℝ → ℝ} (hf : Continuous f) :
    Continuous fun s => ∫ z in (0:ℝ)..1, f (displacement s z) := by
  apply intervalIntegral.continuous_parametric_intervalIntegral_of_continuous'
    (f := fun s z => f (displacement s z))
  unfold Function.uncurry displacement
  fun_prop

theorem weight_nonneg (s : ℝ) : 0 ≤ weight s := by unfold weight; positivity

theorem in_range {s z : ℝ} (hs : s ∈ Icc (-1:ℝ) 1) (hz : z ∈ Icc (0:ℝ) 1) :
    |displacement s z| ≤ 1 := by
  have a : 0 ≤ 1-s^2 := by nlinarith [hs.1,hs.2]
  have b : 0 ≤ 1-z^2 := by nlinarith [hz.1,hz.2]
  unfold displacement
  rw [abs_le]
  constructor
  · nlinarith [mul_nonneg (sq_nonneg s) b,sq_nonneg z]
  nlinarith [mul_nonneg a b]

theorem cap_range {s : ℝ} (hs : s ∈ Icc (-3/4:ℝ) (3/4)) :
    cap s ∈ Icc (0:ℝ) 1 := by
  have h : |4*s/3| ≤ 1 := abs_le.mpr (by constructor <;> linarith [hs.1,hs.2])
  have hu := pow_le_pow_left₀ (abs_nonneg _) h 4
  rw [← abs_pow, abs_of_nonneg (by positivity : 0 ≤ (4*s/3)^4)] at hu
  unfold cap
  constructor <;> linarith [show 0 ≤ (4*s/3)^4 by positivity]

theorem signed (s b : ℝ) :
    (∫ z in (0:ℝ)..b, displacement s z) = primitive s b := by
  have e : displacement s = fun z => (1-2*(1-s^2)) + (2*(1-s^2))*z^2 := by
    funext z
    unfold displacement
    ring
  rw [e,intervalIntegral.integral_add,intervalIntegral.integral_const,
      intervalIntegral.integral_const_mul,integral_pow,smul_eq_mul]
  · unfold primitive
    norm_num
    ring
  all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _

theorem signed_total : (∫ s in (-1:ℝ)..1, weight s * primitive s 1) = 1/5 := by
  have e : (fun s => weight s * primitive s 1) =
      fun s => 1/2*s^4 + 1*s^3 + 3/8*s^2 + (-1/4)*s^1 + (-1/8)*s^0 := by
    funext s
    unfold weight primitive
    ring
  rw [e]
  simp (disch := exact Continuous.intervalIntegrable (by fun_prop) _ _)
    only [intervalIntegral.integral_add,intervalIntegral.integral_const_mul,integral_pow]
  norm_num

theorem squared_inner (s : ℝ) :
    (∫ z in (0:ℝ)..1, (displacement s z)^2) =
      32/15*s^4 - 8/5*s^2 + 7/15 := by
  have e : (fun z => (displacement s z)^2) =
      fun z => (2*s^2-1)^2*z^0 + (4*(2*s^2-1)*(1-s^2))*z^2 + (4*(1-s^2)^2)*z^4 := by
    funext z
    unfold displacement
    ring
  rw [e]
  simp (disch := exact Continuous.intervalIntegrable (by fun_prop) _ _)
    only [intervalIntegral.integral_add,intervalIntegral.integral_const_mul,integral_pow]
  norm_num
  ring

theorem squared : average (fun x => x^2) = 197/525 := by
  have e : (fun s => weight s * ∫ z in (0:ℝ)..1, (displacement s z)^2) =
      fun s => 4/5*s^6 + 8/5*s^5 + 1/5*s^4 + (-6/5)*s^3 + (-17/40)*s^2 +
        7/20*s^1 + 7/40*s^0 := by
    funext s
    rw [squared_inner]
    unfold weight
    ring
  rw [average,e]
  simp (disch := exact Continuous.intervalIntegrable (by fun_prop) _ _)
    only [intervalIntegral.integral_add,intervalIntegral.integral_const_mul,integral_pow]
  norm_num

set_option maxHeartbeats 1500000 in
theorem cap_total :
    (∫ s in (-3/4:ℝ)..(3/4), weight s * (-2 * primitive s (cap s))) =
      23734301/70720000 := by
  have e : (fun s => weight s * (-2 * primitive s (cap s))) =
      fun s => (-359661568/66430125)*s^16 + (-719323136/66430125)*s^15 +
        719323136/66430125*s^13 + 701059072/66430125*s^12 +
        2809856/273375*s^11 + (-2809856/273375)*s^9 + (-942256/273375)*s^8 +
        3808/1125*s^7 + 224/135*s^6 + (-224/3375)*s^5 + (-49231/54000)*s^4 +
        (-1757/1000)*s^3 + (-21/40)*s^2 + 707/1000*s^1 + 707/2000*s^0 := by
    funext s
    unfold weight primitive cap
    ring
  rw [e]
  simp (disch := exact Continuous.intervalIntegrable (by fun_prop) _ _)
    only [intervalIntegral.integral_add,intervalIntegral.integral_const_mul,integral_pow]
  norm_num

def excess (s : ℝ) : ℝ :=
  ∫ z in (0:ℝ)..1, (|displacement s z| - displacement s z)

theorem excess_nonneg (s : ℝ) : 0 ≤ excess s := by
  exact intervalIntegral.integral_nonneg (by norm_num) (fun _ _ => sub_nonneg.mpr (le_abs_self _))

theorem cap_bound {s : ℝ} (hs : s ∈ Icc (-3/4:ℝ) (3/4)) :
    -2 * primitive s (cap s) ≤ excess s := by
  have hb := cap_range hs
  have h : Continuous (displacement s) := by unfold displacement; fun_prop
  rw [← signed, ← intervalIntegral.integral_const_mul]
  refine (intervalIntegral.integral_mono hb.1
    (((continuous_const (y := (-2:ℝ))).mul h).intervalIntegrable _ _)
    ((h.abs.sub h).intervalIntegrable _ _) ?_).trans ?_
  · intro z
    change -2 * displacement s z ≤ |displacement s z| - displacement s z
    linarith [neg_le_abs (displacement s z)]
  exact intervalIntegral.integral_mono_interval le_rfl hb.1 hb.2
    (Filter.Eventually.of_forall fun _ => sub_nonneg.mpr (le_abs_self _))
    ((h.abs.sub h).intervalIntegrable _ _)

/-- The additional integral uses a trial sign on a quartic cap. -/
theorem absolute_lower : 37878301/70720000 ≤ average abs := by
  have hw : Continuous weight := by unfold weight; fun_prop
  have hc : Continuous excess :=
    angular_continuous (f := fun x => |x|-x) (by fun_prop)
  have he : Continuous (fun s => weight s * excess s) := hw.mul hc
  have hp : Continuous (fun s => weight s * (-2 * primitive s (cap s))) := by
    unfold weight primitive cap
    fun_prop
  have b : 23734301/70720000 ≤ ∫ s in (-1:ℝ)..1, weight s * excess s := by
    rw [← cap_total]
    refine (intervalIntegral.integral_mono_on (by norm_num : (-3/4:ℝ) ≤ 3/4)
      (hp.intervalIntegrable _ _) (he.intervalIntegrable _ _)
      (fun s hs => mul_le_mul_of_nonneg_left (cap_bound hs) (weight_nonneg s))).trans ?_
    exact intervalIntegral.integral_mono_interval (by norm_num) (by norm_num) (by norm_num)
      (Filter.Eventually.of_forall fun s => mul_nonneg (weight_nonneg s) (excess_nonneg s))
      (he.intervalIntegrable _ _)
  have e : (fun s => weight s * excess s) =
      fun s => (weight s * ∫ z in (0:ℝ)..1, |displacement s z|) -
        weight s * primitive s 1 := by
    funext s
    have hd : Continuous (displacement s) := by unfold displacement; fun_prop
    rw [excess,intervalIntegral.integral_sub (hd.abs.intervalIntegrable _ _)
      (hd.intervalIntegrable _ _),signed,mul_sub]
  rw [e,intervalIntegral.integral_sub, signed_total] at b
  · unfold average
    linarith
  · exact (hw.mul (angular_continuous continuous_abs)).intervalIntegrable _ _
  exact Continuous.intervalIntegrable (by unfold weight primitive; fun_prop) _ _

end
end LargeZExchange.Angular
