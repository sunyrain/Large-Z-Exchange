import LargeZExchange.Profile
import Mathlib.Tactic.FieldSimp

/-! The bounded rational GGA used in the smooth-density comparison.
The hydrogen calibration is a separate numerical calculation. -/

noncomputable section
namespace LargeZExchange.GGA
open Filter Set Real
open scoped Topology

def factor (μ κ b p : ℝ) :=
  1 + κ * (1 - 1 / (1 + μ*p/κ + b*(μ*p/κ)^2))

def response (μ κ b p : ℝ) :=
  let t := μ * max p 0 / κ
  μ * (1 + b*t) / (1 + t + b*t^2)

variable {μ κ b p : ℝ}

theorem response_eq (hp : 0 ≤ p) :
    response μ κ b p = μ*(1+b*(μ*p/κ))/(1+μ*p/κ+b*(μ*p/κ)^2) := by
  simp only [response, max_eq_left hp]

theorem response_zero (μ κ b : ℝ) : response μ κ b 0 = μ := by simp [response]

theorem factor_eq (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) (hp : 0 ≤ p) :
    factor μ κ b p = 1 + p * response μ κ b p := by
  rw [factor, response_eq hp]
  have hd : 0 < 1+μ*p/κ+b*(μ*p/κ)^2 := by positivity
  field_simp
  ring

theorem factor_range (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) (hp : 0 ≤ p) :
    1 ≤ factor μ κ b p ∧ factor μ κ b p < 1 + κ := by
  have h : 1 ≤ 1+μ*p/κ+b*(μ*p/κ)^2 :=
    (le_add_of_nonneg_right (by positivity : 0 ≤ μ*p/κ)).trans
      (le_add_of_nonneg_right (by positivity))
  have hd : 0 < 1+μ*p/κ+b*(μ*p/κ)^2 := by positivity
  have hlo := (div_le_one hd).mpr h
  have hi : 0 < 1/(1+μ*p/κ+b*(μ*p/κ)^2) := by positivity
  rw [factor]
  constructor
  · exact le_add_of_nonneg_right (mul_nonneg hκ.le (sub_nonneg.mpr hlo))
  exact add_lt_add_left (mul_lt_of_lt_one_right hκ (sub_lt_self _ hi)) _

theorem factor_strict_curvature (hμ : 0 < μ) (hκ : 0 < κ) (hp : 0 < p)
    {c : ℝ} (hb : 0 ≤ b) (hbc : b < c) : factor μ κ b p < factor μ κ c p := by
  unfold factor
  have hd : 0 < 1+μ*p/κ+b*(μ*p/κ)^2 := by positivity
  exact add_lt_add_left (mul_lt_mul_of_pos_left (sub_lt_sub_left
    (one_div_lt_one_div_of_lt hd (add_lt_add_left
      (mul_lt_mul_of_pos_right hbc (by positivity)) _)) _) hκ) _

theorem response_continuous (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) :
    Continuous (response μ κ b) := by
  unfold response
  apply Continuous.div (by fun_prop) (by fun_prop)
  intro x
  have : 0 ≤ max x (0:ℝ) := le_max_right _ _
  positivity

theorem response_bound (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) (hp : 0 ≤ p) :
    response μ κ b p ≤ μ*(1+b) := by
  rw [response_eq hp, div_le_iff₀ (by positivity)]
  set t := μ*p/κ
  have ht : 0 ≤ t := by unfold t; positivity
  have h : 0 ≤ μ*(b + t + (1+b)*b*t^2) := by positivity
  linarith

def pade (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) : Response where
  g := response μ κ b
  continuous := response_continuous hμ hκ hb
  M := μ*(1+b)+κ
  Mpos := by positivity
  positive p hp := by rw [response_eq hp]; positivity
  bounded p hp := (response_bound hμ hκ hb hp).trans (le_add_of_nonneg_right hκ.le)
  saturated p hp := by
    have h := (factor_range hμ hκ hb hp).2
    rw [factor_eq hμ hκ hb hp] at h
    have : 0 < μ*(1+b) := by positivity
    linarith

theorem small_gradient_limit (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun p => (factor μ κ b p - 1)/p) (𝓝[>] 0) (𝓝 μ) := by
  have h := (response_continuous hμ hκ hb).continuousWithinAt (s := Ioi 0) (x := 0)
  rw [ContinuousWithinAt, response_zero] at h
  apply h.congr'
  filter_upwards [self_mem_nhdsWithin] with p hp
  have hpos : 0 < p := hp
  rw [factor_eq hμ hκ hb hpos.le]
  field_simp
  ring

/-- A linked coefficient proof for the exact rational model at any curvature. -/
theorem pade_limit (P : Profile) (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (coefficient P (pade hμ hκ hb)) atTop (𝓝 (81*μ)) := by
  simpa only [pade, response_zero] using coefficient_limit P (pade hμ hκ hb)

theorem target_limit (P : Profile) (hκ : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (coefficient P (pade (by norm_num : (0:ℝ) < 17/81) hκ hb)) atTop (𝓝 17) := by
  have h := pade_limit P (by norm_num : (0:ℝ) < 17/81) hκ hb
  norm_num at h
  exact h

/-- Holding the ordinary second-order slope fixed prevents matching 17 by
adjusting higher powers of the gradient in any admissible response. -/
theorem gradient_incompatibility (P : Profile) (R : Response) (h : R.g 0 = 10/81) :
    ¬ Tendsto (coefficient P R) atTop (𝓝 17) := by
  intro he
  have hlim := tendsto_nhds_unique (coefficient_limit P R) he
  rw [h] at hlim
  norm_num at hlim

end LargeZExchange.GGA
