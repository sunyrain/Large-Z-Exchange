import LargeZExchange.Flux
import LargeZExchange.Radial

/-! Explicit examples for testing the admissibility assumptions. The simple
screen below only models endpoint behavior. It need not solve the TF equation. -/

noncomputable section
namespace LargeZExchange.Examples
open Filter Set Real
open scoped Topology

def weight (a : ℝ) := 30*(a-1)^2*(a-2)^2
def dw (a : ℝ) := 120*(a-1)^3 - 180*(a-1)^2 + 60*(a-1)
def ddw (a : ℝ) := 360*(a-1)^2 - 360*(a-1) + 60
def cutoff (a : ℝ) := 1 - (6*(a-1)^5 - 15*(a-1)^4 + 10*(a-1)^3)

theorem weight_mass : (∫ a in (1:ℝ)..2, weight a) = 1 := by
  apply cutoff_mass (ζ := cutoff) (by unfold weight; fun_prop) _ (by norm_num [cutoff])
    (by norm_num [cutoff])
  intro a
  have h := (hasDerivAt_id' a).sub_const 1
  convert ((((h.pow 5).const_mul 6).sub ((h.pow 4).const_mul 15)).add
    ((h.pow 3).const_mul 10)).const_sub 1 using 1
  unfold weight
  ring

def window : Near.Window where
  w := weight
  d := dw
  dd := ddw
  dw a := by
    have h := hasDerivAt_id' a
    convert ((((h.sub_const 1).pow 2).const_mul 30).mul ((h.sub_const 2).pow 2)) using 1
    simp only [Pi.pow_apply]
    unfold dw
    ring
  d2w a := by
    have h := (hasDerivAt_id' a).sub_const 1
    convert (((h.pow 3).const_mul 120).sub ((h.pow 2).const_mul 180)).add
      (h.const_mul 60) using 1
    unfold ddw
    ring
  hc := by unfold ddw; fun_prop
  edges a ha := by rcases ha with rfl | rfl <;> norm_num [weight, dw]
  positive a _ := by unfold weight; positivity
  mass := weight_mass

/-- An explicit screen with the two limiting radial fluxes. -/
def screen : Flux.Screen where
  H r := 1/(1+r)
  D r := -1/(1+r)^2
  DD r := 2/(1+r)^3
  first r hr := by
    convert (hasDerivAt_const r (1:ℝ)).div ((hasDerivAt_id' r).const_add 1)
      (by positivity) using 1
    ring
  second r hr := by
    convert (hasDerivAt_const r (-1:ℝ)).div (((hasDerivAt_id' r).const_add 1).pow 2)
      (by simp only [Pi.pow_apply]; positivity) using 1
    simp only [Pi.pow_apply]
    field_simp
    ring
  continuous := by
    intro r hr
    have : 0 < r := hr
    apply ContinuousAt.continuousWithinAt
    fun_prop (disch := positivity)
  origin := by
    have h : ContinuousAt (fun x : ℝ => 1/(1+x)) 0 := by fun_prop (disch := norm_num)
    simpa using h.continuousWithinAt (s := Ioi 0) |>.tendsto
  inner := by
    have h : ContinuousAt (fun x : ℝ => x*(-1/(1+x)^2)) 0 := by fun_prop (disch := norm_num)
    simpa using h.continuousWithinAt (s := Ioi 0) |>.tendsto
  decay := tendsto_const_nhds.div_atTop (tendsto_atTop_add_const_left _ 1 tendsto_id)
  outer := by
    have h : Tendsto (fun r : ℝ => 1/(1+r)) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop (tendsto_atTop_add_const_left _ 1 tendsto_id)
    have hp := (h.pow 2).sub h
    norm_num at hp
    apply hp.congr'
    filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
    field_simp
    ring

def profile : GGA.Profile where
  W x := 1/(1+|x|)
  S _ := 1
  continuousW := continuous_const.div (by fun_prop) (fun _ => by positivity)
  continuousS := continuous_const
  W0 := by norm_num
  S0 := rfl
  C := 1
  Cpos := zero_lt_one
  positive x _ := by positivity
  bound x _ := (div_le_one (by positivity)).mpr (le_add_of_nonneg_right (abs_nonneg _))
  decay x hx := by
    rw [abs_of_pos hx, div_mul_eq_mul_div, div_le_one (by positivity)]
    linarith
  screen x _ := (div_le_one (by positivity)).mpr (le_add_of_nonneg_right (abs_nonneg _))

end LargeZExchange.Examples
