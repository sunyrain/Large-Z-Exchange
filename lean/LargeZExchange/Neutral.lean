import LargeZExchange.Gauge

/-! The profile in (F) built directly from the regularity, slope and decay
estimates for H in chapter E. The TF equation is not assumed at the origin. -/

noncomputable section
namespace LargeZExchange.GGA
open Set Real MeasureTheory Filter
open scoped Topology

structure Neutral extends Flux.Screen where
  atZero : H 0 = 1
  values : ∀ x : ℝ, 0 < x → H x ∈ Ioc (0:ℝ) 1
  decreasing : ∀ x : ℝ, 0 < x → D x ≤ 0
  slope : ∀ x : ℝ, 0 < x → -x*D x ≤ 3*H x
  bound : ℝ
  positive : 0 < bound
  tail : ∀ x : ℝ, 0 < x → H x * x ≤ bound

namespace Neutral

variable (P : Neutral)

def shape (x : ℝ) := 1 - x * P.D x / P.H x

theorem shape_range {x : ℝ} (hx : 0 < x) : P.shape x ∈ Icc (1:ℝ) 4 := by
  have hp := (P.values x hx).1
  have hn := mul_nonpos_of_nonneg_of_nonpos hx.le (P.decreasing x hx)
  have hb := P.slope x hx
  have h : -(x*P.D x / P.H x) ≤ 3 := by
    rw [← neg_div, ← neg_mul, div_le_iff₀ hp]
    exact hb
  unfold shape
  exact ⟨by linarith [div_nonpos_of_nonpos_of_nonneg hn hp.le], by linarith⟩

theorem cont_H : ContinuousOn P.H (Ici 0) := by
  intro x hx
  rcases (show 0 ≤ x from hx).eq_or_lt with rfl | h
  · rw [← continuousWithinAt_Ioi_iff_Ici, ContinuousWithinAt, P.atZero]
    exact P.origin
  exact (P.first _ h).continuousAt.continuousWithinAt

theorem cont_shape : ContinuousOn P.shape (Ici 0) := by
  have hc : ContinuousOn (fun x => x*P.D x) (Ici (0:ℝ)) := by
    intro x hx
    rcases (show 0 ≤ x from hx).eq_or_lt with rfl | h
    · rw [← continuousWithinAt_Ioi_iff_Ici, ContinuousWithinAt]
      simp only [zero_mul]
      exact P.inner
    exact (continuousAt_id.mul (P.second _ h).continuousAt).continuousWithinAt
  exact continuousOn_const.sub (hc.div P.cont_H (fun x hx => by
    rcases (show 0 ≤ x from hx).eq_or_lt with rfl | h
    · rw [P.atZero]; norm_num
    exact (P.values _ h).1.ne'))

def w (x : ℝ) := P.H x * P.shape x ^ 2
def s (x : ℝ) := P.shape x ^ 2 / P.H x

theorem shape_sq {x : ℝ} (hx : 0 < x) : P.shape x ^ 2 ≤ 16 := by
  obtain ⟨ha, hb⟩ := P.shape_range hx
  nlinarith

theorem s_positive {x : ℝ} (hx : 0 < x) : 0 < P.s x := by
  have h := (P.values x hx).1
  have h' : 0 < P.shape x := zero_lt_one.trans_le (P.shape_range hx).1
  unfold s
  positivity

/-- The continuous extension to x < 0 is never sampled in the radial integral. -/
def profile : Profile where
  W x := P.w (max x 0)
  S x := P.s (max x 0)
  continuousW := by
    have hw : ContinuousOn P.w (Ici 0) := P.cont_H.mul (P.cont_shape.pow 2)
    exact hw.comp_continuous (continuous_id.max continuous_const) (fun x => mem_Ici.mpr (le_max_right x 0))
  continuousS := by
    have hs : ContinuousOn P.s (Ici 0) := (P.cont_shape.pow 2).div P.cont_H (fun x hx => by
      rcases (show 0 ≤ x from hx).eq_or_lt with rfl | h
      · rw [P.atZero]; norm_num
      exact (P.values _ h).1.ne')
    exact hs.comp_continuous (continuous_id.max continuous_const) (fun x => mem_Ici.mpr (le_max_right x 0))
  W0 := by simp [w, shape, P.atZero]
  S0 := by simp [s, shape, P.atZero]
  C := 16 + 16*P.bound
  Cpos := by have := P.positive; positivity
  positive x hx := by
    rw [max_eq_left hx.le, w]
    exact mul_nonneg (P.values _ hx).1.le (sq_nonneg _)
  bound x hx := by
    rw [max_eq_left hx.le, w]
    exact ((mul_le_of_le_one_left (sq_nonneg _) (P.values _ hx).2).trans
      (P.shape_sq hx)).trans (le_add_of_nonneg_right (by have := P.positive; positivity))
  decay x hx := by
    rw [max_eq_left hx.le, w, mul_comm (P.H _), mul_assoc]
    have hh : 0 ≤ P.H x*x := mul_nonneg (P.values _ hx).1.le hx.le
    exact (mul_le_mul (P.shape_sq hx) (P.tail x hx) hh (by norm_num)).trans
      (le_add_of_nonneg_left (by norm_num))
  screen x hx := by
    rw [max_eq_left hx.le, w, s]
    have h := P.values x hx
    exact (mul_le_of_le_one_left (sq_nonneg _) h.2).trans
      (le_div_self (sq_nonneg _) h.1 h.2)

theorem positive_S (x : ℝ) (hx : 0 < x) : 0 < P.profile.S x := by
  simp only [profile, max_eq_left hx.le]
  exact P.s_positive hx

def k (x : ℝ) := √(2*P.H x/x)
def density (x : ℝ) := P.k x ^ 3 / (3*π^2)

theorem k_pos {x : ℝ} (hx : 0 < x) : 0 < P.k x := by
  have := (P.values x hx).1
  unfold k
  positivity

theorem k_sq {x : ℝ} (hx : 0 < x) : P.k x ^ 2 = 2 * P.H x / x := by
  have := (P.values x hx).1
  exact sq_sqrt (by positivity)

theorem k_deriv {x : ℝ} (hx : 0 < x) :
    HasDerivAt P.k (-(P.k x)*P.shape x/(2*x)) x := by
  have hp := (P.values x hx).1
  have hk := P.k_pos hx
  have h := ((P.first x hx).const_mul 2).div (hasDerivAt_id' x) hx.ne'
  convert h.sqrt (show 2*P.H x / x ≠ 0 by positivity) using 1
  change _ = _ / (2*P.k x)
  rw [shape]
  field_simp
  rw [P.k_sq hx]
  field_simp
  ring

theorem density_deriv {x : ℝ} (hx : 0 < x) :
    HasDerivAt P.density (-(3*P.shape x)*P.density x/(2*x)) x := by
  have hk := P.k_pos hx
  have hπ := Real.pi_pos
  convert ((P.k_deriv hx).pow 3).div_const (3*π^2) using 1
  rw [density]
  field_simp
  ring

def reduced (ε x : ℝ) :=
  ε * (deriv P.density x)^2 / (4 * P.k x ^ 2 * P.density x ^ 2)

theorem reduced_eq {x : ℝ} (hx : 0 < x) (ε : ℝ) :
    P.reduced ε x = A * ε / x * P.profile.S x := by
  have hk := P.k_pos hx
  have hp := (P.values x hx).1
  have hπ := Real.pi_pos
  have hn : 0 < P.density x := by unfold density; positivity
  rw [reduced, (P.density_deriv hx).deriv, P.k_sq hx]
  simp only [profile, max_eq_left hx.le, s, A]
  field_simp
  ring

/-- Positive magnitude above LDA in radial TF units. -/
def energy (μ κ b Z : ℝ) :=
  let ε := exp (-(2*log Z/3))
  ∫ x in Ioi (0:ℝ), (432/ε) * P.H x ^ 2 * (factor μ κ b (P.reduced ε x) - 1)

theorem energy_eq {μ κ b : ℝ} (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) (Z : ℝ) :
    P.energy μ κ b Z = correction P.profile (pade hm hk hb) Z := by
  unfold energy correction
  rw [← integral_const_mul]
  apply setIntegral_congr_fun measurableSet_Ioi
  intro x hx
  have hx' : 0 < x := hx
  have hp := (P.values _ hx').1
  have he := exp_pos (-(2*log Z/3))
  have hs := P.positive_S x hx'
  have ha := A_pos
  dsimp only
  rw [P.reduced_eq hx', factor_eq hm hk hb (by positivity), add_sub_cancel_left]
  simp only [radialIntegrand, profile, max_eq_left hx'.le, pade, w, s, A]
  field_simp
  ring

theorem energy_limit {μ κ b : ℝ} (hm : 0 < μ) (hk : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun Z => P.energy μ κ b Z / log Z) atTop (𝓝 (81*μ)) := by
  simp_rw [P.energy_eq hm hk hb]
  simpa only [pade, response_zero] using radial_limit P.profile (pade hm hk hb)

/-- Both the field in the weak divergence and the exchange integrand
now come from the very same radial screening function. -/
theorem localization (W : Gauge.Test) {κ b : ℝ} (hk : 0 < κ) (hb : 0 ≤ b) :
    let R := pade (by norm_num : (0:ℝ) < 17/81) hk hb
    Tendsto (fun Z => correction (Gauge.localize P.profile W) R Z / log Z) atTop (𝓝 17) ∧
    Tendsto (fun Z => correction (Gauge.localize P.profile W) R Z / log Z +
      Gauge.shift P.toScreen W (Gauge.inverseScale P.profile) (2*log Z/3))
        atTop (𝓝 (21-4*Gauge.mass P.toScreen W)) := by
  intro R
  exact Gauge.localized_target _ _ _ P.positive_S R (by simp [R, pade, response_zero])

end Neutral
end LargeZExchange.GGA
