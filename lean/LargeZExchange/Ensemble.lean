import LargeZExchange.Replacement

/-! Scalar summation in G. The fixed-annulus estimate and the common
potential estimates for the zero modes are inputs. The terminal bound
uses distance in shells from the nuclear end, independent of the index
used in the fixed-annulus limit. -/

noncomputable section
namespace LargeZExchange.Ensemble
open Filter Real Replacement
open scoped Topology BigOperators

/-- Absorb the cross term in the local high-angular-momentum bound (G2).
Here u is the inverse angular momentum, and a includes all fixed constants. -/
theorem absorb {x u C a : ℝ} (hx : 0 ≤ x) (hu : 0 ≤ u) (ha : a ≤ 1/4)
    (h : x^2 ≤ C*u^2 + a*x*(x+u)) : x^2 ≤ (2*C+1)*u^2 := by
  have hb := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ha hx) (add_nonneg hx hu)
  nlinarith [sq_nonneg (x-u), sq_nonneg u]

def nuclear (ρ : ℝ) (k : ℕ) := (1+(k:ℝ))*ρ^k

theorem nuclear_sum {ρ : ℝ} (hr : 0 ≤ ρ) (hu : ρ < 1) : Summable (nuclear ρ) := by
  have h := summable_norm_pow_mul_geometric_of_norm_lt_one 1
    (show ‖ρ‖ < 1 by rw [norm_of_nonneg hr]; exact hu)
  have h' : Summable (fun n : ℕ => (n:ℝ)*ρ^n) := by
    have he (n : ℕ) : ‖(n:ℝ)*ρ^n‖ = (n:ℝ)*ρ^n := Real.norm_of_nonneg (by positivity)
    simpa only [pow_one, he] using h
  unfold nuclear
  simpa only [add_mul, one_mul] using (summable_geometric_of_lt_one hr hu).add h'

def exterior (η : ℝ) (Z : ℕ) :=
  (1 + 1/ell Z) * ((Z:ℝ)^(1/3-4*η) + (Z:ℝ)^(1/12-11*η/8))

theorem exterior_limit {η : ℝ} (hη : 1/12 < η) :
    Tendsto (exterior η) atTop (𝓝 0) := by
  have h₁ := (tendsto_rpow_neg_atTop (by linarith : 0 < 4*η-1/3)).comp
    (tendsto_natCast_atTop_atTop (R := ℝ))
  have h₂ := (tendsto_rpow_neg_atTop (by linarith : 0 < 11*η/8-1/12)).comp
    (tendsto_natCast_atTop_atTop (R := ℝ))
  have hl : Tendsto (fun Z => 1/ell Z) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop Annuli.log_charge
  simpa only [exterior, Function.comp_def, neg_sub, add_zero, mul_zero] using
    (hl.const_add 1).mul (h₁.add h₂)

/-- Eqs. (G1), (J2), (M1) and the estimate after (G2), in units of Z log Z.
The constant C absorbs geometric sums on the exterior. -/
structure Inputs (r : ℕ → ℝ) where
  C : ℝ
  Cpos : 0 ≤ C
  η : ℝ
  split : 1/12 < η
  ρ : ℝ
  positive : 0 ≤ ρ
  decay : ρ < 1
  w : ℕ → ℤ → ℝ
  d : ℤ → ℝ
  summable : Summable d
  fixed : ∀ j, Tendsto (fun Z => w Z j) atTop (𝓝 0)
  bound : ∀ᶠ Z in atTop, ∀ j, |w Z j| ≤ d j
  last : ℕ → Finset ℕ
  estimates : ∀ᶠ Z in atTop, |r Z| ≤
    C/ell Z * (1 + ∑ k ∈ last Z, nuclear ρ k) + (∑' j, w Z j) + C*exterior η Z

theorem ensemble_of_local {r : ℕ → ℝ} (I : Inputs r) : Tendsto r atTop (𝓝 0) := by
  have hw := dominated I.summable I.fixed I.bound
  have hn := nuclear_sum I.positive I.decay
  have hc : Tendsto (fun Z => I.C / ell Z) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop Annuli.log_charge
  have h := ((hc.mul_const (1 + ∑' k, nuclear I.ρ k)).add hw).add
    ((exterior_limit I.split).const_mul I.C)
  simp only [zero_mul, mul_zero, zero_add] at h
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ h
  filter_upwards [I.estimates, Annuli.log_charge.eventually (eventually_gt_atTop 0)]
    with Z hZ hlog
  rw [sub_zero, Real.norm_eq_abs]
  have ht := hn.sum_le_tsum (I.last Z) (fun k _ =>
    mul_nonneg (by positivity : 0 ≤ (1+(k:ℝ))) (pow_nonneg I.positive _))
  exact hZ.trans (add_le_add_right (add_le_add_right (mul_le_mul_of_nonneg_left
    (add_le_add_left ht 1) (div_nonneg I.Cpos hlog.le)) _) _)

end LargeZExchange.Ensemble

namespace LargeZExchange
open Filter Real
open scoped Topology

/-- Version of (I) in terms of local, budget and rank estimates only.
The operators themselves and these estimates remain analytic obligations. -/
theorem uniform_exchange_of_local_estimates {A : ℕ → Type*} [∀ n, Nonempty (A n)]
    (E L X : (Z : ℕ) → A Z → ℝ) (Q : ℕ → ℝ) (hB : Annuli.Inputs Q)
    (hT : ∀ s : (Z : ℕ) → A Z, Replacement.Inputs (fun Z =>
      ((X Z (s Z) - L Z (s Z)) - Q Z) / scale Z))
    (hG : ∀ s : (Z : ℕ) → A Z, Ensemble.Inputs (fun Z =>
      (-E Z (s Z) - X Z (s Z)) / scale Z)) :
    Tendsto (fun Z => ⨆ a : A Z,
      |(E Z a - (-L Z a)) / scale Z + 17/(108*π^2)|) atTop (𝓝 0) :=
  uniform_exchange_of_annuli_T_G E L X Q hB
    (fun s => Replacement.replacement_of_local (hT s))
    (fun s => Ensemble.ensemble_of_local (hG s))

end LargeZExchange
