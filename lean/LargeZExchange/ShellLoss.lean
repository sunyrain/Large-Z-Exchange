import LargeZExchange.Attainment
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-! The angular integrand of the mixed-shell loss and its sign. The
conditional negative-type identity holds before quadrature. -/

noncomputable section
namespace LargeZExchange.Shells
open Real

def weight (t u : ℝ) := 3*(1-u*cos t)^2 - (1-u^2)*(sin t)^2

theorem weight_decomposition (t u : ℝ) :
    weight t u = 2*(1-u*cos t)^2 + (u-cos t)^2 := by
  unfold weight
  rw [show sin t^2 = 1 - cos t^2 by linarith [sin_sq_add_cos_sq t]]
  ring

theorem weight_nonneg (t u : ℝ) : 0 ≤ weight t u := by
  rw [weight_decomposition]
  positivity

theorem harmonic_nonneg (t u d : ℝ) :
    0 ≤ weight t u * (1-cos (2*d*(t-u*sin t))) :=
  mul_nonneg (weight_nonneg t u) (sub_nonneg.mpr (cos_le_one _))

theorem anomaly (θ φ : ℝ) :
    ((θ+φ)-sin (θ+φ))-((θ-φ)-sin (θ-φ)) = 2*(φ-cos θ*sin φ) := by
  rw [sin_add, sin_sub]
  ring

theorem angular_polynomial (θ φ : ℝ) :
    let x := 2*(1-cos (θ+φ))
    let y := 2*(1-cos (θ-φ))
    x^2 + 4*x*y + y^2 = 8*weight φ (cos θ) := by
  dsimp only
  rw [cos_add, cos_sub, weight, show 1-cos θ^2 = sin θ^2 by linarith [sin_sq_add_cos_sq θ]]
  ring

variable {ι : Type} [Fintype ι]

def quadratic (a x : ι → ℝ) (s : ℝ) :=
  ∑ i, ∑ j, a i * a j * (1-cos ((x i-x j)*s))

theorem difference_square (a x : ι → ℝ) (s : ℝ) :
    quadratic a x s = (∑ i, a i)^2 -
      (∑ i, a i*cos (x i*s))^2 - (∑ i, a i*sin (x i*s))^2 := by
  have h (i j : ι) : a i * a j * (1-cos ((x i-x j)*s)) =
      a i*a j - (a i*cos (x i*s))*(a j*cos (x j*s)) -
        (a i*sin (x i*s))*(a j*sin (x j*s)) := by
    rw [sub_mul, cos_sub]
    ring
  simp only [quadratic, h, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul, sq]

theorem zero_mass_sign {a : ι → ℝ} (x : ι → ℝ) (s : ℝ) (ha : ∑ i, a i = 0) :
    quadratic a x s ≤ 0 := by
  rw [difference_square, ha, zero_pow (by decide : 2 ≠ 0)]
  linarith [sq_nonneg (∑ i, a i*cos (x i*s)), sq_nonneg (∑ i, a i*sin (x i*s))]

theorem characteristic (p : Law ι) (s : ℝ) :
    quadratic p.p (fun i => p.J i) s =
      1 - (∑ i, p.p i*cos (p.J i*s))^2 - (∑ i, p.p i*sin (p.J i*s))^2 := by
  rw [difference_square, p.mass, one_pow]

/-- The cost T(k) is a weighted sum over separations. -/
def triangular (d : ℕ → ℝ) (k : ℕ) :=
  ∑ i ∈ Finset.range k, ((k:ℝ)-(i+1:ℝ))*d (i+1)

theorem triangular_nonnegative {d : ℕ → ℝ} (hd : ∀ i, 0 ≤ d i) (k : ℕ) :
    0 ≤ triangular d k := by
  apply Finset.sum_nonneg
  intro i hi
  have e : i + 1 ≤ k := Finset.mem_range.mp hi
  exact mul_nonneg (sub_nonneg.mpr (by exact_mod_cast e)) (hd _)

theorem triangular_positive {d : ℕ → ℝ} (hd : ∀ i, 0 ≤ d i) (hp : 0 < d 1)
    {k : ℕ} (hk : 1 < k) : 0 < triangular d k := by
  apply Finset.sum_pos'
  · intro i hi
    have e : i+1 ≤ k := Finset.mem_range.mp hi
    exact mul_nonneg (sub_nonneg.mpr (by exact_mod_cast e)) (hd _)
  refine ⟨0, Finset.mem_range.mpr (zero_lt_one.trans hk), ?_⟩
  simp only [Nat.cast_zero, zero_add]
  exact mul_pos (sub_pos.mpr (by exact_mod_cast hk)) hp

theorem equal_variance_split (d : ℕ → ℝ) :
    15/128*triangular d 2+1/512*triangular d 4-1/32*triangular d 2 =
      (47*d 1+2*d 2+d 3)/512 := by
  norm_num [triangular, Finset.sum_range_succ]
  ring

end LargeZExchange.Shells
