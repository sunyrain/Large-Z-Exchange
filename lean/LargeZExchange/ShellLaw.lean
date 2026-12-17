import LargeZExchange.Expansion
import Mathlib.Data.Real.Archimedean

/-! The finite probability law of a nested shell cutoff. All results about
the value 36 - 192 Var J are algebraic. They do not assume an analytic
asymptotic for a hydrogenic projector. -/

noncomputable section
namespace LargeZExchange.Shells

structure Law (ι : Type) [Fintype ι] where
  p : ι → ℝ
  nonneg : ∀ i, 0 ≤ p i
  mass : ∑ i, p i = 1
  J : ι → ℤ

def value (v : ℝ) := 36 - 192*v

theorem cell (v : ℝ) : value v = 17 + 3 + 192*(1/12-v) := by unfold value; ring

theorem bernoulli (t : ℝ) : value (t*(1-t)) = 48*(2*t-1)^2 - 12 := by unfold value; ring

theorem bernoulli_bounds {t : ℝ} (ha : 0 ≤ t) (hb : t ≤ 1) :
    -12 ≤ value (t*(1-t)) ∧ value (t*(1-t)) ≤ 36 := by
  constructor
  · rw [bernoulli]
    nlinarith [sq_nonneg (2*t-1)]
  unfold value
  nlinarith

theorem zeros (t : ℝ) : value (t*(1-t)) = 0 ↔ t = 1/4 ∨ t = 3/4 := by
  rw [show value (t*(1-t)) = 192 * ((t-1/4)*(t-3/4)) by unfold value; ring]
  simp [sub_eq_zero]

namespace Law

variable {ι : Type} [Fintype ι] (p : Law ι)

def mean := ∑ i, p.p i * (p.J i : ℝ)
def second := ∑ i, p.p i * (p.J i : ℝ)^2
def variance := p.second - p.mean^2
def coefficient := value p.variance

theorem quadratic (a b : ℝ) :
    ∑ i, p.p i * ((p.J i : ℝ)-a)*((p.J i : ℝ)-b) =
      p.variance + (p.mean-a)*(p.mean-b) := by
  have hs (i : ι) : p.p i * ((p.J i : ℝ)-a)*((p.J i : ℝ)-b) =
      p.p i*(p.J i : ℝ)^2 - (a+b)*(p.p i*(p.J i : ℝ)) + a*b*p.p i := by ring
  simp_rw [hs]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    p.mass, variance, second, mean]
  ring

theorem nonnegative : 0 ≤ p.variance := by
  have h := p.quadratic p.mean p.mean
  simp only [sub_self, zero_mul, add_zero] at h
  rw [← h]
  apply Finset.sum_nonneg
  intro i _
  rw [mul_assoc, ← sq]
  exact mul_nonneg (p.nonneg i) (sq_nonneg _)

theorem pair_identity :
    ∑ i, ∑ j, p.p i * p.p j * ((p.J i : ℝ)-(p.J j : ℝ))^2 = 2*p.variance := by
  have h (i : ι) : ∑ j, p.p i * p.p j * ((p.J i : ℝ)-(p.J j : ℝ))^2 =
      p.p i * p.variance + p.p i*((p.J i : ℝ)-p.mean)*((p.J i : ℝ)-p.mean) := by
    have e := p.quadratic (p.J i) (p.J i)
    calc
      _ = p.p i * ∑ j, p.p j * ((p.J j : ℝ)-(p.J i : ℝ))*((p.J j : ℝ)-(p.J i : ℝ)) := by
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl fun j _ => by ring
      _ = _ := by rw [e]; ring
  simp_rw [h]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, p.mass, p.quadratic]
  ring

theorem integer_slack (l j : ℤ) : 0 ≤ ((j:ℝ)-l)*((j:ℝ)-(l+1:ℝ)) := by
  rcases le_or_gt j l with h | h
  · have : (j:ℝ) ≤ l := by exact_mod_cast h
    exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  have : (l:ℝ)+1 ≤ j := by exact_mod_cast (Int.add_one_le_iff.mpr h)
  exact mul_nonneg (by linarith) (by linarith)

def fraction := p.mean - ⌊p.mean⌋

theorem fraction_range : 0 ≤ p.fraction ∧ p.fraction < 1 :=
  ⟨sub_nonneg.mpr (Int.floor_le _), by unfold fraction; linarith [Int.lt_floor_add_one p.mean]⟩

theorem lattice_minimum : p.fraction * (1-p.fraction) ≤ p.variance := by
  let l := ⌊p.mean⌋
  have h := p.quadratic l ((l:ℝ)+1)
  have g := Finset.sum_nonneg (s := Finset.univ)
    (fun i _ => mul_nonneg (p.nonneg i) (integer_slack l (p.J i)))
  simp_rw [← mul_assoc] at g
  rw [h] at g
  unfold fraction
  unfold l at g
  linarith

theorem interval_maximum (a b : ℤ) (h : ∀ i, 0 < p.p i → a ≤ p.J i ∧ p.J i ≤ b) :
    p.variance ≤ (p.mean-a)*(b-p.mean) := by
  have hg : ∑ i, p.p i*((p.J i : ℝ)-a)*((p.J i : ℝ)-b) ≤ 0 := by
    apply Finset.sum_nonpos
    intro i _
    rcases (p.nonneg i).eq_or_lt with hw | hw
    · rw [← hw]; simp
    obtain ⟨hl, hu⟩ := h i hw
    exact mul_nonpos_of_nonneg_of_nonpos
      (mul_nonneg hw.le (sub_nonneg.mpr (by exact_mod_cast hl)))
      (sub_nonpos.mpr (by exact_mod_cast hu))
  rw [p.quadratic] at hg
  linarith

theorem sharp_bounds (a b : ℤ) (h : ∀ i, 0 < p.p i → a ≤ p.J i ∧ p.J i ≤ b) :
    36 - 192*(p.mean-a)*(b-p.mean) ≤ p.coefficient ∧
    p.coefficient ≤ 36 - 192*p.fraction*(1-p.fraction) := by
  unfold coefficient value
  constructor <;> linarith [p.lattice_minimum, p.interval_maximum a b h]

end Law
end LargeZExchange.Shells
