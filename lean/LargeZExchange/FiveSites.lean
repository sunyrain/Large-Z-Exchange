import LargeZExchange.Contact
import Mathlib.Data.Fin.VecNotation

/-! Five-site comparison in the parameter convention of the paper.
The rational enclosure of the three angular integrals is an explicit
input. The strict optimizer and its interval are proved below. -/

namespace LargeZExchange.FiveSites
noncomputable section

def w (t : ℝ) : Fin 5 → ℝ :=
  ![(70+t)/256,(40-4*t)/256,(36+6*t)/256,(40-4*t)/256,(70+t)/256]

theorem preserved (t : ℝ) :
    (∑ i, w t i) = 1 ∧ (∑ i, w t i*i.val) = 2 ∧
      (∑ i, w t i*(i.val:ℝ)^2) = 13/2 ∧ (∑ i, w t i*(i.val:ℝ)^3) = 23 := by
  norm_num [w,Fin.sum_univ_succ]
  refine ⟨?_,?_,?_,?_⟩ <;> ring

theorem feasible (t : ℝ) :
    (∀ i, 0 ≤ w t i) ↔ -6 ≤ t ∧ t ≤ 10 := by
  constructor
  · intro h
    have ha := h 1
    have hb := h 2
    change 0 ≤ (40 - 4*t)/256 at ha
    change 0 ≤ (36 + 6*t)/256 at hb
    constructor <;> linarith
  rintro ⟨hl,hu⟩ i
  fin_cases i <;> norm_num [w] <;> linarith

def num (a b c : ℝ) := 13*a-50*b+35*c
def den (a b c : ℝ) := 30*a-12*b+2*c
def point (a b c : ℝ) := -4*num a b c/den a b c

def value (a b c t : ℝ) :=
  2*(a*(2*((70+t)/256)*((36+6*t)/256)+((40-4*t)/256)^2)
    + (2*a+b)*(2*((70+t)/256)*((40-4*t)/256))
    + (3*a+2*b+c)*((70+t)/256)^2)

theorem difference {a b c : ℝ} (h : 0 < den a b c) (t : ℝ) :
    value a b c t - value a b c (point a b c) =
      den a b c/65536 * (t-point a b c)^2 := by
  unfold point value
  field_simp
  unfold num den
  ring

theorem minimum {a b c : ℝ} (h : 0 < den a b c) (t : ℝ) (hn : t ≠ point a b c) :
    value a b c (point a b c) < value a b c t := by
  rw [← sub_pos, difference h]
  exact mul_pos (div_pos h (by norm_num)) (sq_pos_of_ne_zero (sub_ne_zero.mpr hn))

theorem oscillator :
    point 2 (8/3) (46/15) = 0 ∧ 0 < den 2 (8/3) (46/15) := by
  norm_num [point,num,den]

theorem kepler {a b c : ℝ}
    (ha : 1.9270840276468898295522378978 < a ∧ a < 1.9270840276468898295522378979)
    (hb : 2.6052269119737578862204478982 < b ∧ b < 2.6052269119737578862204478983)
    (hc : 3.0076945521533222181421247666 < c ∧ c < 3.0076945521533222181421247667) :
    0 < den a b c ∧
    -0.00737672240068399741 < point a b c ∧ point a b c < -0.00737672240068399740 ∧
    3/4 < 2*a/(4*a-b) := by
  have hd : 0 < den a b c := by unfold den; linarith
  have hp : 0 < 4*a-b := by linarith
  refine ⟨hd, ?_, ?_, ?_⟩
  · rw [point, lt_div_iff₀ hd]
    unfold num den
    linarith
  · rw [point, div_lt_iff₀ hd]
    unfold num den
    linarith
  rw [lt_div_iff₀ hp]
  linarith

end
end LargeZExchange.FiveSites
