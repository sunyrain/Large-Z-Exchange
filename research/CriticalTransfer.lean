import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Finite algebra in Critical-Transfer.tex. -/
namespace CriticalTransfer

theorem angular_variable (h l : ℝ) :
    h^2*(l+1)+h^2*l=h^2*(2*l+1) := by ring

theorem endpoint_slope (p r : ℝ) (hp : 0 < p) (hr : 0 < r) :
    0 < 1/(2*r^2*p) := by
  exact one_div_pos.mpr (mul_pos (mul_pos (by norm_num) (sq_pos_of_pos hr)) hp)

theorem wave_absorption (a b t : ℝ) (ha : a ≤ b/2) (ht : 0 ≤ t) :
    a*t-b*t ≤ -(b*t)/2 := by
  nlinarith

theorem cell_decay (a b : ℝ) (hb : 0 ≤ b) (ha : 4*a ≤ b) :
    a ≤ b/4 ∧ a ≤ b := by
  constructor <;> linarith

theorem clipped_transverse (r x y k : ℝ) (hr : r ≠ 0) :
    y+k^2/2-((x-y)/r-r/2)^2/2=
      k^2/2+(x+y)/2-r^2/8-(x-y)^2/(2*r^2) := by
  field_simp
  ring

theorem crossing_condition (r k : ℝ) (hk : 0 < k) (hr : 0 < r) :
    0 ≤ k^2/2-r^2/8 ↔ r ≤ 2*k := by
  have hm : 0 < 2*k+r := by linarith
  have hi : 8*(k^2/2-r^2/8)=(2*k-r)*(2*k+r) := by ring
  constructor
  · intro h
    by_contra hneg
    have he : (2*k-r)*(2*k+r)<0 := mul_neg_of_neg_of_pos (by linarith) hm
    linarith
  · intro h
    have ht : 0 ≤ (2*k-r)*(2*k+r) := mul_nonneg (by linarith) hm.le
    linarith

theorem slope_margin (r w : ℝ) (hr : 0 < r) (hw : w^2 ≤ r^4/8) :
    -r/4+w^2/r^3 ≤ -r/8 := by
  have hc : 0 < r^3 := pow_pos hr 3
  have hu : w^2/r^3 ≤ r/8 := by
    rw [div_le_iff₀ hc]
    convert hw using 1
    ring
  linarith

theorem phase_boundary (x d : ℝ) (hx : 0 ≤ x) (hd : 0 < d) :
    (x+x^2)/(1+x)/(1+d*x) ≤ 1/d := by
  have h1 : 0 < 1+x := by linarith
  have h2 : 0 < 1+d*x := by
    have h := mul_nonneg hd.le hx
    linarith
  field_simp
  nlinarith

theorem zero_angular_endpoint (r k : ℝ) :
    k^2/2-r^2/8=(2*k-r)*(2*k+r)/8 := by ring

theorem carrier_gap (p q w n : ℝ) (hn : 0 < n)
    (hp : p^2/2+w ≤ -2*n) (hq : 2*n ≤ q^2/2+w) :
    0 < (q^2-p^2)/2 := by linarith

theorem carrier_cancel (p q w : ℝ) :
    (q^2/2+w)-(p^2/2+w)=(q^2-p^2)/2 := by ring

theorem iteration_loss (b a t r u : ℝ) (ha : 0 ≤ a)
    (h : b ≤ t+a*r) (hr : r ≤ t+a*u) :
    b ≤ t+a*t+a^2*u := by nlinarith [mul_le_mul_of_nonneg_left hr ha]

theorem absorption_power (a : ℝ) (ha : a ≤ 1) :
    -1+(1-a/2) ≤ 1-a-1/2 := by linarith

theorem witness_powers :
    (1-15/16-1/256 : ℝ)=15/256 ∧
    (9/16-2*(15/16) : ℝ)= -21/16 ∧
    (-21/16 : ℝ) < -1 := by norm_num

theorem response_scale (s : ℝ) :
    (2+s)-1-2= -1+s := by ring

theorem disk_cost (s k : ℝ) (hk : k ≤ s) :
    2+s ≤ 1+2*s+(1-k) := by linarith

end CriticalTransfer
#print axioms CriticalTransfer.angular_variable
#print axioms CriticalTransfer.endpoint_slope
#print axioms CriticalTransfer.wave_absorption
#print axioms CriticalTransfer.cell_decay
#print axioms CriticalTransfer.clipped_transverse
#print axioms CriticalTransfer.crossing_condition
#print axioms CriticalTransfer.slope_margin
#print axioms CriticalTransfer.phase_boundary
#print axioms CriticalTransfer.zero_angular_endpoint
#print axioms CriticalTransfer.carrier_gap
#print axioms CriticalTransfer.carrier_cancel
#print axioms CriticalTransfer.iteration_loss
#print axioms CriticalTransfer.absorption_power
#print axioms CriticalTransfer.witness_powers
#print axioms CriticalTransfer.response_scale
#print axioms CriticalTransfer.disk_cost
