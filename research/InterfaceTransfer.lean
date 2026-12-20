import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Algebraic tests for Interface-Transfer.tex. -/
namespace InterfaceTransfer

theorem split_observable {R : Type*} [Ring R] (f j : R) :
    f = f*j + j*f - j*f*j + (1-j)*f*(1-j) := by
  noncomm_ring

theorem stationary_reduction {R : Type*} [Ring R] (g p d : R)
    (h : g*(p+d)=(p+d)*g) : g*p-p*g= -(g*d-d*g) := by
  rw [mul_add, add_mul] at h
  calc
    g*p-p*g = g*p+g*d-(p*g+d*g)-(g*d-d*g) := by noncomm_ring
    _ = _ := by rw [h, sub_self, zero_sub]

theorem trace_rotation {R : Type*} [Ring R] (tr : R → ℝ)
    (cyc : ∀ x y, tr (x*y)=tr (y*x)) (q d b : R) :
    tr (q*(d*b))-tr (q*(b*d))=tr (d*(b*q))-tr (d*(q*b)) := by
  rw [cyc q (d*b), mul_assoc d b q, ← mul_assoc q b d, cyc (q*b) d]

theorem density_cancellation (x y z a b : ℝ)
    (h : x=y) (ha : x=a) (hb : y= -z+b) : z=b-a := by linarith

theorem principal_phase (p q w : ℝ) :
    ((p+q)^2/2+w)-(p^2/2+w)=p*q+q^2/2 := by ring

theorem high_transfer_gap (p k r : ℝ) (hk : 0 < k)
    (hp : -k ≤ p) (hr : 2*k < r) : 0 < p*r+r^2/2 := by
  have hm : 0 < p+r/2 := by linarith
  have hq : 0 < r := by linarith
  rw [show p*r+r^2/2=(p+r/2)*r by ring]
  exact mul_pos hm hq

theorem no_overlap (p q k : ℝ) (hp : -k ≤ p)
    (ht : p+q ≤ k) (hq : 2*k < q) : False := by linarith

theorem diameter_partition (p q r : ℝ) (hp : p ≤ r)
    (hq : q ≤ r) (ht : 2*r < p+q) : False := by linarith

theorem normal_slice (u k r : ℝ) :
    (r/2-u)*(u+r/2)+(k^2-r^2/4)=k^2-u^2 := by ring

theorem closed_form (k r l : ℝ) (hk : 0 < k) (hr : 0 < r) :
    (k*r+(k^2-r^2/4)*l)/r=
    k*(1+(1-(r/(2*k))^2)/(2*(r/(2*k)))*l) := by
  field_simp
  ring

theorem two_spins_two_orientations (p : ℝ) (hp : p ≠ 0) :
    4*p/(2*p)^3=1/(2*p^2) := by
  field_simp
  ring

theorem averaged_indicator (a b : ℝ) :
    (a-b)-(b-a)=2*(a-b) := by ring

theorem mask_at_two_ends (x y : ℝ) : x*y=x^2+x*(y-x) := by ring

theorem smooth_field_power :
    ((-1:ℝ)/2-1+1)= -1/2 ∧ ((3:ℝ)-6+2+1)=0 := by norm_num

theorem slice_balance (d s : ℝ) :
    (-1/2+2*s-d/2)+(-3/2+d/2)+(1+2*s)= -1+4*s := by ring

theorem first_slice_balance (s : ℝ) :
    -1+(-3/2+1/2)+(1+2*s)= -1+2*s := by ring

theorem remainder_powers :
    ((-2:ℝ)+1/2)= -3/2 ∧ ((-3:ℝ)+1/2)= -5/2 ∧
    ((-3:ℝ)/2-5/2)/2= -2 := by norm_num

theorem scalar_gain (s : ℝ) :
    (-1+s)+3=2+s ∧ (-3)+(2+s)= -1+s := by
  constructor <;> ring

end InterfaceTransfer
#print axioms InterfaceTransfer.split_observable
#print axioms InterfaceTransfer.stationary_reduction
#print axioms InterfaceTransfer.trace_rotation
#print axioms InterfaceTransfer.density_cancellation
#print axioms InterfaceTransfer.principal_phase
#print axioms InterfaceTransfer.high_transfer_gap
#print axioms InterfaceTransfer.no_overlap
#print axioms InterfaceTransfer.diameter_partition
#print axioms InterfaceTransfer.normal_slice
#print axioms InterfaceTransfer.closed_form
#print axioms InterfaceTransfer.two_spins_two_orientations
#print axioms InterfaceTransfer.averaged_indicator
#print axioms InterfaceTransfer.mask_at_two_ends
#print axioms InterfaceTransfer.smooth_field_power
#print axioms InterfaceTransfer.slice_balance
#print axioms InterfaceTransfer.first_slice_balance
#print axioms InterfaceTransfer.remainder_powers
#print axioms InterfaceTransfer.scalar_gain
