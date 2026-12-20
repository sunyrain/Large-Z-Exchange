import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Finite identities for Interface-Stability.tex.
The scalar pressure and local regularity estimates are analytic. -/
namespace InterfaceStability

theorem pauli_split {R : Type*} [Ring R] (g q : R) :
    q*(1-g)*q+(1-q)*g*(1-q)-(g-q)^2=g-g^2 := by
  noncomm_ring

theorem empty_face (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : (a+b)/2=0) : a=0 ∧ b=0 := by
  constructor <;> linarith

theorem full_face (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1)
    (hs : (a+b)/2=1) : a=1 ∧ b=1 := by
  constructor <;> linarith

theorem lift_stationarity {R : Type*} [Ring R] (f d g h : R)
    (hf : f*h=h*f) (hd : d*h=0) (he : h*d=0) :
    (f+d*g*d)*h=h*(f+d*g*d) := by
  rw [add_mul, mul_add, hf, mul_assoc (d*g) d h, hd, mul_zero,
    ← mul_assoc h (d*g) d, ← mul_assoc h d g, he, zero_mul, zero_mul]

theorem masked_expansion {R : Type*} [Ring R] (a b x y u : R) :
    a*u*b-(a-x)*u*(b-y)=x*u*b+a*u*y-x*u*y := by
  noncomm_ring

theorem angular_insertion {R : Type*} [Ring R] (tr : R → ℝ)
    (cyc : ∀ x y, tr (x*y)=tr (y*x)) (a g b c : R) :
    tr (a*g*(b*c))-tr (c*a*(g*b))=0 := by
  rw [← mul_assoc (a*g) b c, cyc (a*g*b) c, ← mul_assoc c (a*g) b,
    ← mul_assoc c a g, ← mul_assoc (c*a) g b, sub_self]

theorem pressure_split (x y z : ℝ) :
    (x+y)^2-x^2+z=2*x*y+y^2+z := by ring

theorem shared_scalar (a b c r s : ℝ) :
    (a*c+r)-(b*c+s)=(a-b)*c+(r-s) := by ring

theorem radial_gap (p q v l : ℝ) :
    (q^2/2+v+l)-(p^2/2+v+l)=(q^2-p^2)/2 := by ring

theorem inverse_gap (p q u : ℝ) (h : p^2 ≠ q^2) :
    (q^2-p^2)/2*(u/((q^2-p^2)/2))=u := by
  have h1 : q^2-p^2 ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp

theorem gap_positive (p q v n : ℝ) (hn : 0 < n)
    (ha : p^2/2+v ≤ -2*n) (hb : 2*n ≤ q^2/2+v) :
    0 < (q^2-p^2)/2 := by linarith

theorem rotation_entry (p q a b c : ℝ) :
    (a*c+b*q)-(p*b+c*a)=b*(q-p) := by ring

theorem witness_coefficient (k : ℝ) :
    (((5*k/4)^2-(k/4)^2)+((7*k/4)^2-(3*k/4)^2))/2=2*k^2 := by ring

theorem witness_difference (e s c m k r : ℝ) :
    ((1-e)*s*c*m*(2*k^2)+r)-(-(1-e)*s*c*m*(2*k^2)+r)=
       4*(1-e)*s*c*m*k^2 := by ring

theorem interface_powers :
    (1-15/16-1/256 : ℝ)=15/256 ∧
    (9/16-15/8 : ℝ)= -21/16 ∧
    (-21/16 : ℝ) < -1 := by norm_num

theorem scalar_powers (s : ℝ) :
    (1+2*s)-3/2+(-1/2+2*s)= -1+4*s ∧
    (2+4*s)-3/2-3/2= -1+4*s := by
  constructor <;> ring

theorem commutator_loss (s : ℝ) (hs : s ≤ 1/4) :
    -1+4*s ≤ -1/2+2*s := by linarith

end InterfaceStability
#print axioms InterfaceStability.pauli_split
#print axioms InterfaceStability.empty_face
#print axioms InterfaceStability.full_face
#print axioms InterfaceStability.lift_stationarity
#print axioms InterfaceStability.masked_expansion
#print axioms InterfaceStability.angular_insertion
#print axioms InterfaceStability.pressure_split
#print axioms InterfaceStability.shared_scalar
#print axioms InterfaceStability.radial_gap
#print axioms InterfaceStability.inverse_gap
#print axioms InterfaceStability.gap_positive
#print axioms InterfaceStability.rotation_entry
#print axioms InterfaceStability.witness_coefficient
#print axioms InterfaceStability.witness_difference
#print axioms InterfaceStability.interface_powers
#print axioms InterfaceStability.scalar_powers
#print axioms InterfaceStability.commutator_loss
