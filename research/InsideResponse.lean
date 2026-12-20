import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Finite identities for Inside-Response.tex. -/
namespace InsideResponse

theorem quadrature_increment (l : ℝ) :
    (l+1)*(l+2)-l*(l+1)=2*(l+1) := by ring

theorem angular_derivative (l h : ℝ) :
    h^2*(l+1)+h^2*l=h^2*(2*l+1) := by ring

theorem intersection (k r u v : ℝ)
    (hr : r ≠ 0) (hin : u^2/2+v-k^2/2=0)
    (hout : (u+r)^2/2+v-k^2/2=0) :
    u= -r/2 ∧ v=k^2/2-r^2/8 := by
  have hprod : (u+r/2)*r=0 := by
    nlinarith
  have hz := (mul_eq_zero.mp hprod).resolve_right hr
  have hu : u= -r/2 := by linarith
  constructor
  · exact hu
  · rw [hu] at hin
    linarith

theorem normal_jacobian (u r : ℝ) :
    (u+r)*1-1*u=r := by ring

theorem interior_transverse (k r : ℝ) (hr : 0 < r)
    (hk : r < 2*k) : 0 < k^2/2-r^2/8 := by
  have hp : 0 < (2*k-r)*(2*k+r) := by
    exact mul_pos (by linarith) (by linarith)
  nlinarith

theorem gap_reverse (p r : ℝ) :
    ((-p-r)+r)^2/2-(-p-r)^2/2= -((p+r)^2/2-p^2/2) := by ring

theorem opposite_quadrants (u v : ℝ) (hu : 0 < u) (hv : v < 0) :
    u-v=u+(-v) ∧ 0 < u-v := by
  constructor
  · ring
  · linarith

theorem slice_identity (k u r : ℝ) :
    (r/2-u)*(u+r/2)+k^2-r^2/4=k^2-u^2 := by ring

theorem primitive_jump (k r : ℝ) :
    (r*k/2-k^2/2)-(r*(-k)/2-(-k)^2/2)=k*r := by ring

theorem profile_closed_form (k r l : ℝ) (hk : 0 < k) (hr : 0 < r) :
    (k*r+(k^2-r^2/4)*l)/r=
      k*(1+(1-(r/(2*k))^2)/(2*(r/(2*k)))*l) := by
  field_simp
  ring

theorem density_normalization (p r h l : ℝ) (hp : 0 < p)
    (hr : 0 < r) (hh : 0 < h) :
    2/(4*p*r^2)*(2*l/h^2)*(h/(2*p*h)^2)=
    2/((2*p)^3*h^3)*(2*p*l/r^2)/(2*p) := by
  field_simp
  ring

theorem spectral_step (a b x y : ℝ) :
    a*(b*y)-(a*x)*b=(y-x)*a*b := by ring

theorem wronskian_amplitude (p a : ℝ) (ha : a^2*p=1) :
    a*(a*p)-(-a*p)*a=2 := by
  nlinarith

theorem angular_nonstationary (l a b : ℝ) (hl : 0 < l)
    (ha : 0 < a) (hb : 0 < b) : 0 < l*a+l*b :=
  add_pos (mul_pos hl ha) (mul_pos hl hb)

theorem scales_equal (x d : ℝ) (hd : d ≠ 0) :
    d*x^2=(d*x)^2/d := by
  field_simp

theorem spectral_order (s k : ℝ) (hs : 0 < s) (hk : k < s) :
    -3/2+8*s+(1-k)/2 > -1 ∧
    -1/2+8*s-(1+s)/2 > -1 := by
  constructor <;> linarith

theorem discarded_disk (s k : ℝ) (hk : k ≤ s) :
    2+s ≤ 1+2*s+(1-k) := by linarith

theorem scaling_transport (d : ℝ) :
    (-3+d)+(1-d)= -2 ∧ (d-1)+1-d=0 := by
  constructor <;> ring

end InsideResponse
#print axioms InsideResponse.quadrature_increment
#print axioms InsideResponse.angular_derivative
#print axioms InsideResponse.intersection
#print axioms InsideResponse.normal_jacobian
#print axioms InsideResponse.interior_transverse
#print axioms InsideResponse.gap_reverse
#print axioms InsideResponse.opposite_quadrants
#print axioms InsideResponse.slice_identity
#print axioms InsideResponse.primitive_jump
#print axioms InsideResponse.profile_closed_form
#print axioms InsideResponse.density_normalization
#print axioms InsideResponse.spectral_step
#print axioms InsideResponse.wronskian_amplitude
#print axioms InsideResponse.angular_nonstationary
#print axioms InsideResponse.scales_equal
#print axioms InsideResponse.spectral_order
#print axioms InsideResponse.discarded_disk
#print axioms InsideResponse.scaling_transport
