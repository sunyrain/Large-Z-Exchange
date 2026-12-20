import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Selected finite steps in Slater-Mixtures.tex. All claims about spectral
tails and uniform operator estimates remain part of the paper argument. -/

namespace SlaterMixtures

theorem plucker {K : Type*} [CommRing K] (a b c d e f g h : K) :
    (a*f-b*e)*(c*h-d*g)=(a*g-c*e)*(b*h-d*f)-(a*h-d*e)*(b*g-c*f) := by
  ring

theorem phase {K : Type*} [Field K] (a t v x y u w : K)
    (h : a*v=x*y-u*w) (ha : a ≠ 0) :
    t*v=t/a*(x*y-u*w) := by
  rw [← h]
  field_simp

theorem phase_zero {K : Type*} [Field K] (a t v x y : K)
    (ha : a = 0) (ht : t=0) : t*v=t/a*(x-y) := by simp [ha,ht]

theorem hilbert_cost (x y v t : ℝ) (h : v^2≤2*t^2)
    (hs : t^2≤x*y) : 2*v^2≤(x+y)^2 := by nlinarith [sq_nonneg (x-y)]

theorem mixture_schwarz (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

theorem absorb_tail (x d e c t : ℝ) (h : c*d≤t*x+e)
    (he : 2*e≤c*d) : c*d/2 ≤ t*x := by linarith

theorem mixture_sign (p q t x : ℝ) :
    ((p+t*q+t^2*x)+(p-t*q+t^2*x))/2=p+t^2*x := by ring

theorem exterior_second {K : Type*} [CommRing K] (a b c d e f g h s : K) :
    ((a+s*e)*(d+s*h)-(b+s*f)*(c+s*g)) +
    ((a-s*e)*(d-s*h)-(b-s*f)*(c-s*g)) =
    2*(a*d-b*c)+2*s^2*(e*h-f*g) := by ring

theorem hermitian_pair {A : Type*} [Ring A] (u v z : A) :
    (u+z)*(v+z)-(u-z)*(v-z)=2*(u*z+z*v) := by noncomm_ring

theorem four_phases {K : Type*} [Field K] (i : K) (hi : i^2= -1)
    (u v a b : K) :
    (u+v)*(a+b)-(u-v)*(a-b)+i*(u+i*v)*(a-i*b)-i*(u-i*v)*(a+i*b) =
      4*u*b := by
  have t : i^2*u*b = -(u*b) := by rw [hi,neg_one_mul,neg_mul]
  have s : i^2*v*a = -(v*a) := by rw [hi,neg_one_mul,neg_mul]
  calc
    _ = 2*u*b+2*v*a-2*(i^2*u*b)+2*(i^2*v*a) := by ring
    _ = 4*u*b := by rw [t,s]; ring

theorem double_filter {K : Type*} [Field K] (a b c d i : K) (hi : i^2= -1) :
    4*((a+b)*(c+d)-(a-b)*(c-d)+i*(a+i*b)*(c-i*d)-i*(a-i*b)*(c+i*d)) =
      16*a*d := by
  rw [four_phases _ hi]
  ring

theorem mixture_mass (s z a : ℝ) (hs : s≠0) (hz : z≠0) :
    (a/(z*s^2))*s^2=a/z := by field_simp

theorem weight_scale (u a : ℝ) (hu : u≠0) :
    a/(u^3*(1/(2*u))^2)=4*a/u := by field_simp; ring

theorem covariance (g d e t : ℝ) :
    (1-t)*g + (t/2)*((g+e*d)+(g-e*d))=g := by ring

theorem signed_response (p a d u t : ℝ) :
    (1-t)*p + (t/2)*((p+a+u*d)+(p-a+u*d))=p+t*u*d := by ring

theorem lower_margin (g s d : ℝ) (hg : 2*s≤g) (hs : 0≤s) (hd : -1≤d) :
    0≤g+s*d := by nlinarith

theorem upper_margin (g s d : ℝ) (hg : g+s≤1) (hs : 0≤s) (hd : d≤1) :
    g+s*d≤1 := by nlinarith

theorem allocation_step (B t m l : ℝ)
    (h : t^6*m≤B*(1+l)) (hm : 0≤m) :
    (t^11)^6*m^5≤(t^6)^6*B^5*(1+l)^5 := by
  have h₁ := mul_nonneg (show 0≤t^6 from by positivity) hm
  have h₂ := pow_le_pow_left₀ h₁ h 5
  calc
    _ = (t^6)^6*(t^6*m)^5 := by ring
    _ ≤ (t^6)^6*(B*(1+l))^5 := mul_le_mul_of_nonneg_left h₂ (by positivity)
    _ = _ := by ring

theorem allocation_sum (m B x y i j : ℝ) (hb : 0<B) (he : B=x+y)
    (hi : B*i≤m*x) (hj : B*j≤m*y) : i+j≤m := by
  apply le_of_mul_le_mul_left _ hb
  rw [mul_add, mul_comm B m]
  calc
    _ ≤ m*x+m*y := add_le_add hi hj
    _ = m*B := by rw [he,mul_add]

theorem component_budget (m k r : ℕ) (hk : k≤16*m) (hr : 32*m<r) :
    1+2*k≤r := by omega

theorem retained_cost (r : ℕ) (hr : 33≤r) :
    1+32*((r-1)/32)≤r ∧ r≤65*((r-1)/32) := by omega

theorem strict_lower (d c r : ℝ) (hc : 0<c) (hr : 0<r)
    (h : c*r≤d) : 0<d := lt_of_lt_of_le (mul_pos hc hr) h

#print axioms plucker
#print axioms phase
#print axioms phase_zero
#print axioms hilbert_cost
#print axioms mixture_schwarz
#print axioms absorb_tail
#print axioms mixture_sign
#print axioms exterior_second
#print axioms hermitian_pair
#print axioms four_phases
#print axioms double_filter
#print axioms mixture_mass
#print axioms weight_scale
#print axioms covariance
#print axioms signed_response
#print axioms lower_margin
#print axioms upper_margin
#print axioms allocation_step
#print axioms allocation_sum
#print axioms component_budget
#print axioms retained_cost
#print axioms strict_lower

end SlaterMixtures
