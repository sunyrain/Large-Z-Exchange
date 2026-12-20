import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-! Scalar and minor identities in Free-Mixtures.tex.
No analytic statement on spectral counts or Fock space is assumed formalized. -/

namespace FreeMixtures

theorem projected_column (x y z t : ℝ) (h : t ≤ x+y+z)
    (hy : y ≤ t/4) (hz : z ≤ t/4) : t/2 ≤ x := by linarith

theorem mean_price (t d m a : ℝ) (h : t ≤ m) (hm : m ≤ d+a)
    (ha : a ≤ t/2) : t/2 ≤ d := by linarith

theorem norm_to_tail (d t n k : ℝ) (ht : t^2*n ≤ d^2)
    (h : d^2 ≤ n*k^2) (hn : 0<n) (hk : 0≤k) : t≤k := by
  have h' : t^2 ≤ k^2 := by
    apply le_of_mul_le_mul_right _ hn
    nlinarith
  by_contra! h''
  nlinarith

theorem trace_shift (q k : ℝ) (hk : k≠0) : q-k*(q/k)=0 := by field_simp; ring

theorem low_budget (b c : ℝ) (hb : 0<b) :
    c/(b^2*(b/16)^2)=256*c/b^4 := by field_simp; ring

theorem exterior_minor {K : Type*} [CommRing K] (a b c d x y u v s t : K) :
    (s*a*x+t*b*y)*(s*c*u+t*d*v)-(s*a*u+t*b*v)*(s*c*x+t*d*y)
       =s*t*(a*d-b*c)*(x*v-u*y) := by ring

theorem average_projector {K : Type*} [CommRing K] (x y p q z w : K) :
    (x+z*y)*(p+w*q)+(x-z*y)*(p-w*q)=2*(x*p+(z*w)*y*q) := by ring

theorem phase_frame {K : Type*} [CommRing K] (i : K) (hi : i^2= -1)
    (x y z a b c : K) :
    (x+y+z)*(a+b+c)+(x-y-z)*(a-b-c)+
    (x+i*y-i*z)*(a-i*b+i*c)+(x-i*y+i*z)*(a+i*b-i*c)
      = 4*(x*a+y*b+z*c) := by
  have key : (1+i^2)*(2*(y-z)*(c-b))=0 := by rw [hi];ring
  linear_combination key

theorem one_phase {K : Type*} [CommRing K] (i : K) (hi : i^2= -1)
    (x y z v t : K) :
    (x+t*y)*(z+t*v)+(x-t*y)*(z-t*v)-
     (x+i*t*y)*(z-i*t*v)-(x-i*t*y)*(z+i*t*v)=0 := by
  have key : 2*t^2*y*v*(1+i^2)=0 := by rw [hi];ring
  linear_combination key

theorem two_exterior {K : Type*} [CommRing K] (i : K) (hi : i^2= -1)
    (x h y z a j b c t : K) :
    ((x+t^2*h)+t*y+t*z)*((a+t^2*j)+t*b+t*c)+
    ((x+t^2*h)-t*y-t*z)*((a+t^2*j)-t*b-t*c)+
    ((x+t^2*h)+i*(t*y)-i*(t*z))*((a+t^2*j)-i*(t*b)+i*(t*c))+
    ((x+t^2*h)-i*(t*y)+i*(t*z))*((a+t^2*j)+i*(t*b)-i*(t*c)) =
       4*(x*a+t^2*(h*a+x*j+y*b+z*c)+t^4*h*j) := by
  rw [phase_frame i hi]
  ring

theorem correlated_wedge {K : Type*} [CommRing K] (f g u v t z w : K) (h : z*w=1) :
    (f+t*z*u)*(g+t*w*v)=f*g+t*z*u*g+t*w*f*v+t^2*u*v := by
  linear_combination (t^2*u*v)*h

theorem low_derivative (d a b s : ℝ) (hs : s≠0) :
    (d*a/s)*(s*b)=d*a*b := by field_simp

theorem correction_pair (a s h l t : ℝ) (hs : s≠0) :
    a/(2*s^2)*((h+s*l+s^2*t-h)+(h-s*l+s^2*t-h))=a*t := by
  field_simp
  ring

theorem single_high (a b s f u X : ℝ) (hb : b≠0) (hs : s≠0) :
    a/(b^2*s^2)*(s*(f+b^4*u)+s^2*b^2*X)-a/(b^2*s)*f
       =a*X+a*b^2/s*u := by field_simp; ring

theorem mixed_cost (b : ℝ) (hb : b≠0) : b^2/(b/16)=16*b := by field_simp

theorem double_high (a b s L H X F Y T : ℝ) (hb : b≠0) (hs : s≠0) :
    a/(s^2*b^2)*(s*(L+b^2*H)+s^2*(F+b^2*(X+Y)+b^4*T))
       -a/(s*b^2)*L-a/b^2*F+a*L
       =a*(X+H/s+(Y+L)+b^2*T) := by field_simp; ring

theorem vacuum_cancel {K : Type*} [CommRing K] (u v w : K) :
    u*(v-w)+u*w=u*v := by ring

theorem one_exterior_polarization {K : Type*} [CommRing K] (i : K) (hi : i^2= -1)
    (x y w v a b c d : K) :
    (x+y+w+v)*(a+b+c+d)-(x+y-w-v)*(a+b-c-d)-
    (x-y+w-v)*(a-b+c-d)+(x-y-w+v)*(a-b-c+d)-
    (x+i*y+i*w-v)*(a-i*b-i*c-d)+(x+i*y-i*w+v)*(a-i*b+i*c+d)+
    (x-i*y+i*w+v)*(a+i*b-i*c+d)-(x-i*y-i*w-v)*(a+i*b+i*c-d) =
      8*(x*d+v*a) := by
  have key : 4*(1+i^2)*(y*c+w*b)=0 := by rw [hi];ring
  linear_combination key

theorem trace_direction {K : Type*} [CommRing K] (a b x y : K)
    (h : x+y=0) : (1+a)*x+(1+b)*y=a*x+b*y := by linear_combination h

theorem two_sided_power (m p q C : ℝ)
    (hp : p*m^2≤q) (hq : q*m^2≤C) : p*m^4≤C := by
  calc
    _ = p*m^2*m^2 := by ring
    _ ≤ q*m^2 := mul_le_mul_of_nonneg_right hp (sq_nonneg m)
    _ ≤ _ := hq

theorem primary_budget (m r k : ℕ) (hr : 400*(k+1)≤r)
    (hm : m≤r/200) : 1+96*m+k≤r := by omega

theorem all_components (r m k low mixed high : ℕ) (hr : 400*(k+1)≤r)
    (hm : m≤r/200) (h : low+mixed+high≤3*m) :
    1+32*low+17*mixed+10*high+k≤r := by omega

theorem column_max (x b l n : ℝ) (ho : x≤b*n) (ht : x≤b*l) :
    x≤b*min n l := by
  rcases le_total n l with h | h
  · rwa [min_eq_left h]
  · rwa [min_eq_right h]

theorem budget_to_floor (m n r : ℝ)
    (h : n^8≤m^5) (hx : r^6*m^5 ≤ 1) :
    (r^3*n^4)^2 ≤ 1 := by
  calc
    _ = r^6*n^8 := by ring
    _ ≤ r^6*m^5 := mul_le_mul_of_nonneg_left h (by positivity)
    _ ≤ _ := hx

theorem finite_sector_price (t m g e c : ℝ) (ht : t≤m+c*e)
    (hm : m≤g) (hg : g≤t/2) : t/2≤c*e := by linarith

#print axioms projected_column
#print axioms mean_price
#print axioms norm_to_tail
#print axioms trace_shift
#print axioms low_budget
#print axioms exterior_minor
#print axioms average_projector
#print axioms phase_frame
#print axioms one_phase
#print axioms two_exterior
#print axioms correlated_wedge
#print axioms low_derivative
#print axioms correction_pair
#print axioms single_high
#print axioms mixed_cost
#print axioms double_high
#print axioms vacuum_cancel
#print axioms one_exterior_polarization
#print axioms trace_direction
#print axioms two_sided_power
#print axioms primary_budget
#print axioms all_components
#print axioms column_max
#print axioms budget_to_floor
#print axioms finite_sector_price

end FreeMixtures
