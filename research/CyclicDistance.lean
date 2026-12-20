import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite algebra in Cyclic-Distance.tex. The interpolation, radial product,
oscillatory integrals and asymptotic estimates are analytic inputs. -/

namespace CyclicDistance

section Factors
variable {R : Type*} [Ring R]

theorem pencil (A B t : R) (ht : t * B = B * t) :
    (A-t)*(B+t)-A*B = (A-B)*t-t*t := by
  calc
    _ = A*t-t*B-t*t := by noncomm_ring
    _ = _ := by rw [ht]; noncomm_ring

theorem split (A B P Q U V : R)
    (hu : P*U=A) (hv : V*Q=B) :
    P*(1-U*V)*Q = P*Q-A*B := by
  rw [mul_sub, mul_one, ← mul_assoc P U, hu, sub_mul, mul_assoc, hv]

theorem intertwine (M N : R) : (M*N)*M=M*(N*M) := mul_assoc _ _ _

theorem inverse_intertwine (M N S T : R)
    (h : S*(1-M*N)=1) (g : (1-N*M)*T=1) : S*M=M*T := by
  calc
    S*M = S*M*((1-N*M)*T) := by rw [g, mul_one]
    _ = S*(1-M*N)*(M*T) := by noncomm_ring
    _ = _ := by rw [h, one_mul]

theorem signature_left (M N S T : R)
    (hc : S*M=M*T) (hg : S*(1-M*N)=1) :
    S-M*T*N=1 := by rw [← hc, ← hg]; noncomm_ring

theorem signature_right (M N S T : R)
    (hc : T*N=N*S) (hg : T*(1-N*M)=1) :
    N*S*M-T = -1 := by rw [← hc, ← hg]; noncomm_ring

theorem gram_trace (A B M N T C : R) (hc : C=N*A+B*N) :
    C*M*T=N*A*M*T+B*(N*M)*T := by rw [hc]; noncomm_ring

theorem hessian_difference (A B S T : R) :
    A*S*(1-S)+B*T*(1-T)=A*S+B*T-(A*S^2+B*T^2) := by
  noncomm_ring
end Factors

theorem scalar_pole {K : Type*} [Field K] (p q t : K)
    (h : p-t≠0) (g : q+t≠0) (h' : p+q≠0) :
    1/((p-t)*(q+t))=(1/(p-t)+1/(q+t))/(p+q) := by
  field_simp
  ring

theorem mixed_pole {K : Type*} [Field K] (p q a b : K)
    (u : p+q≠0) (v : a+q≠0) (w : p+b≠0) (z : a+b≠0)
    (r : a-p≠0) (s : b-q≠0) :
    (1/(p+q)-1/(a+q)-1/(p+b)+1/(a+b))/((a-p)*(b-q))
      = (p+a+q+b)/((p+q)*(a+q)*(p+b)*(a+b)) := by
  field_simp
  ring

theorem scalar_half (p q : ℝ) (hp : 0 < p ^ 2 + q ^ 2) :
    2*p*q/(p^2+q^2) ≤ 1 := by
  rw [div_le_iff₀ hp]
  nlinarith [sq_nonneg (p-q)]

theorem lower_remainder (s : ℝ) (hs : 0≤s) (h : s<1) :
    s+s^2 ≤ s/(1-s) := by
  rw [le_div_iff₀ (sub_pos.mpr h)]
  nlinarith [show 0 ≤ s^3 from pow_nonneg hs 3]

theorem signed_arc {K : Type*} [CommRing K] (a b u v : K) :
    u*v+a*b-a*v-b*u=(u-a)*(v-b) := by ring

theorem two_arc_bernoulli (a b c d : ℝ) :
    a*(b+c+d)+b*(a+c+d)+c*(a+b+d)+d*(a+b+c)
     -(a+b)*(c+d)-(b+c)*(a+d)=(a+c)*(b+d) := by ring

theorem geometric_arc {K : Type*} [CommRing K] (x y g v : K)
    (hv : (x*y-1)*g=v-1) :
    1+v-(x+y)*g+2*(g-1)=g*(x-1)*(y-1) := by
  have e : v = (x*y-1)*g+1 := by rw [hv]; ring
  rw [e]; ring

theorem reciprocal_rate (u v : ℝ) (a : u≠1) (b : v≠1) :
    (u+1)/(u-1)+(v+1)/(v-1)=
      2*(u*v-1)/((u-1)*(v-1)) := by
  have hu : u-1 ≠ 0 := sub_ne_zero.mpr a
  have hv : v-1 ≠ 0 := sub_ne_zero.mpr b
  field_simp
  ring

theorem edge_flux (x y z a b : ℝ) :
    (a+b)*y-a*x-b*z=a*(y-x)+b*(y-z) := by ring

theorem cycle_energy (a b c d w v : ℝ) :
    (w+v)*(a^2+b^2+c^2+d^2)-2*(w*(a*b+c*d)+v*(b*c+d*a)) =
       w*((a-b)^2+(c-d)^2)+v*((b-c)^2+(d-a)^2) := by ring

theorem neighbor_control (x y a : ℝ) :
    (x-y)^2≤2*((x-a)^2+(y-a)^2) := by nlinarith [sq_nonneg (x+y-2*a)]

theorem pinned_matrix (a b x y z : ℝ) :
    a*(x^2+(y-x)^2+(z-y)^2+z^2)-b*(y^2+(z-x)^2)
    =(2*a-b)*(x^2+y^2+z^2)-2*a*(x*y+y*z)+2*b*x*z := by ring

theorem pinned_determinant (a b : ℝ) :
    (2*a-b)^3+2*a^2*b-(2*a-b)*(2*a^2+b^2)=4*a*(a-b)^2 := by ring

theorem curvature_gap (p : ℝ) (h : 3≤p) (k : p≤22/7) :
    0 < (24+12*p-6*p^2)-(12-p^2) := by
  nlinarith [mul_nonneg (show 0≤22/7-p by linarith) (show 0≤p-3 by linarith)]

theorem curvature_positive (p : ℝ) (h : 3≤p) (k : p≤22/7) :
    0 < 12-p^2 := by
  nlinarith [mul_nonneg (show 0≤22/7-p by linarith) (show 0≤22/7+p by linarith)]

theorem gap_transfer (g x y z : ℝ) (hy : 0≤y)
    (h : y≤g-x-z) : z≤g-x := by linarith

theorem logistic_cutoff (u v : ℝ) (h : 0≤u) (k : u≤v) :
    1-v≤1/(1+u) := by
  rw [le_div_iff₀ (by linarith : 0 < 1+u)]
  nlinarith [mul_nonneg h (show 0≤v by linarith)]

theorem fourth_difference (c : ℝ) :
    (1-c)^2=(3-4*c+(2*c^2-1))/2 := by ring

theorem rate_balance (a g t : ℝ) : (a+(1-t)*g)-(a-t*g)=g := by ring

theorem optimized_power (t p : ℝ) (h : t ≠ 1) :
    -1+t*(p-1)/(1-t) = (p*t-1)/(1-t) := by
  have ht : 1-t ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp
  ring

theorem prescribed_cost (r x y e : ℝ)
    (hx : x≤e) (hr : 0≤r) (h : r*x+y ≥ 1) : 1-r*e ≤ y := by
  linarith [mul_le_mul_of_nonneg_left hx hr]

theorem cost_monotone (x a p q : ℝ)
    (h : 0≤x) (h' : p≤q) : p*x+a ≤ q*x+a := by
  exact add_le_add_right (mul_le_mul_of_nonneg_right h' h) _

#print axioms pencil
#print axioms split
#print axioms intertwine
#print axioms inverse_intertwine
#print axioms signature_left
#print axioms signature_right
#print axioms gram_trace
#print axioms hessian_difference
#print axioms scalar_pole
#print axioms mixed_pole
#print axioms scalar_half
#print axioms lower_remainder
#print axioms signed_arc
#print axioms two_arc_bernoulli
#print axioms geometric_arc
#print axioms reciprocal_rate
#print axioms edge_flux
#print axioms cycle_energy
#print axioms neighbor_control
#print axioms pinned_matrix
#print axioms pinned_determinant
#print axioms curvature_gap
#print axioms curvature_positive
#print axioms gap_transfer
#print axioms logistic_cutoff
#print axioms fourth_difference
#print axioms rate_balance
#print axioms optimized_power
#print axioms prescribed_cost
#print axioms cost_monotone

end CyclicDistance
