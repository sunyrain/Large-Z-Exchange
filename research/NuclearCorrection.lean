import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Selected finite statements used in Nuclear-Correction.tex. These are not
proofs of the analytic estimates, interval computations or limit theorems. -/
namespace NuclearCorrection

section Algebra
variable {A : Type*} [Ring A]

theorem graded_even_odd (d u v : A) :
    d*(u*v)+u*v*d = (d*u-u*d)*v+u*(d*v+v*d) := by noncomm_ring

theorem graded_odd_odd (d u v : A) :
    d*(u*v)-u*v*d = (d*u+u*d)*v-u*(d*v+v*d) := by noncomm_ring

/-- An alternating insertion and the two contractions it changes. -/
theorem wick_swap (a b c p q r : A) (h : a*b+b*a=p+q) :
    a*b*c-p*c+r = -(b*a*c-q*c-r) := by
  have h' : a*b=p+q-b*a := eq_sub_of_add_eq h
  rw [h']
  noncomm_ring

theorem second_even (d c B : A) (h : d*c+c*d=1) :
    d*(c*B-B*c)+(c*B-B*c)*d =
       d*c*B-B+B*(d*c)-d*B*c+c*B*d := by
  have h' : c*d=1-d*c := eq_sub_of_add_eq (by rw [add_comm, h])
  rw [sub_mul (c*B), mul_assoc B c d, h']
  noncomm_ring

theorem second_odd (d c B : A) (h : d*c+c*d=1) :
    d*(c*B+B*c)-(c*B+B*c)*d =
       d*c*B-B+B*(d*c)+d*B*c-c*B*d := by
  have h' : c*d=1-d*c := eq_sub_of_add_eq (by rw [add_comm, h])
  rw [add_mul (c*B), mul_assoc B c d, h']
  noncomm_ring

/-- CAR number operator and the anticommutator in the even block bound. -/
theorem one_mode_number (d c : A) (h : d*c+c*d=1) (hc : c*c=0) :
    d*c*(d*c)=d*c := by
  have h' : c*d=1-d*c := eq_sub_of_add_eq (by rw [add_comm, h])
  rw [← mul_assoc, mul_assoc d c d, h', mul_assoc d (1-d*c) c, sub_mul, one_mul, mul_assoc d c c,
    hc, mul_zero, sub_zero]

theorem auxiliary_spaces (s1 s2 C Mstar Q M : A)
    (h1 : s1=C-Mstar*Q*M) (h2 : s2=1-C-Mstar*(1-Q)*M) :
    Mstar*M+s1+s2=1 ∧ Mstar*Q*M+s1=C := by
  rw [h1,h2]
  constructor <;> noncomm_ring

theorem induced_covariance (C Mstar Q G M : A) :
    (C-Mstar*Q*M)+Mstar*G*M=C+Mstar*(G-Q)*M := by noncomm_ring

theorem channel_two_letters (Mst Lst G Q M L t : ℝ) :
    (Mst+t*Lst)*(G-Q)*(M+t*L)-Mst*(G-Q)*M =
      t*(Lst*(G-Q)*M+Mst*(G-Q)*L)+t^2*(Lst*(G-Q)*L) := by ring

theorem square_commutator (B Bst c d : A) :
    2*(Bst*d*c*B+d*Bst*B*c)-(Bst*d-d*Bst)*(c*B-B*c) =
           (Bst*d+d*Bst)*(c*B+B*c) := by noncomm_ring

end Algebra

theorem cofactor_sign (k a b : ℤ) :
    (a-1)+(2*k-b-1) = a+b+2*(k-b-1) := by ring

theorem minor_direction (a b c d e f g h t : ℝ) :
    (a+t*e)*(d+t*h)-(b+t*f)*(c+t*g)-(a*d-b*c) =
       t*(a*h+e*d-b*g-f*c)+t^2*(e*h-f*g) := by ring

/-- Odd-channel gain at the small energy scale. -/
theorem odd_gain (s e : ℝ) (hs : s ≠ 0) : s*(e/s)=e := by field_simp

theorem kernel_bilinear (m n a b : ℝ) :
    m*n-a*b = (m-a)*b+a*(n-b)+(m-a)*(n-b) := by ring

theorem input_product {u v d e : ℝ} (h : |u| ≤ d) (k : |v| ≤ e) :
    |u*v| ≤ d*e := by
  rw [abs_mul]
  exact mul_le_mul h k (abs_nonneg v) ((abs_nonneg u).trans h)

theorem scale_orders :
    -(1:ℝ)+3/4/3= -3/4 ∧
    -(1:ℝ)+2/3/3= -7/9 ∧
    -(1:ℝ)+2/3/6= -8/9 ∧
    -(13:ℝ)/15-(-3/4) = -7/60 ∧
    -(3:ℝ)/4-(-2/3) = -1/12 := by norm_num

theorem kernel_powers :
    -(2:ℝ)/3*(1+3/8)= -11/12 ∧
    -(2:ℝ)/3*(1+1/8)= -3/4 ∧
    -(2:ℝ)/3*(3/2)= -1 ∧
    (3:ℝ)-2/3=7/3 ∧ (3:ℝ)-3/4=9/4 := by norm_num

theorem energy_shell_sum (u : ℝ) (h : u ≠ 0) :
    (1/u)^2/2=1/(2*u^2) := by field_simp

theorem small_ball (p : ℝ) (h : p ≠ 0) :
    2*(2/p)*(4*p/3) = 16/3 := by
  field_simp
  ring

theorem count_response {n a e : ℝ} (hn : 0 < n) (ha : 0 ≤ a)
    (he : e ≤ 1/2) : a/(16*n) ≤ (1-e)*a/(8*n) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right he ha]

theorem tail_weight {V R u v : ℝ} (hR : R < V) (hu : u ≤ R)
    (hu0 : 0 ≤ u) (hv : V ≤ v) :
    (u+v-R)/(v-u) ≤ V/(V-R) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hR.le),
    mul_nonneg (sub_nonneg.mpr hu) (by linarith : 0 ≤ V),
    mul_nonneg (sub_nonneg.mpr hv) (by linarith : 0 ≤ R)]

theorem mixed_tail (A D V b : ℝ) (hb : b ≠ 0) :
    4*((2*A)*(D*V/b))=8*A*D*V/b := by
  field_simp
  ring

theorem euler_tail (y a b : ℝ) (hy : 1+y ≠ 0) (he : b=a*((1-y)/2)) :
    a/(1+y)=a/2+b/(1+y) := by
  rw [he]
  field_simp
  ring

theorem even_moment (even odd r even' : ℝ) (h : r*even'=8*even) :
    even+odd=(odd-even)+r*even'/4 := by linarith

theorem odd_moment (even odd r even' : ℝ) (h : r*even'=8*even) :
    even+odd= -(even-odd)+r*even'/4 := by linarith

theorem first_moment (t a r : ℝ) (h : t=a+r*t) (hr : r ≠ 1) :
    t=a/(1-r) := by
  apply (eq_div_iff (sub_ne_zero.mpr (Ne.symm hr))).mpr
  nlinarith

theorem moment_error {x p : ℝ} (hp : 0 ≤ p) (hx : x ≤ p+2+(2*p+10)/4+1) :
    x ≤ 2*p+10 := by linarith

theorem laguerre_step {m j x y D E F P : ℝ}
    (hm : 0 ≤ m) (hj : 0 ≤ j) (hF : 1 ≤ F)
    (recD : (j+2)*F=2*m*D+j*E)
    (hx : x ≤ P*D) (hy : y ≤ P*E) :
    (2*m*x+j*y)/(j+2)+1 ≤ (P+1)*F := by
  rw [← le_sub_iff_add_le, div_le_iff₀ (by linarith)]
  have h1 := mul_le_mul_of_nonneg_left hx (show 0 ≤ 2*m by linarith)
  have h2 := mul_le_mul_of_nonneg_left hy hj
  have h3 := congrArg (fun z : ℝ => P*z) recD
  dsimp at h3
  nlinarith [mul_nonneg hj (sub_nonneg.mpr hF)]

theorem ratio_derivative (q p g : ℝ) (hq : q ≠ 0) (hp : p ≠ 0)
    (hg : 4*p^2*g^3=81*q^4) :
    (4*g/(3*q))^3=48*q/p^2 := by
  field_simp
  linear_combination 16 * hg

theorem response_displacement (s C d : ℝ) (h : 2*d*s=C) (hd : d ≠ 0) :
    s=C/(2*d) := by
  apply (eq_div_iff (mul_ne_zero (by norm_num) hd)).mpr
  rw [mul_comm, h]

theorem outer_width {s t : ℝ} (hs : 3.08 < s) (ht : t < 2.82) :
    t-s < -(26/100) := by linarith

theorem negative_mass {j w : ℝ} (hj : j < 0) (hw : 0 < w) :
    w*j < 0 := mul_neg_of_pos_of_neg hw hj

theorem cumulative_radius {j w d : ℝ} (hj : 0 < j) (hw : 0 < w)
    (hd : 0 < d) : 0 < w*j/d := div_pos (mul_pos hw hj) hd

#print axioms graded_even_odd
#print axioms graded_odd_odd
#print axioms wick_swap
#print axioms second_even
#print axioms second_odd
#print axioms one_mode_number
#print axioms auxiliary_spaces
#print axioms induced_covariance
#print axioms channel_two_letters
#print axioms square_commutator
#print axioms cofactor_sign
#print axioms minor_direction
#print axioms odd_gain
#print axioms kernel_bilinear
#print axioms input_product
#print axioms scale_orders
#print axioms kernel_powers
#print axioms energy_shell_sum
#print axioms small_ball
#print axioms count_response
#print axioms tail_weight
#print axioms mixed_tail
#print axioms euler_tail
#print axioms even_moment
#print axioms odd_moment
#print axioms first_moment
#print axioms moment_error
#print axioms laguerre_step
#print axioms ratio_derivative
#print axioms response_displacement
#print axioms outer_width
#print axioms negative_mass
#print axioms cumulative_radius

end NuclearCorrection
