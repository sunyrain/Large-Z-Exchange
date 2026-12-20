import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities and exponent balances for Momentum-Scott.tex.
The trace ideals, Fourier transforms, atomic estimates, special function
identities, differential equations and their error bounds require analysis. -/

namespace MomentumScott

section Operators
variable {R : Type*} [Ring R]

theorem localized_defect (G Q : R) :
    Q*(1-G)*Q+(1-Q)*G*(1-Q) - (G-Q)*(G-Q) = G-G*G := by
  noncomm_ring

theorem signed_split (G Q : R) (hq : Q*Q=Q) :
    Q*(1-G)*Q+(1-Q)*G*(1-Q)+Q*(G-Q)+(G-Q)*Q = G-Q := by
  calc
    _ = G-Q*Q := by noncomm_ring
    _ = _ := by rw [hq]

theorem compress_cost (V F H J : R) :
    V*(F*H-J*F)*V = V*(F-J)*H*V+V*J*(H-F)*V := by noncomm_ring

theorem gram_error (F H G J : R) :
    F*H-G*J = (F-G)*H+G*(H-J) := by noncomm_ring

theorem balanced_product (G A : R) :
    G-A = G*(1-A)-(1-G)*A := by noncomm_ring

theorem resolvent_error (S D : R) (h : S*(1+D)=1) :
    1-S=S*D := by rw [mul_add, mul_one] at h; rw [← h]; noncomm_ring

theorem shifted_pair (S D W : R) (h : S*(1+1+D-W)=1) :
    1-S-S=S*(D-W) := by rw [← h]; noncomm_ring

theorem kinetic_shift (P A : R) :
    (P-A)*(P-A)-P*P = A*A-P*A-A*P := by noncomm_ring

end Operators

section Estimates

theorem positivity_drop (a b c d : ℝ) (hb : 0≤b) (hc : 0≤c)
    (hd : 0≤d) (h : a*a+b+c ≤ a*d) : a≤d := by
  by_contra! k
  nlinarith [mul_pos (show 0<a by linarith) (show 0<a-d by linarith)]

theorem cutoff_absorption (M m r : ℝ) (hr : r≤1/4) (hm : 0≤M)
    (h : M≤m+2*M*r) : M≤2*m := by nlinarith

theorem density_split (s d : ℝ) (hs : s≠0) (hd : d=s^4) :
    s^3+d/s=2*s^3 := by rw [hd]; field_simp; ring

theorem compression_power :
    (6:ℝ)/7+(5/2)*(-2/7)=1-6/7 ∧
    (1:ℝ)/2*(1-6/7)=1/14 ∧ -(1:ℝ)/4*(-2/7)=1/14 := by
  constructor
  · ring
  constructor <;> ring

theorem pair_inside_outside :
    -(1:ℝ)/4+3/8*(1/3) = -1/8 ∧ -(3:ℝ)/8*(1/3) = -1/8 := by
  constructor <;> ring

theorem at_nucleus :
    (1:ℝ)/4-3*(1/14)=1/28 ∧ (1:ℝ)/2*(1/14)=1/28 := by
  constructor <;> ring

theorem high_balance :
    (1:ℝ)/14-5/77=1/154 ∧ (1:ℝ)/2*(1/77)=1/154 := by
  constructor <;> ring

theorem trace_middle (s : ℝ) (hs : s ≤ 5) :
    (1-1/256)/14-(s+3)/256 ≥ 1/28 := by linarith

theorem phase_energy (f e : ℝ) (h : 0≤f) (k : f≤2) :
    (e<0 → e*(f-2)=|e| * |f-2|) ∧ (0≤e → e*f=|e| * |f|) := by
  constructor
  · intro r
    rw [abs_of_neg r, abs_of_nonpos (sub_nonpos.mpr k)]
    ring
  · intro r
    rw [abs_of_nonneg r, abs_of_nonneg h]

theorem phase_gap (a b c d x : ℝ)
    (hx : 0<x) (h : c+x*a≤d) (h' : d≤x*b+c) : a≤b := by
  by_contra! k
  nlinarith [mul_pos hx (show 0<a-b by linarith)]

theorem packet_and_shell :
    2-(2:ℝ)*4/5=(1:ℝ)/2*(4/5) ∧
    (2:ℝ)/5-8/35=(3:ℝ)/4*(8/35) ∧
    (6:ℝ)/35/2=3/35 := by
  constructor
  · ring
  constructor <;> ring

theorem matching_margin (s : ℝ) (h : 3-1/560≤s) :
    0<39/40*s-3+3/35 ∧ 0<39/40*(s-2) ∧
    0<2+39/40*(s-5) ∧ 0<39/40*(s-3)+(1-39/40)/14 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem cusp_balance :
    (1:ℝ)/8-2/20>1/320 ∧ (1:ℝ)/16*(1/20)=1/320 ∧
      -(1:ℝ)+7/2*(1/4)= -1/8 := by
  refine ⟨?_, ?_, ?_⟩
  · linarith
  · ring
  · ring

end Estimates

section Constants

theorem chord (p q c a b : ℝ) (ha : a*(1+p^2)=2)
    (hb : b*(1+q^2)=2) :
    a^2*p^2+b^2*q^2-2*a*b*p*q*c+(a-b)^2 =
      a*b*(p^2+q^2-2*p*q*c) := by
  calc
    _ = a*b*(p^2+q^2-2*p*q*c)+(a-b)*(a*(1+p^2)-b*(1+q^2)) := by ring
    _ = _ := by rw [ha,hb]; ring

theorem fock_diagonal (n r π : ℝ) (h : π ≠ 0) (hr : 1+n^2*r^2 ≠ 0) :
    2*n^3*(2/(1+n^2*r^2))^4*n^2/(2*π^2) =
      16*n^5/(π^2*(1+n^2*r^2)^4) := by field_simp; ring

theorem two_tails (π : ℝ) (h : π ≠ 0) :
    16/π^2*(1/6)=8/(3*π^2) ∧
      2/(2*π)^3*(4*π/3)*2^3=8/(3*π^2) := by
  constructor <;> field_simp <;> ring

theorem radial_beta (π a b ζ : ℝ) :
    (64/π)*(a*b/12)*ζ=16/(3*π)*a*b*ζ := by ring

theorem fourth_moment (π : ℝ) (h : π ≠ 0) :
    16/(3*π)*(15*π/8)*(π^2/6)=5*π^2/3 := by field_simp; ring

theorem cusp_rank (π z : ℝ) :
    (8/π)*(2*z/π)=16*z/π^2 := by ring

theorem cusp_log (π z : ℝ) (h : π ≠ 0) :
    4*π*(16*z/π^2)=64*z/π := by field_simp; ring

theorem near_three (π u g : ℝ) (k : u ≠ 0) :
    16/(3*π)*(2+3*u/2)*(1/u+g) =
      32/(3*π*u)+32/(3*π)*(g+3/4)+8*u*g/π := by
  by_cases h : π=0
  · simp [h]
  · field_simp
    ring

theorem near_five (π u z d : ℝ) (k : u ≠ 0) :
    16/(3*π)*6*(2/u-11/6)*(z-u*d) =
      64*z/(π*u)-64/π*(d+11*z/12)+(176/3)*u*d/π := by
  by_cases h : π=0
  · simp [h]
  · field_simp
    ring

theorem finite_part (π x y l H B : ℝ) :
    H + 32/(3*π)*x + (B+32/(3*π)*(y+l))-32/(3*π)*(x+y)
       = H+B+32/(3*π)*l := by ring

theorem jacobian_majorana (t u : ℝ) :
    2*(1-t^2*u)+2*t^2*u=2 := by ring

theorem tf_slope (t u v : ℝ) (h : (1-t^2*u)*v=8*(1-t*u^2)) :
    (t*(1-t^2*u)/2)*(-6*t*u+3*t^2*v) =
      (-3*t^2*u)-(-3*t^2*u)^2+12*t^3 := by
  calc
    _ = -3*t^2*u*(1-t^2*u)+3*t^3/2*((1-t^2*u)*v) := by ring
    _ = _ := by rw [h]; ring

theorem decreasing_rhs (t u : ℝ) (hu : 1≤u) (k : t≤1)
    (hd : t^2*u≤1) : 0≤2*u-t-t^2*u^2 := by
  nlinarith [mul_nonneg (show 0≤u by linarith) (sub_nonneg.mpr hd)]

end Constants

#print axioms localized_defect
#print axioms signed_split
#print axioms compress_cost
#print axioms gram_error
#print axioms balanced_product
#print axioms resolvent_error
#print axioms shifted_pair
#print axioms kinetic_shift
#print axioms positivity_drop
#print axioms cutoff_absorption
#print axioms density_split
#print axioms compression_power
#print axioms pair_inside_outside
#print axioms at_nucleus
#print axioms high_balance
#print axioms trace_middle
#print axioms phase_energy
#print axioms phase_gap
#print axioms packet_and_shell
#print axioms matching_margin
#print axioms cusp_balance
#print axioms chord
#print axioms fock_diagonal
#print axioms two_tails
#print axioms radial_beta
#print axioms fourth_moment
#print axioms cusp_rank
#print axioms cusp_log
#print axioms near_three
#print axioms near_five
#print axioms finite_part
#print axioms jacobian_majorana
#print axioms tf_slope
#print axioms decreasing_rhs

end MomentumScott
