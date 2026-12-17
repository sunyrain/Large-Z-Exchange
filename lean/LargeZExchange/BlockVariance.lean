import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Local scalar implications for the three occupation blocks and
the sharp screening law. Operator and propagation estimates are inputs. -/
namespace LargeZExchange.BlockVariance

theorem pair (p q : ℝ) :
    p * (1-q) + q * (1-p) - (p-q) = 2*q*(1-p) := by ring

/-- The remaining coefficient can be charged to either endpoint. -/
theorem charge {p q : ℝ} (hq : 0 ≤ q) (h : q ≤ p) (hp : p ≤ 1) :
    0 ≤ 2*q*(1-p) ∧ 2*q*(1-p) ≤ 2*(1-p) ∧ 2*q*(1-p) ≤ 2*q := by
  have hq' := h.trans hp
  have hp' := hq.trans h
  exact ⟨mul_nonneg (by linarith) (by linarith),
    by nlinarith [mul_nonneg (sub_nonneg.mpr hq') (sub_nonneg.mpr hp)],
    by nlinarith [mul_nonneg hq hp']⟩

/-- r = sqrt ω, y = sqrt (ω + x²), s = sqrt (Var N).
The commutator estimate is hC. This includes the zero case. -/
theorem variance {r x y s : ℝ} (hr : 0 ≤ r) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (hs : 0 ≤ s) (hsq : y^2 = r^2 + x^2)
    (hC : r^2 ≤ s * (y+x)) : r^2 - 2*r*x ≤ s^2 := by
  have hle : r ≤ y := by nlinarith [sq_nonneg x]
  have hsub : y ≤ s+x := by
    by_contra! hn
    have hpos : 0 < y+x := by linarith
    nlinarith [mul_pos (sub_pos.mpr hn) hpos]
  nlinarith [mul_le_mul_of_nonneg_left (hle.trans hsub) hr, sq_nonneg (r-s)]

/-- The reverse high and low blocks are charged separately. -/
theorem reverseBound {x a c m h l : ℝ} (hx : 0 ≤ x) (hs : x ≤ a + c)
    (ha : a^2 ≤ m*h) (hc : c^2 ≤ m*l) : x^2 ≤ 2*m*(h+l) := by
  have hh : x^2 ≤ (a+c)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hs) (by linarith : 0 ≤ a+c+x)]
  nlinarith [sq_nonneg (a-c)]

/-- Eliminate the remaining commutator by charging the reverse block. -/
theorem deficitBound {D free var ω mid b m r x : ℝ}
    (hD : D = free - var) (hf : free - ω ≤ mid + 2*b)
    (hv : ω - 2*r*x ≤ var) (hr : r^2 = ω) (hm : ω ≤ m) (hx : x^2 ≤ 2*m*b)
    (h : 0 ≤ D - mid - 2*b) :
    (D - mid - 2*b)^2 ≤ 8*m^2*b := by
  have hw : 0 ≤ ω := hr ▸ sq_nonneg r
  have he : D - mid - 2*b ≤ 2*r*x := by linarith
  have hg : (D - mid - 2*b)^2 ≤ (2*r*x)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr he)
      (by linarith : 0 ≤ 2*r*x+(D-mid-2*b))]
  calc
    _ ≤ (2*r*x)^2 := hg
    _ = 4*(ω*x^2) := by rw [← hr]; ring
    _ ≤ 4*(m*x^2) := by linarith [mul_le_mul_of_nonneg_right hm (sq_nonneg x)]
    _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left hx (hw.trans hm)]

theorem pairCap {n b : ℝ} (hn : 0 ≤ n) (hb : 0 ≤ b) :
    min (n^2) (b^2) ≤ n*b := by
  rcases le_total n b with h | h
  · exact (min_le_left _ _).trans (by nlinarith)
  · exact (min_le_right _ _).trans (by nlinarith)

/-- Combine a squared particle-count bound with a tail bound. -/
theorem smallTail {D n M m q : ℝ} (hn : 0 ≤ n) (hm : 0 ≤ m) (hq : 0 ≤ q)
    (hnM : n ≤ M) (hmM : m ≤ M) (h1 : D ≤ n^2) (h2 : D ≤ q^2 + 2*m*q) :
    D ≤ 3*M*q := by
  have he : D ≤ min (n^2) (q^2) + 2*m*q := by
    rcases le_total (n^2) (q^2) with h | h
    · rw [min_eq_left h]
      nlinarith
    · rwa [min_eq_right h]
  linarith [pairCap hn hq, mul_le_mul_of_nonneg_right hnM hq,
    mul_le_mul_of_nonneg_right hmM hq]

/-- The comb identity holds pointwise before any angular average. -/
theorem comb (u : ℝ) :
    (u-1/2)^2 - 2*((u-1/2)^2/2 - 1/24) = 1/12 := by ring

/-- Redistribute the bulk Laplacian, retaining the separate return term. -/
theorem gauge (pole edge bulk volume η : ℝ) :
    17*pole + 3*edge + (bulk + 4*pole - 4*edge) + η*volume =
      21*pole - edge + bulk + η*volume := by ring

theorem total (η : ℝ) :
    21 - 1 + 3/2 * (32/3) * η = 20 + 16*η := by ring

end LargeZExchange.BlockVariance
