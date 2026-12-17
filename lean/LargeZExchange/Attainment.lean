import LargeZExchange.ShellLaw

/-! Equality cases and witnesses for the sharp interval at fixed mean. -/

noncomputable section
namespace LargeZExchange.Shells
namespace Law

variable {ι : Type} [Fintype ι] (p : Law ι)

theorem equality_criterion (a b : ℤ) (ε : ℝ) (hne : ε ≠ 0)
    (h : ∀ i, 0 < p.p i → 0 ≤ ε*((p.J i:ℝ)-a)*((p.J i:ℝ)-b)) :
    p.variance = (p.mean-a)*(b-p.mean) ↔
    ∀ i, 0 < p.p i → p.J i = a ∨ p.J i = b := by
  let f (i : ι) := ε*(p.p i*((p.J i:ℝ)-a)*((p.J i:ℝ)-b))
  have hf : ∀ i ∈ Finset.univ, 0 ≤ f i := by
    intro i _
    unfold f
    rcases (p.nonneg i).eq_or_lt with he | hp
    · simp [← he]
    linarith only [mul_nonneg hp.le (h i hp)]
  have hs : ∑ i, f i = ε*(p.variance+(p.mean-a)*(p.mean-b)) := by
    unfold f
    rw [← Finset.mul_sum, p.quadratic]
  have h0 : p.variance = (p.mean-a)*(b-p.mean) ↔ ∑ i, f i = 0 := by
    rw [hs, mul_eq_zero, or_iff_right hne]
    constructor <;> intro he <;> linarith
  rw [h0, Finset.sum_eq_zero_iff_of_nonneg hf]
  constructor
  · intro hh i hi
    simpa [f, hne, hi.ne', sub_eq_zero] using hh i (Finset.mem_univ i)
  intro hh i _
  rcases (p.nonneg i).eq_or_lt with he | hp
  · simp [f, ← he]
  rcases hh i hp with he | he <;> simp [f, he]

theorem equality_below (a b : ℤ) (h : ∀ i, 0 < p.p i → a ≤ p.J i ∧ p.J i ≤ b) :
    p.coefficient = 36 - 192*(p.mean-a)*(b-p.mean) ↔
      ∀ i, 0 < p.p i → p.J i = a ∨ p.J i = b := by
  have hs : ∀ i, 0 < p.p i → 0 ≤ (-1:ℝ)*((p.J i:ℝ)-a)*((p.J i:ℝ)-b) := by
    intro i hi
    obtain ⟨hu, hv⟩ := h i hi
    exact mul_nonneg_of_nonpos_of_nonpos
      (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (sub_nonneg.mpr (by exact_mod_cast hu)))
      (sub_nonpos.mpr (by exact_mod_cast hv))
  rw [← p.equality_criterion a b (-1) (by norm_num) hs, coefficient, value]
  constructor <;> intro he <;> linarith

theorem equality_above :
    p.coefficient = 36 - 192*p.fraction*(1-p.fraction) ↔
      ∀ i, 0 < p.p i → p.J i = ⌊p.mean⌋ ∨ p.J i = ⌊p.mean⌋+1 := by
  let l := ⌊p.mean⌋
  have hs : ∀ i, 0 < p.p i → 0 ≤ (1:ℝ)*((p.J i:ℝ)-l)*((p.J i:ℝ)-↑(l+1)) := by
    intro i _
    simpa using integer_slack l (p.J i)
  rw [← p.equality_criterion l (l+1) 1 one_ne_zero hs, coefficient, value,
    fraction, Int.cast_add, Int.cast_one]
  unfold l
  constructor <;> intro he <;> linarith

def binary (a b : ℤ) {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1) : Law Bool where
  J i := if i then b else a
  p i := if i then t else 1-t
  nonneg := by intro i; cases i <;> simp [ht, hu]
  mass := by simp

theorem binary_moments (a b : ℤ) {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1) :
    (binary a b ht hu).mean = a+t*(b-a:ℝ) ∧
    (binary a b ht hu).variance = t*(1-t)*(b-a:ℝ)^2 := by
  simp only [variance, second, mean, binary, Fintype.sum_bool, ↓reduceIte, Bool.false_eq_true]
  constructor <;> ring

theorem attain_lower {a b : ℤ} {m : ℝ} (hab : a < b) (ha : (a:ℝ) ≤ m) (hb : m ≤ b) :
    ∃ p : Law Bool, p.mean = m ∧ (∀ i, a ≤ p.J i ∧ p.J i ≤ b) ∧
      p.coefficient = 36-192*(m-a)*(b-m) := by
  have hh : 0 < (b:ℝ)-a := sub_pos.mpr (by exact_mod_cast hab)
  have hl := div_nonneg (sub_nonneg.mpr ha) hh.le
  have hu : (m-a)/((b:ℝ)-a) ≤ 1 := (div_le_one hh).mpr (by linarith)
  let p := binary a b hl hu
  have hm : p.mean = m := by
    rw [show p = binary a b hl hu from rfl, (binary_moments a b hl hu).1,
      div_mul_cancel₀ _ hh.ne']
    ring
  have hs : ∀ i, a ≤ p.J i ∧ p.J i ≤ b := by
    intro i
    cases i <;> simp [p, binary, hab.le]
  refine ⟨p, hm, hs, ?_⟩
  rw [← hm, p.equality_below a b (fun i _ => hs i)]
  intro i _
  cases i <;> simp [p, binary]

theorem attain_upper (m : ℝ) :
    ∃ p : Law Bool, p.mean = m ∧ (∀ i, p.J i = ⌊m⌋ ∨ p.J i = ⌊m⌋+1) ∧
      p.coefficient = 36-192*(m-⌊m⌋)*(1-(m-⌊m⌋)) := by
  have ha := sub_nonneg.mpr (Int.floor_le m)
  have hb : m-⌊m⌋ ≤ 1 := by linarith [Int.lt_floor_add_one m]
  let p := binary ⌊m⌋ (⌊m⌋+1) ha hb
  have hm : p.mean = m := by
    simp only [p, (binary_moments _ _ ha hb).1, Int.cast_add, Int.cast_one]
    ring
  have hs : ∀ i, p.J i = ⌊m⌋ ∨ p.J i = ⌊m⌋+1 := by
    intro i
    cases i <;> simp [p, binary]
  refine ⟨p, hm, hs, ?_⟩
  have he := p.equality_above.mpr (fun i _ => by rw [hm]; exact hs i)
  simpa only [fraction, hm] using he

end Law
end LargeZExchange.Shells
