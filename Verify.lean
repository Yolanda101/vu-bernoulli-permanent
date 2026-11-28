import Std

/-!
# Last-row sign completions / 最后一行的符号补全

The integer list contains the last-row permanental cofactors of a sign matrix
(the permanents obtained by deleting the last row and one column). The last-row expansion is their signed sum. This file studies that
sum for every list of integer coefficients. It does not assume independence
or a probability distribution on the coefficients.

整数列表表示沿最后一行展开时的余子式永久式。每个布尔值选择一项的正负号。
下面的定理证明非空一行若能配平，则至少有两个配平方案。
-/
namespace PermanentCompletion

/-- One binary sign per coefficient, including coefficients equal to zero. -/
def Row : List Int → Type
  | [] => Unit
  | _ :: xs => Bool × Row xs

def signedSum : (xs : List Int) → Row xs → Int
  | [], _ => 0
  | a :: xs, r =>
    if r.1 then signedSum xs r.2 + a else signedSum xs r.2 - a

/-- Count every sign row that gives the target, with multiplicities.
    给定目标值，按第一项符号拆分全部补全方案。 -/
def ways : List Int → Int → Nat
  | [], t => if t = 0 then 1 else 0
  | a :: xs, t => ways xs (t - a) + ways xs (t + a)

/-- The count is positive exactly when an actual sign row reaches the target. -/
theorem positive_iff (xs : List Int) (t : Int) :
    0 < ways xs t ↔ ∃ r : Row xs, signedSum xs r = t := by
  induction xs generalizing t with
  | nil =>
    by_cases h : t = 0
    · subst t
      exact ⟨fun _ => ⟨(), rfl⟩, fun _ => by decide⟩
    · constructor
      · intro hp
        simp [ways, h] at hp
      · rintro ⟨r, hr⟩
        change (0 : Int) = t at hr
        exact False.elim (h hr.symm)
  | cons a xs ih =>
    change 0 < ways xs (t - a) + ways xs (t + a) ↔ _
    constructor
    · intro hp
      by_cases h : 0 < ways xs (t - a)
      · obtain ⟨r, hr⟩ := (ih (t - a)).mp h
        refine ⟨(true, r), ?_⟩
        change signedSum xs r + a = t
        omega
      · have h' : 0 < ways xs (t + a) := by omega
        obtain ⟨r, hr⟩ := (ih (t + a)).mp h'
        refine ⟨(false, r), ?_⟩
        change signedSum xs r - a = t
        omega
    · rintro ⟨⟨b, r⟩, hr⟩
      cases b with
      | false =>
        change signedSum xs r - a = t at hr
        have he : signedSum xs r = t + a := by omega
        have hp := (ih (t + a)).mpr ⟨r, he⟩
        omega
      | true =>
        change signedSum xs r + a = t at hr
        have he : signedSum xs r = t - a := by omega
        have hp := (ih (t - a)).mpr ⟨r, he⟩
        omega

/-- Negating every sign gives the same count at opposite targets. -/
theorem ways_neg (xs : List Int) (t : Int) : ways xs (-t) = ways xs t := by
  induction xs generalizing t with
  | nil =>
    by_cases h : t = 0
    · subst t
      rfl
    · have hn : -t ≠ 0 := by omega
      simp [ways, hn, h]
  | cons a xs ih =>
    change ways xs (-t - a) + ways xs (-t + a) =
      ways xs (t - a) + ways xs (t + a)
    have h₁ : -t - a = -(t + a) := by omega
    have h₂ : -t + a = -(t - a) := by omega
    rw [h₁, h₂, ih (t + a), ih (t - a), Nat.add_comm]

/-- Exact pairing for target zero, valid even when some cofactors vanish. -/
theorem zero_count_pairs (a : Int) (xs : List Int) :
    ways (a :: xs) 0 = 2 * ways xs a := by
  change ways xs (0 - a) + ways xs (0 + a) = 2 * ways xs a
  have h₁ : (0 : Int) - a = -a := by omega
  have h₂ : (0 : Int) + a = a := by omega
  rw [h₁, h₂, ways_neg xs a, Nat.two_mul]

/-- 可配平等价于至少两种符号补全。This is the counting step used in
    the probability comparison with the event that a zero completion exists. -/
theorem attainable_zero_iff_two (a : Int) (xs : List Int) :
    (∃ r : Row (a :: xs), signedSum (a :: xs) r = 0) ↔
      2 ≤ ways (a :: xs) 0 := by
  have he := zero_count_pairs a xs
  have hp := positive_iff (a :: xs) 0
  constructor
  · intro h
    have hpos := hp.mpr h
    omega
  · intro h
    apply hp.mp
    omega

/-- A finite example with both signs present and a zero cofactor. -/
example : ways [2, -1, -1, 0] 0 = 4 := by decide

end PermanentCompletion

#print axioms PermanentCompletion.attainable_zero_iff_two

namespace PermanentCancellation

/-- True records a negative monomial coefficient at a given sign input.
    true 表示该单项在这组自由符号下取负值。 -/
def negativeCount : List Bool → Nat
  | [] => 0
  | false :: xs => negativeCount xs
  | true :: xs => negativeCount xs + 1

def signBalance : List Bool → Int
  | [] => 0
  | false :: xs => signBalance xs + 1
  | true :: xs => signBalance xs - 1

/-- Evaluating the signs counts positive terms minus negative terms. -/
theorem balance_and_weight (xs : List Bool) :
    signBalance xs + 2 * (negativeCount xs : Int) = (xs.length : Int) := by
  induction xs with
  | nil => decide
  | cons b xs ih =>
    cases b <;> simp only [signBalance, negativeCount, List.length_cons] <;> omega

/-- Exact cancellation occurs at middle weight, including the empty list. -/
theorem zero_iff_middle_weight (xs : List Bool) :
    signBalance xs = 0 ↔ xs.length = 2 * negativeCount xs := by
  have h := balance_and_weight xs
  omega

end PermanentCancellation

#print axioms PermanentCancellation.zero_iff_middle_weight
