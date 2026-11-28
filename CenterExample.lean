import Std

/-!
An order-eight zero with 156 surviving assignments, against a mean of 157.5.
八阶显式零点，固定相邻行配对后有 156 个存活项。最低位对应第一列。
-/
namespace CenterExample

def bitAt (mask j : Nat) : Nat := (mask / (2 ^ j)) % 2

def signAt (mask j : Nat) : Int := if bitAt mask j = 0 then 1 else -1

/-- Expansion over ordered distinct columns, one row at a time. -/
def permanent : List Nat → List Nat → Int
  | [], _ => 1
  | row :: rows, cols =>
    (cols.map (fun j => signAt row j * permanent rows (cols.erase j))).sum

def pairedBit (rows : Nat × Nat) (j : Nat) : Nat :=
  (bitAt rows.1 j + bitAt rows.2 j) % 2

/-- Count disjoint unordered monochromatic pairs for the specified row pairs. -/
def surviving : List (Nat × Nat) → List Nat → Nat
  | [], cols => if cols.isEmpty then 1 else 0
  | pair :: pairs, cols =>
    (cols.map (fun j =>
      (cols.map (fun k =>
        if j < k ∧ pairedBit pair j = pairedBit pair k then
          surviving pairs ((cols.erase j).erase k)
        else 0)).sum)).sum

def rows : List Nat := [0, 204, 228, 116, 102, 198, 164, 100]
def pairs : List (Nat × Nat) := [(0, 204), (228, 116), (102, 198), (164, 100)]

theorem example_permanent : permanent rows (List.range 8) = 0 := by native_decide
theorem example_surviving : surviving pairs (List.range 8) = 156 := by native_decide

end CenterExample
