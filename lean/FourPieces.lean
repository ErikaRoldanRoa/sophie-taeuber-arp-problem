/-
Arithmetic core of the four-piece family (hexagon of side n = 2m, x^2 - 10 m^2 = 1).
Lean 4 core only, no Mathlib. The geometry (that the four regions are convex
polyiamonds that tile the hexagon, and the area formula of a region) is NOT formalized here.
-/

/-- If x^2 - 10 m^2 = 1 then m is even. -/
theorem m_even (x m : Int) (h : x*x - 10*(m*m) = 1) : m % 2 = 0 := by
  rcases (by omega : m % 2 = 0 ∨ m % 2 = 1) with hm | hm
  · exact hm
  · exfalso
    obtain ⟨k, hk⟩ : ∃ k, m = 2*k + 1 := ⟨m / 2, by omega⟩
    rcases (by omega : x % 2 = 0 ∨ x % 2 = 1) with hx | hx
    · obtain ⟨j, hj⟩ : ∃ j, x = 2*j := ⟨x / 2, by omega⟩
      subst hj; subst hk
      have e : 4*(j*j) - 10*(4*(k*k) + 4*k + 1) = 1 := by grind
      omega
    · obtain ⟨j, hj⟩ : ∃ j, x = 2*j + 1 := ⟨x / 2, by omega⟩
      subst hj; subst hk
      have e : 4*(j*j) + 4*j + 1 - 10*(4*(k*k) + 4*k + 1) = 1 := by grind
      -- 2(j^2 + j) = 20(k^2 + k) + 5: even = odd
      omega

/-- The four areas, with n = 4q (so m = 2q) and x^2 = 10 m^2 + 1.
    Twice each area is compared with 3 n^2, to stay in the integers. -/
theorem areas (x q : Int) (h : x*x - 10*((2*q)*(2*q)) = 1) :
    let n := 4*q
    -- chord piece: C(x - n) = x^2 - n^2
    2*(x*x - n*n) = 3*(n*n) + 2 ∧
    -- strip between the chord and the diameter: 3 n^2 - C(x - n)
    2*(3*(n*n) - (x*x - n*n)) = 3*(n*n) - 2 ∧
    -- parallelogram of sides n and 3n/4 = 3q: area 2 * n * 3q
    2*(2*n*(3*q)) = 3*(n*n) ∧
    -- the rest of the half hexagon
    2*(3*(n*n) - 2*n*(3*q)) = 3*(n*n) := by
  intro n
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- n < x < 2n for positive x, n = 4q, q > 0. -/
theorem chord_range (x q : Int) (hx : 0 < x) (hq : 0 < q)
    (h : x*x - 10*((2*q)*(2*q)) = 1) : 4*q < x ∧ x < 2*(4*q) := by
  constructor
  · apply Int.lt_of_not_ge; intro hle
    have : x*x ≤ (4*q)*(4*q) := Int.mul_le_mul hle hle (Int.le_of_lt hx) (by omega)
    have hq2 : 0 < q*q := Int.mul_pos hq hq
    grind
  · apply Int.lt_of_not_ge; intro hge
    have hge' : 8*q ≤ x := by omega
    have : (8*q)*(8*q) ≤ x*x := Int.mul_le_mul hge' hge' (by omega) (Int.le_of_lt hx)
    have hq2 : 0 < q*q := Int.mul_pos hq hq
    grind

/-- Four areas within 1 of each other whose sum is a multiple of 4 are equal:
    so in a hexagon of even side (6 n^2 = 24 m^2) four pieces have defect 0 or at least 2. -/
theorem no_defect_one (a b c d t s : Int)
    (ha : a = t ∨ a = t + 1) (hb : b = t ∨ b = t + 1)
    (hc : c = t ∨ c = t + 1) (hd : d = t ∨ d = t + 1)
    (hs : a + b + c + d = 4*s) : a = b ∧ b = c ∧ c = d := by
  rcases ha with ha | ha <;> rcases hb with hb | hb <;>
  rcases hc with hc | hc <;> rcases hd with hd | hd <;> omega

/-- The first three members. -/
example : (19:Int)*19 - 10*(6*6) = 1 ∧ (721:Int)*721 - 10*(228*228) = 1 ∧
    (27379:Int)*27379 - 10*(8658*8658) = 1 := by decide

/-- The recurrence (x, m) ↦ (19x + 60m, 6x + 19m) keeps the equation: infinitely many members. -/
theorem next_member (x m : Int) (h : x*x - 10*(m*m) = 1) :
    (19*x + 60*m)*(19*x + 60*m) - 10*((6*x + 19*m)*(6*x + 19*m)) = 1 := by grind
