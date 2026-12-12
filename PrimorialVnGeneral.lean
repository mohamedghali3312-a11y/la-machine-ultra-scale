-- Universal Primorial Wheel Theory for arbitrary V_n = ∏_{i=1}^n p_i
-- Pure Lean 4 (zero external dependencies, zero sorryAx)

namespace LaMachineUniversalVn

/-- Definition of the generalized primorial V(ps) = ∏_{p ∈ ps} p -/
def primorial : List Nat → Nat
  | [] => 1
  | p :: ps => p * primorial ps

/-- Euler totient product φ(V(ps)) = ∏_{p ∈ ps} (p - 1) -/
def totientProduct : List Nat → Nat
  | [] => 1
  | p :: ps => (p - 1) * totientProduct ps

/-- 1. Universal Primorial Tower Divisibility: V_n divides V_{n+1} = p_{n+1} * V_n -/
theorem primorial_step_divides (p : Nat) (ps : List Nat) :
    primorial ps ∣ primorial (p :: ps) := by
  exact Nat.dvd_mul_left (primorial ps) p

/-- 2. Universal Projective Tower Lift:
    Coprimality with V_{n+1} implies coprimality with V_n for ANY n -/
theorem universal_tower_coprime_lift (x p : Nat) (ps : List Nat)
    (h : Nat.gcd x (primorial (p :: ps)) = 1) :
    Nat.gcd x (primorial ps) = 1 := by
  have hdvd : primorial ps ∣ primorial (p :: ps) := primorial_step_divides p ps
  have hg : Nat.gcd x (primorial ps) ∣ Nat.gcd x (primorial (p :: ps)) :=
    Nat.gcd_dvd_gcd_of_dvd_right x hdvd
  rw [h] at hg
  exact Nat.eq_one_of_dvd_one hg

/-- 3. Universal Mirror Involution Symmetry for ANY V_n:
    For any n and any r ≤ V_n, gcd(r, V_n) = 1 → gcd(V_n - r, V_n) = 1 -/
theorem universal_mirror_symmetry (ps : List Nat) (r : Nat)
    (hr : r ≤ primorial ps) (hcop : Nat.gcd r (primorial ps) = 1) :
    Nat.gcd (primorial ps - r) (primorial ps) = 1 := by
  have h1 : Nat.gcd (primorial ps - r) (primorial ps) = Nat.gcd (primorial ps) (primorial ps - r) :=
    Nat.gcd_comm _ _
  rw [h1]
  have h2 : Nat.gcd (primorial ps) (primorial ps - r) = Nat.gcd (primorial ps) r := by
    obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le hr
    have hsub : primorial ps - r = k := by omega
    rw [hk, hsub, Nat.add_comm, Nat.gcd_add_self_left]
  rw [h2, Nat.gcd_comm]
  exact hcop

/-- 4. Concrete Instantiation Check for V_1 through V_8 -/
def first8Primes : List Nat := [2, 3, 5, 7, 11, 13, 17, 19]

theorem v8_universal_check :
    primorial first8Primes = 9699690 ∧ totientProduct first8Primes = 1658880 := by
  decide

end LaMachineUniversalVn
