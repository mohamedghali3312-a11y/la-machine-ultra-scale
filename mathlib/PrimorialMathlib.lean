import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# Universal Primorial Wheel Symmetry in Mathlib (`ZMod` & `Nat.Coprime`)

This module formalizes the mirror involution symmetry on reduced residue systems
modulo arbitrary primorials $V_n = \prod_{p \in S} p$ using standard Mathlib structures
(`Nat.Coprime`, `ZMod`, and `IsUnit`).
-/

namespace MathlibPrimorialWheel

open Finset BigOperators

/-- Generalized primorial over a finite set of primes -/
def primorialFinset (S : Finset ℕ) : ℕ :=
  ∏ p ∈ S, p

/-- 1. Universal Coprimality Mirror Lemma in Mathlib:
    For any `V` and any `r ≤ V`, `Nat.Coprime r V ↔ Nat.Coprime (V - r) V`. -/
theorem coprime_mirror_iff (V r : ℕ) (hr : r ≤ V) :
    Nat.Coprime r V ↔ Nat.Coprime (V - r) V := by
  exact (Nat.coprime_self_sub_left hr).symm

/-- 2. Quotient Ring Unit Involution in `(ZMod V)ˣ`:
    In the quotient ring `ZMod V`, negation `x ↦ -x` preserves invertibility (`IsUnit`),
    providing the algebraic foundation for mirror wheel compression. -/
theorem zmod_neg_isUnit_iff (V : ℕ) (x : ZMod V) :
    IsUnit (-x) ↔ IsUnit x := by
  exact IsUnit.neg_iff

/-- 3. Projective Tower Divisibility for Primorial Finsets -/
theorem primorial_subset_dvd {S T : Finset ℕ} (hST : S ⊆ T) :
    primorialFinset S ∣ primorialFinset T := by
  exact Finset.prod_dvd_prod_of_subset S T (fun x => x) hST

end MathlibPrimorialWheel
