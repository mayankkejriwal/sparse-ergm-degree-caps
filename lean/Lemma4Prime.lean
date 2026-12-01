/-
The analytic and generating-function core of memo 6, Lemma 4′ (set-encoded exploration).

What is checked here:
* `subset_sum`: Σ_{Z ⊆ s} Π_{z∈Z} f z = Π_{z∈s} (1 + f z)  (apex lists are sets).
* `prod_le_exp`, `list_weight`: a list drawn from a pool with ≤ n items of weight ≤ a and
  ≤ m items of weight ≤ b weighs at most exp(n a + m b).
* `b1_pool`: |N_K(y) \ {x}| ≤ D - 1 when deg ≤ D and x ∈ N_K(y).
* `tree_level`, `Trec`: one level of the abstract record tree (n two-edge items of weight A,
  m one-edge items of weight B) has total weight (1 + A W²)^n (1 + B W)^m.
* `Trec_le`: the fixed-point induction: if exp(n A T² + m B T) ≤ T with T ≥ 1, every depth-k
  tree weight is ≤ T.
* `nonempty_subset_sum`, `root_bound`: the root list (nonempty) weighs ≤ exp(n A T²) − 1.
* `star_sufficient`, `lemma4prime_core`: condition (★) holds at T = e whenever
  m q e ≤ 1 − δ and n c q² e² ≤ δ, and then all tree weights are ≤ e.
* `final_bound`: N q c² (e^{n c q² T²} − 1) ≤ (c³ T² a³ / 2) n e^{n c q² T²} when q³ n² = a³.

What is NOT checked here (by hand, memo 4 Section 2 and memo 6 Section 2): that the
breadth-first exploration's records determine the triangle-connected class F, i.e. that the
map from classes to abstract record trees is injective, and that every actual record is an
abstract tree with the pool sizes above.
-/
import Mathlib

open Finset Real

namespace Lemma4Prime

/-- Sum over subsets of products equals the product of `1 + f`. -/
theorem subset_sum {ι : Type*} [DecidableEq ι] (s : Finset ι) (f : ι → ℝ) :
    ∑ Z ∈ s.powerset, ∏ z ∈ Z, f z = ∏ z ∈ s, (1 + f z) := by
  have h := Finset.prod_add f (fun _ => (1 : ℝ)) s
  simp only [prod_const_one, mul_one] at h
  rw [← h]
  exact prod_congr rfl (fun z _ => add_comm _ _)

/-- `Π (1 + f) ≤ exp (Σ f)` for nonnegative `f`. -/
theorem prod_le_exp {ι : Type*} (s : Finset ι) (f : ι → ℝ) (hf : ∀ i ∈ s, 0 ≤ f i) :
    ∏ z ∈ s, (1 + f z) ≤ exp (∑ z ∈ s, f z) := by
  rw [Real.exp_sum]
  apply Finset.prod_le_prod₀
  · intro i hi; linarith [hf i hi]
  · intro i _; have := Real.add_one_le_exp (f i); linarith

/-- Pool split: at most `n` items of weight ≤ `a`, at most `m` items of weight ≤ `b`. -/
theorem pool_sum {ι : Type*} [DecidableEq ι] (A B : Finset ι) (hAB : Disjoint A B)
    (f : ι → ℝ) (a b : ℝ) (n m : ℕ) (hA : ∀ i ∈ A, f i ≤ a) (hB : ∀ i ∈ B, f i ≤ b)
    (hnA : A.card ≤ n) (hmB : B.card ≤ m) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    ∑ i ∈ A ∪ B, f i ≤ n * a + m * b := by
  rw [sum_union hAB]
  have h1 : ∑ i ∈ A, f i ≤ A.card * a := by
    have := Finset.sum_le_card_nsmul A f a hA
    simpa [nsmul_eq_mul] using this
  have h2 : ∑ i ∈ B, f i ≤ B.card * b := by
    have := Finset.sum_le_card_nsmul B f b hB
    simpa [nsmul_eq_mul] using this
  have h3 : (A.card : ℝ) * a ≤ n * a :=
    mul_le_mul_of_nonneg_right (by exact_mod_cast hnA) ha
  have h4 : (B.card : ℝ) * b ≤ m * b :=
    mul_le_mul_of_nonneg_right (by exact_mod_cast hmB) hb
  linarith

/-- The list found from one processed edge is a subset of the pool; its total weight is at
most `exp (n a + m b)`. -/
theorem list_weight {ι : Type*} [DecidableEq ι] (A B : Finset ι) (hAB : Disjoint A B)
    (f : ι → ℝ) (a b : ℝ) (n m : ℕ) (hA : ∀ i ∈ A, f i ≤ a) (hB : ∀ i ∈ B, f i ≤ b)
    (hnA : A.card ≤ n) (hmB : B.card ≤ m) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hf : ∀ i ∈ A ∪ B, 0 ≤ f i) :
    ∑ Z ∈ (A ∪ B).powerset, ∏ z ∈ Z, f z ≤ exp (n * a + m * b) := by
  rw [subset_sum]
  calc ∏ z ∈ A ∪ B, (1 + f z) ≤ exp (∑ z ∈ A ∪ B, f z) := prod_le_exp _ _ hf
    _ ≤ exp (n * a + m * b) :=
      Real.exp_le_exp.mpr (pool_sum A B hAB f a b n m hA hB hnA hmB ha hb)

/-- B1 pool: the explored neighbourhood of `y` minus `x` has at most `D - 1` elements. -/
theorem b1_pool {α : Type*} [DecidableEq α] (s : Finset α) (x : α) (D : ℕ)
    (hs : s.card ≤ D) (hx : x ∈ s) : (s.erase x).card ≤ D - 1 := by
  rw [Finset.card_erase_of_mem hx]; omega

/-- One level of the abstract record tree: choosing a subset of the `n` two-edge items and a
subset of the `m` one-edge items, with subtree weight `W`, has total weight
`(1 + A W²)^n (1 + B W)^m`. -/
theorem tree_level (n m : ℕ) (A B W : ℝ) :
    ∑ Z₁ ∈ (univ : Finset (Fin n)).powerset, ∑ Z₂ ∈ (univ : Finset (Fin m)).powerset,
      (∏ _z ∈ Z₁, A * W ^ 2) * (∏ _z ∈ Z₂, B * W)
      = (1 + A * W ^ 2) ^ n * (1 + B * W) ^ m := by
  rw [← Finset.sum_mul_sum, subset_sum, subset_sum]
  simp [Finset.prod_const, Finset.card_univ, Fintype.card_fin]

/-- Total weight of abstract record trees of depth ≤ k. -/
noncomputable def Trec (A B : ℝ) (n m : ℕ) : ℕ → ℝ
  | 0 => 1
  | k + 1 => (1 + A * Trec A B n m k ^ 2) ^ n * (1 + B * Trec A B n m k) ^ m

theorem Trec_nonneg (A B : ℝ) (n m : ℕ) (hA : 0 ≤ A) (hB : 0 ≤ B) :
    ∀ k, 0 ≤ Trec A B n m k
  | 0 => by simp [Trec]
  | k + 1 => by
    have h := Trec_nonneg A B n m hA hB k
    show 0 ≤ (1 + A * Trec A B n m k ^ 2) ^ n * (1 + B * Trec A B n m k) ^ m
    have e1 : 0 ≤ 1 + A * Trec A B n m k ^ 2 := by
      have := mul_nonneg hA (sq_nonneg (Trec A B n m k)); linarith
    have e2 : 0 ≤ 1 + B * Trec A B n m k := by
      have := mul_nonneg hB h; linarith
    exact mul_nonneg (pow_nonneg e1 n) (pow_nonneg e2 m)

/-- The fixed-point induction of Lemma 4′. -/
theorem Trec_le (A B T : ℝ) (n m : ℕ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hT : 1 ≤ T)
    (hfix : exp (n * A * T ^ 2 + m * B * T) ≤ T) : ∀ k, Trec A B n m k ≤ T
  | 0 => by simpa [Trec] using hT
  | k + 1 => by
    have ih := Trec_le A B T n m hA hB hT hfix k
    have h0 := Trec_nonneg A B n m hA hB k
    show (1 + A * Trec A B n m k ^ 2) ^ n * (1 + B * Trec A B n m k) ^ m ≤ T
    generalize Trec A B n m k = x at ih h0
    have e1 : 1 + A * x ^ 2 ≤ exp (A * T ^ 2) := by
      have hx2 : x ^ 2 ≤ T ^ 2 := by nlinarith
      have : A * x ^ 2 ≤ A * T ^ 2 := mul_le_mul_of_nonneg_left hx2 hA
      have := Real.add_one_le_exp (A * T ^ 2); linarith
    have e2 : 1 + B * x ≤ exp (B * T) := by
      have : B * x ≤ B * T := mul_le_mul_of_nonneg_left ih hB
      have := Real.add_one_le_exp (B * T); linarith
    have p1 : 0 ≤ 1 + A * x ^ 2 := by
      have := mul_nonneg hA (sq_nonneg x); linarith
    have p2 : 0 ≤ 1 + B * x := by
      have := mul_nonneg hB h0; linarith
    calc (1 + A * x ^ 2) ^ n * (1 + B * x) ^ m
        ≤ exp (A * T ^ 2) ^ n * exp (B * T) ^ m := by
          apply mul_le_mul (pow_le_pow_left₀ p1 e1 n) (pow_le_pow_left₀ p2 e2 m)
            (pow_nonneg p2 m) (pow_nonneg (exp_pos _).le n)
      _ = exp (n * A * T ^ 2 + m * B * T) := by
          rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add]; ring_nf
      _ ≤ T := hfix

/-- Sum over nonempty subsets. -/
theorem nonempty_subset_sum {ι : Type*} [DecidableEq ι] (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    ∑ Z ∈ s.powerset.erase ∅, ∏ z ∈ Z, f z ≤ exp (∑ z ∈ s, f z) - 1 := by
  have h := subset_sum s f
  rw [← Finset.add_sum_erase _ _ (Finset.empty_mem_powerset s)] at h
  simp only [prod_empty] at h
  have := prod_le_exp s f hf
  linarith

/-- The root list: only two-edge items, at least one; weight ≤ exp(n A T²) − 1. -/
theorem root_bound {ι : Type*} [DecidableEq ι] (s : Finset ι) (n : ℕ) (hs : s.card ≤ n)
    (A T : ℝ) (hA : 0 ≤ A) :
    ∑ Z ∈ s.powerset.erase ∅, ∏ _z ∈ Z, A * T ^ 2 ≤ exp (n * A * T ^ 2) - 1 := by
  have h0 : 0 ≤ A * T ^ 2 := mul_nonneg hA (sq_nonneg T)
  have h := nonempty_subset_sum s (fun _ => A * T ^ 2) (fun _ _ => h0)
  have hsum : ∑ _z ∈ s, A * T ^ 2 ≤ n * A * T ^ 2 := by
    rw [Finset.sum_const, nsmul_eq_mul]
    have : (s.card : ℝ) ≤ n := by exact_mod_cast hs
    nlinarith
  have := Real.exp_le_exp.mpr hsum
  linarith

/-- Condition (★) at `T = e`. -/
theorem star_sufficient (n m : ℕ) (q c δ : ℝ)
    (h1 : (m : ℝ) * q * exp 1 ≤ 1 - δ) (h2 : (n : ℝ) * c * q ^ 2 * exp 1 ^ 2 ≤ δ) :
    exp ((n : ℝ) * (c * q ^ 2) * exp 1 ^ 2 + (m : ℝ) * q * exp 1) ≤ exp 1 := by
  apply Real.exp_le_exp.mpr
  have : (n : ℝ) * (c * q ^ 2) * exp 1 ^ 2 = (n : ℝ) * c * q ^ 2 * exp 1 ^ 2 := by ring
  linarith

/-- Lemma 4′, core: under the sufficient condition all abstract tree weights are ≤ e, with
`A = c q²` (two-edge items: types A and B2) and `B = q` (one-edge items: type B1, `m = 2(D-1)`). -/
theorem lemma4prime_core (n m : ℕ) (q c δ : ℝ) (hq : 0 ≤ q) (hc : 0 ≤ c)
    (h1 : (m : ℝ) * q * exp 1 ≤ 1 - δ) (h2 : (n : ℝ) * c * q ^ 2 * exp 1 ^ 2 ≤ δ) :
    ∀ k, Trec (c * q ^ 2) q n m k ≤ exp 1 := by
  apply Trec_le (c * q ^ 2) q (exp 1) n m (mul_nonneg hc (sq_nonneg q)) hq
  · have := Real.add_one_le_exp (1 : ℝ); linarith
  · have := star_sufficient n m q c δ h1 h2
    have e : (n : ℝ) * (c * q ^ 2) * exp 1 ^ 2 + (m : ℝ) * q * exp 1
        = (n : ℝ) * (c * q ^ 2) * exp 1 ^ 2 + (m : ℝ) * q * exp 1 := rfl
    simpa [e] using this

/-- `exp x - 1 ≤ x exp x` for `x ≥ 0`. -/
theorem exp_sub_one_le (x : ℝ) : exp x - 1 ≤ x * exp x := by
  have h := Real.add_one_le_exp (-x)
  have key : (1 - x) * exp x ≤ 1 := by
    calc (1 - x) * exp x = (-x + 1) * exp x := by ring
      _ ≤ exp (-x) * exp x := mul_le_mul_of_nonneg_right h (exp_pos x).le
      _ = 1 := by rw [← Real.exp_add]; simp
  linarith

/-- Final form: with `q³ n² = a³` (i.e. `q = a n^{-2/3}`),
`N q c² (e^{α T²} − 1) ≤ (c³ T² a³ / 2) · n · e^{α T²}`, `N = n(n−1)/2`, `α = n c q²`. -/
theorem final_bound (n : ℕ) (q c a T : ℝ) (hq : 0 ≤ q) (hc : 0 ≤ c)
    (hqa : q ^ 3 * (n : ℝ) ^ 2 = a ^ 3) :
    ((n : ℝ) * ((n : ℝ) - 1) / 2) * q * c ^ 2 * (exp ((n : ℝ) * c * q ^ 2 * T ^ 2) - 1)
      ≤ (c ^ 3 * T ^ 2 * a ^ 3 / 2) * (n : ℝ) * exp ((n : ℝ) * c * q ^ 2 * T ^ 2) := by
  set x := (n : ℝ) * c * q ^ 2 * T ^ 2 with hx
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have hx0 : 0 ≤ x := by positivity
  have hE : 0 ≤ exp x - 1 := by have := Real.add_one_le_exp x; linarith
  have h1 := exp_sub_one_le x
  have hN : (n : ℝ) * ((n : ℝ) - 1) / 2 * q * c ^ 2 ≤ (n : ℝ) ^ 2 / 2 * q * c ^ 2 := by
    have : (n : ℝ) * ((n : ℝ) - 1) ≤ (n : ℝ) ^ 2 := by nlinarith
    have hqc : 0 ≤ q * c ^ 2 := by positivity
    nlinarith
  have hN0 : 0 ≤ (n : ℝ) ^ 2 / 2 * q * c ^ 2 := by positivity
  calc ((n : ℝ) * ((n : ℝ) - 1) / 2) * q * c ^ 2 * (exp x - 1)
      ≤ (n : ℝ) ^ 2 / 2 * q * c ^ 2 * (exp x - 1) := mul_le_mul_of_nonneg_right hN hE
    _ ≤ (n : ℝ) ^ 2 / 2 * q * c ^ 2 * (x * exp x) := mul_le_mul_of_nonneg_left h1 hN0
    _ = (c ^ 3 * T ^ 2 * (q ^ 3 * (n : ℝ) ^ 2) / 2) * (n : ℝ) * exp x := by rw [hx]; ring
    _ = (c ^ 3 * T ^ 2 * a ^ 3 / 2) * (n : ℝ) * exp x := by rw [hqa]

end Lemma4Prime

#print axioms Lemma4Prime.lemma4prime_core
#print axioms Lemma4Prime.list_weight
#print axioms Lemma4Prime.tree_level
#print axioms Lemma4Prime.root_bound
#print axioms Lemma4Prime.final_bound
