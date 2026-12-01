/-
Hub bound for the transitive-edge ERGM (memo 3, Proposition 1).

Graphs on a finite vertex type V are finite sets S of non-diagonal unordered pairs
(the edge set). `te S` counts edges whose two endpoints have a common neighbour in S.
The partition function is
  Z = Σ_{S ⊆ U} p^|S| (1-p)^(|U|-|S|) w^(te S),   U = all non-diagonal pairs.
We prove
  (lower) Z ≥ p^|star h| (1 - p + p w)^|U \ star h|   for any vertex h, if 0 ≤ p ≤ 1 ≤ w,
  (upper) Z ≤ (1 - p + p w)^|U|                         if 0 ≤ p ≤ 1 ≤ w,
where star h = pairs containing h. With |V| = n, |star h| = n-1 and |U \ star h| = C(n-1,2).
-/
import Mathlib

open Finset

namespace HubBound

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- All non-diagonal unordered pairs: the edges of the complete graph. -/
def U (V : Type*) [Fintype V] [DecidableEq V] : Finset (Sym2 V) :=
  (univ : Finset (Sym2 V)).filter (fun e => ¬ e.IsDiag)

/-- Pairs containing `h`. -/
def star (h : V) : Finset (Sym2 V) := (U V).filter (fun e => h ∈ e)

open Classical in
/-- Number of edges of `S` whose endpoints have a common neighbour in `S`. -/
noncomputable def te (S : Finset (Sym2 V)) : ℕ :=
  (S.filter (fun e => ∃ w : V, ∀ x ∈ e, s(x, w) ∈ S)).card

lemma te_le_card (S : Finset (Sym2 V)) : te S ≤ S.card := by
  classical
  unfold te
  exact card_filter_le _ _

lemma star_subset_U (h : V) : star h ⊆ U V := filter_subset _ _

/-- Combinatorial core: if `S` contains every pair at `h`, every edge of `S` not at `h`
has `h` as a common neighbour, so `|S| ≤ te S + |star h|`. -/
lemma card_le_te_add (h : V) (S : Finset (Sym2 V)) (hS : S ⊆ U V) (hst : star h ⊆ S) :
    S.card ≤ te S + (star h).card := by
  classical
  have hsub : S ⊆ S.filter (fun e => ∃ w : V, ∀ x ∈ e, s(x, w) ∈ S) ∪ star h := by
    intro e he
    by_cases hh : h ∈ e
    · exact mem_union_right _ (mem_filter.2 ⟨hS he, hh⟩)
    · refine mem_union_left _ (mem_filter.2 ⟨he, h, ?_⟩)
      intro x hx
      apply hst
      refine mem_filter.2 ⟨?_, Sym2.mem_mk_right x h⟩
      refine mem_filter.2 ⟨mem_univ _, ?_⟩
      rw [Sym2.mk_isDiag_iff]
      rintro rfl
      exact hh hx
  calc S.card ≤ (S.filter (fun e => ∃ w : V, ∀ x ∈ e, s(x, w) ∈ S) ∪ star h).card :=
        card_le_card hsub
    _ ≤ _ := card_union_le _ _
    _ = te S + (star h).card := by unfold te; congr 2

/-- The partition function of the transitive-edge model on edge sets of `K_V`. -/
noncomputable def Z (V : Type*) [Fintype V] [DecidableEq V] (p w : ℝ) : ℝ :=
  ∑ S ∈ (U V).powerset, p ^ S.card * (1 - p) ^ ((U V).card - S.card) * w ^ te S

theorem Z_upper (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 1 ≤ w) :
    Z V p w ≤ (p * w + (1 - p)) ^ (U V).card := by
  rw [← sum_pow_mul_eq_add_pow]
  unfold Z
  apply sum_le_sum
  intro S _
  have h1 : 0 ≤ p ^ S.card * (1 - p) ^ ((U V).card - S.card) :=
    mul_nonneg (pow_nonneg hp0 _) (pow_nonneg (by linarith) _)
  calc _ ≤ p ^ S.card * (1 - p) ^ ((U V).card - S.card) * w ^ S.card :=
        mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hw (te_le_card S)) h1
    _ = _ := by ring

theorem Z_lower (h : V) (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 1 ≤ w) :
    p ^ (star h).card * (p * w + (1 - p)) ^ ((U V) \ star h).card ≤ Z V p w := by
  set R := (U V) \ star h with hR
  have hdisj : ∀ T ∈ R.powerset, Disjoint (star h) T := by
    intro T hT
    exact disjoint_of_subset_right (mem_powerset.1 hT) disjoint_sdiff
  have hcardR : R.card = (U V).card - (star h).card := card_sdiff_of_subset (star_subset_U h)
  -- each term on the right is bounded by the term of Z at S = star h ∪ T
  have key : ∀ T ∈ R.powerset,
      p ^ (star h).card * ((p * w) ^ T.card * (1 - p) ^ (R.card - T.card)) ≤
      p ^ (star h ∪ T).card * (1 - p) ^ ((U V).card - (star h ∪ T).card) * w ^ te (star h ∪ T) := by
    intro T hT
    have hc : (star h ∪ T).card = (star h).card + T.card := card_union_of_disjoint (hdisj T hT)
    have hTR : T ⊆ R := mem_powerset.1 hT
    have hSU : star h ∪ T ⊆ U V :=
      union_subset (star_subset_U h) (hTR.trans sdiff_subset)
    have hte : T.card ≤ te (star h ∪ T) := by
      have := card_le_te_add h (star h ∪ T) hSU subset_union_left
      omega
    rw [hc, hcardR, Nat.sub_sub, mul_pow, pow_add]
    have hw' : w ^ T.card ≤ w ^ te (star h ∪ T) := pow_le_pow_right₀ hw hte
    have hnn : 0 ≤ p ^ (star h).card * p ^ T.card * (1 - p) ^ ((U V).card - ((star h).card + T.card)) :=
      mul_nonneg (mul_nonneg (pow_nonneg hp0 _) (pow_nonneg hp0 _)) (pow_nonneg (by linarith) _)
    calc p ^ (star h).card * (p ^ T.card * w ^ T.card * (1 - p) ^ ((U V).card - ((star h).card + T.card)))
        = p ^ (star h).card * p ^ T.card * (1 - p) ^ ((U V).card - ((star h).card + T.card)) * w ^ T.card := by
          ring
      _ ≤ p ^ (star h).card * p ^ T.card * (1 - p) ^ ((U V).card - ((star h).card + T.card)) *
            w ^ te (star h ∪ T) := mul_le_mul_of_nonneg_left hw' hnn
  -- the map T ↦ star h ∪ T is injective on R.powerset and lands in (U V).powerset
  have hinj : Set.InjOn (fun T => star h ∪ T) (R.powerset : Set (Finset (Sym2 V))) := by
    intro A hA B hB hAB
    have hA' := hdisj A hA; have hB' := hdisj B hB
    simp only at hAB
    calc A = (star h ∪ A) \ star h := (union_sdiff_cancel_left hA').symm
      _ = (star h ∪ B) \ star h := by rw [hAB]
      _ = B := union_sdiff_cancel_left hB'
  have himg : R.powerset.image (fun T => star h ∪ T) ⊆ (U V).powerset := by
    intro S hS
    obtain ⟨T, hT, rfl⟩ := mem_image.1 hS
    exact mem_powerset.2 (union_subset (star_subset_U h) ((mem_powerset.1 hT).trans sdiff_subset))
  calc p ^ (star h).card * (p * w + (1 - p)) ^ R.card
      = ∑ T ∈ R.powerset, p ^ (star h).card * ((p * w) ^ T.card * (1 - p) ^ (R.card - T.card)) := by
        rw [← mul_sum, sum_pow_mul_eq_add_pow]
    _ ≤ ∑ T ∈ R.powerset, p ^ (star h ∪ T).card * (1 - p) ^ ((U V).card - (star h ∪ T).card) *
          w ^ te (star h ∪ T) := sum_le_sum key
    _ = ∑ S ∈ R.powerset.image (fun T => star h ∪ T),
          p ^ S.card * (1 - p) ^ ((U V).card - S.card) * w ^ te S :=
        (sum_image (f := fun S => p ^ S.card * (1 - p) ^ ((U V).card - S.card) * w ^ te S) hinj).symm
    _ ≤ Z V p w := by
        unfold Z
        apply sum_le_sum_of_subset_of_nonneg himg
        intro S _ _
        exact mul_nonneg (mul_nonneg (pow_nonneg hp0 _) (pow_nonneg (by linarith) _))
          (pow_nonneg (by linarith) _)

/-- `|U| = C(n, 2)`. -/
lemma card_U : (U V).card = (Fintype.card V).choose 2 := by
  rw [U, ← Fintype.card_subtype]
  exact Sym2.card_subtype_not_diag

/-- `|star h| = n - 1`. -/
lemma card_star (h : V) : (star h).card = Fintype.card V - 1 := by
  have : star h = (univ.erase h).image (fun x => s(h, x)) := by
    ext e
    induction e using Sym2.ind with
    | _ a b =>
      simp only [star, U, mem_filter, mem_univ, true_and, Sym2.mk_isDiag_iff, mem_image,
        mem_erase, ne_eq, Sym2.mem_iff]
      aesop
  rw [this, card_image_of_injective _ (fun x y hxy => Sym2.congr_right.1 hxy), card_erase_of_mem
    (mem_univ h), card_univ]

/-- Lower bound with the counts made explicit:
`Z ≥ p^(n-1) (1 - p + p w)^(C(n,2) - (n-1))`, and `C(n,2) - (n-1) = C(n-1,2)`. -/
theorem Z_lower' [Nonempty V] (h : V) (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 1 ≤ w) :
    p ^ (Fintype.card V - 1) * (p * w + (1 - p)) ^ ((Fintype.card V - 1).choose 2) ≤ Z V p w := by
  have h1 := Z_lower h p w hp0 hp1 hw
  rw [card_sdiff_of_subset (star_subset_U h), card_star, card_U] at h1
  have hn : 1 ≤ Fintype.card V := Fintype.card_pos
  have hc : (Fintype.card V).choose 2 - (Fintype.card V - 1) = (Fintype.card V - 1).choose 2 := by
    obtain ⟨m, hm⟩ : ∃ m, Fintype.card V = m + 1 := ⟨Fintype.card V - 1, by omega⟩
    rw [hm, Nat.choose_succ_succ', Nat.choose_one_right]
    simp
  rwa [hc] at h1

end HubBound

#print axioms HubBound.Z_lower'
#print axioms HubBound.Z_upper
