/-
Polymer domination for the transitive-edge ERGM (memo 4, Lemma 1), and the tilting
inequality used for the lower bound on transitive edges (memo 4, Lemma 5).

Graphs on a finite vertex type V are finite sets S of non-diagonal unordered pairs.
`tri S` is the set of edges of S that lie in a triangle of S, and `te S = |tri S|`.

Lemma 1 (`domination`). Let 𝒞 be any family of graphs closed under taking subgraphs
(for example: all graphs with maximum degree ≤ D). If 0 ≤ p ≤ 1 and 0 ≤ w, then
  Σ_{G ∈ 𝒞} p^|G| (1-p)^(|U|-|G|) w^(te G)
    ≤ Σ_{H ∈ 𝒞, te H = |H|} (p w)^|H| · Σ_{G₀ ⊆ U \ H, H ∪ G₀ ∈ 𝒞} p^|G₀| (1-p)^(|U \ H| - |G₀|).
The inner sum is at most 1 (`domination'`). H ranges over triangle-covered graphs:
every edge of H lies in a triangle of H (`te_tri`).

Lemma 5 (`tilt`). For nonnegative weights f, any statistic t, k, θ and r ≥ 0,
  Σ_{i : t i ≤ k} f i · exp(θ t i) ≤ exp(r k) · Σ_i f i · exp((θ - r) t i).
-/
import Mathlib

open Finset

namespace CapBound

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- All non-diagonal unordered pairs: the edges of the complete graph. -/
def U (V : Type*) [Fintype V] [DecidableEq V] : Finset (Sym2 V) :=
  (univ : Finset (Sym2 V)).filter (fun e => ¬ e.IsDiag)

open Classical in
/-- Edges of `S` whose endpoints have a common neighbour in `S`. -/
noncomputable def tri (S : Finset (Sym2 V)) : Finset (Sym2 V) :=
  S.filter (fun e => ∃ w : V, ∀ x ∈ e, s(x, w) ∈ S)

/-- Number of transitive edges. -/
noncomputable def te (S : Finset (Sym2 V)) : ℕ := (tri S).card

lemma tri_subset (S : Finset (Sym2 V)) : tri S ⊆ S := by
  unfold tri; exact filter_subset _ _

lemma mem_tri {S : Finset (Sym2 V)} {e : Sym2 V} :
    e ∈ tri S ↔ e ∈ S ∧ ∃ w : V, ∀ x ∈ e, s(x, w) ∈ S := by
  unfold tri; exact mem_filter

/-- If `ab` lies in the triangle `abw` of `S`, then so do `aw` and `bw`;
hence `tri S` is triangle-covered: `tri (tri S) = tri S`. -/
lemma tri_tri (S : Finset (Sym2 V)) : tri (tri S) = tri S := by
  apply Subset.antisymm (tri_subset _)
  intro e he
  have he' := he
  rw [mem_tri] at he
  obtain ⟨heS, w, hw⟩ := he
  rw [mem_tri]
  refine ⟨he', w, ?_⟩
  induction e using Sym2.ind with
  | _ a b =>
    have ha : s(a, w) ∈ S := hw a (Sym2.mem_mk_left a b)
    have hb : s(b, w) ∈ S := hw b (Sym2.mem_mk_right a b)
    intro x hx
    rcases Sym2.mem_iff.1 hx with hxa | hxb
    · subst hxa
      rw [mem_tri]
      refine ⟨ha, b, ?_⟩
      intro y hy
      rcases Sym2.mem_iff.1 hy with hy1 | hy2
      · subst hy1; exact heS
      · subst hy2; rw [Sym2.eq_swap]; exact hb
    · subst hxb
      rw [mem_tri]
      refine ⟨hb, a, ?_⟩
      intro y hy
      rcases Sym2.mem_iff.1 hy with hy1 | hy2
      · subst hy1; rw [Sym2.eq_swap]; exact heS
      · subst hy2; rw [Sym2.eq_swap]; exact ha

lemma te_tri (S : Finset (Sym2 V)) : te (tri S) = (tri S).card := by
  unfold te; rw [tri_tri]

/-- Lemma 1: domination of a subgraph-closed TE model by a sum over triangle-covered
subgraphs `H`, each weighted by `(p w)^|H|` times the base probability of the rest. -/
theorem domination (𝒞 : Finset (Finset (Sym2 V))) (hC : ∀ G ∈ 𝒞, G ⊆ U V)
    (hdown : ∀ G ∈ 𝒞, ∀ H ⊆ G, H ∈ 𝒞) (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 0 ≤ w) :
    ∑ G ∈ 𝒞, p ^ G.card * (1 - p) ^ ((U V).card - G.card) * w ^ te G ≤
    ∑ H ∈ 𝒞.filter (fun H => te H = H.card),
      (p * w) ^ H.card * ∑ G₀ ∈ ((U V) \ H).powerset.filter (fun G₀ => H ∪ G₀ ∈ 𝒞),
        p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) := by
  classical
  -- group the graphs G by H = tri G
  have hmaps : ∀ G ∈ 𝒞, tri G ∈ 𝒞.filter (fun H => te H = H.card) := by
    intro G hG
    exact mem_filter.2 ⟨hdown G hG (tri G) (tri_subset G), te_tri G⟩
  rw [← sum_fiberwise_of_maps_to hmaps]
  apply sum_le_sum
  intro H _
  set F := 𝒞.filter (fun G => tri G = H) with hF
  have hnn : ∀ G₀ : Finset (Sym2 V), 0 ≤ p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) :=
    fun G₀ => mul_nonneg (pow_nonneg hp0 _) (pow_nonneg (by linarith) _)
  -- each term factors as (p w)^|H| times the base weight of G \ H
  have key : ∀ G ∈ F, p ^ G.card * (1 - p) ^ ((U V).card - G.card) * w ^ te G =
      (p * w) ^ H.card * (p ^ (G \ H).card * (1 - p) ^ (((U V) \ H).card - (G \ H).card)) := by
    intro G hGF
    obtain ⟨hG, hGH⟩ := mem_filter.1 hGF
    have hHG : H ⊆ G := hGH ▸ tri_subset G
    have hHU : H ⊆ U V := hHG.trans (hC G hG)
    have hcard : (G \ H).card + H.card = G.card := card_sdiff_add_card_eq_card hHG
    have hte : te G = H.card := by unfold te; rw [hGH]
    have hexp : (U V).card - G.card = ((U V) \ H).card - (G \ H).card := by
      rw [card_sdiff_of_subset hHU]
      have : G.card ≤ (U V).card := card_le_card (hC G hG)
      omega
    rw [hte, hexp, ← hcard, pow_add, mul_pow]
    ring
  rw [sum_congr rfl key, ← mul_sum]
  apply mul_le_mul_of_nonneg_left _ (pow_nonneg (mul_nonneg hp0 hw) _)
  -- G ↦ G \ H is injective on the fibre and lands in the admissible G₀
  have hinj : Set.InjOn (fun G => G \ H) (F : Set (Finset (Sym2 V))) := by
    intro G₁ h₁ G₂ h₂ h12
    have s₁ : H ⊆ G₁ := (mem_filter.1 h₁).2 ▸ tri_subset G₁
    have s₂ : H ⊆ G₂ := (mem_filter.1 h₂).2 ▸ tri_subset G₂
    simp only at h12
    calc G₁ = G₁ \ H ∪ H := (sdiff_union_of_subset s₁).symm
      _ = G₂ \ H ∪ H := by rw [h12]
      _ = G₂ := sdiff_union_of_subset s₂
  have himg : F.image (fun G => G \ H) ⊆
      ((U V) \ H).powerset.filter (fun G₀ => H ∪ G₀ ∈ 𝒞) := by
    intro G₀ hG₀
    obtain ⟨G, hGF, rfl⟩ := mem_image.1 hG₀
    obtain ⟨hG, hGH⟩ := mem_filter.1 hGF
    have hHG : H ⊆ G := hGH ▸ tri_subset G
    refine mem_filter.2 ⟨mem_powerset.2 (sdiff_subset_sdiff (hC G hG) le_rfl), ?_⟩
    rw [union_sdiff_of_subset hHG]; exact hG
  calc ∑ G ∈ F, p ^ (G \ H).card * (1 - p) ^ (((U V) \ H).card - (G \ H).card)
      = ∑ G₀ ∈ F.image (fun G => G \ H),
          p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) :=
        (sum_image (f := fun G₀ => p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card))
          hinj).symm
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg himg (fun G₀ _ _ => hnn G₀)

/-- Lemma 1, crude form: the inner base probability is at most 1. -/
theorem domination' (𝒞 : Finset (Finset (Sym2 V))) (hC : ∀ G ∈ 𝒞, G ⊆ U V)
    (hdown : ∀ G ∈ 𝒞, ∀ H ⊆ G, H ∈ 𝒞) (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 0 ≤ w) :
    ∑ G ∈ 𝒞, p ^ G.card * (1 - p) ^ ((U V).card - G.card) * w ^ te G ≤
    ∑ H ∈ 𝒞.filter (fun H => te H = H.card), (p * w) ^ H.card := by
  classical
  refine (domination 𝒞 hC hdown p w hp0 hp1 hw).trans (sum_le_sum ?_)
  intro H _
  have hnn : ∀ G₀ : Finset (Sym2 V), 0 ≤ p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) :=
    fun G₀ => mul_nonneg (pow_nonneg hp0 _) (pow_nonneg (by linarith) _)
  have hle : ∑ G₀ ∈ ((U V) \ H).powerset.filter (fun G₀ => H ∪ G₀ ∈ 𝒞),
      p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) ≤ 1 := by
    calc _ ≤ ∑ G₀ ∈ ((U V) \ H).powerset,
          p ^ G₀.card * (1 - p) ^ (((U V) \ H).card - G₀.card) :=
          sum_le_sum_of_subset_of_nonneg (filter_subset _ _) (fun G₀ _ _ => hnn G₀)
      _ = (p + (1 - p)) ^ ((U V) \ H).card := sum_pow_mul_eq_add_pow p (1 - p) _
      _ = 1 := by ring
  calc (p * w) ^ H.card * _ ≤ (p * w) ^ H.card * 1 :=
        mul_le_mul_of_nonneg_left hle (pow_nonneg (mul_nonneg hp0 hw) _)
    _ = (p * w) ^ H.card := mul_one _

/-- The degree-capped family: graphs with every vertex in at most `D` edges. -/
def capped (D : ℕ) : Finset (Finset (Sym2 V)) :=
  (U V).powerset.filter (fun G => ∀ v : V, (G.filter (fun e => v ∈ e)).card ≤ D)

lemma capped_sub (D : ℕ) : ∀ G ∈ (capped D : Finset (Finset (Sym2 V))), G ⊆ U V :=
  fun _ hG => mem_powerset.1 (mem_filter.1 hG).1

lemma capped_down (D : ℕ) :
    ∀ G ∈ (capped D : Finset (Finset (Sym2 V))), ∀ H ⊆ G, H ∈ capped D := by
  intro G hG H hHG
  obtain ⟨hGU, hdeg⟩ := mem_filter.1 hG
  refine mem_filter.2 ⟨mem_powerset.2 (hHG.trans (mem_powerset.1 hGU)), fun v => ?_⟩
  exact (card_le_card (filter_subset_filter _ hHG)).trans (hdeg v)

/-- Lemma 1 for the degree-capped TE model. -/
theorem domination_capped (D : ℕ) (p w : ℝ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hw : 0 ≤ w) :
    ∑ G ∈ (capped D : Finset (Finset (Sym2 V))),
        p ^ G.card * (1 - p) ^ ((U V).card - G.card) * w ^ te G ≤
    ∑ H ∈ (capped D : Finset (Finset (Sym2 V))).filter (fun H => te H = H.card),
        (p * w) ^ H.card :=
  domination' _ (capped_sub D) (capped_down D) p w hp0 hp1 hw

/-- Lemma 5 (tilting): on `{t ≤ k}`, `exp(θ t) ≤ exp(r k) exp((θ - r) t)` for `r ≥ 0`. -/
theorem tilt {ι : Type*} (s : Finset ι) (f : ι → ℝ) (t : ι → ℕ) (hf : ∀ i ∈ s, 0 ≤ f i)
    (k : ℕ) (θ r : ℝ) (hr : 0 ≤ r) :
    ∑ i ∈ s.filter (fun i => t i ≤ k), f i * Real.exp (θ * t i) ≤
      Real.exp (r * k) * ∑ i ∈ s, f i * Real.exp ((θ - r) * t i) := by
  rw [mul_sum]
  calc ∑ i ∈ s.filter (fun i => t i ≤ k), f i * Real.exp (θ * t i)
      ≤ ∑ i ∈ s.filter (fun i => t i ≤ k), Real.exp (r * k) * (f i * Real.exp ((θ - r) * t i)) := by
        apply sum_le_sum
        intro i hi
        obtain ⟨his, hik⟩ := mem_filter.1 hi
        have hk : (t i : ℝ) ≤ k := by exact_mod_cast hik
        have e1 : Real.exp (θ * t i) = Real.exp ((θ - r) * t i) * Real.exp (r * t i) := by
          rw [← Real.exp_add]; ring_nf
        have e2 : Real.exp (r * t i) ≤ Real.exp (r * k) :=
          Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left hk hr)
        rw [e1]
        have h0 : 0 ≤ f i * Real.exp ((θ - r) * t i) := mul_nonneg (hf i his) (Real.exp_pos _).le
        nlinarith [h0, e2]
    _ ≤ ∑ i ∈ s, Real.exp (r * k) * (f i * Real.exp ((θ - r) * t i)) :=
        sum_le_sum_of_subset_of_nonneg (filter_subset _ _)
          (fun i hi _ => mul_nonneg (Real.exp_pos _).le (mul_nonneg (hf i hi) (Real.exp_pos _).le))

end CapBound

#print axioms CapBound.domination_capped
#print axioms CapBound.tilt
