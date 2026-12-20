import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-!
The finite-dimensional layer realization criterion, PC-14213.
A prefix index is arbitrary. All children of a layer are realized at once.
We use a unital multiplicatively and adjoint closed family of protected
operators. Taking their complex linear span gives the same test.
-/

noncomputable section
open Submodule
open scoped InnerProductSpace

namespace LocalRecords
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {I J K : Type*}

abbrev Op (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] :=
  E →L[ℂ] E

/-- Identity, products and adjoints only. Additive closure is unnecessary. -/
structure Protected (A : K → Op E) : Prop where
  unit : ∃ k, A k = 1
  mul : ∀ k l, ∃ m, ∀ x, A m x = A k (A l x)
  adj : ∀ k, ∃ l, ∀ x y, ⟪A k x, y⟫_ℂ = ⟪x, A l y⟫_ℂ

structure Resolution [Fintype I] (P : I → Op E) : Prop where
  total : ∀ x, ∑ i, P i x = x
  herm : ∀ i x y, ⟪P i x, y⟫_ℂ = ⟪x, P i y⟫_ℂ
  orth : ∀ i j, i ≠ j → ∀ x, P i (P j x) = 0
  idem : ∀ i x, P i (P i x) = P i x

def ChildTest (A : K → Op E) (v : I → J → E) : Prop :=
  ∀ i j, i ≠ j → ∀ p q k, ⟪v i p, A k (v j q)⟫_ℂ = 0

def sector (A : K → Op E) (v : I → J → E) (i : I) : Submodule ℂ E :=
  Submodule.span ℂ (Set.range (fun z : K × J => A z.1 (v i z.2)))

variable {A : K → Op E} {v : I → J → E}

lemma sector_mem (a : Protected A) (v : I → J → E) (i : I) (p : J) :
    v i p ∈ sector A v i := by
  obtain ⟨l, hl⟩ := a.unit
  apply Submodule.subset_span
  exact ⟨(l,p), by simp [hl]⟩

lemma invariant_sector (a : Protected A) (v : I → J → E) (i : I)
    (k : K) {x : E} (hx : x ∈ sector A v i) : A k x ∈ sector A v i := by
  unfold sector at hx ⊢
  induction hx using Submodule.span_induction with
  | mem y hy =>
    obtain ⟨⟨l,p⟩, rfl⟩ := hy
    obtain ⟨m, hm⟩ := a.mul k l
    exact Submodule.subset_span ⟨(m,p), hm _⟩
  | zero => simp
  | add x y _ _ ix iy => rw [map_add]; exact Submodule.add_mem _ ix iy
  | smul r x _ ix => rw [map_smul]; exact Submodule.smul_mem _ r ix

lemma sector_orth (a : Protected A) (test : ChildTest A v)
    (i j : I) (h : i ≠ j) {x y : E}
    (hx : x ∈ sector A v i) (hy : y ∈ sector A v j) : ⟪x,y⟫_ℂ = 0 := by
  unfold sector at hx hy
  induction hx using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨⟨k,p⟩,rfl⟩ := hx
    induction hy using Submodule.span_induction with
    | mem y hy =>
      obtain ⟨⟨l,q⟩,rfl⟩ := hy
      obtain ⟨k', ha⟩ := a.adj k
      obtain ⟨m,hm⟩ := a.mul k' l
      change ⟪A k (v i p), A l (v j q)⟫_ℂ = 0
      rw [ha, ← hm]
      exact test i j h p q m
    | zero => simp
    | add x y _ _ ix iy => rw [inner_add_right,ix,iy,add_zero]
    | smul r x _ ix => rw [inner_smul_right,ix,mul_zero]
  | zero => simp
  | add x y _ _ ix iy => rw [inner_add_left,ix,iy,add_zero]
  | smul r x _ ix => rw [inner_smul_left,ix,mul_zero]

variable [FiniteDimensional ℂ E]

lemma sector_commutes (a : Protected A) (v : I → J → E) (i : I)
    (k : K) (x : E) :
    (sector A v i).starProjection (A k x) =
    A k ((sector A v i).starProjection x) := by
  apply Submodule.eq_starProjection_of_mem_of_inner_eq_zero
  · exact invariant_sector a v i k (Submodule.starProjection_apply_mem _ _)
  · intro w hw
    obtain ⟨l, hl⟩ := a.adj k
    rw [← map_sub,hl]
    exact Submodule.starProjection_inner_eq_zero _ _ (invariant_sector a v i l hw)

lemma sector_kills (a : Protected A) (test : ChildTest A v) (i j : I)
    (h : i ≠ j) {x : E} (hx : x ∈ sector A v j) :
    (sector A v i).starProjection x = 0 := by
  apply Submodule.eq_starProjection_of_mem_of_inner_eq_zero (Submodule.zero_mem _)
  intro w hw
  rw [sub_zero]
  exact sector_orth a test j i (Ne.symm h) hx hw


variable [Fintype I] [Nonempty I]

/-- All columns, including different protected-index coefficients,
    are split by one PVM. The converse gives every linear test. -/
theorem simultaneous_realization (a : Protected A) (v : I → J → E) :
    ChildTest A v ↔ ∃ P : I → Op E, Resolution P ∧
    (∀ i k x, P i (A k x) = A k (P i x)) ∧
    (∀ i p, P i (∑ j, v j p) = v i p) := by
  classical
  constructor
  · intro test
    let Q := fun i => (sector A v i).starProjection
    let R : Op E := 1 - ∑ i, Q i
    obtain ⟨o⟩ := ‹Nonempty I›
    let P := fun i => Q i + if i = o then R else 0
    have rn (x : E) : R x = x - ∑ i, Q i x := by
      simp [R]
    have pn (i : I) (x : E) : P i x = Q i x + if i = o then R x else 0 := by
      by_cases h : i = o <;> simp [P,h]
    have hq (i j : I) (h : i ≠ j) (x : E) : Q i (Q j x) = 0 :=
      sector_kills a test i j h (Submodule.starProjection_apply_mem _ _)
    have idq (i : I) (x : E) : Q i (Q i x) = Q i x :=
      Submodule.starProjection_eq_self_iff.mpr (Submodule.starProjection_apply_mem _ _)
    have qr (i : I) (x : E) : Q i (R x) = 0 := by
      rw [rn,map_sub,map_sum,Finset.sum_eq_single i]
      · rw [idq,sub_self]
      · exact fun j _ hj => hq i j (Ne.symm hj) x
      · simp
    have rq (i : I) (x : E) : R (Q i x) = 0 := by
      rw [rn,Finset.sum_eq_single i]
      · rw [idq,sub_self]
      · exact fun j _ hj => hq j i hj x
      · simp
    have symq (i : I) (x y : E) : ⟪Q i x,y⟫_ℂ = ⟪x,Q i y⟫_ℂ :=
      Submodule.inner_starProjection_left_eq_right _ _ _
    have symr (x y : E) : ⟪R x,y⟫_ℂ = ⟪x,R y⟫_ℂ := by
      simp only [rn,inner_sub_left,inner_sub_right,sum_inner,inner_sum,symq]
    have tot (x : E) : ∑ i, P i x = x := by
      simp only [pn,Finset.sum_add_distrib]
      simp [rn]
    have ort (i j : I) (h : i ≠ j) (x : E) : P i (P j x) = 0 := by
      by_cases hi : i = o
      · have hj : j ≠ o := by rintro rfl; exact h hi
        simp only [pn,ite_eq_left hi,ite_eq_right hj,add_zero,hq _ _ h,rq]
      · by_cases hj : j = o
        · simp only [pn,ite_eq_right hi,ite_eq_left hj,add_zero,map_add,hq _ _ h,qr]
        · simp [pn,hi,hj,hq _ _ h]
    have com (i : I) (k : K) (x : E) : Q i (A k x) = A k (Q i x) :=
      sector_commutes a v i k x
    have cr (k : K) (x : E) : R (A k x) = A k (R x) := by
      simp only [rn,map_sub,map_sum,com]
    have splitq (i : I) (p : J) : Q i (∑ j, v j p) = v i p := by
      rw [map_sum,Finset.sum_eq_single i]
      · exact Submodule.starProjection_eq_self_iff.mpr (sector_mem a v i p)
      · exact fun j _ hj => sector_kills a test i j (Ne.symm hj) (sector_mem a v j p)
      · simp
    refine ⟨P, ⟨tot, ?_, ort, ?_⟩, ?_, ?_⟩
    · intro i x y
      by_cases h : i = o <;>
        simp [pn,h,inner_add_left,inner_add_right,symq,symr]
    · intro i x
      have h := tot (P i x)
      rw [Finset.sum_eq_single i] at h
      · exact h
      · exact fun j _ hj => ort j i hj x
      · simp
    · intro i k x
      by_cases h : i = o <;> simp [pn,h,com,cr]
    · intro i p
      have r : R (∑ j, v j p) = 0 := by simp only [rn,splitq,sub_self]
      simp [pn,splitq,r]
  · rintro ⟨P,res,comm,split⟩ i j hij p q k
    rw [← split i p, ← split j q, res.herm, comm, res.orth i j hij,
        map_zero, inner_zero_right]

end LocalRecords

#print axioms LocalRecords.simultaneous_realization

