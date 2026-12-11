import FilterState

/-! Compact trapping set in the coordinates (S,Y,Z), with S proportional
to f - 1. Intersecting the image with x ≥ 0 retains boundary points. -/
namespace ReducedModel.Recip
open Real Set

private lemma unpack_sum {v : Triple} (b γ : ℝ) (hv : v ∈ Equal.domain) :
    Equal.S b γ (Equal.unpack b γ v) = v.1 := by
  have hy : Equal.y γ (Equal.unpack b γ v) = v.2.1 ^ γ⁻¹ := by
    dsimp only [Equal.y, Equal.unpack]
    rw [one_div, div_rpow hv.1.le hv.2.le, mul_comm,
      div_mul_cancel₀ _ (rpow_pos_of_pos hv.2 _).ne']
  unfold Equal.S
  rw [hy]
  dsimp only [Equal.unpack]
  ring

private lemma filter_interval {a b γ m : ℝ} (ha : 1 < a) (hb : 0 < b) (v : Triple) :
    Equal.S b γ v ∈ Icc ((a-1)*(b/a)*(m-1)) (a-1) ↔
      m ≤ filt a b γ v ∧ (b/a)*(filt a b γ v - 1) ≤ 1 := by
  have ha' := one_pos.trans ha
  have ha₁ := sub_pos.mpr ha
  have h := mul_pos ha₁ (div_pos hb ha')
  have he : (b/a)*(filt a b γ v - 1) = Equal.S b γ v/(a-1) := by
    unfold filt
    field_simp
    ring
  rw [he, div_le_one ha₁, mem_Icc]
  refine and_congr_left' ?_
  unfold filt
  rw [mul_comm _ (m-1), ← le_div_iff₀ h]
  constructor <;> intro hi <;> linarith only [hi]

lemma trap {a b γ L U m : ℝ} (ha : 1 < a) (hb : 0 < b) (hγ : 0 < γ)
    (hl : 0 < L) (hm : 0 < m) :
    ∃ K : Set Triple, IsCompact K ∧ K ⊆ region a b γ ∧
      ∀ v ∈ region a b γ, L ≤ Equal.y γ v → Equal.y γ v ≤ U →
        L ≤ Equal.Z γ v → Equal.Z γ v ≤ U → m ≤ filt a b γ v → v ∈ K := by
  let T : Set Triple := Icc ((a-1)*(b/a)*(m-1)) (a-1) ×ˢ Icc (L^γ) (U^γ) ×ˢ Icc L U
  have hT : IsCompact T := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have hin : T ⊆ Equal.domain := by
    intro q hq
    exact ⟨(rpow_pos_of_pos hl γ).trans_le hq.2.1.1, hl.trans_le hq.2.2.1⟩
  have hi := hT.image_of_continuousOn ((Equal.unpack_cont b γ).mono hin)
  have hc : IsClosed {v : Triple | 0 ≤ v.1} := isClosed_le continuous_const continuous_fst
  refine ⟨(Equal.unpack b γ '' T) ∩ {v | 0 ≤ v.1}, hi.inter_right hc, ?_, ?_⟩
  · rintro _ ⟨⟨q,hq,rfl⟩, hx⟩
    have hd := hin hq
    have hs : Equal.S b γ (Equal.unpack b γ q) ∈ Icc ((a-1)*(b/a)*(m-1)) (a-1) := by
      rw [unpack_sum b γ hd]
      exact hq.1
    obtain ⟨hf,hu⟩ := (filter_interval ha hb _).mp hs
    exact ⟨hx, ⟨div_pos hd.1 hd.2, rpow_pos_of_pos hd.2 _⟩, hm.trans_le hf, hu⟩
  · intro v hv hy₀ hy₁ hz₀ hz₁ hf
    have hy := Equal.y_pos γ hv.2.1
    refine ⟨⟨(Equal.S b γ v, Equal.Y γ v, Equal.Z γ v), ?_,
      Equal.unpack_state b hγ hv.2.1⟩, hv.1⟩
    exact ⟨(filter_interval ha hb _).mpr ⟨hf,hv.2.2.2⟩,
      ⟨rpow_le_rpow hl.le hy₀ hγ.le, rpow_le_rpow hy.le hy₁ hγ.le⟩, hz₀, hz₁⟩

#print axioms trap
end ReducedModel.Recip
