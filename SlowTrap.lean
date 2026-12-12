import SlowDefs

/- A uniform bound for the sum and a compact box in (S,Y,Z). -/
namespace ReducedModel.Slower
open Real Recip Set

lemma Hyp.rate_pos {a b β γ p m h : ℝ} (hw : Hyp a b β γ p m h) : 0 < a := by
  have hm := hw.hg.trans_le hw.hgm
  have h := (mul_pos hw.hh (sub_pos.mpr hw.ha)).trans_le hw.budget
  have hs := pos_of_mul_pos_right h (show 0 ≤ 2*m by positivity)
  linarith only [hs]

lemma keep_sum {a b N : ℝ} {x y P : ℝ → ℝ} (o : Rates a b x y P)
    (ha : a < 1) (hb : 0 < b) (hn : a+b ≤ a*N) (hi : x 0+b*y 0 < N) :
    ∀ t ≥ 0, x t+b*y t < N := by
  have H := keep_pos (g := fun t => N-(x t+b*y t))
    (d := fun t => -(a+b-a*x t-b*y t)) a (continuousOn_const.sub o.sum_cont)
    (fun t ht => (o.sum_deriv t ht).const_sub N)
    (fun t ht => by
      linarith only [hn,mul_nonneg (sub_nonneg.mpr ha.le) (mul_pos hb (o.py t ht.le)).le])
    le_rfl (sub_pos.mpr hi)
  exact fun t ht => sub_pos.mp (H t ht)

lemma trap {b γ L U N : ℝ} (hb : 0 < b) (hg : 0 < γ) (hl : 0 < L) :
    ∃ K : Set Triple, IsCompact K ∧ K ⊆ region ∧
      ∀ v ∈ region, v.1+b*Equal.y γ v < N → L ≤ Equal.Y γ v → Equal.Y γ v ≤ U →
        L ≤ Equal.Z γ v → Equal.Z γ v ≤ U → v ∈ K := by
  let T : Set Triple := Icc (-(1+b)) N ×ˢ Icc L U ×ˢ Icc L U
  have hT : IsCompact T := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have hin : T ⊆ Equal.domain := by
    intro q hq
    exact ⟨hl.trans_le hq.2.1.1, hl.trans_le hq.2.2.1⟩
  have hi := hT.image_of_continuousOn ((Equal.unpack_cont b γ).mono hin)
  have hc : IsClosed {v : Triple | 0 ≤ v.1} := isClosed_le continuous_const continuous_fst
  refine ⟨(Equal.unpack b γ '' T) ∩ {v | 0 ≤ v.1}, hi.inter_right hc, ?_, ?_⟩
  · rintro _ ⟨⟨q,hq,rfl⟩, hx⟩
    have hd := hin hq
    exact ⟨hx,div_pos hd.1 hd.2,rpow_pos_of_pos hd.2 _⟩
  · intro v hv hn hy₀ hy₁ hz₀ hz₁
    refine ⟨⟨(Equal.S b γ v, Equal.Y γ v, Equal.Z γ v), ?_,
      Equal.unpack_state b hg hv.2⟩, hv.1⟩
    refine ⟨?_,⟨hy₀,hy₁⟩,hz₀,hz₁⟩
    rw [mem_Icc]
    unfold Equal.S
    constructor <;> linarith only [hv.1,mul_pos hb (Equal.y_pos γ hv.2),hn,hb]

#print axioms keep_sum
#print axioms trap
end ReducedModel.Slower
