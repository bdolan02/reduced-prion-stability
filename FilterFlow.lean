import FilterOrbit
import FilterEntry

/- Entrance and compact bounds for the normalized state. -/
namespace ReducedModel.Recip
open Real Set Filter Topology
noncomputable section

variable {a b β γ p : ℝ} {q : ℝ → Triple}

def inner (a b γ : ℝ) : Set Triple :=
  {v | v ∈ orthant ∧ Inside a b v.1 (Equal.y γ v)}

lemma inner_mem (ha : 1 < a) (hb : 0 < b) (γ : ℝ) : inner a b γ ∈ 𝓝 unitState := by
  have he : unitState ∈ Equal.domain := ⟨one_pos,one_pos⟩
  have hy : Equal.y γ unitState = 1 := by simp [Equal.y,unitState]
  have h1 : ContinuousAt (fun v : Triple => v.1) unitState := continuousAt_fst
  have h2 : ContinuousAt (fun v : Triple => v.2.1) unitState := continuousAt_snd.fst
  have h3 : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have hN : ContinuousAt (fun v : Triple => v.1+b*Equal.y γ v) unitState :=
    h1.add ((Equal.y_at γ he).const_mul b)
  have hL : 1+b/a < unitState.1+b*Equal.y γ unitState := by
    rw [hy,mul_one]
    exact add_lt_add_right (div_lt_self hb ha) _
  have hU : unitState.1+b*Equal.y γ unitState < a+b := by
    rw [hy,mul_one]
    exact add_lt_add_left ha _
  exact inter_mem (inter_mem (h1.eventually (lt_mem_nhds one_pos))
    (inter_mem (h2.eventually (lt_mem_nhds one_pos)) (h3.eventually (lt_mem_nhds one_pos))))
    (inter_mem (hN.eventually (lt_mem_nhds hL)) (hN.eventually (gt_mem_nhds hU)))

lemma inner_region (ha : 1 < a) (hb : 0 < b) (γ : ℝ) : inner a b γ ⊆ region a b γ := by
  rintro v ⟨hv,h₁,h₂⟩
  have ha' := one_pos.trans ha
  have hk := mul_pos (sub_pos.mpr ha) (div_pos hb ha')
  have eq : (a-1)*(b/a)*(filt a b γ v-1) = v.1+b*Equal.y γ v-(1+b) := by
    unfold filt Equal.S
    rw [add_sub_cancel_left, mul_div_cancel₀ _ hk.ne']
    ring
  have hz : (a-1)*(b/a) = b-b/a := by field_simp
  refine ⟨hv.1.le,hv.2,?_,?_⟩
  · apply pos_of_mul_pos_right _ hk.le
    linarith only [eq,h₁,hz]
  · apply le_of_mul_le_mul_left _ (sub_pos.mpr ha)
    linarith only [eq,h₂]

lemma unit_region (ha : 1 < a) (hb : 0 < b) (γ : ℝ) : unitState ∈ region a b γ :=
  inner_region ha hb γ (mem_of_mem_nhds (inner_mem ha hb γ))

lemma Orbit.rates (o : Orbit a b β γ p q) (hβ : 0 < β) (hβ' : β < 1) :
    Rates a b (fun t => (q t).1) (fun t => Equal.y γ (q t))
      (fun t => speed β γ p (q t)) := by
  refine ⟨o.cont.fst, ?_, fun t ht => (o.pos t ht).1,
    fun t ht => Equal.y_pos γ (o.pos t ht).2, ?_, o.dx, o.dy⟩
  · exact fun t ht => (Equal.y_at γ (v := q t) (o.pos t ht).2).comp_continuousWithinAt
      (o.cont t ht)
  · intro t ht
    have hv := o.pos t ht
    exact div_pos hv.1 (dpos hβ hβ' p (Equal.y_pos γ hv.2) hv.2.2)

lemma Orbit.enter (o : Orbit a b β γ p q) (ha : 1 < a) (hb : 0 < b)
    (hβ : 0 < β) (hβ' : β < 1) : ∃ T ≥ 0, q T ∈ inner a b γ := by
  have hr := o.rates hβ hβ'
  obtain ⟨T,hT,h⟩ := hr.enter ha hb (sub_pos.mpr hβ') (by
    intro t ht
    have hv := o.pos t ht
    apply div_le_div_of_nonneg_left hv.1.le (sub_pos.mpr hβ')
    exact le_add_of_nonneg_right (mul_pos hβ (mul_pos
      (rpow_pos_of_pos (Equal.y_pos γ hv.2) _) (rpow_pos_of_pos hv.2.2 _))).le)
  exact ⟨T,hT,o.pos T hT,h T le_rfl⟩

lemma Orbit.stay (o : Orbit a b β γ p q) (ha : 1 < a) (hb : 0 < b)
    (hβ : 0 < β) (hβ' : β < 1) (hi : q 0 ∈ inner a b γ) :
    ∀ t ≥ 0, q t ∈ region a b γ :=
  fun t ht => inner_region ha hb γ ⟨o.pos t ht,(o.rates hβ hβ').stay ha hb hi.2 t ht⟩

lemma Orbit.keep_f (o : Orbit a b β γ p q) (ha : 1 < a) (hb : 0 < b)
    {m : ℝ} (h₀ : m < filt a b γ (q 0)) (hy : ∀ t ≥ 0, m ≤ Equal.y γ (q t)) :
    ∀ t ≥ 0, m ≤ filt a b γ (q t) := by
  have hc : ContinuousOn (fun t => filt a b γ (q t)) (Ici 0) :=
    fun t ht => (filt_at (v := q t) a b γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have h := keep_pos (g := fun t => filt a b γ (q t) - m)
    (d := fun t => a*(Equal.y γ (q t)-filt a b γ (q t))) a
    (hc.sub continuousOn_const) (fun t ht => (o.df ha hb ht).sub_const m)
    (fun t ht => by linarith only [mul_nonneg (one_pos.trans ha).le (sub_nonneg.mpr (hy t ht.le))])
    le_rfl (sub_pos.mpr h₀)
  exact fun t ht => (sub_pos.mp (h t ht)).le

lemma Orbit.keep_Z (o : Orbit a b β γ p q) (hg : 0 < γ) {l u : ℝ}
    (hl : l < Equal.Z γ (q 0)) (hu : Equal.Z γ (q 0) < u)
    (hy : ∀ t ≥ 0, l ≤ Equal.Y γ (q t) ∧ Equal.Y γ (q t) ≤ u) :
    ∀ t ≥ 0, l ≤ Equal.Z γ (q t) ∧ Equal.Z γ (q t) ≤ u := by
  have hc : ContinuousOn (fun t => Equal.Z γ (q t)) (Ici 0) :=
    fun t ht => (Equal.Z_at (v := q t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have h₁ := keep_pos (g := fun t => Equal.Z γ (q t) - l)
    (d := fun t => γ*(Equal.Y γ (q t)-Equal.Z γ (q t))) γ
    (hc.sub continuousOn_const) (fun t ht => (o.dZ ht).sub_const l)
    (fun t ht => by linarith only [mul_nonneg hg.le (sub_nonneg.mpr (hy t ht.le).1)])
    le_rfl (sub_pos.mpr hl)
  have h₂ := keep_pos (g := fun t => u - Equal.Z γ (q t))
    (d := fun t => -(γ*(Equal.Y γ (q t)-Equal.Z γ (q t)))) γ
    (continuousOn_const.sub hc) (fun t ht => (o.dZ ht).const_sub u)
    (fun t ht => by linarith only [mul_nonneg hg.le (sub_nonneg.mpr (hy t ht.le).2)])
    le_rfl (sub_pos.mpr hu)
  exact fun t ht => ⟨(sub_pos.mp (h₁ t ht)).le,(sub_pos.mp (h₂ t ht)).le⟩

#print axioms Orbit.enter
#print axioms Orbit.stay
#print axioms Orbit.keep_f
#print axioms Orbit.keep_Z
end
end ReducedModel.Recip
