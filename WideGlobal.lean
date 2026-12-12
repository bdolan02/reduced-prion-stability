import SquareGlobal

/-!
# A complementary sufficient condition at larger b

We formalize criterion (I) in FILTERS.md on 0 < a < 1 using the scalar
forward comparison of SquareGlobal. A strict lower bound on the lag of
the affine filter handles equality. The main result is stability_wide.
-/
namespace ReducedModel.Asymmetric
structure Wide (a b β γ p d : ℝ) : Prop where
  ha : 0 < a
  ha' : a < 1
  hb : 0 < b
  hβ : 0 ≤ β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hp' : p ≤ 1
  hd : 0 < d
  hd' : d = b/a
  hwide : (1-a)*d+β ≤ b

namespace Wide
open Real Filter Set Topology TailInward
variable {a b β γ p d U V ε A R : ℝ} {x : ℝ → Triple}
variable (w : Wide a b β γ p d)
include w

lemma hb' : b = a*d := by rw [w.hd',mul_div_cancel₀ _ w.ha.ne']

lemma state (v : Triple) :
    v.1 = affine a b d (Equal.y γ v) (Recip.filt a b γ v) := by
  rw [w.hd']
  exact affine_eq w.ha w.ha' w.hb γ v

theorem recover_close {ε : ℝ} (hε : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ v ∈ orthant,
      dist (Equal.y γ v) 1 < δ → dist (Recip.filt a b γ v) 1 < δ →
      dist v.2.2 1 < δ → dist v unitState < ε := by
  let F : Triple → Triple := fun u =>
    (affine a b d u.1 u.2.1, u.1 ^ γ / u.2.2 ^ γ, u.2.2)
  have hc : ContinuousAt F unitState := by
    have cy : ContinuousAt (fun u : Triple => u.1) unitState := continuousAt_fst
    have cf : ContinuousAt (fun u : Triple => u.2.1) unitState := continuousAt_snd.fst
    have cz : ContinuousAt (fun u : Triple => u.2.2) unitState := continuousAt_snd.snd
    have cx : ContinuousAt (fun u : Triple => affine a b d u.1 u.2.1) unitState := (((cy.sub_const 1).const_mul b).const_sub 1).sub
      ((cf.sub_const 1).const_mul ((1-a)*d))
    have hZ : unitState.2.2 ^ γ ≠ 0 := by simp [unitState]
    have cw := (cy.rpow_const (p := γ) (Or.inr w.hg.le)).div
      (cz.rpow_const (p := γ) (Or.inr w.hg.le)) hZ
    exact cx.prodMk (cw.prodMk cz)
  have hunit : F unitState = unitState := by simp [F, affine, unitState]
  obtain ⟨δ, hδ, hF⟩ := Metric.continuousAt_iff.mp hc ε hε
  refine ⟨δ, hδ, ?_⟩
  intro v hv hy hf hz
  have hr : F (Equal.y γ v, Recip.filt a b γ v, v.2.2) = v := by
    have hw : Equal.Y γ v / Equal.Z γ v = v.2.1 := by
      have hp : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2.2 _
      rw [Equal.eq_y (v := v) w.hg hv.2, mul_div_cancel_left₀ _ hp.ne']
    exact Prod.ext (w.state v).symm (Prod.ext hw rfl)
  have hclose : dist (Equal.y γ v, Recip.filt a b γ v, v.2.2) unitState < δ := by
    rw [Prod.dist_eq, Prod.dist_eq]
    exact max_lt hy (max_lt hf hz)
  simpa only [hr, hunit] using hF hclose

theorem attracts_of_y
    (hy : ∀ x, Recip.Orbit a b β γ p x →
      Tendsto (fun t => Equal.y γ (x t)) atTop (𝓝 1)) :
    Attracts (Recip.Orbit a b β γ p) unitState := by
  intro x o
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨δ, hδ, hclose⟩ := w.recover_close hε
  have hlo : 1-δ/2 < liminf (fun t => Equal.y γ (x t)) atTop := by
    rw [(hy x o).liminf_eq]
    exact sub_lt_self _ (half_pos hδ)
  have hhi : limsup (fun t => Equal.y γ (x t)) atTop < 1+δ/2 := by
    rw [(hy x o).limsup_eq]
    exact lt_add_of_pos_right _ (half_pos hδ)
  have hdist (r : ℝ) (hl : 1-δ/2 ≤ r) (hu : r ≤ 1+δ/2) : dist r 1 < δ := by
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith only [hl, hu, hδ]
  filter_upwards [eventually_gt_atTop (0 : ℝ),
    TailInward.joint_lower o w.ha w.ha' w.hb w.hg hlo,
    TailInward.joint_upper o w.ha w.ha' w.hb w.hg hhi] with t ht hl hu
  exact hclose (x t) (o.pos t ht.le) (hdist _ hl.1 hu.1)
    (hdist _ hl.2.1 hu.2.1) (hdist _ hl.2.2 hu.2.2)

#print axioms recover_close
#print axioms attracts_of_y

variable (o : Recip.Orbit a b β γ p x)
include o

lemma testHigh (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U) (hu : 0 < U)
    (hε : 0 < ε) (hm : 0 ≤ 1-R)
    (hl : ∀ᶠ t in atTop, 1-R ≤ Equal.y γ (x t) ∧ 1-R ≤ (x t).2.2)
    (hf : ∀ᶠ t in atTop, 1+U-ε ≤ Equal.y γ (x t) → A ≤ Recip.filt a b γ (x t)) :
    1-β*R ≤ affine a b d (1+U-ε) A :=
  high_test (x := fun t => (x t).1) (y := fun t => Equal.y γ (x t))
    (z := fun t => (x t).2.2) (f := fun t => Recip.filt a b γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1) w.ha' w.hd w.hb w.hβ w.hβ' w.hp w.hp' hε hm
    (fun t ht => Equal.y_pos γ (o.pos t ht.le).2) o.dy
    ((eventually_gt_atTop (0:ℝ)).mono fun t ht => (o.pos t ht.le).1)
    (Eventually.of_forall fun t => w.state (x t)) (Eventually.of_forall fun _ => rfl)
    hM hu (hl.mono fun _ h => h.1) (hl.mono fun _ h => h.2) hf

lemma testLow (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hε : 0 < ε) (hr : 0 < R)
    (hl : ∀ᶠ t in atTop, Equal.y γ (x t) ≤ 1+R ∧ (x t).2.2 ≤ 1+R)
    (hf : ∀ᶠ t in atTop, Equal.y γ (x t) ≤ 1-V+ε → Recip.filt a b γ (x t) ≤ A) :
    affine a b d (1-V+ε) A ≤ 1+β*R :=
  low_test (x := fun t => (x t).1) (y := fun t => Equal.y γ (x t))
    (z := fun t => (x t).2.2) (f := fun t => Recip.filt a b γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1) w.ha' w.hd w.hb w.hβ w.hβ' w.hp w.hp' hε hr
    (fun t ht => Equal.y_pos γ (o.pos t ht.le).2) (fun t ht => (o.pos t ht.le).2.2)
    o.dy (bounded_y o w.ha w.ha' w.hb)
    ((eventually_gt_atTop (0:ℝ)).mono fun t ht => (o.pos t ht.le).1)
    (Eventually.of_forall fun t => w.state (x t)) (Eventually.of_forall fun _ => rfl)
    hm (hl.mono fun _ h => h.1) (hl.mono fun _ h => h.2) hf

lemma oneSideHigh (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U) (hu : 0 < U)
    (hm : 1 ≤ liminf (fun t => Equal.y γ (x t)) atTop) : False := by
  have h : 1-β*0 ≤ affine a b d (1+U-0) (1-0) := by
    refine compare_zero (F := fun e => 1-β*e) (G := fun e => affine a b d (1+U-e) (1-e))
      (by fun_prop) (by unfold affine; fun_prop) ?_
    filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (show (0:ℝ)<1 from one_pos))]
      with e he he'
    change 0 < e at he
    change e < 1 at he'
    have hl := joint_lower o w.ha w.ha' w.hb w.hg ((sub_lt_self _ he).trans_le hm)
    exact w.testHigh o hM hu he (sub_nonneg.mpr he'.le)
      (hl.mono fun _ r => ⟨r.1,r.2.2⟩) (hl.mono fun _ r _ => r.2.1)
  unfold affine at h
  linarith only [h,mul_pos w.hb hu]

lemma oneSideLow (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V) (hv : 0 < V)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop ≤ 1) : False := by
  have h : affine a b d (1-V+0) (1+0) ≤ 1+β*0 := by
    refine compare_zero (F := fun e => affine a b d (1-V+e) (1+e)) (G := fun e => 1+β*e)
      (by unfold affine; fun_prop) (by fun_prop) ?_
    filter_upwards [self_mem_nhdsWithin] with e he
    change 0 < e at he
    have hl := joint_upper o w.ha w.ha' w.hb w.hg (hM.trans_lt (lt_add_of_pos_right _ he))
    exact w.testLow o hm he he (hl.mono fun _ r => ⟨r.1,r.2.2⟩) (hl.mono fun _ r _ => r.2.1)
  unfold affine at h
  linarith only [h,mul_pos w.hb hv]

#print axioms oneSideHigh
#print axioms oneSideLow
end Wide
end ReducedModel.Asymmetric

/- A uniform lower bound on the affine filter away from the lower
end of the input interval. The input may dip as low as -1. -/
namespace ReducedModel.Asymmetric
open Filter

variable {a H M : ℝ} {f y h : ℝ → ℝ}

noncomputable def lagCoeff (a H M : ℝ) : ℝ :=
  a/(2*((M+1)*H+1)+a*(M+1))

theorem lagCoeff_pos (ha : 0 < a) (hH : 0 < H) (hM : 0 < M) :
    0 < lagCoeff a H M := by
  unfold lagCoeff
  positivity

/-- The coefficient is independent of the lower endpoint, the slack
and the particular solution. -/
theorem strict_lag_bound (ha : 0 < a) (hH : 0 < H) (hM : 0 < M)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t)
    (hh : ∀ᶠ t in atTop, -1 ≤ h t ∧ h t ≤ H) (hy : ∀ᶠ t in atTop, y t ≤ M)
    {m ε : ℝ} (hm : -1 ≤ m) (hl : ∀ᶠ t in atTop, m ≤ y t) (hε : 0 < ε) :
    ∀ᶠ t in atTop, m+lagCoeff a H M*(y t-m)^2-ε ≤ f t := by
  let c := lagCoeff a H M
  have hc : 0 < c := lagCoeff_pos ha hH hM
  have hden : 0 < 2*((M+1)*H+1)+a*(M+1) := by positivity
  have he : c*(2*((M+1)*H+1)+a*(M+1)) = a := div_mul_cancel₀ _ hden.ne'
  have hw : ∀ᶠ t in atTop, -ε ≤ f t-m-c*(y t-m)^2 := by
    refine TailInward.tail_lower (g := fun t => f t-m-c*(y t-m)^2)
      (v := fun t => a*(y t-f t)-c*(2*(y t-m)*(y t*h t))) ?_ ha hε ?_
    · intro t ht
      apply (((df t ht).sub_const m).sub
        ((((dy t ht).sub_const m).pow 2).const_mul c)).congr_deriv
      norm_num
    · filter_upwards [hh,hy,hl] with t ht hi lo
      have h₀ : 0 ≤ y t+1 := by linarith only [lo,hm]
      have hv : y t*h t ≤ (M+1)*H+1 := by
        linarith only [mul_nonneg h₀ (sub_nonneg.mpr ht.2),
          mul_le_mul_of_nonneg_right hi hH.le,ht.1]
      have hu : y t-m ≤ M+1 := by linarith only [hi,hm]
      have hs : 0 ≤ a-2*c*(y t*h t)-a*c*(y t-m) := by
        linarith only [he,mul_le_mul_of_nonneg_left hv hc.le,
          mul_le_mul_of_nonneg_left hu (mul_pos ha hc).le]
      linarith only [mul_nonneg (sub_nonneg.mpr lo) hs]
  change ∀ᶠ t in atTop, m+c*(y t-m)^2-ε ≤ f t
  exact hw.mono fun t ht => by linarith only [ht]

theorem strict_lag (ha : 0 < a) (hH : 0 < H) (hM : 0 < M)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t)
    (hh : ∀ᶠ t in atTop, -1 ≤ h t ∧ h t ≤ H) (hy : ∀ᶠ t in atTop, y t ≤ M) :
    ∃ c : ℝ, 0 < c ∧ ∀ m : ℝ, -1 ≤ m → (∀ᶠ t in atTop, m ≤ y t) →
      ∀ ε : ℝ, 0 < ε → ∀ᶠ t in atTop, m+c*(y t-m)^2-ε ≤ f t := by
  exact ⟨lagCoeff a H M,lagCoeff_pos ha hH hM,
    fun _ hm hl _ hε => strict_lag_bound ha hH hM df dy hh hy hm hl hε⟩

#print axioms lagCoeff_pos
#print axioms strict_lag_bound
#print axioms strict_lag
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric.Wide
open Real Set Filter Topology TailInward
variable {a b β γ p d U V : ℝ} {x : ℝ → Triple}
variable (w : Wide a b β γ p d) (o : Recip.Orbit a b β γ p x)
include w o

lemma bounded_speed : ∃ H : ℝ, 0 < H ∧
    ∀ᶠ t in atTop, -1 ≤ Recip.speed β γ p (x t)-1 ∧ Recip.speed β γ p (x t)-1 ≤ H := by
  have h₀ := sub_pos.mpr w.hβ'
  have h₁ := sub_pos.mpr w.ha'
  have h₂ := mul_pos h₁ w.hd
  let K := 1+b+2*((1-a)*d)
  have hk : 0 < K := add_pos (add_pos one_pos w.hb) (mul_pos zero_lt_two h₂)
  refine ⟨K/(1-β),div_pos hk h₀,?_⟩
  have hl := (show (-1:ℝ) < 0 by norm_num).trans_le (liminf_y_nonneg o w.ha w.ha' w.hb)
  filter_upwards [eventually_gt_atTop (0:ℝ),joint_lower o w.ha w.ha' w.hb w.hg hl] with t ht hf
  have hx := o.pos t ht.le
  have hy := Equal.y_pos γ hx.2
  have hD : 1-β ≤ Recip.D β p (Equal.y γ (x t)) (x t).2.2 :=
    le_add_of_nonneg_right (mul_nonneg w.hβ (r_lower w.hp w.hp' le_rfl hy.le hx.2.2.le))
  have h₃ : (x t).1 ≤ K := by
    rw [w.state _]
    unfold K affine
    linarith only [mul_pos w.hb hy,mul_le_mul_of_nonneg_left hf.2.1 h₂.le]
  have h₄ : Recip.speed β γ p (x t) ≤ K/(1-β) :=
    div_le_div₀ hk.le h₃ h₀ hD
  have h₅ : 0 < Recip.speed β γ p (x t) := div_pos hx.1 (h₀.trans_le hD)
  constructor <;> linarith only [h₄,h₅]

lemma strict_high (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hv : 0 < V) (hv' : V ≤ 1) : U < V := by
  obtain ⟨H,hH,hh⟩ := w.bounded_speed o
  have hy := joint_upper o w.ha w.ha' w.hb w.hg
    (hM.trans_lt (lt_add_of_pos_right _ (show (0:ℝ)<1 from one_pos)))
  obtain ⟨c,hc,hlag⟩ := strict_lag (h := fun t => Recip.speed β γ p (x t)-1)
    w.ha hH (add_pos (add_pos one_pos hu) one_pos)
    (affine_filter o w.ha w.ha' w.hb) o.dy hh (hy.mono fun _ h => h.1)
  have h : 1-β*width V 0 ≤ affine a b d (1+U-0) (1-V-0+c*(U+V)^2-0) := by
    refine compare_zero (F := fun e => 1-β*width V e)
      (G := fun e => affine a b d (1+U-e) (1-V-e+c*(U+V)^2-e))
      (by unfold width; fun_prop) (by unfold affine; fun_prop) ?_
    filter_upwards [self_mem_nhdsWithin,
      mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (show (0:ℝ)<1 from one_pos))] with e he he'
    change 0 < e at he
    change e < 1 at he'
    have hj := joint_lower_clip o w.ha w.ha' w.hb w.hg ((sub_lt_self _ he).trans_eq hm.symm)
    have hw : 1-width V e = max 0 (1-V-e) := sub_sub_cancel _ _
    have hf := hlag (1-V-e) (by linarith only [hv',he'])
      (hj.mono fun _ h => (le_max_right _ _).trans h.1) e he
    refine w.testHigh o hM hu he (by rw [hw]; exact le_max_left _ _) ?_ ?_
    · rw [hw]
      exact hj.mono fun _ h => ⟨h.1,h.2.2⟩
    · filter_upwards [hf] with t ht
      intro hyt
      have hgap : U+V ≤ Equal.y γ (x t)-(1-V-e) := by linarith only [hyt]
      linarith only [ht,mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (add_pos hu hv).le hgap 2) hc.le]
  rw [width_zero hv'] at h
  unfold affine at h
  have hpos := mul_pos (mul_pos (sub_pos.mpr w.ha') w.hd) (mul_pos hc (sq_pos_of_pos (add_pos hu hv)))
  apply lt_of_mul_lt_mul_left _ w.hb.le
  linarith only [h,hpos,mul_le_mul_of_nonneg_right w.hwide hv.le]

lemma weak_low (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V) (hu : 0 < U) : V ≤ U := by
  have h : affine a b d (1-V+0) (1+(U+0)) ≤ 1+β*(U+0) := by
    refine compare_zero (F := fun e => affine a b d (1-V+e) (1+(U+e)))
      (G := fun e => 1+β*(U+e)) (by unfold affine; fun_prop) (by fun_prop) ?_
    filter_upwards [self_mem_nhdsWithin] with e he
    change 0 < e at he
    have hj := joint_upper o w.ha w.ha' w.hb w.hg
      (hM.trans_lt (show 1+U < 1+(U+e) by linarith only [he]))
    exact w.testLow o hm he (add_pos hu he) (hj.mono fun _ ht => ⟨ht.1,ht.2.2⟩)
      (hj.mono fun _ ht _ => ht.2.1)
  unfold affine at h
  apply le_of_mul_le_mul_left _ w.hb
  linarith only [h,mul_le_mul_of_nonneg_right w.hwide hu.le]

theorem y_tends : Tendsto (fun t => Equal.y γ (x t)) atTop (𝓝 1) := by
  let M := limsup (fun t => Equal.y γ (x t)) atTop
  let m := liminf (fun t => Equal.y γ (x t)) atTop
  have h₀ : 0 ≤ m := liminf_y_nonneg o w.ha w.ha' w.hb
  have hm : m = 1-(1-m) := (sub_sub_cancel _ _).symm
  have hM : M = 1+(M-1) := by ring
  have hsup : M ≤ 1 := by
    by_contra! h
    have hu := sub_pos.mpr h
    have hv : 0 < 1-m := sub_pos.mpr (lt_of_not_ge (w.oneSideHigh o hM hu))
    have hv' : 1-m ≤ 1 := sub_le_self _ h₀
    exact (w.strict_high o hM hm hu hv hv').not_ge (w.weak_low o hM hm hu)
  have hinf : 1 ≤ m := le_of_not_gt (fun h => w.oneSideLow o hm (sub_pos.mpr h) hsup)
  exact tendsto_of_le_liminf_of_limsup_le hinf hsup (bounded_y o w.ha w.ha' w.hb) (lower_bounded_y o)

omit o in
theorem attracts : Attracts (Recip.Orbit a b β γ p) unitState :=
  w.attracts_of_y (fun _ o => w.y_tends o)

#print axioms bounded_speed
#print axioms strict_high
#print axioms weak_low
#print axioms y_tends
#print axioms attracts
end ReducedModel.Asymmetric.Wide

/- A symmetric interval for y, f and z. At a first contact of y the
affine filter is still strictly inside. Its positive coefficient in
the drift comparison gives strictness even at equality in hwide. -/
namespace ReducedModel.Asymmetric.Wide
open Real Set Filter Topology

def InBand (a b γ V : ℝ) (v : Triple) : Prop :=
  Equal.y γ v ∈ Ioo (1-V) (1+V) ∧
  Recip.filt a b γ v ∈ Ioo (1-V) (1+V) ∧
  v.2.2 ∈ Ioo (1-V) (1+V)

lemma start (a b γ : ℝ) {V : ℝ} (hv : 0 < V) :
    ∃ r : ℝ, 0 < r ∧ ∀ v, dist v unitState < r → InBand a b γ V v := by
  have hd : unitState ∈ Equal.domain := ⟨one_pos, one_pos⟩
  have cy := Equal.y_at γ hd
  have cf := Recip.filt_at a b γ hd
  have cz : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have hy : Equal.y γ unitState = 1 := by simp [Equal.y, unitState]
  have hf : Recip.filt a b γ unitState = 1 := by
    simp [Recip.filt, Equal.S, Equal.y, unitState]
  have hi : Ioo (1-V) (1+V) ∈ 𝓝 (1 : ℝ) :=
    Ioo_mem_nhds (sub_lt_self _ hv) (lt_add_of_pos_right _ hv)
  have hiy : Ioo (1-V) (1+V) ∈ 𝓝 (Equal.y γ unitState) := by rw [hy]; exact hi
  have hif : Ioo (1-V) (1+V) ∈ 𝓝 (Recip.filt a b γ unitState) := by rw [hf]; exact hi
  have hs : ∀ᶠ v in 𝓝 unitState, InBand a b γ V v := by
    filter_upwards [cy.eventually_mem hiy, cf.eventually_mem hif, cz.eventually_mem hi]
      with v h1 h2 h3
    exact ⟨h1, h2, h3⟩
  obtain ⟨δ, hδ, hstart⟩ := Metric.eventually_nhds_iff.mp hs
  exact ⟨δ, hδ, fun _ hv₀ => hstart hv₀⟩

variable {a b β γ p d V T : ℝ} {x : ℝ → Triple}
variable (w : Wide a b β γ p d) (o : Recip.Orbit a b β γ p x)

include w o in
lemma two_filters (hv' : V < 1) (hi : InBand a b γ V (x 0))
    (hy : ∀ s ∈ Icc 0 T, Equal.y γ (x s) ∈ Icc (1-V) (1+V)) :
    ∀ s ∈ Icc 0 T, Recip.filt a b γ (x s) ∈ Ioo (1-V) (1+V) ∧
      (x s).2.2 ∈ Ioo (1-V) (1+V) := by
  have cf : ContinuousOn (fun s => Recip.filt a b γ (x s)) (Ici 0) :=
    fun t ht => (Recip.filt_at (v := x t) a b γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have cz : ContinuousOn (fun s => Equal.Z γ (x s)) (Ici 0) :=
    fun t ht => (Equal.Z_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have hf := filter_on w.ha cf (TailInward.affine_filter o w.ha w.ha' w.hb) hy hi.2.1
  have h0 := sub_pos.mpr hv'
  have hZ : ∀ s ∈ Icc 0 T, Equal.Z γ (x s) ∈ Ioo ((1-V)^γ) ((1+V)^γ) := by
    refine filter_on (u := fun s => Equal.Y γ (x s)) w.hg cz (fun _ ht => o.dZ ht) ?_ ?_
    · intro t ht
      exact ⟨rpow_le_rpow h0.le (hy t ht).1 w.hg.le,
        rpow_le_rpow (Equal.y_pos γ (o.pos t ht.1).2).le (hy t ht).2 w.hg.le⟩
    · exact ⟨rpow_lt_rpow h0.le hi.2.2.1 w.hg,
        rpow_lt_rpow (o.pos 0 le_rfl).2.2.le hi.2.2.2 w.hg⟩
  intro t ht
  have hz := (o.pos t ht.1).2.2
  exact ⟨hf t ht, (rpow_lt_rpow_iff h0.le hz.le w.hg).mp (hZ t ht).1,
    (rpow_lt_rpow_iff hz.le ((o.pos 0 le_rfl).2.2.trans hi.2.2.2).le w.hg).mp (hZ t ht).2⟩

include w in
lemma boundary (hv : 0 < V) (hv' : V < 1) {v : Triple} (hx : v ∈ orthant)
    (hy : Equal.y γ v ∈ Icc (1-V) (1+V))
    (hf : Recip.filt a b γ v ∈ Ioo (1-V) (1+V))
    (hz : v.2.2 ∈ Ioo (1-V) (1+V)) :
    (Equal.y γ v = 1-V → 0 < Equal.y γ v * (Recip.speed β γ p v-1)) ∧
    (Equal.y γ v = 1+V → Equal.y γ v * (Recip.speed β γ p v-1) < 0) := by
  have hpos := Equal.y_pos γ hx.2
  have hlo := r_lower w.hp w.hp' (sub_pos.mpr hv').le hy.1 hz.1.le
  have hhi := r_upper w.hp w.hp' hpos hx.2.2 hy.2 hz.2.le
  have hDlo : 1-β*V ≤ Recip.D β p (Equal.y γ v) v.2.2 := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hlo w.hβ]
  have hDhi : Recip.D β p (Equal.y γ v) v.2.2 ≤ 1+β*V := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hhi w.hβ]
  have hD := (H_den w.hβ w.hβ' hv'.le).trans_le hDlo
  have hs := w.state v
  unfold affine at hs
  have hgap := mul_le_mul_of_nonneg_right w.hwide hv.le
  have hk := mul_pos (sub_pos.mpr w.ha') w.hd
  constructor
  · intro he
    rw [he] at hs
    have h₁ : 1+β*V < v.1 := by
      linarith only [hs, hgap, mul_lt_mul_of_pos_left hf.2 hk]
    exact mul_pos hpos (sub_pos.mpr ((one_lt_div hD).mpr (hDhi.trans_lt h₁)))
  · intro he
    rw [he] at hs
    have h₁ : v.1 < 1-β*V := by
      linarith only [hs, hgap, mul_lt_mul_of_pos_left hf.1 hk]
    exact mul_neg_of_pos_of_neg hpos (sub_neg.mpr ((div_lt_one hD).mpr (h₁.trans_le hDlo)))

include w o in
theorem stay (hv : 0 < V) (hv' : V < 1) (hi : InBand a b γ V (x 0)) :
    ∀ t ≥ 0, InBand a b γ V (x t) := by
  have cy : ContinuousOn (fun s => Equal.y γ (x s)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have h : ∀ t ≥ 0, Equal.y γ (x t) ∈ Ioo (1-V) (1+V) := by
    refine tube_exit cy o.dy hi.1 ?_
    intro t ht hy
    have he : t ∈ Icc 0 t := ⟨ht.le, le_rfl⟩
    obtain ⟨hf, hz⟩ := w.two_filters o hv' hi hy t he
    exact w.boundary hv hv' (o.pos t ht.le) (hy t he) hf hz
  intro t ht
  have he : t ∈ Icc 0 t := ⟨ht, le_rfl⟩
  have hy : ∀ s ∈ Icc 0 t, Equal.y γ (x s) ∈ Icc (1-V) (1+V) :=
    fun s hs => Ioo_subset_Icc_self (h s hs.1)
  exact ⟨h t ht, w.two_filters o hv' hi hy t he⟩

include w in
theorem stable : Stable (Recip.Orbit a b β γ p) unitState := by
  intro ε hε
  obtain ⟨δ, hδ, close⟩ := w.recover_close hε
  obtain ⟨V, hv, hsmall⟩ := exists_between (lt_min one_pos hδ)
  obtain ⟨hv', hV⟩ := lt_min_iff.mp hsmall
  obtain ⟨r, hr, hstart⟩ := start a b γ hv
  refine ⟨r, hr, ?_⟩
  intro x o hi t ht
  have hbnd (s : ℝ) (hs : s ∈ Ioo (1-V) (1+V)) : dist s 1 < δ := by
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith only [hs.1, hs.2, hV]
  obtain ⟨hy, hf, hz⟩ := w.stay o hv hv' (hstart _ hi) t ht
  exact close (x t) (o.pos t ht) (hbnd _ hy) (hbnd _ hf) (hbnd _ hz)

#print axioms start
#print axioms two_filters
#print axioms boundary
#print axioms stay
#print axioms stable
end ReducedModel.Asymmetric.Wide

namespace ReducedModel
open Filter Topology
noncomputable section

def wideCondition (a b β : ℝ) : Prop := a < 1 ∧ (1-a)*(b/a)+β ≤ b

variable {l δ μ τ h γ p : ℝ}

/-- Transfer the comparison to the original variables for every positive
γ and nonnegative p. The high-power theorem covers p ≥ 1. -/
theorem global_wide (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : wideCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h))) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases le_total 1 p with hp₁ | hp₁
  · exact global_high_power hl hδ hμ hτ hh hγ hr hp₁
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hβ : 0 ≤ 1-1/(1+h*z) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hz.le)))
  have hβ' : 1-1/(1+h*z) < 1 := sub_lt_self _ (by positivity)
  have ha := div_pos hδ hμ
  have hb := div_pos hq hv
  have w : Asymmetric.Wide (δ/μ) (z/v) (1-1/(1+h*z)) γ p ((z/v)/(δ/μ)) :=
    ⟨ha,hbound.1,hb,hβ,hβ',hγ,hp,hp₁,div_pos hb ha,rfl,hbound.2⟩
  have hu : recover v z unitState = (v,1,z) := by simp [recover,unitState]
  have hn : normalize v z (v,1,z) = unitState := by
    simp [normalize,unitState,show v ≠ 0 from hv.ne',hz.ne']
  constructor
  · intro ε hε
    obtain ⟨η,hη,hrec⟩ := Metric.continuousAt_iff.mp
      ((recover_cont v z).continuousAt (x := unitState)) ε hε
    obtain ⟨d,hd,hstable⟩ := w.stable η hη
    obtain ⟨d',hd',hnorm⟩ := Metric.continuousAt_iff.mp
      ((normalize_cont v z).continuousAt (x := (v,1,z))) d hd
    refine ⟨d',hd',?_⟩
    intro x hx hi t ht
    change dist (x 0) (v,1,z) < d' at hi
    have h₀ : dist (scaled μ v z x 0) unitState < d := by
      simpa only [scaled, zero_div, hn] using hnorm hi
    have h₁ := hstable _ (Recip.scaled_orbit hx hγ hμ hv hq hh he₁ he₂) h₀ (μ*t)
      (mul_nonneg hμ.le ht)
    have hv' : 0 < v := hv
    change dist (x t) (v,1,z) < ε
    change dist (scaled μ v z x (μ*t)) unitState < η at h₁
    simpa only [hu, recover_scaled hμ hv' hz] using hrec h₁
  · intro x hx
    have ht : Tendsto (fun t : ℝ => μ*t) atTop atTop := tendsto_id.const_mul_atTop hμ
    have h₁ := (w.attracts _ (Recip.scaled_orbit hx hγ hμ hv hq hh he₁ he₂)).comp ht
    have h₂ := (recover_cont v z).continuousAt.tendsto.comp h₁
    have hv' : 0 < v := hv
    change Tendsto x atTop (𝓝 (v,1,z))
    change Tendsto (fun t => recover v z (scaled μ v z x (μ*t))) atTop
      (𝓝 (recover v z unitState)) at h₂
    simpa only [hu, recover_scaled hμ hv' hz] using h₂

/-- The previous alternatives and the filter criterion. -/
theorem stability_wide (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      wideCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h))) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hs : wideCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h))
  · exact global_wide hl hδ hμ hτ hh hγ hp hr hs
  exact stability_square hl hδ hμ hτ hh hγ hp hr (by tauto)


#print axioms global_wide
#check stability_wide
#print axioms stability_wide
end
end ReducedModel

namespace ReducedModel
open Real
variable {a b β γ p l δ μ τ h : ℝ}

/-- Removing the auxiliary condition a < 1 by the earlier rate theorem.
The right hand side of the test is b times (2 - 1/a). -/
theorem stability_by_ratio (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : 1-1/(1+h*bridgeQ l δ μ τ h) ≤
      (2-1/(δ/μ))*(bridgeQ l δ μ τ h / bridgeV l δ μ τ h)) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  have ha := div_pos hδ hμ
  rcases lt_or_ge (δ/μ) 1 with hs | hs
  · apply global_wide hl hδ hμ hτ hh hγ hp hr
    refine ⟨hs,?_⟩
    have hid (b : ℝ) : (1-δ/μ)*(b/(δ/μ))+(2-1/(δ/μ))*b = b := by
      field_simp
      ring
    linarith only [hbound,hid (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)]
  · apply stability_uniform hl hδ hμ hτ hh hγ hp hr
    exact Or.inr (Or.inr ((min_le_left _ _).trans
      (((div_le_one (add_pos one_pos hγ)).mpr (le_add_of_nonneg_right hγ.le)).trans hs)))

/-- At a = 3/5, b = 1, β = 1/3 the filter test is sharp as an
inequality. This statement asserts stability, with no optimality claim. -/
theorem wide_endpoint :
    let sol := Forward (8/5) (3/5) 1 (3/2) (1/2) (1/100) 0
    Stable sol (1,1,1) ∧ Attracts sol (1,1,1) := by
  have h := stability_by_ratio (l := 8/5) (δ := 3/5) (μ := 1)
    (τ := 3/2) (h := 1/2) (γ := 1/100) (p := 0)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num [bridgeQ,bridgeV])
  have hc : center (8/5) (3/5) 1 (3/2) (1/2) = (1,1,1) := by
    norm_num [center,bridgeQ,bridgeV]
  rw [hc] at h
  exact h

/-- At this example, none of the previous formal alternatives holds. -/
theorem wide_separation :
    wideCondition (3/5) 1 (1/3) ∧
    ¬ (1 ≤ (0:ℝ)+1/100 ∨ (1:ℝ)/2 = 0 ∨
      min (1/(1+1/100)) (Slower.cutoff 1 (1/100)) ≤ 3/5 ∨
      boxCondition (3/5) 1 (1/3) (1/100) ∨
      quarterCondition (3/5) 1 (1/3) (1/100) ∨ squareCondition (3/5) 1 (1/3)) := by
  have hl : Slower.lower 1 (1/100) = 1/200 := by norm_num [Slower.lower]
  let w := Slower.weight 1 (1/100)
  have hw : 1/20 < w := by
    apply lt_of_lt_of_le _ (le_max_right _ _)
    rw [hl]
    exact (lt_sqrt (by norm_num)).mpr (by norm_num)
  have ht : 3/5 < Slower.cutoff 1 (1/100) := by
    unfold Slower.cutoff
    rw [hl]
    change 3/5 < (w^2+(1/200)^2)/(w+1/200)^2
    apply (lt_div_iff₀ (sq_pos_of_pos (by linarith only [hw]))).mpr
    linarith only [sq_nonneg (w-1/20),hw]
  refine ⟨by norm_num [wideCondition],?_⟩
  rintro (h|h|h|h|h|h)
  · norm_num at h
  · norm_num at h
  · exact (lt_min (by norm_num) ht).not_ge h
  · linarith only [h.1]
  · linarith only [h.1]
  · linarith only [h.1]

#print axioms stability_by_ratio
#print axioms wide_endpoint
#print axioms wide_separation
end ReducedModel
