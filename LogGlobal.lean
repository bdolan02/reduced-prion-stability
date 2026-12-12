import WideGlobal

/-!
# A logarithmic comparison near the threshold

One-sided estimates for the upper limit and the loss in log y after a
downward crossing of one exclude nonconstant limiting oscillations.
A separate first-contact proof gives Lyapunov stability, including equality.
The main theorems are stability_log and stability_log_threshold.
See LOG_FACE.md for the argument, hypotheses and relationship to earlier work.
-/

namespace ReducedModel.Asymmetric
structure LogRates (a b β γ p d : ℝ) : Prop where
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
  hg' : γ ≤ 1
  hβp : 0 < β
  hsmall : (1-a)*d/a+β*(1-p)/γ ≤ 1

namespace LogRates
open Real Filter Set Topology TailInward Wide
variable {a b β γ p d U V ε A R : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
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
omit o
variable {T : ℝ}
include o in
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

noncomputable def localCap (d β R : ℝ) := (d+β)*R/(1-β*R)

lemma cap_pos (hR : 0 < R) (hR₁ : R < 1) : 0 < localCap d β R :=
  div_pos (mul_pos (add_pos_of_pos_of_nonneg w.hd w.hβ) hR) (H_den w.hβ w.hβ' hR₁.le)

variable {v : Triple}
lemma denom (hv : v ∈ orthant) :
    1-β ≤ Recip.D β p (Equal.y γ v) v.2.2 :=
  le_add_of_nonneg_right (mul_nonneg w.hβ
    (r_lower w.hp w.hp' le_rfl (Equal.y_pos γ hv.2).le hv.2.2.le))

lemma multiplier (hv : v ∈ orthant) :
    Recip.D β p (Equal.y γ v) v.2.2 * (Recip.speed β γ p v-1) =
      -b*(Equal.y γ v-1)-(1-a)*d*(Recip.filt a b γ v-1)-
        β*(Recip.r p (Equal.y γ v) v.2.2-1) := by
  have hD := (sub_pos.mpr w.hβ').trans_le (w.denom hv)
  unfold Recip.speed
  rw [mul_sub,mul_div_cancel₀ _ hD.ne',w.state v]
  unfold Recip.D affine
  ring

lemma cap (hv : v ∈ orthant) (hR : 0 < R) (hR₁ : R < 1)
    (hy : |Equal.y γ v-1| ≤ R) (hf : |Recip.filt a b γ v-1| ≤ R)
    (hz : |v.2.2-1| ≤ R) : |Recip.speed β γ p v-1| ≤ localCap d β R := by
  have hy' := Equal.y_pos γ hv.2
  have hz' := hv.2.2
  have hup := r_upper (M := 1+R) w.hp w.hp' hy' hz'
    (by linarith only [(abs_le.mp hy).2]) (by linarith only [(abs_le.mp hz).2])
  have hlo := r_lower (m := max 0 (1-R)) w.hp w.hp' (le_max_left _ _)
    (max_le hy'.le (by linarith only [(abs_le.mp hy).1]))
    (max_le hz'.le (by linarith only [(abs_le.mp hz).1]))
  have hr : 1-R ≤ Recip.r p (Equal.y γ v) v.2.2 := (le_max_right _ _).trans hlo
  have hk := mul_pos (sub_pos.mpr w.ha') w.hd
  have hD := (sub_pos.mpr w.hβ').trans_le (w.denom hv)
  have hD' : 1-β*R ≤ Recip.D β p (Equal.y γ v) v.2.2 := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr w.hβ]
  apply le_of_mul_le_mul_left _ hD
  rw [← abs_of_pos hD,← abs_mul,abs_of_pos hD,w.multiplier hv]
  have h₀ : (d+β)*R ≤ Recip.D β p (Equal.y γ v) v.2.2*localCap d β R := by
    have H := mul_le_mul_of_nonneg_right hD' (w.cap_pos hR hR₁).le
    unfold localCap at H ⊢
    rwa [mul_div_cancel₀ _ (H_den w.hβ w.hβ' hR₁.le).ne'] at H
  apply le_trans _ h₀
  have hh : b*R = a*d*R := by rw [w.hb']
  rw [abs_le]
  constructor
  · linarith only [hh,mul_le_mul_of_nonneg_left (abs_le.mp hy).2 w.hb.le,
      mul_le_mul_of_nonneg_left (abs_le.mp hf).2 hk.le,mul_le_mul_of_nonneg_left hup w.hβ]
  · linarith only [hh,mul_le_mul_of_nonneg_left (abs_le.mp hy).1 w.hb.le,
      mul_le_mul_of_nonneg_left (abs_le.mp hf).1 hk.le,mul_le_mul_of_nonneg_left hr w.hβ]

end LogRates
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real

private lemma mean_ratio {p y z : ℝ} (hy : 0 < y) (hz : 0 < z) :
    Recip.r p y z/y = (z/y)^(1-p) := by
  have h : y^p*y^(1-p) = y := by
    rw [← rpow_add hy,show p+(1-p) = 1 by ring,rpow_one]
  unfold Recip.r
  rw [div_rpow hz.le hy.le,div_eq_div_iff hy.ne' (rpow_pos_of_pos hy (1-p)).ne']
  linarith only [congrArg (fun w => z^(1-p)*w) h]

lemma r_am {p y z : ℝ} (hp : 0 ≤ p) (hp' : p ≤ 1) (hy : 0 < y) (hz : 0 < z) :
    Recip.r p y z-y ≤ (1-p)*(z-y) := by
  have h := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ z/y-1 by linarith only [div_pos hz hy]) (sub_nonneg.mpr hp')
    (sub_le_self 1 hp)
  rw [show 1+(z/y-1) = z/y by ring,← mean_ratio (p := p) hy hz] at h
  linarith only [mul_le_mul_of_nonneg_left h hy.le,mul_div_cancel₀ (Recip.r p y z) hy.ne',
    congrArg (fun w => (1-p)*w) (mul_div_cancel₀ z hy.ne')]

lemma r_log {p y z : ℝ} (hy : 0 < y) (hz : 0 < z) :
    y-Recip.r p y z ≤ (1-p)*(y*(log y-log z)) := by
  have h := log_le_sub_one_of_pos (rpow_pos_of_pos (div_pos hz hy) (1-p))
  rw [log_rpow (div_pos hz hy),log_div hz.ne' hy.ne',← mean_ratio (p := p) hy hz] at h
  linarith only [mul_le_mul_of_nonneg_left h hy.le,mul_div_cancel₀ (Recip.r p y z) hy.ne']

#print axioms r_am
#print axioms r_log
end ReducedModel.Asymmetric

/- Common bounds on the affine filter and the geometric mean.
The two directions for z use its value and its logarithm separately. -/
namespace ReducedModel.Asymmetric
open Real Filter Set

variable {a b β γ p M Q ε T : ℝ} {x : ℝ → Triple}

/-- Both comparison principles use the same differential inequality,
restricted to the times at which the input bounds hold. -/
def LagControl (P : ℝ → Prop) (k R : ℝ) (g : ℝ → ℝ) : Prop :=
  ContinuousOn g (Ici 0) ∧ ∃ v : ℝ → ℝ,
    (∀ t, 0 < t → HasDerivAt g (v t) t) ∧
    ∀ t, 0 ≤ t → P t → v t+k*g t ≤ R

private lemma lag_on {P : ℝ → Prop} {k R : ℝ} {g : ℝ → ℝ}
    (hk : 0 < k) (hg : LagControl P k R g)
    (hP : ∀ t ∈ Icc 0 T, P t) (hi : g 0 < R/k) :
    ∀ t ∈ Icc 0 T, g t < R/k := by
  obtain ⟨cg,v,dg,hs⟩ := hg
  have h := keep_on (T := T) (g := fun t => R/k-g t) (v := fun t => -v t)
    k (continuousOn_const.sub cg) (fun t ht => (dg t ht).const_sub (R/k))
    (fun t ht => by linarith only [hs t ht.1 (hP t ht),mul_div_cancel₀ R hk.ne'])
    (sub_pos.mpr hi)
  exact fun t ht => sub_pos.mp (h t ht)

lemma lag_concave {y z : ℝ} (hy : 0 < y) (hz : 0 < z)
    (hg : 0 < γ) (hg' : γ ≤ 1) :
    z*(y^γ/z^γ-1) ≤ γ*(y-z) := by
  have h := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ y/z-1 by linarith only [div_pos hy hz]) hg.le hg'
  rw [show 1+(y/z-1)=y/z by ring,div_rpow hy.le hz.le] at h
  linarith only [mul_le_mul_of_nonneg_left h hz.le,
    congrArg (fun t => γ*t) (mul_div_cancel₀ y hz.ne')]

private lemma lag_log {y z : ℝ} (hy : 0 < y) (hz : 0 < z) (γ : ℝ) :
    γ*(log y-log z) ≤ y^γ/z^γ-1 := by
  have h := log_le_sub_one_of_pos (div_pos (rpow_pos_of_pos hy γ) (rpow_pos_of_pos hz γ))
  rw [log_div (rpow_pos_of_pos hy γ).ne' (rpow_pos_of_pos hz γ).ne',
    log_rpow hy,log_rpow hz,← mul_sub] at h
  exact h

private lemma lag_controls (o : Recip.Orbit a b β γ p x)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ) (hg' : γ ≤ 1)
    (hM : 0 < M) (hQ : 0 < Q) :
    let y := fun t => Equal.y γ (x t)
    let z := fun t => (x t).2.2
    let f := fun t => Recip.filt a b γ (x t)
    let h := fun t => Recip.speed β γ p (x t)-1
    let P := fun t => y t ≤ M ∧ |h t| ≤ Q
    let P' := fun t => y t ≤ M ∧ h t ≤ Q
    LagControl P a (M*Q) (fun t => f t-y t) ∧
    LagControl P' a (M*Q) (fun t => y t-f t) ∧
    LagControl P γ (M*Q) (fun t => z t-y t) ∧
    LagControl P' γ (M*Q) (fun t => M*(log (y t)-log (z t))) := by
  intro y z f h P P'
  have hy (t : ℝ) (ht : 0 ≤ t) : 0 < y t := Equal.y_pos γ (o.pos t ht).2
  have hz (t : ℝ) (ht : 0 ≤ t) : 0 < z t := (o.pos t ht).2.2
  have cy : ContinuousOn y (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have cf : ContinuousOn f (Ici 0) :=
    fun t ht => (Recip.filt_at (v := x t) a b γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have cz : ContinuousOn z (Ici 0) := o.cont.snd.snd
  have dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t := o.dy
  have df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t :=
    TailInward.affine_filter o ha ha' hb
  have dz : ∀ t, 0 < t → HasDerivAt z (z t*(y t^γ/z t^γ-1)) t := o.dz
  have hs (t : ℝ) (ht : 0 ≤ t) (ht' : P t) : |y t*h t| ≤ M*Q := by
    rw [abs_mul,abs_of_pos (hy t ht)]
    exact mul_le_mul ht'.1 ht'.2 (abs_nonneg _) hM.le
  have hs' (t : ℝ) (ht : 0 ≤ t) (ht' : P' t) : y t*h t ≤ M*Q :=
    (mul_le_mul_of_nonneg_left ht'.2 (hy t ht).le).trans
      (mul_le_mul_of_nonneg_right ht'.1 hQ.le)
  have cl := ((cy.log (fun t ht => (hy t ht).ne')).sub
    (cz.log (fun t ht => (hz t ht).ne'))).const_mul M
  refine ⟨⟨cf.sub cy,fun t => a*(y t-f t)-y t*h t,fun t ht => (df t ht).sub (dy t ht),?_⟩,
    ⟨cy.sub cf,fun t => y t*h t-a*(y t-f t),fun t ht => (dy t ht).sub (df t ht),?_⟩,
    ⟨cz.sub cy,fun t => z t*(y t^γ/z t^γ-1)-y t*h t,fun t ht => (dz t ht).sub (dy t ht),?_⟩,
    ⟨cl,fun t => M*(h t-(y t^γ/z t^γ-1)),?_,?_⟩⟩
  · intro t ht ht'
    linarith only [(abs_le.mp (hs t ht ht')).1]
  · intro t ht ht'
    linarith only [hs' t ht ht']
  · intro t ht ht'
    linarith only [(abs_le.mp (hs t ht ht')).1,lag_concave (hy t ht) (hz t ht) hg hg']
  · intro t ht
    have d₁ : HasDerivAt (fun s => log (y s)) (h t) t := by
      apply ((dy t ht).log (hy t ht.le).ne').congr_deriv
      exact mul_div_cancel_left₀ _ (hy t ht.le).ne'
    have d₂ : HasDerivAt (fun s => log (z s)) (y t^γ/z t^γ-1) t := by
      apply ((dz t ht).log (hz t ht.le).ne').congr_deriv
      exact mul_div_cancel_left₀ _ (hz t ht.le).ne'
    exact (d₁.sub d₂).const_mul M
  · intro t ht ht'
    have hh : h t ≤ Q := ht'.2
    linarith only [mul_le_mul_of_nonneg_left hh hM.le,
      mul_le_mul_of_nonneg_left (lag_log (hy t ht) (hz t ht) γ) hM.le]

/-- On a finite interval the three strict initial comparisons suffice
for strict bounds without increasing the radii. -/
theorem weighted_lag_on (o : Recip.Orbit a b β γ p x)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ) (hg' : γ ≤ 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hM : 0 < M) (hQ : 0 < Q)
    (hy : ∀ t ∈ Icc 0 T, Equal.y γ (x t) ≤ M)
    (hh : ∀ t ∈ Icc 0 T, |Recip.speed β γ p (x t)-1| ≤ Q)
    (hf : |Recip.filt a b γ (x 0)-Equal.y γ (x 0)| < M*Q/a)
    (hz : (x 0).2.2-Equal.y γ (x 0) < M*Q/γ)
    (hl : log (Equal.y γ (x 0))-log (x 0).2.2 < Q/γ) :
    ∀ t ∈ Icc 0 T, |Recip.filt a b γ (x t)-Equal.y γ (x t)| < M*Q/a ∧
      |Recip.r p (Equal.y γ (x t)) (x t).2.2-Equal.y γ (x t)| ≤ (1-p)*(M*Q/γ) := by
  obtain ⟨h₁,h₂,h₃,h₄⟩ := lag_controls o ha ha' hb hg hg' hM hQ
  have hP : ∀ t ∈ Icc 0 T, Equal.y γ (x t) ≤ M ∧ |Recip.speed β γ p (x t)-1| ≤ Q :=
    fun t ht => ⟨hy t ht,hh t ht⟩
  have hP' : ∀ t ∈ Icc 0 T, Equal.y γ (x t) ≤ M ∧ Recip.speed β γ p (x t)-1 ≤ Q :=
    fun t ht => ⟨hy t ht,(abs_le.mp (hh t ht)).2⟩
  have hf' : Equal.y γ (x 0)-Recip.filt a b γ (x 0) < M*Q/a := by
    linarith only [(abs_lt.mp hf).1]
  have hl' := mul_lt_mul_of_pos_left hl hM
  rw [← mul_div_assoc] at hl'
  intro t ht
  have h₅ := lag_on ha h₁ hP (abs_lt.mp hf).2 t ht
  have h₆ := lag_on ha h₂ hP' hf' t ht
  have h₇ := lag_on hg h₃ hP hz t ht
  have h₈ := lag_on hg h₄ hP' hl' t ht
  have hy' := Equal.y_pos γ (o.pos t ht.1).2
  have hz' := (o.pos t ht.1).2.2
  have hn := sub_nonneg.mpr hp'
  have hw : Equal.y γ (x t)*(log (Equal.y γ (x t))-log (x t).2.2) ≤ M*Q/γ := by
    rcases le_total (log (Equal.y γ (x t))-log (x t).2.2) 0 with h | h
    · exact (mul_nonpos_of_nonneg_of_nonpos hy'.le h).trans (div_pos (mul_pos hM hQ) hg).le
    exact (mul_le_mul_of_nonneg_right (hy t ht) h).trans h₈.le
  refine ⟨abs_lt.mpr ⟨by linarith only [h₆],h₅⟩,abs_le.mpr ⟨?_,?_⟩⟩
  · linarith only [r_log (p := p) hy' hz',mul_le_mul_of_nonneg_left hw hn]
  · exact (r_am hp hp' hy' hz').trans (mul_le_mul_of_nonneg_left h₇.le hn)

#print axioms weighted_lag_on
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real Set

/-- The two logarithmic face bounds are incompatible at positive amplitude. -/
lemma strict_log_face {U : ℝ} (hu : 0 < U) :
    1 - Real.exp (-U) < Real.log (1 + U) := by
  let F : ℝ → ℝ := fun x => log (1+x) + exp (-x)
  have hd (x : ℝ) (hx : 0 ≤ x) :
      HasDerivAt F (1/(1+x) - exp (-x)) x := by
    have hp : 0 < 1+x := add_pos_of_pos_of_nonneg one_pos hx
    apply ((((hasDerivAt_id' x).const_add 1).log hp.ne').add
      (hasDerivAt_id' x).neg.exp).congr_deriv
    simp only [Pi.neg_apply]
    ring
  have hm : StrictMonoOn F (Ici 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) ?_ ?_
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    intro x hx
    rw [interior_Ici, mem_Ioi] at hx
    rw [(hd x hx.le).deriv, sub_pos, exp_neg, one_div]
    apply (inv_lt_inv₀ (exp_pos x) (add_pos one_pos hx)).mpr
    rw [add_comm]
    exact add_one_lt_exp hx.ne'
  have h := hm (show (0 : ℝ) ∈ Ici 0 from mem_Ici.mpr le_rfl) (mem_Ici.mpr hu.le) hu
  apply sub_lt_iff_lt_add.mpr
  simpa [F] using h

/-- The final crossing from above before a point strictly below one. -/
lemma last_face {y : ℝ → ℝ} {s T : ℝ} (hc : ContinuousOn y (Set.Ici 0))
    (hs : 0 < s) (hst : s ≤ T) (hys : 1 < y s) (hyt : y T < 1) :
    ∃ t ∈ Set.Icc s T, y t = 1 ∧ ∀ v ∈ Set.Icc t T, y v ≤ 1 := by
  have hcont : ContinuousOn y (Icc s T) :=
    hc.mono fun _ h => hs.le.trans h.1
  let S := Icc s T ∩ y ⁻¹' ({1} : Set ℝ)
  have hclosed : IsClosed S :=
    hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton
  obtain ⟨r,hr,her⟩ := intermediate_value_Icc' hst hcont
    (show (1 : ℝ) ∈ Icc (y T) (y s) from ⟨hyt.le,hys.le⟩)
  have hmax : IsGreatest S (sSup S) :=
    hclosed.isGreatest_csSup ⟨r,hr,her⟩ ⟨T, fun _ h => h.1.2⟩
  have ht : y (sSup S) = 1 := hmax.1.2
  refine ⟨sSup S, hmax.1.1, ht, ?_⟩
  intro v hv
  by_contra! hbad
  have hsv := hmax.1.1.1.trans hv.1
  have hcv : ContinuousOn y (Icc v T) :=
    hcont.mono fun _ h => ⟨hsv.trans h.1, h.2⟩
  obtain ⟨u,hu,heu⟩ := intermediate_value_Icc' hv.2 hcv
    (show (1 : ℝ) ∈ Icc (y T) (y v) from ⟨hyt.le,hbad.le⟩)
  have huS : u ∈ S := ⟨⟨hsv.trans hu.1,hu.2⟩,heu⟩
  have hev : v = sSup S := le_antisymm (hu.1.trans (hmax.2 huS)) hv.1
  exact hbad.ne ((congrArg y hev).trans ht).symm

#print axioms strict_log_face
#print axioms last_face
end ReducedModel.Asymmetric

/- Bound the loss in log y on a positive-time interval during which y ≤ 1. -/
namespace ReducedModel.Asymmetric
open Real Set

variable {a γ k B U t₀ T : ℝ} {y h f z v : ℝ → ℝ}

private lemma descent_monotone {g w : ℝ → ℝ}
    (ht : 0 < t₀) (dg : ∀ t, 0 < t → HasDerivAt g (w t) t)
    (hs : ∀ t ∈ Icc t₀ T, 0 ≤ w t) : MonotoneOn g (Icc t₀ T) := by
  have hc : ContinuousOn g (Icc t₀ T) :=
    fun t hm => (dg t (ht.trans_le hm.1)).continuousAt.continuousWithinAt
  apply monotoneOn_of_hasDerivWithinAt_nonneg (f' := w) (convex_Icc _ _) hc
  · intro t hm
    rw [interior_Icc] at hm
    exact (dg t (ht.trans hm.1)).hasDerivWithinAt
  · intro t hm
    exact hs t (interior_subset hm)

/-- An upper differential bound suffices for the same exponential estimate
as an exact linear filter. -/
private lemma descent_filter (ha : 0 < a) (ht : 0 < t₀)
    (df : ∀ t, 0 < t → HasDerivAt f (v t) t)
    (hv : ∀ t, 0 < t → v t ≤ a*(y t-f t))
    (hf : f t₀ ≤ 1+U) (hu : 0 < U) (hy : ∀ t ∈ Icc t₀ T, y t ≤ 1) :
    ∀ t ∈ Icc t₀ T, max 0 (f t-1) ≤ U*exp (a*(t₀-t)) := by
  have hd : ∀ t, 0 < t → HasDerivAt (fun s => (1-f s)*exp (a*(s-t₀)))
      ((a*(1-f t)-v t)*exp (a*(t-t₀))) t := by
    intro t hp
    apply (((df t hp).const_sub 1).mul
      (((hasDerivAt_id' t).sub_const t₀).const_mul a).exp).congr_deriv
    ring
  have hm : MonotoneOn (fun s => (1-f s)*exp (a*(s-t₀))) (Icc t₀ T) := by
    refine descent_monotone (w := fun t => (a*(1-f t)-v t)*exp (a*(t-t₀))) ht hd ?_
    intro t hs
    apply mul_nonneg _ (exp_pos _).le
    exact sub_nonneg.mpr ((hv t (ht.trans_le hs.1)).trans
      (mul_le_mul_of_nonneg_left (sub_le_sub_right (hy t hs) _) ha.le))
  intro t hs
  have h := hm (left_mem_Icc.mpr (hs.1.trans hs.2)) hs hs.1
  change (1-f t₀)*exp (a*(t₀-t₀)) ≤ (1-f t)*exp (a*(t-t₀)) at h
  rw [sub_self,mul_zero,exp_zero,mul_one] at h
  refine max_le (mul_nonneg hu.le (exp_pos _).le) ?_
  apply le_of_mul_le_mul_right _ (exp_pos (a*(t-t₀)))
  rw [mul_assoc U,← exp_add,show a*(t₀-t)+a*(t-t₀) = 0 by ring,exp_zero,mul_one]
  linarith only [h,hf]

private lemma descent_weight (ha : 0 < a) (k U t₀ t : ℝ) :
    HasDerivAt (fun s => k/a*(U*exp (a*(t₀-s)))) (-(k*(U*exp (a*(t₀-t))))) t := by
  apply (((((hasDerivAt_id' t).const_sub t₀).const_mul a).exp.const_mul U).const_mul
    (k/a)).congr_deriv
  linarith only [congrArg (fun w => w*(U*exp (a*(t₀-t)))) (div_mul_cancel₀ k ha.ne')]

/-- During an excursion below one, only the initial excesses of the two
filters enter the bound. The endpoints may coincide. -/
theorem log_descent (ha : 0 < a) (hg : 0 < γ) (hk : 0 ≤ k) (hB : 0 ≤ B)
    (dy : ∀ t, 0 < t → HasDerivAt (fun s => log (y s)) (h t) t)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dz : ∀ t, 0 < t → HasDerivAt z (v t) t)
    (hv : ∀ t, 0 < t → v t ≤ γ*(y t-z t))
    (ht : 0 < t₀) (hT : t₀ ≤ T) (hf : f t₀ ≤ 1+U) (hz : z t₀ ≤ 1+U)
    (hu : 0 < U) (hy : ∀ s ∈ Icc t₀ T, y s ≤ 1)
    (hd : ∀ s ∈ Icc t₀ T, -(k*max 0 (f s-1)+B*max 0 (z s-1)) ≤ h s) :
    log (y t₀)-(k/a+B/γ)*U ≤ log (y T) := by
  have h₁ := descent_filter (v := fun t => a*(y t-f t)) ha ht df
    (fun _ _ => le_rfl) hf hu hy
  have h₂ := descent_filter hg ht dz hv hz hu hy
  let g := fun t => log (y t)-(k/a*(U*exp (a*(t₀-t)))+B/γ*(U*exp (γ*(t₀-t))))
  let w := fun t => h t+(k*(U*exp (a*(t₀-t)))+B*(U*exp (γ*(t₀-t))))
  have dg : ∀ t, 0 < t → HasDerivAt g (w t) t := by
    intro t hp
    apply ((dy t hp).sub ((descent_weight ha k U t₀ t).add
      (descent_weight hg B U t₀ t))).congr_deriv
    unfold w
    ring
  have hm : MonotoneOn g (Icc t₀ T) := by
    refine descent_monotone ht dg ?_
    intro t hs
    unfold w
    linarith only [hd t hs,mul_le_mul_of_nonneg_left (h₁ t hs) hk,
      mul_le_mul_of_nonneg_left (h₂ t hs) hB]
  calc
    log (y t₀)-(k/a+B/γ)*U = g t₀ := by
      simp only [g,sub_self,mul_zero,exp_zero,mul_one,add_mul]
    _ ≤ g T := hm (left_mem_Icc.mpr hT) (right_mem_Icc.mpr hT) hT
    _ ≤ log (y T) := by
      unfold g
      exact sub_le_self _ (by positivity)

#print axioms log_descent
end ReducedModel.Asymmetric

/- Upper comparison with an affine filter and a logarithmic filter.
The first gap is log y - f + 1, which needs no sign assumption on f. -/
namespace ReducedModel.Asymmetric.LogRates
open Real Filter TailInward

variable {a b β γ p d U V ε H : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
include w

private lemma high_speed (o : Recip.Orbit a b β γ p x)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hv : 0 < V) (he : 0 < ε) :
    ∀ᶠ t in atTop, Recip.speed β γ p (x t)-1 ≤ (d+β)*(V+ε)/(1-β) := by
  have hl := joint_lower o w.ha w.ha' w.hb w.hg
    ((show 1-(V+ε) < 1-V by linarith only [he]).trans_eq hm.symm)
  have hα := sub_pos.mpr w.hβ'
  have hH : 0 < (d+β)*(V+ε)/(1-β) :=
    div_pos (mul_pos (add_pos_of_pos_of_nonneg w.hd w.hβ) (add_pos hv he)) hα
  filter_upwards [eventually_gt_atTop (0 : ℝ), hl] with t ht h
  have hx := o.pos t ht.le
  have hr : 1-(V+ε) ≤ Recip.r p (Equal.y γ (x t)) (x t).2.2 :=
    (le_max_right (0 : ℝ) _).trans (r_lower w.hp w.hp' (le_max_left _ _)
      (max_le (Equal.y_pos γ hx.2).le h.1) (max_le hx.2.2.le h.2.2))
  apply le_of_mul_le_mul_left _ (hα.trans_le (w.denom hx))
  rw [w.multiplier hx]
  apply le_trans _ (mul_le_mul_of_nonneg_right (w.denom hx) hH.le)
  rw [mul_div_cancel₀ _ hα.ne']
  linarith only [congrArg (fun c => c*(V+ε)) w.hb',
    mul_le_mul_of_nonneg_left h.1 w.hb.le,
    mul_le_mul_of_nonneg_left h.2.1 (mul_pos (sub_pos.mpr w.ha') w.hd).le,
    mul_le_mul_of_nonneg_left hr w.hβ]

private lemma high_gaps (o : Recip.Orbit a b β γ p x) (he : 0 < ε)
    (hh : ∀ᶠ t in atTop, Recip.speed β γ p (x t)-1 ≤ H) :
    ∀ᶠ t in atTop,
      log (Equal.y γ (x t))-Recip.filt a b γ (x t)+1-H/a ≤ ε ∧
      log (Equal.y γ (x t))-log (x t).2.2-H/γ ≤ ε := by
  let y := fun t => Equal.y γ (x t)
  let z := fun t => (x t).2.2
  let f := fun t => Recip.filt a b γ (x t)
  let h := fun t => Recip.speed β γ p (x t)-1
  have hy (t : ℝ) (ht : 0 < t) : 0 < y t := Equal.y_pos γ (o.pos t ht.le).2
  have hz (t : ℝ) (ht : 0 < t) : 0 < z t := (o.pos t ht.le).2.2
  have dy (t : ℝ) (ht : 0 < t) : HasDerivAt (fun s => log (y s)) (h t) t := by
    apply ((o.dy t ht).log (hy t ht).ne').congr_deriv
    exact mul_div_cancel_left₀ _ (hy t ht).ne'
  have dz (t : ℝ) (ht : 0 < t) :
      HasDerivAt (fun s => log (z s)) (y t^γ/z t^γ-1) t := by
    apply ((o.dz t ht).log (hz t ht).ne').congr_deriv
    exact mul_div_cancel_left₀ _ (hz t ht).ne'
  have df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t :=
    affine_filter o w.ha w.ha' w.hb
  have hh' : ∀ᶠ t in atTop, h t ≤ H := hh
  apply Filter.Eventually.and
  · refine tail_upper (g := fun t => log (y t)-f t+1-H/a)
      (v := fun t => h t-a*(y t-f t))
      (fun t ht => (((dy t ht).sub (df t ht)).add_const 1).sub_const (H/a)) w.ha he ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ), hh'] with t ht h₀
    linarith only [h₀, mul_div_cancel₀ H w.ha.ne',
      mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (hy t ht)) w.ha.le]
  · refine tail_upper (g := fun t => log (y t)-log (z t)-H/γ)
      (v := fun t => h t-(y t^γ/z t^γ-1))
      (fun t ht => ((dy t ht).sub (dz t ht)).sub_const (H/γ)) w.hg he ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ), hh'] with t ht h₀
    have h₁ := rpow_pos_of_pos (hy t ht) γ
    have h₂ := rpow_pos_of_pos (hz t ht) γ
    have hl := log_le_sub_one_of_pos (div_pos h₁ h₂)
    rw [log_div h₁.ne' h₂.ne', log_rpow (hy t ht), log_rpow (hz t ht)] at hl
    linarith only [h₀, hl, mul_div_cancel₀ H w.hg.ne']

lemma high_drift {v : Triple} (hv : v ∈ orthant) (he : 0 < ε)
    (hf : log (Equal.y γ v)-Recip.filt a b γ v+1-H/a ≤ ε)
    (hz : log (Equal.y γ v)-log v.2.2-H/γ ≤ ε) :
    Recip.D β p (Equal.y γ v) v.2.2 * (Recip.speed β γ p v-1) ≤
      ((1-a)*d/a+β*(1-p)/γ)*H+(d+β)*(ε-log (Equal.y γ v)) := by
  have hy := Equal.y_pos γ hv.2
  have hr : log (Equal.y γ v)-(1-p)*(H/γ)-ε ≤ Recip.r p (Equal.y γ v) v.2.2-1 := by
    have h₁ := rpow_pos_of_pos hy p
    have h₂ := rpow_pos_of_pos hv.2.2 (1-p)
    have h₃ := log_le_sub_one_of_pos (mul_pos h₁ h₂)
    rw [log_mul h₁.ne' h₂.ne', log_rpow hy, log_rpow hv.2.2] at h₃
    unfold Recip.r
    linarith only [h₃, mul_le_mul_of_nonneg_left hz (sub_nonneg.mpr w.hp'),
      mul_nonneg w.hp he.le]
  rw [w.multiplier hv]
  have hi : ((1-a)*d/a+β*(1-p)/γ)*H =
      (1-a)*d*(H/a)+β*((1-p)*(H/γ)) := by ring
  rw [hi]
  linarith only [congrArg (fun c => c*log (Equal.y γ v)) w.hb',
    mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos hy) w.hb.le,
    mul_le_mul_of_nonneg_left hf (mul_pos (sub_pos.mpr w.ha') w.hd).le,
    mul_le_mul_of_nonneg_left hr w.hβ, mul_nonneg (mul_pos w.ha w.hd).le he.le]

theorem high (hsum : (1-a)*d/a+β*(1-p)/γ ≤ 1-β) (o : Recip.Orbit a b β γ p x)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hv : 0 < V) : Real.log (1+U) ≤ V := by
  by_contra! h
  let e := (log (1+U)-V)/4
  have he : 0 < e := div_pos (sub_pos.mpr h) (by norm_num)
  have hstrip : 0 < 1+U-exp (V+3*e) := by
    have h₁ : V+3*e < log (1+U) := by unfold e; linarith only [h]
    exact sub_pos.mpr ((exp_lt_exp.mpr h₁).trans_eq (exp_log (add_pos one_pos hu)))
  have hA := add_pos_of_pos_of_nonneg w.hd w.hβ
  have hH : 0 < (d+β)*(V+e)/(1-β) :=
    div_pos (mul_pos hA (add_pos hv he)) (sub_pos.mpr w.hβ')
  have hs : ((1-a)*d/a+β*(1-p)/γ)*((d+β)*(V+e)/(1-β)) ≤ (d+β)*(V+e) := by
    have hs' := mul_le_mul_of_nonneg_right hsum hH.le
    rwa [mul_div_cancel₀ _ (sub_pos.mpr w.hβ').ne'] at hs'
  have hgaps := w.high_gaps o he (w.high_speed o hm hv he)
  have htop := joint_upper o w.ha w.ha' w.hb w.hg
    (hM.trans_lt (show 1+U < 1+(U+1) by linarith))
  have hB := add_pos_of_pos_of_nonneg one_pos (mul_nonneg w.hβ (add_pos hu one_pos).le)
  have hη := div_pos (mul_pos hA he) hB
  refine TailInward.upper (y := fun t => Equal.y γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1)
    (fun t ht => Equal.y_pos γ (o.pos t ht.le).2) o.dy
    ((add_pos one_pos hu).trans_eq hM.symm) hstrip hη ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ), hgaps, htop] with t ht hg ht'
  intro hy
  rw [hM, sub_sub_cancel] at hy
  have hl := log_le_log (exp_pos _) hy
  rw [log_exp] at hl
  have hx := o.pos t ht.le
  have hD : Recip.D β p (Equal.y γ (x t)) (x t).2.2 ≤ 1+β*(U+1) := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left
      (r_upper w.hp w.hp' (Equal.y_pos γ hx.2) hx.2.2 ht'.1 ht'.2.2) w.hβ]
  apply le_of_mul_le_mul_left _ ((sub_pos.mpr w.hβ').trans_le (w.denom hx))
  linarith only [w.high_drift hx he hg.1 hg.2, hs,
    mul_le_mul_of_nonneg_left hl hA.le, mul_le_mul_of_nonneg_right hD hη.le,
    div_mul_cancel₀ ((d+β)*e) hB.ne']

#print axioms high
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel.Asymmetric.LogRates
open Real Set Filter Topology TailInward
variable {a b β γ p d U : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
include w

lemma low_drift {v : Triple} (hx : v ∈ orthant) (hy : Equal.y γ v ≤ 1) :
    -((1-a)*d*max 0 (Recip.filt a b γ v-1)+β*(1-p)*max 0 (v.2.2-1)) ≤
      Recip.speed β γ p v-1 := by
  have hk := (mul_pos (sub_pos.mpr w.ha') w.hd).le
  have hB := mul_nonneg w.hβ (sub_nonneg.mpr w.hp')
  have hf := mul_le_mul_of_nonneg_left (le_max_right (0:ℝ) (Recip.filt a b γ v-1)) hk
  have hz := mul_le_mul_of_nonneg_left (le_max_right (0:ℝ) (v.2.2-1)) hB
  have hn := mul_nonneg hB (le_max_left (0:ℝ) (v.2.2-1))
  have hn' := mul_nonneg hk (le_max_left (0:ℝ) (Recip.filt a b γ v-1))
  have hy' := mul_nonneg w.hb.le (sub_nonneg.mpr hy)
  have hD := (sub_pos.mpr w.hβ').trans_le (w.denom hx)
  rcases le_total 1 (Recip.D β p (Equal.y γ v) v.2.2) with h | h
  · have hr : Recip.r p (Equal.y γ v) v.2.2-1 ≤ (1-p)*(v.2.2-1) := by
      linarith only [r_am w.hp w.hp' (Equal.y_pos γ hx.2) hx.2.2,
        mul_nonneg w.hp (sub_nonneg.mpr hy)]
    apply le_of_mul_le_mul_left _ hD
    rw [w.multiplier hx]
    linarith only [mul_le_mul_of_nonneg_right h (add_nonneg hn' hn),hf,hz,hy',
      mul_le_mul_of_nonneg_left hr w.hβ]
  · have hv : v.1 ≤ Recip.speed β γ p v :=
      (le_div_iff₀ hD).mpr (mul_le_of_le_one_right hx.1.le h)
    have hv' := w.state v
    unfold affine at hv'
    linarith only [hv,hv',hy',hf,hn]

variable (o : Recip.Orbit a b β γ p x)
include o

theorem low (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hu : 0 < U) : exp (-U) ≤ liminf (fun t => Equal.y γ (x t)) atTop := by
  suffices exp (-(U+0)) ≤ liminf (fun t => Equal.y γ (x t)) atTop by simpa using this
  refine compare_zero (F := fun e => exp (-(U+e)))
    (G := fun _ => liminf (fun t => Equal.y γ (x t)) atTop)
    (by fun_prop) continuousAt_const ?_
  filter_upwards [self_mem_nhdsWithin] with e he
  change 0 < e at he
  have hj := joint_upper o w.ha w.ha' w.hb w.hg
    (hM.trans_lt (show 1+U < 1+(U+e) by linarith only [he]))
  obtain ⟨t₀,ht₀⟩ := eventually_atTop.mp hj
  have hex : ∃ s, 0 < s ∧ t₀ ≤ s ∧ 1 < Equal.y γ (x s) := by
    by_contra! h
    have h₁ : ∀ᶠ t in atTop, Equal.y γ (x t) ≤ 1 := by
      filter_upwards [eventually_gt_atTop (0:ℝ),eventually_ge_atTop t₀] with t ht ht'
      exact h t ht ht'
    have h₂ := limsup_le_of_le (lower_bounded_y o).isCoboundedUnder_le h₁
    linarith only [h₂,hM,hu]
  obtain ⟨s,hs,hs₀,hys⟩ := hex
  apply le_liminf_of_le (bounded_y o w.ha w.ha' w.hb).isCoboundedUnder_ge
  filter_upwards [eventually_ge_atTop s] with T hT
  rcases le_or_gt 1 (Equal.y γ (x T)) with hyt | hyt
  · exact (exp_le_one_iff.mpr (neg_nonpos.mpr (add_pos hu he).le)).trans hyt
  have cy : ContinuousOn (fun t => Equal.y γ (x t)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  obtain ⟨t,ht,heq,hle⟩ := last_face cy hs hT hys hyt
  have hbnd := ht₀ t (hs₀.trans ht.1)
  have hh := log_descent (y := fun t => Equal.y γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1)
    (f := fun t => Recip.filt a b γ (x t)) (z := fun t => (x t).2.2)
    (v := fun t => (x t).2.2*(Equal.y γ (x t)^γ/(x t).2.2^γ-1))
    w.ha w.hg (mul_pos (sub_pos.mpr w.ha') w.hd).le
    (mul_nonneg w.hβ (sub_nonneg.mpr w.hp'))
    (fun u hu => by
      have hy := Equal.y_pos γ (o.pos u hu.le).2
      apply ((o.dy u hu).log hy.ne').congr_deriv
      exact mul_div_cancel_left₀ _ hy.ne')
    (affine_filter o w.ha w.ha' w.hb) o.dz
    (fun u hu => lag_concave (Equal.y_pos γ (o.pos u hu.le).2)
      (o.pos u hu.le).2.2 w.hg w.hg')
    (hs.trans_le ht.1) ht.2 hbnd.2.1 hbnd.2.2 (add_pos hu he) hle
    (fun u hu => w.low_drift (o.pos u ((hs.le.trans ht.1).trans hu.1)) (hle u hu))
  rw [heq, log_one] at hh
  refine le_trans (exp_le_exp.mpr ?_) (exp_log (Equal.y_pos γ (o.pos T (hs.le.trans hT)).2)).le
  linarith only [hh,mul_le_mul_of_nonneg_right w.hsmall
    (add_pos hu he).le]

theorem y_tends (hsum : (1-a)*d/a+β*(1-p)/γ ≤ 1-β) : Tendsto (fun t => Equal.y γ (x t)) atTop (𝓝 1) := by
  let M := limsup (fun t => Equal.y γ (x t)) atTop
  let m := liminf (fun t => Equal.y γ (x t)) atTop
  have hm : m = 1-(1-m) := (sub_sub_cancel _ _).symm
  have hM : M = 1+(M-1) := by ring
  have hsup : M ≤ 1 := by
    by_contra! h
    have hu := sub_pos.mpr h
    have hv : 0 < 1-m := sub_pos.mpr (lt_of_not_ge (w.oneSideHigh o hM hu))
    have hh := w.high hsum o hM hm hu hv
    have hl : exp (-(M-1)) ≤ m := w.low o hM hu
    linarith only [hh,hl,strict_log_face hu]
  have hinf : 1 ≤ m := le_of_not_gt (fun h => w.oneSideLow o hm (sub_pos.mpr h) hsup)
  exact tendsto_of_le_liminf_of_limsup_le hinf hsup (bounded_y o w.ha w.ha' w.hb) (lower_bounded_y o)

omit o in
theorem attracts (hsum : (1-a)*d/a+β*(1-p)/γ ≤ 1-β) : Attracts (Recip.Orbit a b β γ p) unitState :=
  w.attracts_of_y (fun _ o => w.y_tends o hsum)

#print axioms low
#print axioms y_tends
#print axioms attracts
end ReducedModel.Asymmetric.LogRates

/- A first exit of y from a small symmetric interval would contradict
the finite-interval bounds on both filter errors. -/
namespace ReducedModel.Asymmetric.LogRates
open Real Set Filter Topology

variable {a b β γ p d V : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
include w

lemma start_lag (hv : 0 < V) (hv' : V < 1) :
    ∃ r : ℝ, 0 < r ∧ ∀ v, dist v unitState < r →
      Wide.InBand a b γ V v ∧
      |Recip.filt a b γ v-Equal.y γ v| < (1+V)*localCap d β V/a ∧
      v.2.2-Equal.y γ v < (1+V)*localCap d β V/γ ∧
      log (Equal.y γ v)-log v.2.2 < localCap d β V/γ := by
  have hd : unitState ∈ Equal.domain := ⟨one_pos, one_pos⟩
  have cy := Equal.y_at γ hd
  have cf := Recip.filt_at a b γ hd
  have cz : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have hy : Equal.y γ unitState = 1 := by simp [Equal.y, unitState]
  have hf : Recip.filt a b γ unitState = 1 := by
    simp [Recip.filt, Equal.S, Equal.y, unitState]
  have hz : unitState.2.2 = 1 := rfl
  have hQ := w.cap_pos hv hv'
  have h₁ : |Recip.filt a b γ unitState-Equal.y γ unitState| < (1+V)*localCap d β V/a := by
    rw [hf, hy, sub_self, abs_zero]
    exact div_pos (mul_pos (add_pos one_pos hv) hQ) w.ha
  have h₂ : unitState.2.2-Equal.y γ unitState < (1+V)*localCap d β V/γ := by
    rw [hz, hy, sub_self]
    exact div_pos (mul_pos (add_pos one_pos hv) hQ) w.hg
  have h₃ : log (Equal.y γ unitState)-log unitState.2.2 < localCap d β V/γ := by
    rw [hy, hz, sub_self]
    exact div_pos hQ w.hg
  have cl := (cy.log (Equal.y_pos γ hd).ne').sub (cz.log hd.2.ne')
  have hs : ∀ᶠ v in 𝓝 unitState,
      |Recip.filt a b γ v-Equal.y γ v| < (1+V)*localCap d β V/a ∧
      v.2.2-Equal.y γ v < (1+V)*localCap d β V/γ ∧
      log (Equal.y γ v)-log v.2.2 < localCap d β V/γ := by
    filter_upwards [(cf.sub cy).abs.eventually (gt_mem_nhds h₁),
      (cz.sub cy).eventually (gt_mem_nhds h₂), cl.eventually (gt_mem_nhds h₃)]
      with v h1 h2 h3
    exact ⟨h1, h2, h3⟩
  obtain ⟨r, hr, hstart⟩ := Wide.start a b γ hv
  obtain ⟨s, hs', hlag⟩ := Metric.eventually_nhds_iff.mp hs
  refine ⟨min r s, lt_min hr hs', ?_⟩
  intro v h
  exact ⟨hstart v (lt_min_iff.mp h).1, hlag (lt_min_iff.mp h).2⟩

lemma tube_spare (hv : 0 < V) (hV : V < β) (hscale : 2*V < 1-((1-a)*d/a+β*(1-p)/γ)) :
    (1-a)*d*((1+V)*localCap d β V/a)+β*((1-p)*((1+V)*localCap d β V/γ)) < (d+β)*V := by
  have hv' := hV.trans w.hβ'
  have hQ := w.cap_pos hv hv'
  have hs : (1+V)*((1-a)*d/a+β*(1-p)/γ) < 1-β*V := by
    linarith only [hscale,mul_le_mul_of_nonneg_left w.hsmall hv.le,mul_lt_mul_of_pos_right w.hβ' hv]
  calc
    _ = ((1+V)*((1-a)*d/a+β*(1-p)/γ))*localCap d β V := by ring
    _ < (1-β*V)*localCap d β V := mul_lt_mul_of_pos_right hs hQ
    _ = (d+β)*V := mul_div_cancel₀ _ (H_den w.hβ w.hβ' hv'.le).ne'

lemma tube_drift (hv : 0 < V) (hV : V < β) (hscale : 2*V < 1-((1-a)*d/a+β*(1-p)/γ)) {v : Triple} (hx : v ∈ orthant)
    (hf : |Recip.filt a b γ v-Equal.y γ v| < (1+V)*localCap d β V/a)
    (hr : |Recip.r p (Equal.y γ v) v.2.2-Equal.y γ v| ≤ (1-p)*((1+V)*localCap d β V/γ)) :
    (Equal.y γ v = 1-V → 0 < Equal.y γ v * (Recip.speed β γ p v-1)) ∧
    (Equal.y γ v = 1+V → Equal.y γ v * (Recip.speed β γ p v-1) < 0) := by
  have hsp := w.tube_spare hv hV hscale
  have hD := (sub_pos.mpr w.hβ').trans_le (w.denom hx)
  have hy := Equal.y_pos γ hx.2
  have hk := mul_pos (sub_pos.mpr w.ha') w.hd
  have hb : b*(Equal.y γ v-1) = a*d*(Equal.y γ v-1) := by rw [w.hb']
  have hm := w.multiplier hx
  constructor
  · intro he
    apply mul_pos hy
    apply pos_of_mul_pos_right _ hD.le
    linarith only [hm,hb,hsp,congrArg (fun u => (d+β)*(u-1)) he,
      mul_le_mul_of_nonneg_left (abs_lt.mp hf).2.le hk.le,
      mul_le_mul_of_nonneg_left (abs_le.mp hr).2 w.hβ]
  · intro he
    apply mul_neg_of_pos_of_neg hy
    apply neg_of_mul_neg_right _ hD.le
    linarith only [hm,hb,hsp,congrArg (fun u => (d+β)*(u-1)) he,
      mul_le_mul_of_nonneg_left (abs_lt.mp hf).1.le hk.le,
      mul_le_mul_of_nonneg_left (abs_le.mp hr).1 w.hβ]

theorem stay (o : Recip.Orbit a b β γ p x) (hv : 0 < V) (hV : V < β) (hscale : 2*V < 1-((1-a)*d/a+β*(1-p)/γ))
    (hi : Wide.InBand a b γ V (x 0))
    (hf : |Recip.filt a b γ (x 0)-Equal.y γ (x 0)| < (1+V)*localCap d β V/a)
    (hz : (x 0).2.2-Equal.y γ (x 0) < (1+V)*localCap d β V/γ)
    (hl : log (Equal.y γ (x 0))-log (x 0).2.2 < localCap d β V/γ) :
    ∀ t ≥ 0, Wide.InBand a b γ V (x t) := by
  have hv' := hV.trans w.hβ'
  have cy : ContinuousOn (fun s => Equal.y γ (x s)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have habs (u : ℝ) (hu : u ∈ Icc (1-V) (1+V)) : |u-1| ≤ V := by
    rw [abs_le]
    constructor <;> linarith only [hu.1, hu.2]
  have h : ∀ t ≥ 0, Equal.y γ (x t) ∈ Ioo (1-V) (1+V) := by
    refine tube_exit cy o.dy hi.1 ?_
    intro t ht hy
    have he : t ∈ Icc 0 t := ⟨ht.le, le_rfl⟩
    have hfil := w.two_filters o hv' hi hy
    have hM : ∀ s ∈ Icc 0 t, Equal.y γ (x s) ≤ 1+V := fun s hs => (hy s hs).2
    have hcap : ∀ s ∈ Icc 0 t, |Recip.speed β γ p (x s)-1| ≤ localCap d β V := by
      intro s hs
      obtain ⟨hfs, hzs⟩ := hfil s hs
      exact w.cap (o.pos s hs.1) hv hv' (habs _ (hy s hs))
        (habs _ (Ioo_subset_Icc_self hfs)) (habs _ (Ioo_subset_Icc_self hzs))
    obtain ⟨hf', hr⟩ := weighted_lag_on o w.ha w.ha' w.hb w.hg w.hg' w.hp w.hp'
      (add_pos one_pos hv) (w.cap_pos hv hv') hM hcap hf hz hl t he
    exact w.tube_drift hv hV hscale (o.pos t ht.le) hf' hr
  intro t ht
  have he : t ∈ Icc 0 t := ⟨ht, le_rfl⟩
  have hy : ∀ s ∈ Icc 0 t, Equal.y γ (x s) ∈ Icc (1-V) (1+V) :=
    fun s hs => Ioo_subset_Icc_self (h s hs.1)
  exact ⟨h t ht, w.two_filters o hv' hi hy t he⟩

theorem stable (hstrict : (1-a)*d/a+β*(1-p)/γ < 1) : Stable (Recip.Orbit a b β γ p) unitState := by
  intro ε hε
  obtain ⟨δ, hδ, close⟩ := w.recover_close hε
  obtain ⟨V,hv,hsmall⟩ := exists_between (lt_min (lt_min w.hβp hδ)
    (half_pos (sub_pos.mpr hstrict)))
  obtain ⟨hβV,hV⟩ := lt_min_iff.mp (lt_min_iff.mp hsmall).1
  have hscale := (lt_min_iff.mp hsmall).2
  obtain ⟨r, hr, hstart⟩ := w.start_lag hv (hβV.trans w.hβ')
  refine ⟨r, hr, ?_⟩
  intro x o hi t ht
  have hbnd (s : ℝ) (hs : s ∈ Ioo (1-V) (1+V)) : dist s 1 < δ := by
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith only [hs.1, hs.2, hV]
  obtain ⟨h0, hf0, hz0, hl0⟩ := hstart _ hi
  obtain ⟨hy, hf, hz⟩ := w.stay o hv hβV (by linarith only [hscale]) h0 hf0 hz0 hl0 t ht
  exact close (x t) (o.pos t ht) (hbnd _ hy) (hbnd _ hf) (hbnd _ hz)

#print axioms start_lag
#print axioms tube_spare
#print axioms tube_drift
#print axioms stay
#print axioms stable
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel
open Filter Topology
noncomputable section

def logCondition (a b β γ p : ℝ) : Prop :=
  a < 1 ∧ γ ≤ 1 ∧ (1-a)*(b/a)/a+β*(1-p)/γ ≤ 1-β

variable {l δ μ τ h γ p : ℝ}

/-- Transfer the comparison to the original variables for every positive
γ and nonnegative p. The high-power theorem covers p ≥ 1. -/
theorem global_log (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : logCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases le_total 1 p with hp₁ | hp₁
  · exact global_high_power hl hδ hμ hτ hh hγ hr hp₁
  rcases hh.eq_or_lt with h0 | hpos
  · exact stability_uniform hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inl h0.symm))
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hβ : 0 ≤ 1-1/(1+h*z) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hz.le)))
  have hβ' : 1-1/(1+h*z) < 1 := sub_lt_self _ (by positivity)
  have hβp : 0 < 1-1/(1+h*z) :=
    sub_pos.mpr ((div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hpos hz)))
  have ha := div_pos hδ hμ
  have hb := div_pos hq hv
  have w : Asymmetric.LogRates (δ/μ) (z/v) (1-1/(1+h*z)) γ p ((z/v)/(δ/μ)) :=
    ⟨ha,hbound.1,hb,hβ,hβ',hγ,hp,hp₁,div_pos hb ha,rfl,hbound.2.1,hβp,
      hbound.2.2.trans (sub_le_self 1 hβ)⟩
  have hu : recover v z unitState = (v,1,z) := by simp [recover,unitState]
  have hn : normalize v z (v,1,z) = unitState := by
    simp [normalize,unitState,show v ≠ 0 from hv.ne',hz.ne']
  constructor
  · intro ε hε
    obtain ⟨η,hη,hrec⟩ := Metric.continuousAt_iff.mp
      ((recover_cont v z).continuousAt (x := unitState)) ε hε
    obtain ⟨d,hd,hstable⟩ := w.stable (lt_of_le_of_lt hbound.2.2 (sub_lt_self _ hβp)) η hη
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
    have h₁ := (w.attracts hbound.2.2 _ (Recip.scaled_orbit hx hγ hμ hv hq hh he₁ he₂)).comp ht
    have h₂ := (recover_cont v z).continuousAt.tendsto.comp h₁
    have hv' : 0 < v := hv
    change Tendsto x atTop (𝓝 (v,1,z))
    change Tendsto (fun t => recover v z (scaled μ v z x (μ*t))) atTop
      (𝓝 (recover v z unitState)) at h₂
    simpa only [hu, recover_scaled hμ hv' hz] using h₂

/-- The previous alternatives and a logarithmic criterion. -/
theorem stability_log (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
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
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      logCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hs : logCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p
  · exact global_log hl hδ hμ hτ hh hγ hp hr hs
  exact stability_wide hl hδ hμ hτ hh hγ hp hr (by tauto)


#print axioms global_log
#check stability_log
#print axioms stability_log
end
end ReducedModel

namespace ReducedModel
variable {l δ μ τ h γ p a b β r : ℝ}

lemma threshold_to_log (ha : 0 < a) (ha' : a < 1) (hb : 0 < b)
    (hβ : 0 ≤ β) (hg : 0 < γ) (hg' : γ ≤ 1)
    (hid : b/a+β = (r-1)*(1-β)) (hr : 1 < r)
    (h₁ : (1-a)*(r-1) ≤ a) (h₂ : (1-p)*(r-1) ≤ γ) :
    logCondition a b β γ p := by
  have hd := div_pos hb ha
  have hf : (1-a)*(b/a)/a*(r-1) ≤ b/a := by
    rw [div_mul_eq_mul_div]
    apply (div_le_iff₀ ha).mpr
    linarith only [mul_le_mul_of_nonneg_left h₁ hd.le]
  have hz : β*(1-p)/γ*(r-1) ≤ β := by
    rw [div_mul_eq_mul_div]
    apply (div_le_iff₀ hg).mpr
    linarith only [mul_le_mul_of_nonneg_left h₂ hβ]
  refine ⟨ha',hg',?_⟩
  apply le_of_mul_le_mul_right _ (sub_pos.mpr hr)
  linarith only [hf,hz,hid]

/-- A threshold taking account of both weights. -/
theorem stability_log_weighted (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (h₁ : (1-δ/μ)*(l*τ/(δ*μ)-1) ≤ δ/μ)
    (h₂ : (1-p)*(l*τ/(δ*μ)-1) ≤ γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases le_or_gt 1 (δ/μ) with ha | ha
  · apply stability_uniform hl hδ hμ hτ hh hγ hp hr
    exact Or.inr (Or.inr ((min_le_left _ _).trans
      (((div_le_one (add_pos one_pos hγ)).mpr (le_add_of_nonneg_right hγ.le)).trans ha)))
  rcases le_or_gt 1 γ with hg | hg
  · exact stability_uniform hl hδ hμ hτ hh hγ hp hr (Or.inl (by linarith only [hg,hp]))
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hv' : 0 < v := hv
  have hβ : 0 ≤ 1-1/(1+h*z) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hz.le)))
  have he : 1+h*z = τ*v/μ := by
    apply (eq_div_iff hμ.ne').mpr
    change τ*v = μ*(1+h*z) at he₂
    rw [mul_comm,he₂]
  have hid : l*τ/(δ*μ) = (1+z/v/(δ/μ))*(1+h*z) := by
    change l = δ*v+μ*z at he₁
    rw [he₁,he]
    field_simp
  apply global_log hl hδ hμ hτ hh hγ hp hr
  refine threshold_to_log (div_pos hδ hμ) ha (div_pos hz hv') hβ hγ hg.le ?_ hr h₁ h₂
  rw [hid,sub_sub_cancel]
  have hd : 0 < 1+h*z := by positivity
  field_simp
  ring

/-- A closed interval above one, independent of p and saturation. -/
theorem stability_log_threshold (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hn : l*τ/(δ*μ) ≤ 1+min (δ/μ) γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  have h := sub_pos.mpr hr
  apply stability_log_weighted hl hδ hμ hτ hh hγ hp hr
  · linarith only [hn,min_le_left (δ/μ) γ,mul_pos (div_pos hδ hμ) h]
  · linarith only [hn,min_le_right (δ/μ) γ,mul_nonneg hp h.le]

theorem log_example :
    let sol := Forward (90001/900000) (1/10) 1 (10000/9901) (89100000/9901) (1/100) 0
    Stable sol (1,1,1/900000) ∧ Attracts sol (1,1,1/900000) := by
  have h := global_log (l := 90001/900000) (δ := 1/10) (μ := 1)
    (τ := 10000/9901) (h := 89100000/9901) (γ := 1/100) (p := 0)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num [logCondition,bridgeV,bridgeQ])
  have hc : center (90001/900000) (1/10) 1 (10000/9901) (89100000/9901) =
      (1,1,1/900000) := by norm_num [center,bridgeQ,bridgeV]
  rw [hc] at h
  exact h

theorem log_separation :
    logCondition (1/10) (1/900000) (99/10000) (1/100) 0 ∧
    ¬ (1 ≤ (0:ℝ)+1/100 ∨ (89100000:ℝ)/9901 = 0 ∨
      min (1/(1+1/100)) (Slower.cutoff (1/900000) (1/100)) ≤ 1/10 ∨
      boxCondition (1/10) (1/900000) (99/10000) (1/100) ∨
      quarterCondition (1/10) (1/900000) (99/10000) (1/100) ∨
      squareCondition (1/10) (1/900000) (99/10000) ∨
      wideCondition (1/10) (1/900000) (99/10000)) := by
  have hs := square_separation (a := 1/10) (b := 1/900000) (γ := 1/100)
    (h := 89100000/9901) (p := 0) (β := 99/10000)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h₁ : ¬squareCondition (1/10) (1/900000) (99/10000) := by norm_num [squareCondition]
  have h₂ : ¬wideCondition (1/10) (1/900000) (99/10000) := by norm_num [wideCondition]
  exact ⟨by norm_num [logCondition],by tauto⟩

#print axioms threshold_to_log
#print axioms stability_log_weighted
#check stability_log_threshold
#print axioms stability_log_threshold
#print axioms log_example
#print axioms log_separation
end ReducedModel
