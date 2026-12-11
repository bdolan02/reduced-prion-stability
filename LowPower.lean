import Attraction
import Below

/- Strict Lyapunov certificate for 0 ≤ p < 1, p + γ ≥ 1.
The state is (x,w,z). The fourth quantity y is determined by w and z. -/
namespace ReducedModel
open Real Set
noncomputable section

abbrev Triple := ℝ × ℝ × ℝ
def orthant : Set Triple := {q | 0 < q.1 ∧ 0 < q.2.1 ∧ 0 < q.2.2}
def unitState : Triple := (1,1,1)
def coord (s t : ℝ) (q : Triple) := q.2.2 * q.2.1 ^ t * q.2.1 ^ s
def value (b α s t : ℝ) (q : Triple) :=
  energy b α s t q.1 (coord s t q) q.2.1 q.2.2
def rate (a b α s t : ℝ) (q : Triple) :=
  pairing a b α s t q.1 q.2.1 q.2.2

variable {a b α s t : ℝ} {q : Triple}

lemma coord_pos (s t : ℝ) (h : q ∈ orthant) : 0 < coord s t q :=
  mul_pos (mul_pos h.2.2 (rpow_pos_of_pos h.2.1 _)) (rpow_pos_of_pos h.2.1 _)

lemma L_nonneg {x : ℝ} (h : 0 < x) : 0 ≤ L x := sub_nonneg.mpr (log_le_sub_one_of_pos h)

lemma L_pos {x : ℝ} (h : 0 < x) (hn : x ≠ 1) : 0 < L x :=
  sub_pos.mpr (log_lt_sub_one_of_pos h hn)

lemma mixed_nonneg (h : q ∈ orthant) (hs : 0 < s) (ht : 0 ≤ t) :
    0 ≤ coord s t q - q.2.2 - (s+t) * (q.2.2 * B t q.2.1) := by
  have hw := h.2.1
  have h₁ : t * B t q.2.1 = q.2.1 ^ t - 1 := by
    by_cases h0 : t = 0
    · simp [h0]
    · simp only [B, if_neg h0]
      field_simp
  have h₂ := log_le_sub_one_of_pos (rpow_pos_of_pos hw s)
  rw [log_rpow hw] at h₂
  have h₃ := mul_le_mul_of_nonneg_left (bounds hw ht).2 hs.le
  have h₄ := mul_le_mul_of_nonneg_left h₂ (rpow_pos_of_pos hw t).le
  have h₅ : 0 ≤ q.2.1 ^ t * q.2.1 ^ s - 1 - (s+t)*B t q.2.1 := by
    linarith only [h₁, h₃, h₄]
  unfold coord
  linarith only [mul_nonneg h.2.2.le h₅]

lemma value_lower (h : q ∈ orthant) (hα : α < 1) (hs : 0 < s) (ht : 0 ≤ t) :
    L q.1 / b + α * L (coord s t q) + (1 - α)*s*L q.2.2 ≤ value b α s t q := by
  unfold value energy
  linarith only [mul_nonneg (sub_nonneg.mpr hα.le) (mixed_nonneg h hs ht)]

def restore (s t : ℝ) (v : Triple) : Triple :=
  (v.1, (v.2.1/v.2.2) ^ (t+s)⁻¹, v.2.2)

lemma restore_coord (h : q ∈ orthant) (hs : 0 < s) (ht : 0 ≤ t) :
    restore s t (q.1, coord s t q, q.2.2) = q := by
  have he : coord s t q / q.2.2 = q.2.1 ^ (t+s) := by
    rw [rpow_add h.2.1, div_eq_iff h.2.2.ne']
    unfold coord
    ring
  have hts : 0 < t+s := add_pos_of_nonneg_of_pos ht hs
  simp only [restore, he, Real.rpow_rpow_inv h.2.1.le hts.ne']

lemma value_pos (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hs : 0 < s) (ht : 0 ≤ t)
    (h : q ∈ orthant) (hne : q ≠ unitState) : 0 < value b α s t q := by
  apply lt_of_lt_of_le _ (value_lower h hα' hs ht)
  have hx := div_nonneg (L_nonneg h.1) hb.le
  have hy := mul_nonneg hα.le (L_nonneg (coord_pos s t h))
  have hz' := mul_pos (sub_pos.mpr hα') hs
  have hz := mul_nonneg hz'.le (L_nonneg h.2.2)
  by_cases x : q.1 = 1
  · by_cases y : coord s t q = 1
    · have z : q.2.2 ≠ 1 := by
        intro z
        apply hne
        have he := restore_coord h hs ht
        rw [x,y,z] at he
        simpa [restore, unitState] using he.symm
      exact add_pos_of_nonneg_of_pos (add_nonneg hx hy) (mul_pos hz' (L_pos h.2.2 z))
    · exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos hx
        (mul_pos hα (L_pos (coord_pos s t h) y))) hz
  · exact add_pos_of_pos_of_nonneg
      (add_pos_of_pos_of_nonneg (div_pos (L_pos h.1 x) hb) hy) hz

/-- A closed interval inside the positive axis containing a scalar sublevel. -/
def box (C : ℝ) := Icc (exp (-C-1)) (2*(C+log 2))

lemma L_box {u C : ℝ} (hu : 0 < u) (hc : L u ≤ C) : u ∈ box C := by
  unfold L at hc
  constructor
  · rw [← log_le_log_iff (exp_pos _) hu, log_exp]
    linarith
  · have ht := log_le_sub_one_of_pos (show 0 < u/2 by positivity)
    rw [log_div hu.ne' (by norm_num)] at ht
    linarith

lemma continuous_restore (s t : ℝ) : ContinuousOn (restore s t) orthant := by
  intro v hv
  have hq : 0 < v.2.1 / v.2.2 := div_pos hv.2.1 hv.2.2
  have hy : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  exact (continuousAt_fst.prodMk
    (((hy.div hz hv.2.2.ne').rpow_const (Or.inl hq.ne')).prodMk hz)).continuousWithinAt

lemma value_trap (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hs : 0 < s) (ht : 0 ≤ t)
    (C : ℝ) : ∃ K : Set Triple, IsCompact K ∧ K ⊆ orthant ∧
      ∀ q ∈ orthant, value b α s t q ≤ C → q ∈ K := by
  let A : Set Triple := box (C*b) ×ˢ box (C/α) ×ˢ box (C/((1-α)*s))
  have hA : IsCompact A := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have hin : A ⊆ orthant := by
    intro v hv
    exact ⟨(exp_pos _).trans_le hv.1.1, (exp_pos _).trans_le hv.2.1.1,
      (exp_pos _).trans_le hv.2.2.1⟩
  refine ⟨restore s t '' A, hA.image_of_continuousOn ((continuous_restore s t).mono hin), ?_, ?_⟩
  · rintro _ ⟨v,hv,rfl⟩
    have h := hin hv
    exact ⟨h.1, rpow_pos_of_pos (div_pos h.2.1 h.2.2) _, h.2.2⟩
  · intro v hv hc
    have hx := div_nonneg (L_nonneg hv.1) hb.le
    have hy := mul_nonneg hα.le (L_nonneg (coord_pos s t hv))
    have hz' := mul_pos (sub_pos.mpr hα') hs
    have hz := mul_nonneg hz'.le (L_nonneg hv.2.2)
    have hsum := (value_lower hv hα' hs ht).trans hc
    refine ⟨(v.1, coord s t v, v.2.2), ⟨?_, ?_, ?_⟩, restore_coord hv hs ht⟩
    · exact L_box hv.1 ((div_le_iff₀ hb).mp (by linarith only [hsum, hy, hz]))
    · exact L_box (coord_pos s t hv) ((le_div_iff₀ hα).mpr (by linarith only [hsum, hx, hz]))
    · exact L_box hv.2.2 ((le_div_iff₀ hz').mpr (by linarith only [hsum, hx, hy]))

lemma B_continuous {w : ℝ} (t : ℝ) (hw : 0 < w) : ContinuousAt (B t) w := by
  change ContinuousAt (fun x => B t x) w
  by_cases ht : t = 0
  · simp only [B, ht, if_true]
    exact continuousAt_log hw.ne'
  · simp only [B, if_neg ht]
    exact ((continuousAt_id.rpow_const (Or.inl hw.ne')).sub_const _).div_const t

lemma coord_continuous (s t : ℝ) (h : q ∈ orthant) : ContinuousAt (coord s t) q := by
  have hw : ContinuousAt (fun v : Triple => v.2.1) q := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun v : Triple => v.2.2) q := continuous_snd.snd.continuousAt
  exact (hz.mul (hw.rpow_const (Or.inl h.2.1.ne'))).mul (hw.rpow_const (Or.inl h.2.1.ne'))

lemma value_continuous (b α s t : ℝ) : ContinuousOn (value b α s t) orthant := by
  intro v hv
  have hx : ContinuousAt (fun q : Triple => q.1) v := continuous_fst.continuousAt
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  have hy := coord_continuous s t hv
  have hB := (B_continuous t hv.2.1).comp (f := fun q : Triple => q.2.1) hw
  have h₁ := ((hx.sub_const 1).sub (hx.log hv.1.ne')).div_const b
  have h₂ := ((hy.sub_const 1).sub (hy.log (coord_pos s t hv).ne')).const_mul α
  have h₃ := ((((hz.sub_const 1).sub (hz.log hv.2.2.ne')).const_mul s).add hy).sub hz
  apply ContinuousAt.continuousWithinAt
  exact ((h₁.add h₂).add ((h₃.sub ((hz.mul hB).const_mul (s+t))).const_mul
    (1-α)))

lemma rate_continuous (a b : ℝ) (hα : 0 < α) (hα' : α < 1)
    (s t : ℝ) : ContinuousOn (rate a b α s t) orthant := by
  intro v hv
  have hx : ContinuousAt (fun q : Triple => q.1) v := continuous_fst.continuousAt
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  have hy := coord_continuous s t hv
  have hB := (B_continuous t hv.2.1).comp (f := fun q : Triple => q.2.1) hw
  have hd := ((hz.mul (hw.rpow_const (p := t) (Or.inl hv.2.1.ne'))).const_mul
    (1-α)).const_add α
  have hd' : 0 < α + (1-α)*(v.2.2*v.2.1^t) :=
    add_pos hα (mul_pos (sub_pos.mpr hα') (mul_pos hv.2.2 (rpow_pos_of_pos hv.2.1 t)))
  have h₁ := (((continuousAt_const (y := (1 : ℝ))).div hx hv.1.ne').const_sub 1).div_const b
  have h₂ := ((hx.const_sub 1).const_mul a).add
    ((((hx.mul hy).div hd hd'.ne').const_sub 1).const_mul b)
  have h₃ := (hy.sub hd).mul ((hx.div hd hd'.ne').sub_const 1)
  have h₄ := (((hz.sub_const 1).sub (hz.mul hB)).const_mul ((1-α)*s)).mul (hw.sub_const 1)
  apply ContinuousAt.continuousWithinAt
  exact (((h₁.mul h₂).add h₃).add h₄)

/-- The strict Lyapunov certificate with every sublevel controlled inside
the positive orthant. No assumption on an orbit's limiting behavior. -/
theorem low_certificate (ha : 0 < a) (hb : 0 < b) (hα : 0 < α) (hα' : α < 1)
    (hs : 0 < s) (hs' : s ≤ 1) (ht : 0 ≤ t) :
    StrictEnergy.Certificate orthant unitState (value b α s t) (rate a b α s t) := by
  refine ⟨⟨one_pos, one_pos, one_pos⟩, value_continuous b α s t,
    rate_continuous a b hα hα' s t, ?_, ?_,
    fun _ h => value_pos hb hα hα' hs ht h, ?_, value_trap hb hα hα' hs ht⟩
  · simp [unitState, value, coord, energy, L, B]
  · simp [unitState, rate, pairing]
  · intro v h hn
    apply pairing_neg ha hb hα hα' hs hs' ht h.1 h.2.1 h.2.2
    by_contra! he
    exact hn (Prod.ext he.1 (Prod.ext he.2.1 he.2.2))

#print axioms value_trap
#print axioms low_certificate
end
end ReducedModel
