import FilterDefs

/- On the normalized state (x,w,z), the sum x+by determines f.
The energy is used after entry into the indicated region. -/
namespace ReducedModel.Recip
open Real Set
noncomputable section

def filt (a b γ : ℝ) (v : Triple) := 1 + Equal.S b γ v / ((a-1)*(b/a))

def region (a b γ : ℝ) : Set Triple :=
  {v | 0 ≤ v.1 ∧ v ∈ Equal.domain ∧ 0 < filt a b γ v ∧ (b/a)*(filt a b γ v-1) ≤ 1}

def value (a b β γ p : ℝ) (v : Triple) :=
  L (Equal.Y γ v) / γ +
  (a-1)*(b/a)/a * (H γ (filt a b γ v) / D β p (Equal.y γ v) v.2.2) +
  β/γ * Equal.primitive (1-β) ((1-p)/γ) (Equal.Z γ v)

def loss (a d β γ p x y z f : ℝ) :=
  d*(A γ y + (a-1)*B γ y f - (a-1)/a*C β γ p x y z*H γ f) + β*R β γ p y z

def change (a b β γ p : ℝ) (v : Triple) :=
  -(loss a (b/a) β γ p v.1 (Equal.y γ v) v.2.2 (filt a b γ v)) /
    D β p (Equal.y γ v) v.2.2

lemma filt_at {v : Triple} (a b γ : ℝ) (hv : v ∈ Equal.domain) :
    ContinuousAt (filt a b γ) v :=
  ((Equal.S_at b γ hv).div_const ((a-1)*(b/a))).const_add 1

lemma filt_eq {a b : ℝ} (ha : 1 < a) (hb : 0 < b) (γ : ℝ) (v : Triple) :
    v.1 = 1 - (b/a)*(Equal.y γ v-1) + (a-1)*(b/a)*(filt a b γ v-Equal.y γ v) := by
  have ha' := one_pos.trans ha
  have ha₁ := sub_pos.mpr ha
  unfold filt Equal.S
  field_simp
  ring

lemma dpos {β y z : ℝ} (hb : 0 < β) (hb' : β < 1) (p : ℝ) (hy : 0 < y) (hz : 0 < z) :
    0 < D β p y z :=
  add_pos (sub_pos.mpr hb') (mul_pos hb (mul_pos (rpow_pos_of_pos hy _) (rpow_pos_of_pos hz _)))

lemma d₁pos {β z : ℝ} (hb : 0 < β) (hb' : β < 1) (p : ℝ) (hz : 0 < z) :
    0 < D₁ β p z := add_pos (sub_pos.mpr hb') (mul_pos hb (rpow_pos_of_pos hz _))

end
end ReducedModel.Recip
