import BoxFamily
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Order.LiminfLimsup
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FunProp
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Topology.Order.Monotone
import Mathlib.Topology.Order.DenselyOrdered
import Mathlib.Topology.Order.LiminfLimsup
import QuarterGlobal

/-!
# Stability and attraction by quadratic comparison

The main result is ReducedModel.stability_square. It adds squareCondition
to the earlier alternatives in stability_quarter. The proof in SQUARE.md
is formalized up to a = 3/7 using only positive forward trajectories.

* Asymmetric.square_inward makes the two limiting tests incompatible.
* Asymmetric.Rates.y_tends proves convergence of the scalar coordinate.
* Asymmetric.Rates.stay rules out first contact with a shrinking interval.
* global_square returns to the original time and variables.
* square_separation and square_endpoint check the added range.

The trajectory convention comes from Forward.lean and theopavlove's
proposed formulation in lefttosolve-bio/left-to-solve-biology#32.
-/

/- The two face values for forward comparison. The identities work for
arbitrary q, in particular with d = b/a and q = β/d. -/
namespace ReducedModel.Asymmetric
noncomputable section

def H (d β V : ℝ) : ℝ := (d+β)*V/(1-β*V)
def J (d β U : ℝ) : ℝ := (d+β)*U/(1+β*U)
def C (a d β V : ℝ) : ℝ := a/(a+H d β V)
def B (a d β U : ℝ) : ℝ := a/(a-J d β U)

variable {a d β q L U V : ℝ}

lemma H_den (hβ : 0 ≤ β) (hβ' : β < 1) (hv' : V ≤ 1) : 0 < 1-β*V :=
  sub_pos.mpr ((mul_le_of_le_one_right hβ hv').trans_lt hβ')

lemma J_den (hβ : 0 ≤ β) (hu : 0 < U) : 0 < 1+β*U :=
  add_pos_of_pos_of_nonneg one_pos (mul_nonneg hβ hu.le)

lemma H_pos (hd : 0 < d) (hβ : 0 ≤ β) (hβ' : β < 1) (hv : 0 < V) (hv' : V ≤ 1) :
    0 < H d β V :=
  div_pos (mul_pos (add_pos_of_pos_of_nonneg hd hβ) hv) (H_den hβ hβ' hv')

lemma J_pos (hd : 0 < d) (hβ : 0 ≤ β) (hu : 0 < U) : 0 < J d β U :=
  div_pos (mul_pos (add_pos_of_pos_of_nonneg hd hβ) hu) (J_den hβ hu)

lemma H_scale (ha : 0 < a) (hβ : 0 ≤ β) (hβ' : β < 1) (hv' : V ≤ 1)
    (hL : L = (1-a)*(d+β)/a) :
    a*(1+(d+L)*V) = (a+H d β V)*(1-β*V) := by
  have hm := (eq_div_iff ha.ne').mp hL
  have hs : H d β V * (1-β*V) = (d+β)*V :=
    div_mul_cancel₀ _ (H_den hβ hβ' hv').ne'
  linear_combination V*hm - hs

lemma J_scale (ha : 0 < a) (hβ : 0 ≤ β) (hu : 0 < U)
    (hL : L = (1-a)*(d+β)/a) :
    a*(1-(d+L)*U) = (a-J d β U)*(1+β*U) := by
  have hm := (eq_div_iff ha.ne').mp hL
  have hs : J d β U * (1+β*U) = (d+β)*U :=
    div_mul_cancel₀ _ (J_den hβ hu).ne'
  linear_combination hs - U*hm

lemma upper_den (ha : 0 < a) (hd : 0 < d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a) :
    0 < 1+(d+L)*V := by
  have hp : 0 < a*(1+(d+L)*V) := by
    rw [H_scale ha hβ hβ' hv' hL]
    exact mul_pos (add_pos ha (H_pos hd hβ hβ' hv hv')) (H_den hβ hβ' hv')
  exact pos_of_mul_pos_right hp ha.le

lemma J_lt (ha : 0 < a) (hβ : 0 ≤ β) (hu : 0 < U) (hL : L = (1-a)*(d+β)/a)
    (hcap : (d+L)*U < 1) : J d β U < a := by
  have hp := mul_pos ha (sub_pos.mpr hcap)
  rw [J_scale ha hβ hu hL] at hp
  exact sub_pos.mp (pos_of_mul_pos_left hp (J_den hβ hu).le)

lemma C_bounds (ha : 0 < a) (hd : 0 < d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hv : 0 < V) (hv' : V ≤ 1) :
    0 < a+H d β V ∧ 0 < C a d β V ∧ C a d β V < 1 := by
  have hp := H_pos hd hβ hβ' hv hv'
  have hden := add_pos ha hp
  exact ⟨hden,div_pos ha hden,(div_lt_one hden).mpr (lt_add_of_pos_right _ hp)⟩

lemma B_bounds (ha : 0 < a) (hd : 0 < d) (hβ : 0 ≤ β) (hu : 0 < U)
    (hL : L = (1-a)*(d+β)/a) (hcap : (d+L)*U < 1) :
    0 < 1-(d+L)*U ∧ 0 < a-J d β U ∧ 1 < B a d β U := by
  have hden := sub_pos.mpr (J_lt ha hβ hu hL hcap)
  exact ⟨sub_pos.mpr hcap,hden,(one_lt_div hden).mpr (sub_lt_self _ (J_pos hd hβ hu))⟩

lemma C_mul (ha : 0 < a) (hd : 0 < d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a) :
    C a d β V * (1+(d+L)*V) = 1-β*V := by
  have hp := add_pos ha (H_pos hd hβ hβ' hv hv')
  unfold C
  rw [div_mul_eq_mul_div,div_eq_iff hp.ne',mul_comm (1-β*V)]
  exact H_scale ha hβ hβ' hv' hL

lemma B_mul (ha : 0 < a) (hβ : 0 ≤ β) (hu : 0 < U)
    (hL : L = (1-a)*(d+β)/a) (hcap : (d+L)*U < 1) :
    B a d β U * (1-(d+L)*U) = 1+β*U := by
  have hp := sub_pos.mpr (J_lt ha hβ hu hL hcap)
  unfold B
  rw [div_mul_eq_mul_div,div_eq_iff hp.ne',mul_comm (1+β*U)]
  exact J_scale ha hβ hu hL

/-- The upper face identity holds up to and including V = 1. -/
theorem upper_face (ha : 0 < a) (hd : 0 < d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a) :
    a*U + (1-a)*(C a d β V * (1+U)-1) - q*V =
      (U*(1+d*V) - ((q+L)*V+q*(d+L)*V^2))/(1+(d+L)*V) := by
  have hm := (eq_div_iff ha.ne').mp hL
  have hc := C_mul ha hd hβ hβ' hv hv' hL
  apply (eq_div_iff (upper_den ha hd hβ hβ' hv hv' hL).ne').mpr
  linear_combination (1-a)*(1+U)*hc + V*(1+U)*hm

/-- The lower face identity uses the strict cap, with no restriction on V. -/
theorem lower_face (ha : 0 < a) (hβ : 0 ≤ β) (hu : 0 < U)
    (hL : L = (1-a)*(d+β)/a) (hcap : (d+L)*U < 1) :
    a*V + (1-a)*(1-B a d β U * (1-V)) - q*U =
      (V*(1-d*U) - ((q+L)*U-q*(d+L)*U^2))/(1-(d+L)*U) := by
  have hm := (eq_div_iff ha.ne').mp hL
  have hb := B_mul ha hβ hu hL hcap
  apply (eq_div_iff (sub_pos.mpr hcap).ne').mpr
  linear_combination U*(1-V)*hm - (1-a)*(1-V)*hb

#print axioms upper_face
#print axioms lower_face
#print axioms C_bounds
#print axioms B_bounds
end
end ReducedModel.Asymmetric

/- Retain the size of the correction at the upper extreme. -/
namespace ReducedModel.Asymmetric
noncomputable section

def corrected (d L q K U V : ℝ) :=
  U*(1+d*V)-V*((L+q)+q*(d+L)*V)+K*(U+V)^2

def inwardGap (d L q U V : ℝ) :=
  V*(1-d*U)-U*((L+q)-q*(d+L)*U)

variable {a β d L q K U V : ℝ}

theorem square_cap (hd : 0 < d) (hl : 0 < L) (hq : 0 ≤ q) (hk : 0 < K)
    (hc : L+q ≤ 1) (he : q*(d+L) ≤ q+K) (hu : 0 < U)
    (hv : 0 < V) (hv' : V ≤ 1) (ha : corrected d L q K U V ≤ 0) :
    (d+L)*U < 1 := by
  by_contra! hu'
  have hr := add_pos hd hl
  have hm := mul_nonneg (sub_nonneg.mpr hu') (show 0 ≤ 1+d*V+2*K*V by positivity)
  have h₁ := mul_pos (mul_pos hr hk) (sq_pos_of_pos hu)
  have h₂ := mul_nonneg (mul_nonneg (add_pos one_pos hr).le (sub_nonneg.mpr hc)) hv.le
  have h₃ := mul_nonneg (mul_nonneg (mul_nonneg hq hr.le) hv.le) (sub_nonneg.mpr hv')
  have h₄ := mul_nonneg (mul_nonneg hr.le (sub_nonneg.mpr he)) (sq_nonneg V)
  have h₅ := mul_nonneg (add_nonneg hk.le (sub_nonneg.mpr he)) hv.le
  unfold corrected at ha
  linarith only [mul_le_mul_of_nonneg_left ha hr.le,hm,h₁,h₂,h₃,h₄,h₅,hv']

theorem square_inward (hd : 0 < d) (hl : 0 < L) (hq : 0 ≤ q) (hk : 0 < K)
    (hc : L+q ≤ 1) (he : q*(d+L) ≤ q+K) (hu : 0 < U)
    (hv : 0 < V) (hv' : V ≤ 1) (ha : corrected d L q K U V ≤ 0) :
    (d+L)*U < 1 ∧ 0 < inwardGap d L q U V := by
  have hcap := square_cap hd hl hq hk hc he hu hv hv' ha
  refine ⟨hcap,?_⟩
  by_contra! ht
  have hs : 1-(L+q)+(K-q*(d+L))*V+(q*(d+L)+K)*U ≤ 0 := by
    apply nonpos_of_mul_nonpos_left _ (add_pos hu hv)
    unfold corrected at ha
    unfold inwardGap at ht
    linarith only [ha,ht]
  have hvu : U < V := by
    by_contra! h
    have hn := mul_nonneg (mul_nonneg hq (add_pos hd hl).le) (sub_nonneg.mpr h)
    linarith only [hc,hs,hn,mul_pos hk (add_pos hu hv)]
  have hru : (d+L)*U < V := by
    by_contra! h
    linarith only [hc,hs,mul_nonneg hq (sub_nonneg.mpr h),
      mul_nonneg (sub_nonneg.mpr he) hv.le,mul_pos hk hu]
  have hm : (L+q)*U < V := (mul_le_of_le_one_left hu.le hc).trans_lt hvu
  unfold inwardGap at ht
  linarith only [ht,mul_pos (sub_pos.mpr hcap) (sub_pos.mpr hm),
    mul_pos (mul_pos hl hu) (sub_pos.mpr hru)]

theorem square_gain (ha : 0 < a) (ha' : a ≤ 3/7) (hd : 0 < d) (hβ : 0 ≤ β)
    (hβq : β = q*d) (hq : 0 ≤ q) (hl : 0 < L) (hL : L*a = (1-a)*(d+β))
    (hc : L+q ≤ 1)
    (hK : K*(1+2*L/((1-a)*(1-β))) = (1-a)*d) :
    0 < K ∧ q*(d+L) ≤ q+K := by
  have ha₁ : 0 < 1-a := by linarith only [ha']
  have hq' : q < 1 := by linarith only [hl,hc]
  have hsum : 4*(d+β) ≤ 3*(1-q) := by
    have h := mul_le_mul_of_nonneg_right (show L ≤ 1-q by linarith only [hc]) ha.le
    linarith only [hL,h,mul_le_mul_of_nonneg_right ha' (add_nonneg hd.le hβ),
      mul_le_mul_of_nonneg_right ha' (sub_pos.mpr hq').le]
  have hd' : d ≤ 1 := by linarith only [hsum,hq,hβ]
  have hβ' : β ≤ q := hβq.le.trans (mul_le_of_le_one_right hq hd')
  have h₀ : 0 < 1-β := sub_pos.mpr (hβ'.trans_lt hq')
  have hp := mul_pos ha₁ h₀
  have hr : 2*L/((1-a)*(1-β)) ≤ 7/2 := by
    apply (div_le_iff₀ hp).mpr
    linarith only [hc,hβ',mul_le_mul_of_nonneg_right ha' h₀.le]
  have hk : 0 < K := by
    have h := mul_pos ha₁ hd
    rw [← hK] at h
    exact pos_of_mul_pos_left h (add_pos one_pos (div_pos (by positivity) hp)).le
  have hlow : d/8 ≤ K := by
    linarith only [hK,hd,mul_le_mul_of_nonneg_left hr hk.le,
      mul_le_mul_of_nonneg_right ha' hd.le]
  have hbud : q*(d-q) ≤ d/8 := by
    rcases le_total q (1/8) with h | h
    · linarith only [mul_le_mul_of_nonneg_right h hd.le,sq_nonneg q]
    have hs : 4*d*(1+q) ≤ 3*(1-q) := by rw [hβq] at hsum; linarith only [hsum]
    apply le_of_mul_le_mul_right _ (show 0 < 4*(1+q) by positivity)
    have h₁ := mul_nonneg (sq_nonneg (q-1/5)) (show 0 ≤ q+2/5 by positivity)
    linarith only [mul_le_mul_of_nonneg_left hs (sub_nonneg.mpr h),
      h₁,sq_nonneg (q-579/2800)]
  exact ⟨hk,by linarith only [hbud,hlow,mul_le_mul_of_nonneg_left hc hq]⟩

#print axioms square_cap
#print axioms square_inward
#print axioms square_gain
end
end ReducedModel.Asymmetric

/- Bounds for the normalized logarithmic derivative on a tail.
The lower face of the box may be zero. -/
namespace ReducedModel.Asymmetric
open Real
noncomputable section

variable {a b d β p γ U V L m M x y z f ε : ℝ}

lemma r_lower (hp : 0 ≤ p) (hp' : p ≤ 1) (hm : 0 ≤ m)
    (hy : m ≤ y) (hz : m ≤ z) : m ≤ Recip.r p y z := by
  have hq := sub_nonneg.mpr hp'
  rcases hm.eq_or_lt with he|hl
  · rw [← he]
    exact mul_nonneg (rpow_nonneg (hm.trans hy) _) (rpow_nonneg (hm.trans hz) _)
  unfold Recip.r
  calc
    m = m^p*m^(1-p) := by rw [← rpow_add hl,show p+(1-p)=1 by ring,rpow_one]
    _ ≤ _ := mul_le_mul (rpow_le_rpow hm hy hp) (rpow_le_rpow hm hz hq)
      (rpow_pos_of_pos hl _).le (rpow_nonneg (hm.trans hy) _)

lemma r_upper (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hy : 0 < y) (hz : 0 < z) (hy' : y ≤ M) (hz' : z ≤ M) :
    Recip.r p y z ≤ M := by
  have hM := hy.trans_le hy'
  unfold Recip.r
  calc
    _ ≤ M^p*M^(1-p) := mul_le_mul (rpow_le_rpow hy.le hy' hp)
      (rpow_le_rpow hz.le hz' (sub_nonneg.mpr hp')) (rpow_pos_of_pos hz _).le
      (rpow_pos_of_pos hM _).le
    _ = M := by rw [← rpow_add hM,show p+(1-p)=1 by ring,rpow_one]

def affine (a b d y f : ℝ) : ℝ := 1-b*(y-1)-(1-a)*d*(f-1)

lemma affine_eq (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (γ : ℝ) (v : Triple) :
    v.1 = affine a b (b/a) (Equal.y γ v) (Recip.filt a b γ v) := by
  have hn : a-1 ≠ 0 := (sub_neg.mpr ha').ne
  unfold affine Recip.filt Equal.S
  field_simp
  ring

/-- The eps term allows m to vanish even when f is still negative. -/
def capRate (a d β V ε : ℝ) : ℝ := ((d+β)*V+(1-a)*d*ε)/(1-β*V)

theorem upper_slope
    (hd : 0 < d) (ha' : a < 1) (hb : b = a*d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hv' : V ≤ 1) (hx : 0 < x)
    (hx' : x = affine a b d y f)
    (hy : 1-V ≤ y) (hz : 1-V ≤ z) (hf : 1-V-ε ≤ f) :
    x/Recip.D β p y z - 1 ≤ capRate a d β V ε - b/(1-β*V)*(y-(1-V)) := by
  have h0 := H_den hβ hβ' hv'
  have hr := r_lower hp hp' (sub_nonneg.mpr hv') hy hz
  have hD : 1-β*V ≤ Recip.D β p y z := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr hβ]
  apply le_trans (sub_le_sub_right (div_le_div_of_nonneg_left hx.le h0 hD) 1)
  have hfd := mul_le_mul_of_nonneg_left hf (mul_pos (sub_pos.mpr ha') hd).le
  rw [hx',hb]
  unfold affine capRate
  field_simp
  linarith only [hfd]

theorem lower_slope
    (hd : 0 < d) (ha' : a < 1) (hb : b = a*d) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hu : 0 < U) (hx : 0 < x)
    (hx' : x = affine a b d y f) (hy : 0 < y) (hz : 0 < z)
    (hy' : y ≤ 1+U) (hz' : z ≤ 1+U) (hf : f ≤ 1+U) (ha : 0 < a) :
    -J d β U ≤ x/Recip.D β p y z - 1 := by
  have h0 := J_den hβ hu
  have hr := r_upper hp hp' hy hz hy' hz'
  have hD : Recip.D β p y z ≤ 1+β*U := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr hβ]
  have hpD : 0 < Recip.D β p y z := add_pos_of_pos_of_nonneg (sub_pos.mpr hβ')
    (mul_nonneg hβ (mul_nonneg (rpow_pos_of_pos hy p).le (rpow_pos_of_pos hz (1-p)).le))
  apply le_trans _ (sub_le_sub_right (div_le_div_of_nonneg_left hx.le hpD hD) 1)
  have hfd := mul_le_mul_of_nonneg_left hf (mul_pos (sub_pos.mpr ha') hd).le
  have hyd := mul_le_mul_of_nonneg_left hy' (mul_pos ha hd).le
  rw [hx',hb]
  unfold affine J
  field_simp
  linarith only [hfd,hyd]

#print axioms r_lower
#print axioms r_upper
#print axioms affine_eq
#print axioms upper_slope
#print axioms lower_slope
end
end ReducedModel.Asymmetric

/- Scalar tail comparisons for positive forward solutions. Time zero is
outside every comparison interval, so no regularity there is needed. -/
namespace ReducedModel.TailInward
open Filter Set

/-- A downward drift above a fixed level eventually bounds the function by
that level. For each late endpoint t compare on [s,t] with the affine
function of slope -η/2 ending at that level. -/
theorem eventually_below {g v : ℝ → ℝ} {A η : ℝ}
    (dg : ∀ t, 0 < t → HasDerivAt g (v t) t) (hη : 0 < η)
    (hd : ∀ᶠ t in atTop, A ≤ g t → v t ≤ -η) :
    ∀ᶠ t in atTop, g t ≤ A := by
  obtain ⟨s,hs⟩ := eventually_atTop.mp ((eventually_gt_atTop (0 : ℝ)).and hd)
  filter_upwards [eventually_ge_atTop s, eventually_ge_atTop ((g s-A)/(η/2)+s)]
    with t hst ht
  let B : ℝ → ℝ := fun u => A + (η/2)*(t-u)
  have hi : g s ≤ B s := by
    have htime : (g s-A)/(η/2) ≤ t-s := le_sub_iff_add_le.mpr ht
    have hm := (div_le_iff₀ (half_pos hη)).mp htime
    unfold B
    linarith only [hm]
  have hc : ContinuousOn g (Icc s t) := fun u hu =>
    (dg u (hs u hu.1).1).continuousAt.continuousWithinAt
  have hD : ∀ u ∈ Ico s t, HasDerivWithinAt g (v u) (Ici u) u :=
    fun u hu => (dg u (hs u hu.1).1).hasDerivWithinAt
  have hB (u : ℝ) : HasDerivAt B (-(η/2)) u := by
    apply ((((hasDerivAt_id' u).const_sub t).const_mul (η/2)).const_add A).congr_deriv
    simp
  have hcross : ∀ u ∈ Ico s t, g u = B u → v u < -(η/2) := by
    intro u hu he
    have hA : A ≤ g u := by
      rw [he]
      exact le_add_of_nonneg_right (mul_nonneg (half_pos hη).le (sub_nonneg.mpr hu.2.le))
    exact ((hs u hu.1).2 hA).trans_lt (by linarith only [hη])
  have h : g t ≤ B t := image_le_of_deriv_right_lt_deriv_boundary
    (f' := v) (B := B) (B' := fun _ => -(η/2)) hc hD hi hB hcross (right_mem_Icc.mpr hst)
  simpa [B] using h

private lemma log_deriv {y h : ℝ → ℝ}
    (hy : ∀ t, 0 < t → 0 < y t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t * h t) t) (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun u => Real.log (y u)) (h t) t := by
  apply ((dy t ht).log (hy t ht).ne').congr_deriv
  exact mul_div_cancel_left₀ _ (hy t ht).ne'

/-- Positive logarithmic drift near the liminf is impossible, including
when the liminf is zero. The width and the drift need not be equal. -/
theorem lower {y h : ℝ → ℝ} {ε η : ℝ}
    (hy : ∀ t, 0 < t → 0 < y t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t * h t) t)
    (hb : IsBoundedUnder (· ≤ ·) atTop y) (hε : 0 < ε) (hη : 0 < η)
    (hd : ∀ᶠ t in atTop, y t ≤ liminf y atTop + ε → η ≤ h t) : False := by
  have hzero : ∀ᶠ t in atTop, 0 ≤ y t :=
    (eventually_gt_atTop (0 : ℝ)).mono fun t ht => (hy t ht).le
  have hm : 0 ≤ liminf y atTop := le_liminf_of_le hb.isCoboundedUnder_ge hzero
  have hA := add_pos_of_nonneg_of_pos hm hε
  have hlog : ∀ᶠ t in atTop, -Real.log (y t) ≤ -Real.log (liminf y atTop + ε) := by
    apply eventually_below (g := fun t => -Real.log (y t)) (v := fun t => -h t)
      (A := -Real.log (liminf y atTop + ε)) (fun t ht => (log_deriv hy dy t ht).neg) hη
    filter_upwards [eventually_gt_atTop (0 : ℝ),hd] with t ht hd'
    intro he
    exact neg_le_neg (hd' ((Real.log_le_log_iff (hy t ht) hA).mp (neg_le_neg_iff.mp he)))
  have he : ∀ᶠ t in atTop, liminf y atTop + ε ≤ y t := by
    filter_upwards [eventually_gt_atTop (0 : ℝ),hlog] with t ht ht'
    exact (Real.log_le_log_iff hA (hy t ht)).mp (neg_le_neg_iff.mp ht')
  exact (not_lt.mpr (le_liminf_of_le hb.isCoboundedUnder_ge he)) (lt_add_of_pos_right _ hε)

/-- A strictly negative logarithmic drift near a positive limsup is
impossible. Positivity of y already gives the required lower bound. -/
theorem upper {y h : ℝ → ℝ} {ε η : ℝ}
    (hy : ∀ t, 0 < t → 0 < y t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t * h t) t)
    (hM : 0 < limsup y atTop) (hε : 0 < ε) (hη : 0 < η)
    (hd : ∀ᶠ t in atTop, limsup y atTop - ε ≤ y t → h t ≤ -η) : False := by
  let A := max (limsup y atTop / 2) (limsup y atTop - ε)
  have hA : 0 < A := (half_pos hM).trans_le (le_max_left _ _)
  have hlt : A < limsup y atTop := max_lt (half_lt_self hM) (sub_lt_self _ hε)
  have hlog : ∀ᶠ t in atTop, Real.log (y t) ≤ Real.log A := by
    apply eventually_below (g := fun t => Real.log (y t)) (v := h) (A := Real.log A)
      (log_deriv hy dy) hη
    filter_upwards [eventually_gt_atTop (0 : ℝ),hd] with t ht hd'
    intro he
    have ha : limsup y atTop - ε ≤ A := le_max_right _ _
    exact hd' (ha.trans ((Real.log_le_log_iff hA (hy t ht)).mp he))
  have he : ∀ᶠ t in atTop, y t ≤ A := by
    filter_upwards [eventually_gt_atTop (0 : ℝ),hlog] with t ht ht'
    exact (Real.log_le_log_iff (hy t ht) hA).mp ht'
  have hzero : ∀ᶠ t in atTop, 0 ≤ y t :=
    (eventually_gt_atTop (0 : ℝ)).mono fun t ht => (hy t ht).le
  exact (not_lt.mpr (limsup_le_of_le (isCoboundedUnder_le_of_eventually_le atTop hzero) he)) hlt

#print axioms eventually_below
#print axioms lower
#print axioms upper
end ReducedModel.TailInward

/- Linear comparison on a tail and the strict square correction. -/
namespace ReducedModel.TailInward
open Filter Set Real

variable {a b β γ p t : ℝ} {f y z h : ℝ → ℝ}

theorem affine_filter {q : ℝ → Triple} (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun u => Recip.filt a b γ (q u))
      (a*(Equal.y γ (q t)-Recip.filt a b γ (q t))) t := by
  have hn : a - 1 ≠ 0 := (sub_neg.mpr ha').ne
  apply (((((o.dx t ht).sub_const 1).add (((o.dy t ht).sub_const 1).const_mul b)).div_const
    ((a-1)*(b/a))).const_add 1).congr_deriv
  unfold Recip.filt Equal.S
  field_simp
  ring

theorem tail_upper {g v : ℝ → ℝ} {k ε : ℝ}
    (dg : ∀ t, 0 < t → HasDerivAt g (v t) t) (hk : 0 < k) (he : 0 < ε)
    (hd : ∀ᶠ t in atTop, v t + k*g t ≤ 0) :
    ∀ᶠ t in atTop, g t ≤ ε := by
  apply eventually_below dg (mul_pos hk he)
  filter_upwards [hd] with t ht
  intro h
  linarith only [ht,mul_le_mul_of_nonneg_left h hk.le]

theorem tail_lower {g v : ℝ → ℝ} {k ε : ℝ}
    (dg : ∀ t, 0 < t → HasDerivAt g (v t) t) (hk : 0 < k) (he : 0 < ε)
    (hd : ∀ᶠ t in atTop, 0 ≤ v t + k*g t) :
    ∀ᶠ t in atTop, -ε ≤ g t := by
  have H := tail_upper (g := fun t => -g t) (v := fun t => -v t)
    (fun t ht => (dg t ht).neg) hk he (hd.mono fun t ht => by linarith only [ht])
  exact H.mono fun t ht => neg_le.mp ht

theorem filter_lower {m m' : ℝ}
    (ha : 0 < a) (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (hm : m < m') (hy : ∀ᶠ t in atTop, m' ≤ y t) :
    ∀ᶠ t in atTop, m ≤ f t := by
  have H := tail_lower (g := fun t => f t-m') (v := fun t => a*(y t-f t))
    (fun t ht => (df t ht).sub_const m') ha (sub_pos.mpr hm)
    (hy.mono fun t ht => by linarith only [mul_le_mul_of_nonneg_left ht ha.le])
  exact H.mono fun t ht => by linarith only [ht]

theorem filter_upper {M M' : ℝ}
    (ha : 0 < a) (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (hm : M' < M) (hy : ∀ᶠ t in atTop, y t ≤ M') :
    ∀ᶠ t in atTop, f t ≤ M := by
  have H := tail_upper (g := fun t => f t-M') (v := fun t => a*(y t-f t))
    (fun t ht => (df t ht).sub_const M') ha (sub_pos.mpr hm)
    (hy.mono fun t ht => by linarith only [mul_le_mul_of_nonneg_left ht ha.le])
  exact H.mono fun t ht => by linarith only [ht]

lemma corrected_sign {C H k η y m h f : ℝ}
    (ha : 0 < a) (hc : 0 ≤ C) (he : 0 ≤ η)
    (hm : 0 ≤ m) (hy : m ≤ y) (hk : 0 ≤ k)
    (hd : h ≤ H-k*(y-m)) (hC : C*(a+H) = a) (hη : η*(a+2*H) = C*k) :
    0 ≤ a*(y-f) - C*(y*h) - η*(2*(y-m)*(y*h)) + a*(f-C*y-η*(y-m)^2) := by
  have hu := sub_nonneg.mpr hy
  have hy' := hm.trans hy
  have hh := hd.trans (sub_le_self _ (mul_nonneg hk hu))
  have h₁ := mul_le_mul_of_nonneg_left hd (mul_nonneg hc hy')
  have h₂ := mul_le_mul_of_nonneg_left hh
    (mul_nonneg (mul_nonneg he hu) hy')
  have h₃ := mul_nonneg (mul_nonneg (mul_nonneg he ha.le) hm) hu
  linarith only [h₁,h₂,h₃,congrArg (fun t => t*y) hC,congrArg (fun t => t*y*(y-m)) hη]

theorem corrected_lower {C H k η m ε : ℝ}
    (ha : 0 < a) (hc : 0 ≤ C) (he : 0 ≤ η) (hm : 0 ≤ m) (hk : 0 ≤ k)
    (hC : C*(a+H) = a) (hη : η*(a+2*H) = C*k)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t)
    (hy : ∀ᶠ t in atTop, m ≤ y t) (hd : ∀ᶠ t in atTop, h t ≤ H-k*(y t-m))
    (hε : 0 < ε) :
    ∀ᶠ t in atTop, C*y t+η*(y t-m)^2-ε ≤ f t := by
  have hw : ∀ᶠ t in atTop, -ε ≤ f t-C*y t-η*(y t-m)^2 := by
    refine tail_lower (g := fun t => f t-C*y t-η*(y t-m)^2)
      (v := fun t => a*(y t-f t)-C*(y t*h t)-η*(2*(y t-m)*(y t*h t))) ?_ ha hε ?_
    · intro t ht
      apply (((df t ht).sub ((dy t ht).const_mul C)).sub
        ((((dy t ht).sub_const m).pow 2).const_mul η)).congr_deriv
      norm_num
    · filter_upwards [hy,hd] with t hy' hd'
      exact corrected_sign ha hc he hm hy' hk hd' hC hη
  exact hw.mono fun t ht => by linarith only [ht]

theorem linear_upper {B J ε : ℝ}
    (ha : 0 < a) (hb : 0 ≤ B) (hB : B*(a-J) = a)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t)
    (hy : ∀ᶠ t in atTop, 0 ≤ y t) (hd : ∀ᶠ t in atTop, -J ≤ h t)
    (hε : 0 < ε) :
    ∀ᶠ t in atTop, f t ≤ B*y t+ε := by
  have hw := tail_upper (g := fun t => f t-B*y t) (v := fun t => a*(y t-f t)-B*(y t*h t))
    (fun t ht => (df t ht).sub ((dy t ht).const_mul B)) ha hε
    (by
      filter_upwards [hy,hd] with t hy' hd'
      linarith only [mul_le_mul_of_nonneg_left hd' (mul_nonneg hb hy'),
        congrArg (fun u => u*y t) hB])
  exact hw.mono fun t ht => by linarith only [ht]

#print axioms affine_filter
#print axioms filter_lower
#print axioms filter_upper
#print axioms corrected_sign
#print axioms corrected_lower
#print axioms linear_upper
end ReducedModel.TailInward

/- Eliminate a nonnegative upper or strictly positive lower inward margin
by evaluating the scalar drift near a tail extremum. -/
namespace ReducedModel.Asymmetric
open Real Filter

variable {a b d β p U V q L ε A R η : ℝ}
variable {x y z f h : ℝ → ℝ}

lemma affine_anti (ha' : a < 1) (hd : 0 < d) (hb : 0 < b)
    {y₀ y₁ f₀ f₁ : ℝ} (hy : y₀ ≤ y₁) (hf : f₀ ≤ f₁) :
    affine a b d y₁ f₁ ≤ affine a b d y₀ f₀ := by
  unfold affine
  linarith only [mul_le_mul_of_nonneg_left hy hb.le,
    mul_le_mul_of_nonneg_left hf (mul_pos (sub_pos.mpr ha') hd).le]

theorem upper_margin
    (ha : 0 < a) (ha' : a < 1) (hd : 0 < d) (hb : b = a*d) (hβ : 0 ≤ β)
    (hβ' : β < 1) (hq : β = q*d) (hu : 0 < U) (hv : 0 < V) (hv' : V ≤ 1)
    (hL : L = (1-a)*(d+β)/a) (hη : 0 < η)
    (he : (q+L)*V+q*(d+L)*V^2 ≤ U*(1+d*V)) :
    affine a b d (1+U) (C a d β V*(1+U)+η*(U+V)^2) < 1-β*V := by
  have h := div_nonneg (sub_nonneg.mpr he) (upper_den ha hd hβ hβ' hv hv' hL).le
  rw [← upper_face ha hd hβ hβ' hv hv' hL] at h
  have hc := mul_pos (mul_pos (sub_pos.mpr ha') hd) (mul_pos hη
    (sq_pos_of_pos (add_pos hu hv)))
  unfold affine
  rw [hb]
  linarith only [hc,mul_nonneg hd.le h,congrArg (fun t => t*V) hq]

theorem lower_margin
    (ha : 0 < a) (hd : 0 < d) (hb : b = a*d) (hβ : 0 ≤ β)
    (hq : β = q*d) (hu : 0 < U) (hL : L = (1-a)*(d+β)/a)
    (hcap : (d+L)*U < 1) (ht : (q+L)*U-q*(d+L)*U^2 < V*(1-d*U)) :
    1+β*U < affine a b d (1-V) (B a d β U*(1-V)) := by
  have h := div_pos (sub_pos.mpr ht) (sub_pos.mpr hcap)
  rw [← lower_face ha hβ hu hL hcap] at h
  unfold affine
  rw [hb]
  linarith only [mul_pos hd h,congrArg (fun t => t*U) hq]

theorem high_test
    (ha' : a < 1) (hd : 0 < d) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hε : 0 < ε) (hm : 0 ≤ 1-R)
    (hy : ∀ t, 0 < t → 0 < y t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t * h t) t)
    (hx : ∀ᶠ t in atTop, 0 < x t)
    (hx' : ∀ᶠ t in atTop, x t = affine a b d (y t) (f t))
    (hh : ∀ᶠ t in atTop, h t = x t/Recip.D β p (y t) (z t)-1)
    (hM : limsup y atTop = 1+U) (hu : 0 < U)
    (hl : ∀ᶠ t in atTop, 1-R ≤ y t) (hz : ∀ᶠ t in atTop, 1-R ≤ z t)
    (hf : ∀ᶠ t in atTop, 1+U-ε ≤ y t → A ≤ f t) :
    1-β*R ≤ affine a b d (1+U-ε) A := by
  by_contra! he
  have hD := H_den hβ hβ' (sub_nonneg.mp hm)
  have hg := sub_pos.mpr ((div_lt_one hD).mpr he)
  have hMp : 0 < limsup y atTop := hM.symm ▸ add_pos one_pos hu
  apply TailInward.upper hy dy hMp hε hg
  filter_upwards [hx,hx',hh,hl,hz,hf] with t ht xt hh' yl zl fl
  rw [hM,hh']
  intro hy'
  have hr := r_lower hp hp' hm yl zl
  have hden : 1-β*R ≤ Recip.D β p (y t) (z t) := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr hβ]
  have hA := affine_anti ha' hd hb hy' (fl hy')
  rw [← xt] at hA
  have hu' := (div_le_div_of_nonneg_left ht.le hD hden).trans
    (div_le_div_of_nonneg_right hA hD.le)
  linarith only [hu']

theorem low_test
    (ha' : a < 1) (hd : 0 < d) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hε : 0 < ε) (hr : 0 < R)
    (hy : ∀ t, 0 < t → 0 < y t) (hz : ∀ t, 0 < t → 0 < z t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t * h t) t)
    (hbnd : IsBoundedUnder (· ≤ ·) atTop y)
    (hx : ∀ᶠ t in atTop, 0 < x t)
    (hx' : ∀ᶠ t in atTop, x t = affine a b d (y t) (f t))
    (hh : ∀ᶠ t in atTop, h t = x t/Recip.D β p (y t) (z t)-1)
    (hm : liminf y atTop = 1-V)
    (hl : ∀ᶠ t in atTop, y t ≤ 1+R) (hz' : ∀ᶠ t in atTop, z t ≤ 1+R)
    (hf : ∀ᶠ t in atTop, y t ≤ 1-V+ε → f t ≤ A) :
    affine a b d (1-V+ε) A ≤ 1+β*R := by
  by_contra! he
  have hD := J_den hβ hr
  have hg := sub_pos.mpr ((one_lt_div hD).mpr he)
  apply TailInward.lower hy dy hbnd hε hg
  filter_upwards [eventually_gt_atTop (0 : ℝ),hx,hx',hh,hl,hz',hf]
    with t ht hx₀ xt hh' yl zl fl
  rw [hm,hh']
  intro hy'
  have hr' := r_upper hp hp' (hy t ht) (hz t ht) yl zl
  have hden : Recip.D β p (y t) (z t) ≤ 1+β*R := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr' hβ]
  have hpD : 0 < Recip.D β p (y t) (z t) := add_pos_of_pos_of_nonneg (sub_pos.mpr hβ')
    (mul_nonneg hβ (mul_nonneg (rpow_pos_of_pos (hy t ht) p).le
      (rpow_pos_of_pos (hz t ht) (1-p)).le))
  have hA := affine_anti ha' hd hb hy' (fl hy')
  rw [← xt] at hA
  exact sub_le_sub_right ((div_le_div_of_nonneg_right hA hD.le).trans
    (div_le_div_of_nonneg_left hx₀.le hpD hden)) 1

#print axioms affine_anti
#print axioms upper_margin
#print axioms lower_margin
#print axioms high_test
#print axioms low_test
end ReducedModel.Asymmetric

/- The two limiting tail tests are incompatible after the gain from
the filter correction. No limiting or trajectory hypothesis is hidden
inside the scalar test. -/
namespace ReducedModel.Asymmetric

variable {a b d β q L K U V η : ℝ}

/-- The nonnegative upper face comparison becomes A ≤ 0. -/
theorem corrected_from_face
    (ha : 0 < a) (hd : 0 < d) (hb : b = a*d)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hβq : β = q*d)
    (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a)
    (hk : K ≤ (1-a)*η*(1+(d+L)*V))
    (ht : 1-β*V ≤ affine a b d (1+U) (C a d β V*(1+U)+η*(U+V)^2)) :
    corrected d L q K U V ≤ 0 := by
  have hs : a*U + (1-a)*(C a d β V*(1+U)-1)-q*V+(1-a)*η*(U+V)^2 ≤ 0 := by
    apply nonpos_of_mul_nonpos_left _ hd
    unfold affine at ht
    rw [hb] at ht
    linarith only [ht,congrArg (fun v => v*V) hβq]
  have hn := upper_den ha hd hβ hβ' hv hv' hL
  have he := (eq_div_iff hn.ne').mp (upper_face (U := U) (q := q) ha hd hβ hβ' hv hv' hL)
  unfold corrected
  linarith only [mul_le_mul_of_nonneg_right hs hn.le,he,
    mul_le_mul_of_nonneg_right hk (sq_nonneg (U+V))]

theorem incompatible_faces
    (ha : 0 < a) (hd : 0 < d) (hb : b = a*d)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hβq : β = q*d) (hq : 0 ≤ q)
    (hl : 0 < L) (hL : L = (1-a)*(d+β)/a)
    (hc : L+q ≤ 1) (he : q*(d+L) ≤ q+K) (hk : 0 < K)
    (hu : 0 < U) (hv : 0 < V) (hv' : V ≤ 1)
    (hη : K ≤ (1-a)*η*(1+(d+L)*V))
    (hi : 1-β*V ≤ affine a b d (1+U) (C a d β V*(1+U)+η*(U+V)^2))
    (lo : (d+L)*U < 1 → affine a b d (1-V) (B a d β U*(1-V)) ≤ 1+β*U) :
    False := by
  have hupp := corrected_from_face ha hd hb hβ hβ' hβq hv hv' hL hη hi
  obtain ⟨hcap,ht⟩ := square_inward hd hl hq hk hc he hu hv hv' hupp
  unfold inwardGap at ht
  have ht' : (q+L)*U-q*(d+L)*U^2 < V*(1-d*U) := by linarith only [ht]
  exact (not_lt.mpr (lo hcap)) (lower_margin ha hd hb hβ hβq hu hL hcap ht')

#print axioms corrected_from_face
#print axioms incompatible_faces
end ReducedModel.Asymmetric

/- Rate data and exact coefficient of the comparison square. -/
namespace ReducedModel.Asymmetric
open Real Filter Set Topology
noncomputable section

structure Rates (a b β γ p d q L K : ℝ) : Prop where
  ha : 0 < a
  ha' : a < 1
  hb : 0 < b
  hβ : 0 ≤ β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hp' : p ≤ 1
  hd : 0 < d
  hq : 0 ≤ q
  hl : 0 < L
  hk : 0 < K
  hd' : d = b/a
  hβq : β = q*d
  hL : L = (1-a)*(d+β)/a
  hK : K*(a+2*((d+β)/(1-β))) = (1-a)*b
  hc : L+q ≤ 1
  he : q*(d+L) ≤ q+K

def gain (a b d β : ℝ) := (1-a)*b/(a+2*((d+β)/(1-β)))
def coeff (a b d β V : ℝ) :=
  C a d β V * (b/(1-β*V))/(a+2*H d β V)

variable {a b β γ p d q L K U V : ℝ}

theorem rates_of_condition
    (ha : 0 < a) (ha₁ : a ≤ 3/7) (hb : 0 < b)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hg : 0 < γ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hc : (1-a)*(b+a*β)/a^2+a*β/b ≤ 1) :
    Rates a b β γ p (b/a) (a*β/b) ((1-a)*(b/a+β)/a) (gain a b (b/a) β) := by
  have ha' : a < 1 := by linarith only [ha₁]
  have hd := div_pos hb ha
  have hq := div_nonneg (mul_nonneg ha.le hβ) hb.le
  have hl := div_pos (mul_pos (sub_pos.mpr ha') (add_pos_of_pos_of_nonneg hd hβ)) ha
  have hβq : β = (a*β/b)*(b/a) := by field_simp
  have hc' : (1-a)*(b/a+β)/a+a*β/b ≤ 1 := by
    rw [show (1-a)*(b/a+β)/a = (1-a)*(b+a*β)/a^2 by field_simp]
    exact hc
  have hD := sub_pos.mpr hβ'
  have hδ : 0 < a+2*((b/a+β)/(1-β)) := by positivity
  have hK : gain a b (b/a) β * (a+2*((b/a+β)/(1-β))) = (1-a)*b :=
    div_mul_cancel₀ _ hδ.ne'
  have hK' : gain a b (b/a) β * (1+2*((1-a)*(b/a+β)/a)/((1-a)*(1-β))) =
      (1-a)*(b/a) := by
    have hn := sub_pos.mpr ha'
    have h : 1+2*((1-a)*(b/a+β)/a)/((1-a)*(1-β)) = (a+2*((b/a+β)/(1-β)))/a := by
      field_simp
    rw [h,← mul_div_assoc,hK,mul_div_assoc]
  obtain ⟨hk,he⟩ := square_gain ha ha₁ hd hβ hβq hq hl (div_mul_cancel₀ _ ha.ne') hc' hK'
  exact ⟨ha,ha',hb,hβ,hβ',hg,hp,hp',hd,hq,hl,hk,rfl,hβq,rfl,hK,hc',he⟩

namespace Rates
variable (w : Rates a b β γ p d q L K)
include w

lemma hb' : b = a*d := by rw [w.hd',mul_div_cancel₀ _ w.ha.ne']

lemma state (v : Triple) :
    v.1 = affine a b d (Equal.y γ v) (Recip.filt a b γ v) := by
  rw [w.hd']
  exact affine_eq w.ha w.ha' w.hb γ v

lemma coeff_props (hv : 0 < V) (hv' : V ≤ 1) :
    0 < coeff a b d β V ∧
    coeff a b d β V*(a+2*H d β V) = C a d β V*(b/(1-β*V)) ∧
    K ≤ (1-a)*coeff a b d β V*(1+(d+L)*V) := by
  have hp := H_pos w.hd w.hβ w.hβ' hv hv'
  have hn := H_den w.hβ w.hβ' hv'
  have h₁ := (C_bounds w.ha w.hd w.hβ w.hβ' hv hv').2.1
  have h₂ := add_pos w.ha (mul_pos zero_lt_two hp)
  have h₃ := mul_pos h₁ (div_pos w.hb hn)
  have hc : coeff a b d β V*(a+2*H d β V) = C a d β V*(b/(1-β*V)) :=
    div_mul_cancel₀ _ h₂.ne'
  refine ⟨div_pos h₃ h₂,hc,?_⟩
  have hr : H d β V ≤ (d+β)/(1-β) := by
    have h := add_pos_of_pos_of_nonneg w.hd w.hβ
    exact (div_le_div_of_nonneg_right (mul_le_of_le_one_right h.le hv') hn.le).trans
      (div_le_div_of_nonneg_left h.le (sub_pos.mpr w.hβ')
        (sub_le_sub_left (mul_le_of_le_one_right w.hβ hv') 1))
  have hx : coeff a b d β V*(a+2*H d β V)*(1+(d+L)*V) = b := by
    rw [hc,mul_right_comm,C_mul w.ha w.hd w.hβ w.hβ' hv hv' w.hL,
      mul_div_cancel₀ _ hn.ne']
  apply le_of_mul_le_mul_right _ h₂
  have h₄ := mul_le_mul_of_nonneg_left hr w.hk.le
  have he := w.hK
  linarith only [h₄,he,congrArg (fun u => (1-a)*u) hx]

#print axioms coeff_props
end Rates
end
end ReducedModel.Asymmetric

/- Bounds on the scalar coordinate and their transfer to both filters.
No sign assumption on the affine filter is used at the initial time. -/
namespace ReducedModel.TailInward
open Filter Real

variable {a b β γ p : ℝ} {q : ℝ → Triple}

/-- Above the chosen level the derivative of x+b*y is at most -1. -/
theorem bounded_y (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) :
    IsBoundedUnder (· ≤ ·) atTop (fun t => Equal.y γ (q t)) := by
  have hs : ∀ᶠ t in atTop, (q t).1 + b * Equal.y γ (q t) ≤ (a+b+1)/a := by
    refine eventually_below (g := fun t => (q t).1 + b * Equal.y γ (q t))
      (v := fun t => a+b-a*(q t).1-b*Equal.y γ (q t)) ?_ one_pos ?_
    · intro t ht
      apply ((o.dx t ht).add ((o.dy t ht).const_mul b)).congr_deriv
      ring
    · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      intro he
      have hy := Equal.y_pos γ (o.pos t ht.le).2
      linarith only [(div_le_iff₀ ha).mp he, mul_pos (sub_pos.mpr ha') (mul_pos hb hy)]
  apply isBoundedUnder_of_eventually_le (a := ((a+b+1)/a)/b)
  filter_upwards [eventually_gt_atTop (0 : ℝ), hs] with t ht hs'
  apply (le_div_iff₀ hb).mpr
  linarith only [hs', (o.pos t ht.le).1]

theorem lower_bounded_y (o : Recip.Orbit a b β γ p q) :
    IsBoundedUnder (· ≥ ·) atTop (fun t => Equal.y γ (q t)) := by
  apply isBoundedUnder_of_eventually_ge (a := (0 : ℝ))
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  exact (Equal.y_pos γ (o.pos t ht.le).2).le

theorem liminf_y_nonneg (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) :
    0 ≤ liminf (fun t => Equal.y γ (q t)) atTop := by
  apply le_liminf_of_le (bounded_y o ha ha' hb).isCoboundedUnder_ge
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
  exact (Equal.y_pos γ (o.pos t ht.le).2).le

/-- The input and both filters eventually exceed any strict lower bound
on the lower limit. For a nonpositive threshold only f needs filtering. -/
theorem joint_lower (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ)
    {m : ℝ} (hm : m < liminf (fun t => Equal.y γ (q t)) atTop) :
    ∀ᶠ t in atTop, m ≤ Equal.y γ (q t) ∧ m ≤ Recip.filt a b γ (q t) ∧ m ≤ (q t).2.2 := by
  obtain ⟨m', hgap, hlim⟩ := exists_between hm
  have hy : ∀ᶠ t in atTop, m' ≤ Equal.y γ (q t) :=
    (eventually_lt_of_lt_liminf hlim (lower_bounded_y o)).mono fun _ h => h.le
  have hf := filter_lower ha (affine_filter o ha ha' hb) hgap hy
  have hz : ∀ᶠ t in atTop, m ≤ (q t).2.2 := by
    rcases le_or_gt m 0 with h | h
    · filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht
      exact h.trans (o.pos t ht.le).2.2.le
    · have hY : ∀ᶠ t in atTop, m' ^ γ ≤ Equal.Y γ (q t) :=
        hy.mono fun _ hyt => rpow_le_rpow (h.trans hgap).le hyt hg.le
      have hZ := filter_lower (f := fun t => Equal.Z γ (q t))
        (y := fun t => Equal.Y γ (q t)) hg (fun _ ht => o.dZ ht)
        (rpow_lt_rpow h.le hgap hg) hY
      filter_upwards [eventually_gt_atTop (0 : ℝ), hZ] with t ht hzt
      exact (rpow_le_rpow_iff h.le (o.pos t ht.le).2.2.le hg).mp hzt
  filter_upwards [hy, hf, hz] with t hyt hft hzt
  exact ⟨hgap.le.trans hyt, hft, hzt⟩

/-- A strict upper bound propagates to both filters. -/
theorem joint_upper (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ)
    {M : ℝ} (hM : limsup (fun t => Equal.y γ (q t)) atTop < M) :
    ∀ᶠ t in atTop, Equal.y γ (q t) ≤ M ∧ Recip.filt a b γ (q t) ≤ M ∧ (q t).2.2 ≤ M := by
  obtain ⟨M', hlim, hgap⟩ := exists_between hM
  have hbnd := bounded_y o ha ha' hb
  have hm : 0 < M' := lt_of_le_of_lt ((liminf_y_nonneg o ha ha' hb).trans
    (liminf_le_limsup hbnd (lower_bounded_y o))) hlim
  have hy : ∀ᶠ t in atTop, Equal.y γ (q t) ≤ M' :=
    (eventually_lt_of_limsup_lt hlim hbnd).mono fun _ h => h.le
  have hf := filter_upper ha (affine_filter o ha ha' hb) hgap hy
  have hY : ∀ᶠ t in atTop, Equal.Y γ (q t) ≤ M' ^ γ := by
    filter_upwards [eventually_gt_atTop (0 : ℝ), hy] with t ht hyt
    exact rpow_le_rpow (Equal.y_pos γ (o.pos t ht.le).2).le hyt hg.le
  have hZ := filter_upper (f := fun t => Equal.Z γ (q t))
    (y := fun t => Equal.Y γ (q t)) hg (fun _ ht => o.dZ ht)
    (rpow_lt_rpow hm.le hgap hg) hY
  filter_upwards [eventually_gt_atTop (0 : ℝ), hy, hf, hZ] with t ht hyt hft hzt
  exact ⟨hyt.trans hgap.le, hft,
    (rpow_le_rpow_iff (o.pos t ht.le).2.2.le (hm.trans hgap).le hg).mp hzt⟩

theorem joint_lower_clip (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ)
    {m : ℝ} (hm : m < liminf (fun t => Equal.y γ (q t)) atTop) :
    ∀ᶠ t in atTop, max 0 m ≤ Equal.y γ (q t) ∧ m ≤ Recip.filt a b γ (q t) ∧
      max 0 m ≤ (q t).2.2 := by
  filter_upwards [eventually_gt_atTop (0 : ℝ), joint_lower o ha ha' hb hg hm] with t ht h
  exact ⟨max_le (Equal.y_pos γ (o.pos t ht.le).2).le h.1, h.2.1,
    max_le (o.pos t ht.le).2.2.le h.2.2⟩

/-- Tail bounds with the extra slack in the affine filter, also when the
lower limit of y is zero. -/
theorem joint_lower_slack (o : Recip.Orbit a b β γ p q)
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hg : 0 < γ)
    {m ε : ℝ} (hm : m ≤ liminf (fun t => Equal.y γ (q t)) atTop) (hε : 0 < ε) :
    ∀ᶠ t in atTop, max 0 (m-ε) ≤ Equal.y γ (q t) ∧
      max 0 (m-ε)-ε ≤ Recip.filt a b γ (q t) ∧ max 0 (m-ε) ≤ (q t).2.2 := by
  have hl := (sub_lt_self m hε).trans_le hm
  have h₀ := max_le (liminf_y_nonneg o ha ha' hb) hl.le
  have hf := (sub_lt_self _ hε).trans_le h₀
  filter_upwards [joint_lower_clip o ha ha' hb hg hl, joint_lower o ha ha' hb hg hf] with t h h'
  exact ⟨h.1, h'.2.1, h.2.2⟩

#print axioms bounded_y
#print axioms lower_bounded_y
#print axioms liminf_y_nonneg
#print axioms joint_lower
#print axioms joint_upper
#print axioms joint_lower_clip
#print axioms joint_lower_slack
end ReducedModel.TailInward

/- Translate tail inequalities to scalar conditions at the two extremes. -/
namespace ReducedModel.Asymmetric
open Real Filter Set Topology TailInward
noncomputable section

lemma compare_zero {F G : ℝ → ℝ} (hF : ContinuousAt F 0) (hG : ContinuousAt G 0)
    (h : ∀ᶠ e in 𝓝[>] (0 : ℝ), F e ≤ G e) : F 0 ≤ G 0 :=
  le_of_tendsto_of_tendsto (hF.tendsto.mono_left nhdsWithin_le_nhds)
    (hG.tendsto.mono_left nhdsWithin_le_nhds) h

namespace Rates
variable {a b β γ p d q L K U V ε A R : ℝ} {x : ℝ → Triple}
variable (w : Rates a b β γ p d q L K) (o : Recip.Orbit a b β γ p x)
include w o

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
end Rates
end
end ReducedModel.Asymmetric

/- Close the comparisons by taking the slack to zero from the right. -/
namespace ReducedModel.Asymmetric
open Real Filter Set Topology TailInward
noncomputable section

def width (V ε : ℝ) := 1-max 0 (1-V-ε)
def rate (a d β V ε : ℝ) := capRate a d β (width V ε) ε
def slope (a d β V ε : ℝ) := a/(a+rate a d β V ε)
def curve (a b d β V ε : ℝ) :=
  slope a d β V ε * (b/(1-β*width V ε))/(a+2*rate a d β V ε)
def limitBound (a b d β V U ε : ℝ) :=
  slope a d β V ε*(1+U-ε)+curve a b d β V ε*((1+U-ε)-(1-width V ε))^2-ε

variable {a b β γ p d q L K U V ε : ℝ} {x : ℝ → Triple}

lemma width_zero (hv' : V ≤ 1) : width V 0 = V := by
  simp [width,max_eq_right (sub_nonneg.mpr hv')]

lemma rate_zero (a d β : ℝ) (hv' : V ≤ 1) : rate a d β V 0 = H d β V := by
  simp [rate,capRate,width_zero hv',H]

lemma limitBound_zero (a b d β U : ℝ) (hv' : V ≤ 1) :
    limitBound a b d β V U 0 = C a d β V*(1+U)+coeff a b d β V*(U+V)^2 := by
  simp only [limitBound,curve,slope,rate_zero _ _ _ hv',width_zero hv', sub_zero,
    show 1+U-(1-V)=U+V by ring]
  rfl

namespace Rates
variable (w : Rates a b β γ p d q L K)
include w

lemma bound_cont (hv : 0 < V) (hv' : V ≤ 1) :
    ContinuousAt (limitBound a b d β V U) 0 := by
  have hp := H_pos w.hd w.hβ w.hβ' hv hv'
  have h0 : 1-β*width V 0 ≠ 0 := by rw [width_zero hv']; exact (H_den w.hβ w.hβ' hv').ne'
  have h₁ : a+rate a d β V 0 ≠ 0 := by
    rw [rate_zero a d β hv']
    exact (add_pos w.ha hp).ne'
  have h₂ : a+2*rate a d β V 0 ≠ 0 := by
    rw [rate_zero a d β hv']
    exact (add_pos w.ha (mul_pos zero_lt_two hp)).ne'
  have hw : ContinuousAt (width V) 0 := by unfold width; fun_prop
  have hr : ContinuousAt (rate a d β V) 0 := by
    unfold rate capRate
    fun_prop (disch := exact h0)
  have hs : ContinuousAt (slope a d β V) 0 :=
    continuousAt_const.div (continuousAt_const.add hr) h₁
  have hc : ContinuousAt (curve a b d β V) 0 :=
    (hs.mul (continuousAt_const.div (continuousAt_const.sub (continuousAt_const.mul hw)) h0)).div
      (continuousAt_const.add (continuousAt_const.mul hr)) h₂
  unfold limitBound
  fun_prop

variable (o : Recip.Orbit a b β γ p x)
include o

theorem upper_slack (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hv : 0 < V) (hε : 0 < ε) (hs : ε < U) :
    1-β*width V ε ≤ affine a b d (1+U-ε) (limitBound a b d β V U ε) := by
  let R := width V ε
  have hmR : 1-R = max 0 (1-V-ε) := sub_sub_cancel _ _
  have hR : 0 < R := sub_pos.mpr (max_lt one_pos (by linarith only [hv,hε]))
  have hm' : 0 ≤ 1-R := by rw [hmR]; exact le_max_left _ _
  have hR' := sub_nonneg.mp hm'
  have ht : ∀ᶠ t in atTop, 1-R ≤ Equal.y γ (x t) ∧
      1-R-ε ≤ Recip.filt a b γ (x t) ∧ 1-R ≤ (x t).2.2 := by
    rw [hmR]
    exact joint_lower_slack o w.ha w.ha' w.hb w.hg hm.symm.le hε
  have hn := H_den w.hβ w.hβ' hR'
  have hk := div_pos w.hb hn
  have hr : 0 < rate a d β V ε := div_pos
    (add_pos (mul_pos (add_pos_of_pos_of_nonneg w.hd w.hβ) hR)
      (mul_pos (mul_pos (sub_pos.mpr w.ha') w.hd) hε)) hn
  have hc : 0 < slope a d β V ε := div_pos w.ha (add_pos w.ha hr)
  have h₂ := add_pos w.ha (mul_pos zero_lt_two hr)
  have hη : 0 < curve a b d β V ε := div_pos (mul_pos hc hk) h₂
  have hd : ∀ᶠ t in atTop, Recip.speed β γ p (x t)-1 ≤
      rate a d β V ε-b/(1-β*R)*(Equal.y γ (x t)-(1-R)) := by
    filter_upwards [eventually_gt_atTop (0:ℝ),ht] with t ht' h
    exact upper_slope w.hd w.ha' w.hb' w.hβ w.hβ' w.hp w.hp' hR' (o.pos t ht'.le).1
      (w.state _) h.1 h.2.2 h.2.1
  have hfilter := corrected_lower (f := fun t => Recip.filt a b γ (x t))
    (y := fun t => Equal.y γ (x t)) (h := fun t => Recip.speed β γ p (x t)-1)
    w.ha hc.le hη.le hm' hk.le (div_mul_cancel₀ _ (add_pos w.ha hr).ne')
    (div_mul_cancel₀ _ h₂.ne') (affine_filter o w.ha w.ha' w.hb)
    o.dy (ht.mono fun _ h => h.1) hd hε
  refine w.testHigh o hM hu hε hm' (ht.mono fun _ h => ⟨h.1,h.2.2⟩) ?_
  filter_upwards [hfilter] with t h
  intro hy
  have hs' : 0 ≤ 1+U-ε-(1-R) := by linarith only [hs,hR]
  exact le_trans (sub_le_sub_right (add_le_add (mul_le_mul_of_nonneg_left hy hc.le)
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hs' (sub_le_sub_right hy _) 2) hη.le)) ε) h

theorem upper_limit (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hv : 0 < V) (hv' : V ≤ 1) :
    1-β*V ≤ affine a b d (1+U) (C a d β V*(1+U)+coeff a b d β V*(U+V)^2) := by
  have hw : ContinuousAt (width V) 0 := by unfold width; fun_prop
  have hf := w.bound_cont (U := U) hv hv'
  have ht : 1-β*width V 0 ≤ affine a b d (1+U-0) (limitBound a b d β V U 0) := by
    refine compare_zero (F := fun e => 1-β*width V e)
      (G := fun e => affine a b d (1+U-e) (limitBound a b d β V U e))
      (by fun_prop) (by unfold affine; fun_prop) ?_
    filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds (gt_mem_nhds hu)] with e he hs
    exact w.upper_slack o hM hm hu hv he hs
  rwa [width_zero hv',sub_zero,limitBound_zero a b d β U hv'] at ht

theorem lower_slack (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hε : 0 < ε) (hcap : (d+L)*(U+ε) < 1) :
    affine a b d (1-V+ε) (B a d β (U+ε)*(1-V+ε)+ε) ≤ 1+β*(U+ε) := by
  have hur := add_pos hu hε
  have hl := joint_upper o w.ha w.ha' w.hb w.hg
    (show limsup (fun t => Equal.y γ (x t)) atTop < 1+(U+ε) by rw [hM]; linarith only [hε])
  have hb := B_bounds w.ha w.hd w.hβ hur w.hL hcap
  have hB := one_pos.trans hb.2.2
  have hd : ∀ᶠ t in atTop, -J d β (U+ε) ≤ Recip.speed β γ p (x t)-1 := by
    filter_upwards [eventually_gt_atTop (0:ℝ), hl] with t ht s
    have hy := Equal.y_pos γ (o.pos t ht.le).2
    exact lower_slope w.hd w.ha' w.hb' w.hβ w.hβ' w.hp w.hp' hur (o.pos t ht.le).1
      (w.state _) hy (o.pos t ht.le).2.2 s.1 s.2.2 s.2.1 w.ha
  have hfilter := linear_upper (f := fun t => Recip.filt a b γ (x t))
    (y := fun t => Equal.y γ (x t)) (h := fun t => Recip.speed β γ p (x t)-1)
    w.ha hB.le (div_mul_cancel₀ _ hb.2.1.ne') (affine_filter o w.ha w.ha' w.hb)
    o.dy ((eventually_gt_atTop (0:ℝ)).mono fun t ht => (Equal.y_pos γ (o.pos t ht.le).2).le)
    hd hε
  refine w.testLow o hm hε hur (hl.mono fun _ h => ⟨h.1,h.2.2⟩) ?_
  filter_upwards [hfilter] with t h
  intro hy
  exact h.trans (add_le_add (mul_le_mul_of_nonneg_left hy hB.le) le_rfl)

theorem lower_limit (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hcap : (d+L)*U < 1) :
    affine a b d (1-V) (B a d β U*(1-V)) ≤ 1+β*U := by
  have he : ContinuousAt (fun e => (d+L)*(U+e)) 0 := by fun_prop
  have hj : ContinuousAt (fun e => J d β (U+e)) 0 := by
    have h₁ : 1+β*(U+0) ≠ 0 := by rw [add_zero]; exact (J_den w.hβ hu).ne'
    unfold J
    fun_prop (disch := exact h₁)
  have hn : a-J d β (U+0) ≠ 0 := by
    rw [add_zero]
    exact (sub_pos.mpr (J_lt w.ha w.hβ hu w.hL hcap)).ne'
  have hb : ContinuousAt (fun e => B a d β (U+e)) 0 :=
    continuousAt_const.div (continuousAt_const.sub hj) hn
  have hr : ∀ᶠ e in 𝓝 (0:ℝ), (d+L)*(U+e) < 1 :=
    he.eventually (gt_mem_nhds (by simpa using hcap))
  have h := compare_zero (F := fun e => affine a b d (1-V+e) (B a d β (U+e)*(1-V+e)+e))
    (G := fun e => 1+β*(U+e)) (by unfold affine; fun_prop) (by fun_prop)
    (by
      filter_upwards [self_mem_nhdsWithin,hr.filter_mono nhdsWithin_le_nhds] with e h₁ h₂
      exact w.lower_slack o hM hm hu h₁ h₂)
  simpa only [add_zero] using h

theorem y_tends : Tendsto (fun t => Equal.y γ (x t)) atTop (𝓝 1) := by
  let M := limsup (fun t => Equal.y γ (x t)) atTop
  let m := liminf (fun t => Equal.y γ (x t)) atTop
  have h₀ : 0 ≤ m := liminf_y_nonneg o w.ha w.ha' w.hb
  have hb := bounded_y o w.ha w.ha' w.hb
  have hb' := lower_bounded_y o
  have hm : m = 1-(1-m) := (sub_sub_cancel _ _).symm
  have hM : M = 1+(M-1) := by ring
  have hsup : M ≤ 1 := by
    by_contra! h
    have hu := sub_pos.mpr h
    have hv : 0 < 1-m := sub_pos.mpr (lt_of_not_ge (w.oneSideHigh o hM hu))
    have hv' : 1-m ≤ 1 := sub_le_self _ h₀
    exact incompatible_faces w.ha w.hd w.hb' w.hβ w.hβ' w.hβq w.hq w.hl w.hL
      w.hc w.he w.hk hu hv hv' (w.coeff_props hv hv').2.2 (w.upper_limit o hM hm hu hv hv')
      (w.lower_limit o hM hm hu)
  have hinf : 1 ≤ m := le_of_not_gt (fun h => w.oneSideLow o hm (sub_pos.mpr h) hsup)
  exact tendsto_of_le_liminf_of_limsup_le hinf hsup hb hb'

#print axioms upper_limit
#print axioms lower_limit
#print axioms y_tends
end Rates
end
end ReducedModel.Asymmetric

/- A shrinking interval for the first exit argument. -/
namespace ReducedModel.Asymmetric
open Set

variable {a b d β q L K U V η ε p x z f : ℝ}

/-- The corrected upper face has one positive root, bounded by the
uncorrected numerator at zero with its sign reversed. -/
theorem tube_root (hd : 0 < d) (hl : 0 < L) (hq : 0 ≤ q) (hk : 0 < K)
    (hv : 0 < V) (hsmall : 0 < (L+q)+(q*(d+L)-K)*V) :
    ∃ U, 0 < U ∧ U ≤ V*((L+q)+q*(d+L)*V) ∧ corrected d L q K U V = 0 ∧
      ∀ W, 0 < W → corrected d L q K W V = 0 → W = U := by
  let M := V*((L+q)+q*(d+L)*V)
  have hM : 0 < M := by
    unfold M
    positivity
  have hzero : corrected d L q K 0 V < 0 := by
    unfold corrected
    linarith only [mul_pos hv hsmall]
  have hright : 0 ≤ corrected d L q K M V := by
    change 0 ≤ M*(1+d*V)-M+K*(M+V)^2
    linarith only [mul_pos hM (mul_pos hd hv),mul_nonneg hk.le (sq_nonneg (M+V))]
  have hcont : ContinuousOn (fun u => corrected d L q K u V) (Icc 0 M) := by
    apply Continuous.continuousOn
    unfold corrected
    fun_prop
  obtain ⟨u,hu,he⟩ := intermediate_value_Icc hM.le hcont
    (show (0 : ℝ) ∈ Icc (corrected d L q K 0 V) (corrected d L q K M V)
      from ⟨hzero.le,hright⟩)
  change corrected d L q K u V = 0 at he
  have hu₀ : 0 < u := by
    refine lt_of_le_of_ne hu.1 ?_
    intro heq
    rw [← heq] at he
    exact hzero.ne he
  refine ⟨u,hu₀,hu.2,he,?_⟩
  intro W hW heW
  have hpos : 0 < 1+d*V+K*(W+u+2*V) := by positivity
  have hid : (W-u)*(1+d*V+K*(W+u+2*V)) = 0 := by
    unfold corrected at he heW
    linarith only [he,heW]
  exact sub_eq_zero.mp ((mul_eq_zero.mp hid).resolve_right hpos.ne')

/-- Both distances from the equilibrium can be made arbitrarily small
while the lower face retains a strictly positive margin. -/
theorem tube_select (hd : 0 < d) (hl : 0 < L) (hq : 0 ≤ q) (hk : 0 < K)
    (hc : L+q ≤ 1) (he : q*(d+L) ≤ q+K) (hε : 0 < ε) :
    ∃ V U, 0 < V ∧ V < 1 ∧ V < ε ∧ 0 < U ∧ U < ε ∧
      corrected d L q K U V = 0 ∧ (d+L)*U < 1 ∧ 0 < inwardGap d L q U V := by
  let M := (L+q)+q*(d+L)
  have hM : 0 < M := by
    unfold M
    positivity
  have hδ : 0 < min (min 1 ε) (min ((L+q)/K) (ε/M)) :=
    lt_min (lt_min one_pos hε)
      (lt_min (div_pos (add_pos_of_pos_of_nonneg hl hq) hk) (div_pos hε hM))
  obtain ⟨v,hv,hs⟩ := exists_between hδ
  obtain ⟨hv1,hvε⟩ := lt_min_iff.mp (lt_min_iff.mp hs).1
  obtain ⟨hvk,hvM⟩ := lt_min_iff.mp (lt_min_iff.mp hs).2
  have hqR := mul_nonneg hq (add_pos hd hl).le
  have hsmall : 0 < (L+q)+(q*(d+L)-K)*v := by
    linarith only [(lt_div_iff₀ hk).mp hvk,mul_nonneg hqR hv.le]
  obtain ⟨u,hu,hbound,hroot,_⟩ := tube_root hd hl hq hk hv hsmall
  have hbnd : (L+q)+q*(d+L)*v ≤ M := by
    unfold M
    linarith only [mul_le_of_le_one_right hqR hv1.le]
  have huε := (hbound.trans (mul_le_mul_of_nonneg_left hbnd hv.le)).trans_lt
    ((lt_div_iff₀ hM).mp hvM)
  exact ⟨v,u,hv,hv1,hvε,hu,huε,hroot,square_inward hd hl hq hk hc he hu hv hv1.le hroot.le⟩

/-- The zero-slack quadratic filter inequality is strict at the unit state. -/
theorem tube_unit (ha : 0 < a) (hd : 0 < d) (hb : b = a*d)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hl : 0 < L) (hL : L = (1-a)*(d+β)/a)
    (hv : 0 < V) (hv' : V < 1)
    (hη : η*(a+2*H d β V) = C a d β V*(b/(1-β*V))) :
    C a d β V+η*V^2 < 1 := by
  have h0 := H_den hβ hβ' hv'.le
  have hh := H_pos hd hβ hβ' hv hv'.le
  have hc := C_mul ha hd hβ hβ' hv hv'.le hL
  have hn := upper_den ha hd hβ hβ' hv hv'.le hL
  have heta : η*(1+(d+L)*V)*(a+2*H d β V) = b := by
    rw [mul_right_comm η, hη, mul_right_comm (C a d β V), hc, mul_div_cancel₀ _ h0.ne']
  have hetad : η*(1+(d+L)*V) < d := by
    apply lt_of_mul_lt_mul_right _ (show 0 ≤ a+2*H d β V by positivity)
    linarith only [heta,hb,mul_pos hd hh]
  apply lt_of_mul_lt_mul_right _ hn.le
  linarith only [hc,mul_lt_mul_of_pos_right hetad (sq_pos_of_pos hv),
    mul_pos (mul_pos hd hv) (sub_pos.mpr hv'),mul_nonneg hβ hv.le,mul_pos hl hv]

/-- The strict filter comparison at the upper face gives a strict
drift sign even when the corrected polynomial vanishes. -/
theorem tube_upper_affine (ha : 0 < a) (ha' : a < 1) (hd : 0 < d) (hb : b = a*d)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hβq : β = q*d)
    (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a)
    (hη : K ≤ (1-a)*η*(1+(d+L)*V)) (hr : corrected d L q K U V = 0)
    (hf : C a d β V*(1+U)+η*(U+V)^2 < f) :
    affine a b d (1+U) f < 1-β*V := by
  have hn := upper_den ha hd hβ hβ' hv hv' hL
  have he := (eq_div_iff hn.ne').mp (upper_face (U := U) (q := q) ha hd hβ hβ' hv hv' hL)
  have hs : 0 ≤ a*U+(1-a)*(C a d β V*(1+U)-1)-q*V+(1-a)*η*(U+V)^2 := by
    apply nonneg_of_mul_nonneg_left _ hn
    unfold corrected at hr
    linarith only [he,hr,mul_le_mul_of_nonneg_right hη (sq_nonneg (U+V))]
  unfold affine
  rw [hb]
  linarith only [mul_nonneg hd.le hs,mul_lt_mul_of_pos_left hf (mul_pos (sub_pos.mpr ha') hd),
    congrArg (fun v => v*V) hβq]

theorem tube_upper (ha : 0 < a) (ha' : a < 1) (hd : 0 < d) (hb : b = a*d)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hβq : β = q*d) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hu : 0 < U) (hv : 0 < V) (hv' : V ≤ 1) (hL : L = (1-a)*(d+β)/a)
    (hη : K ≤ (1-a)*η*(1+(d+L)*V)) (hr : corrected d L q K U V = 0)
    (hx : x = affine a b d (1+U) f) (hz : 1-V ≤ z)
    (hf : C a d β V*(1+U)+η*(U+V)^2 < f) :
    (1+U)*(x/Recip.D β p (1+U) z-1) < 0 := by
  have hx' : x < 1-β*V := by
    rw [hx]
    exact tube_upper_affine ha ha' hd hb hβ hβ' hβq hv hv' hL hη hr hf
  have hm := r_lower hp hp' (sub_nonneg.mpr hv') (show 1-V ≤ 1+U by linarith only [hu,hv]) hz
  have hD : 1-β*V ≤ Recip.D β p (1+U) z := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hm hβ]
  have hpD := (H_den hβ hβ' hv').trans_le hD
  exact mul_neg_of_pos_of_neg (add_pos one_pos hu)
    (sub_neg.mpr ((div_lt_one hpD).mpr (hx'.trans_le hD)))

#print axioms tube_root
#print axioms tube_select
#print axioms tube_unit
#print axioms tube_upper_affine
#print axioms tube_upper
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Set Filter Topology

/-- The scalar state stays strictly inside the interval if the derivative
points inward at each possible first contact. The derivative at time zero
is immaterial. -/
theorem tube_exit {y dy : ℝ → ℝ} {l u : ℝ}
    (hc : ContinuousOn y (Ici 0))
    (hd : ∀ t, 0 < t → HasDerivAt y (dy t) t)
    (hi : y 0 ∈ Ioo l u)
    (hin : ∀ t, 0 < t → (∀ s ∈ Icc 0 t, y s ∈ Icc l u) →
      (y t = l → 0 < dy t) ∧ (y t = u → dy t < 0)) :
    ∀ t, 0 ≤ t → y t ∈ Ioo l u := by
  intro t ht
  by_contra hbad
  let S := Ici (0 : ℝ) ∩ y ⁻¹' (Ioo l u)ᶜ
  have hclosed : IsClosed S :=
    hc.preimage_isClosed_of_isClosed isClosed_Ici isOpen_Ioo.isClosed_compl
  let T := sInf S
  have hmin : IsLeast S T :=
    hclosed.isLeast_csInf ⟨t,ht,hbad⟩ ⟨0,fun _ hs => hs.1⟩
  have hout : y T ∉ Ioo l u := hmin.1.2
  have hT : 0 < T := by
    refine lt_of_le_of_ne hmin.1.1 ?_
    intro he
    apply hout
    rw [← he]
    exact hi
  have hleft : ∀ s ∈ Ico 0 T, y s ∈ Ioo l u := by
    intro s hs
    by_contra hn
    exact hs.2.not_ge (hmin.2 (show s ∈ S from ⟨hs.1,hn⟩))
  have hfirst : y T ∈ Icc l u := by
    have hlim : Tendsto y (𝓝[<] T) (𝓝 (y T)) := (hd T hT).continuousAt.continuousWithinAt
    apply isClosed_Icc.mem_of_tendsto hlim
    filter_upwards [Ico_mem_nhdsLT hT] with s hs
    exact Ioo_subset_Icc_self (hleft s hs)
  have hbox : ∀ s ∈ Icc 0 T, y s ∈ Icc l u := by
    intro s hs
    rcases hs.2.eq_or_lt with he | hs'
    · rw [he]
      exact hfirst
    exact Ioo_subset_Icc_self (hleft s ⟨hs.1,hs'⟩)
  have hface := hin T hT hbox
  have hsl := (hasDerivAt_iff_tendsto_slope_left_right.mp (hd T hT)).1
  rcases hfirst.1.eq_or_lt with he | hl
  · apply (hface.1 he.symm).not_ge
    apply le_of_tendsto hsl
    filter_upwards [Ico_mem_nhdsLT hT] with s hs
    rw [slope_def_field,← he]
    exact (div_neg_of_pos_of_neg (sub_pos.mpr (hleft s hs).1) (sub_neg.mpr hs.2)).le
  have he : y T = u := hfirst.2.eq_or_lt.resolve_right (fun hu => hout ⟨hl,hu⟩)
  apply (hface.2 he).not_ge
  apply ge_of_tendsto hsl
  filter_upwards [Ico_mem_nhdsLT hT] with s hs
  rw [slope_def_field,he]
  exact (div_pos_of_neg_of_neg (sub_neg.mpr (hleft s hs).2) (sub_neg.mpr hs.2)).le

#print axioms tube_exit
end ReducedModel.Asymmetric

/- The inverse change from (y,f,z) to (x,w,z) is continuous at the
unit state. The same neighborhood comparison gives stability and
recovers the full limit from the one scalar limit. -/
namespace ReducedModel.Asymmetric.Rates
open Filter Real Set Topology

variable {a b β γ p d q L K : ℝ}
variable (w : Rates a b β γ p d q L K)
include w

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
end ReducedModel.Asymmetric.Rates

/- Finite-time comparison and the two strict filter bounds used at a first contact. -/
namespace ReducedModel.Asymmetric
open Set Real
variable {a b d β γ p L q K U V T : ℝ}

theorem keep_on {g v : ℝ → ℝ} (k : ℝ)
    (hc : ContinuousOn g (Ici 0)) (hd : ∀ t > 0, HasDerivAt g (v t) t)
    (hn : ∀ t ∈ Icc 0 T, 0 ≤ v t + k*g t) (hi : 0 < g 0) :
    ∀ t ∈ Icc 0 T, 0 < g t := by
  have hm : MonotoneOn (fun t => g t * exp (k*t)) (Icc 0 T) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun t => (v t + k*g t) * exp (k*t))
      (convex_Icc _ _) ((hc.mono Icc_subset_Ici_self).mul
        (continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn)
    · intro t ht
      rw [interior_Icc] at ht
      apply HasDerivAt.hasDerivWithinAt
      apply ((hd t ht.1).mul ((hasDerivAt_id' t).const_mul k).exp).congr_deriv
      ring
    · intro t ht
      rw [interior_Icc] at ht
      exact mul_nonneg (hn t ⟨ht.1.le,ht.2.le⟩) (exp_pos _).le
  intro t ht
  have h₁ : 0 < g t * exp (k*t) :=
    (mul_pos hi (exp_pos (k*0))).trans_le (hm ⟨le_rfl,ht.1.trans ht.2⟩ ht ht.1)
  exact pos_of_mul_pos_left h₁ (exp_pos _).le

theorem filter_on {g u : ℝ → ℝ} {l r k : ℝ}
    (hk : 0 < k) (hc : ContinuousOn g (Ici 0))
    (hd : ∀ t > 0, HasDerivAt g (k*(u t-g t)) t)
    (hu : ∀ t ∈ Icc 0 T, u t ∈ Icc l r) (hi : g 0 ∈ Ioo l r) :
    ∀ t ∈ Icc 0 T, g t ∈ Ioo l r := by
  have hlo := keep_on (T := T) (g := fun t => g t-l) (v := fun t => k*(u t-g t)) k
    (hc.sub continuousOn_const) (fun t ht => (hd t ht).sub_const l)
    (fun t ht => by linarith only [mul_le_mul_of_nonneg_left (hu t ht).1 hk.le])
    (sub_pos.mpr hi.1)
  have hhi := keep_on (T := T) (g := fun t => r-g t) (v := fun t => -(k*(u t-g t))) k
    (continuousOn_const.sub hc) (fun t ht => (hd t ht).const_sub r)
    (fun t ht => by linarith only [mul_le_mul_of_nonneg_left (hu t ht).2 hk.le])
    (sub_pos.mpr hi.2)
  exact fun t ht => ⟨sub_pos.mp (hlo t ht),sub_pos.mp (hhi t ht)⟩

theorem strict_comparison {f y h : ℝ → ℝ} {C H k η m B J : ℝ}
    (ha : 0 < a) (hc : 0 ≤ C) (he : 0 ≤ η) (hm : 0 ≤ m) (hk : 0 ≤ k)
    (hC : C*(a+H) = a) (hη : η*(a+2*H) = C*k)
    (hb : 0 ≤ B) (hB : B*(a-J) = a)
    (cf : ContinuousOn f (Ici 0)) (cy : ContinuousOn y (Ici 0))
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t)
    (hy : ∀ t ∈ Icc 0 T, m ≤ y t)
    (hd : ∀ t ∈ Icc 0 T, -J ≤ h t ∧ h t ≤ H-k*(y t-m))
    (h₁ : C*y 0+η*(y 0-m)^2 < f 0) (h₂ : f 0 < B*y 0) :
    ∀ t ∈ Icc 0 T, C*y t+η*(y t-m)^2 < f t ∧ f t < B*y t := by
  have hlo : ∀ t ∈ Icc 0 T, 0 < f t-C*y t-η*(y t-m)^2 := by
    refine keep_on (g := fun t => f t-C*y t-η*(y t-m)^2)
      (v := fun t => a*(y t-f t)-C*(y t*h t)-η*(2*(y t-m)*(y t*h t))) a
      ((cf.sub (continuousOn_const.mul cy)).sub
        (continuousOn_const.mul ((cy.sub continuousOn_const).pow 2))) ?_ ?_ (by linarith only [h₁])
    · intro t ht
      apply (((df t ht).sub ((dy t ht).const_mul C)).sub
        ((((dy t ht).sub_const m).pow 2).const_mul η)).congr_deriv
      norm_num
    · exact fun t ht => TailInward.corrected_sign ha hc he hm (hy t ht) hk (hd t ht).2 hC hη
  have hhi := keep_on (T := T) (g := fun t => B*y t-f t)
    (v := fun t => B*(y t*h t)-a*(y t-f t)) a ((continuousOn_const.mul cy).sub cf)
    (fun t ht => ((dy t ht).const_mul B).sub (df t ht))
    (fun t ht => by
      linarith only [mul_le_mul_of_nonneg_left (hd t ht).1 (mul_nonneg hb (hm.trans (hy t ht))),
        congrArg (fun u => u*y t) hB]) (sub_pos.mpr h₂)
  exact fun t ht => ⟨by linarith only [hlo t ht],sub_pos.mp (hhi t ht)⟩

#print axioms keep_on
#print axioms filter_on
#print axioms strict_comparison
end ReducedModel.Asymmetric

/- A neighborhood at the unit state satisfying the two strict filter
comparisons and the three open interval conditions. -/
namespace ReducedModel.Asymmetric
open Filter Set Topology

def Inside (a b d β γ U V : ℝ) (v : Triple) : Prop :=
  Equal.y γ v ∈ Ioo (1-V) (1+U) ∧
  Recip.filt a b γ v ∈ Ioo (1-V) (1+U) ∧
  v.2.2 ∈ Ioo (1-V) (1+U) ∧
  C a d β V * Equal.y γ v + coeff a b d β V * (Equal.y γ v - (1-V))^2 <
    Recip.filt a b γ v ∧
  Recip.filt a b γ v < B a d β U * Equal.y γ v

namespace Rates
variable {a b β γ p d q L K : ℝ}

theorem start (w : Rates a b β γ p d q L K) {U V : ℝ}
    (hu : 0 < U) (hv : 0 < V) (hv' : V < 1) (hcap : (d+L)*U < 1) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ v, dist v unitState < δ → Inside a b d β γ U V v := by
  have hd : unitState ∈ Equal.domain := ⟨one_pos, one_pos⟩
  have cy := Equal.y_at γ hd
  have cf := Recip.filt_at a b γ hd
  have cz : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have hy : Equal.y γ unitState = 1 := by simp [Equal.y, unitState]
  have hf : Recip.filt a b γ unitState = 1 := by
    simp [Recip.filt, Equal.S, Equal.y, unitState]
  have hi : Ioo (1-V) (1+U) ∈ 𝓝 (1 : ℝ) :=
    Ioo_mem_nhds (sub_lt_self _ hv) (lt_add_of_pos_right _ hu)
  have hiy : Ioo (1-V) (1+U) ∈ 𝓝 (Equal.y γ unitState) := by rw [hy]; exact hi
  have hif : Ioo (1-V) (1+U) ∈ 𝓝 (Recip.filt a b γ unitState) := by rw [hf]; exact hi
  have h₁ : C a d β V * Equal.y γ unitState +
      coeff a b d β V * (Equal.y γ unitState - (1-V))^2 < Recip.filt a b γ unitState := by
    rw [hy, hf, mul_one, sub_sub_cancel]
    exact tube_unit w.ha w.hd w.hb' w.hβ w.hβ' w.hl w.hL hv hv'
      (w.coeff_props hv hv'.le).2.1
  have h₂ : Recip.filt a b γ unitState < B a d β U * Equal.y γ unitState := by
    rw [hy, hf, mul_one]
    exact (B_bounds w.ha w.hd w.hβ hu w.hL hcap).2.2
  have cl := (cy.const_mul (C a d β V)).add
    (((cy.sub_const (1-V)).pow 2).const_mul (coeff a b d β V))
  have cr := cy.const_mul (B a d β U)
  have hs : ∀ᶠ v in 𝓝 unitState, Inside a b d β γ U V v := by
    filter_upwards [cy.eventually_mem hiy, cf.eventually_mem hif, cz.eventually_mem hi,
      cl.eventually_lt cf h₁, cf.eventually_lt cr h₂] with v h1 h2 h3 h4 h5
    exact ⟨h1, h2, h3, h4, h5⟩
  obtain ⟨δ, hδ, hstart⟩ := Metric.eventually_nhds_iff.mp hs
  exact ⟨δ, hδ, fun _ hv₀ => hstart hv₀⟩

#print axioms start
end Rates
end ReducedModel.Asymmetric

/- Stability follows by a first contact for y. Until any such contact,
both comparisons for the affine filter are strict. -/
namespace ReducedModel.Asymmetric.Rates
open Real Set

variable {a b β γ p d q L K U V T : ℝ} {x : ℝ → Triple}
variable (w : Rates a b β γ p d q L K) (o : Recip.Orbit a b β γ p x)

include w o in
lemma two_filters (hv' : V < 1) (hi : Inside a b d β γ U V (x 0))
    (hy : ∀ s ∈ Icc 0 T, Equal.y γ (x s) ∈ Icc (1-V) (1+U)) :
    ∀ s ∈ Icc 0 T, Recip.filt a b γ (x s) ∈ Ioo (1-V) (1+U) ∧
      (x s).2.2 ∈ Ioo (1-V) (1+U) := by
  have cf : ContinuousOn (fun s => Recip.filt a b γ (x s)) (Ici 0) :=
    fun t ht => (Recip.filt_at (v := x t) a b γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have cz : ContinuousOn (fun s => Equal.Z γ (x s)) (Ici 0) :=
    fun t ht => (Equal.Z_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have hf := filter_on w.ha cf (TailInward.affine_filter o w.ha w.ha' w.hb) hy hi.2.1
  have h0 := sub_pos.mpr hv'
  have hZ : ∀ s ∈ Icc 0 T, Equal.Z γ (x s) ∈ Ioo ((1-V)^γ) ((1+U)^γ) := by
    refine filter_on (u := fun s => Equal.Y γ (x s)) w.hg cz (fun _ ht => o.dZ ht) ?_ ?_
    · intro t ht
      exact ⟨rpow_le_rpow h0.le (hy t ht).1 w.hg.le,
        rpow_le_rpow (Equal.y_pos γ (o.pos t ht.1).2).le (hy t ht).2 w.hg.le⟩
    · exact ⟨rpow_lt_rpow h0.le hi.2.2.1.1 w.hg,
        rpow_lt_rpow (o.pos 0 le_rfl).2.2.le hi.2.2.1.2 w.hg⟩
  intro t ht
  have hz := (o.pos t ht.1).2.2
  exact ⟨hf t ht,(rpow_lt_rpow_iff h0.le hz.le w.hg).mp (hZ t ht).1,
    (rpow_lt_rpow_iff hz.le ((o.pos 0 le_rfl).2.2.trans hi.2.2.1.2).le w.hg).mp (hZ t ht).2⟩

include w o in
lemma compare_on (hu : 0 < U) (hv : 0 < V) (hv' : V < 1) (hcap : (d+L)*U < 1)
    (hi : Inside a b d β γ U V (x 0))
    (hy : ∀ s ∈ Icc 0 T, Equal.y γ (x s) ∈ Icc (1-V) (1+U)) :
    ∀ s ∈ Icc 0 T, C a d β V*Equal.y γ (x s) +
        coeff a b d β V*(Equal.y γ (x s)-(1-V))^2 < Recip.filt a b γ (x s) ∧
      Recip.filt a b γ (x s) < B a d β U*Equal.y γ (x s) := by
  have hf := w.two_filters o hv' hi hy
  have cf : ContinuousOn (fun s => Recip.filt a b γ (x s)) (Ici 0) :=
    fun t ht => (Recip.filt_at (v := x t) a b γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have cy : ContinuousOn (fun s => Equal.y γ (x s)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have hC := C_bounds w.ha w.hd w.hβ w.hβ' hv hv'.le
  have hB := B_bounds w.ha w.hd w.hβ hu w.hL hcap
  have he := w.coeff_props hv hv'.le
  have hk := div_pos w.hb (H_den w.hβ w.hβ' hv'.le)
  refine strict_comparison (T := T) (h := fun t => Recip.speed β γ p (x t)-1)
    w.ha hC.2.1.le he.1.le (sub_pos.mpr hv').le hk.le (div_mul_cancel₀ _ hC.1.ne') he.2.1
    (one_pos.trans hB.2.2).le (div_mul_cancel₀ _ hB.2.1.ne') cf cy
    (TailInward.affine_filter o w.ha w.ha' w.hb) o.dy (fun t ht => (hy t ht).1)
    ?_ hi.2.2.2.1 hi.2.2.2.2
  intro t ht
  have hx := o.pos t ht.1
  obtain ⟨hf',hz⟩ := hf t ht
  refine ⟨lower_slope w.hd w.ha' w.hb' w.hβ w.hβ' w.hp w.hp' hu hx.1 (w.state _)
    (Equal.y_pos γ hx.2) hx.2.2 (hy t ht).2 hz.2.le hf'.2.le w.ha,?_⟩
  have hh := upper_slope (ε := 0) w.hd w.ha' w.hb' w.hβ w.hβ' w.hp w.hp' hv'.le
    hx.1 (w.state _) (hy t ht).1 hz.1.le (by rw [sub_zero]; exact hf'.1.le)
  simpa only [capRate, mul_zero, add_zero, H, Recip.speed] using hh

include w in
lemma lower_in (hu : 0 < U) (hv' : V < 1) (hcap : (d+L)*U < 1)
    (hgap : 0 < inwardGap d L q U V) {v : Triple} (hx : v ∈ orthant)
    (hy : Equal.y γ v = 1-V) (hy' : Equal.y γ v ≤ 1+U) (hz' : 1-V ≤ v.2.2) (hz : v.2.2 ≤ 1+U)
    (hf : Recip.filt a b γ v < B a d β U*Equal.y γ v) :
    0 < Equal.y γ v*(Recip.speed β γ p v-1) := by
  have ht : (q+L)*U-q*(d+L)*U^2 < V*(1-d*U) := by
    unfold inwardGap at hgap
    linarith only [hgap]
  have hl := lower_margin w.ha w.hd w.hb' w.hβ w.hβq hu w.hL hcap ht
  have h₁ : 1+β*U < v.1 := by
    rw [w.state v,hy]
    rw [hy] at hf
    exact hl.trans_le (affine_anti w.ha' w.hd w.hb le_rfl hf.le)
  have hpos := Equal.y_pos γ hx.2
  have h₂ := r_upper w.hp w.hp' hpos hx.2.2 hy' hz
  have h₃ := r_lower w.hp w.hp' (sub_pos.mpr hv').le hy.ge
    hz'
  have hD : Recip.D β p (Equal.y γ v) v.2.2 ≤ 1+β*U := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left h₂ w.hβ]
  have hD' : 0 < Recip.D β p (Equal.y γ v) v.2.2 :=
    add_pos_of_pos_of_nonneg (sub_pos.mpr w.hβ')
      (mul_nonneg w.hβ ((sub_pos.mpr hv').le.trans h₃))
  exact mul_pos hpos (sub_pos.mpr ((one_lt_div hD').mpr (hD.trans_lt h₁)))

include w o in
theorem stay (hu : 0 < U) (hv : 0 < V) (hv' : V < 1)
    (hr : corrected d L q K U V = 0) (hcap : (d+L)*U < 1)
    (hgap : 0 < inwardGap d L q U V) (hi : Inside a b d β γ U V (x 0)) :
    ∀ t ≥ 0, Inside a b d β γ U V (x t) := by
  have cy : ContinuousOn (fun s => Equal.y γ (x s)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  have h : ∀ t ≥ 0, Equal.y γ (x t) ∈ Ioo (1-V) (1+U) := by
    refine tube_exit cy o.dy hi.1 ?_
    intro t ht hy
    have he : t ∈ Icc 0 t := ⟨ht.le,le_rfl⟩
    have hz := (w.two_filters o hv' hi hy t he).2
    obtain ⟨hf,hf'⟩ := w.compare_on o hu hv hv' hcap hi hy t he
    constructor
    · exact fun h₁ => w.lower_in hu hv' hcap hgap (o.pos t ht.le) h₁ (hy t he).2 hz.1.le hz.2.le hf'
    · intro h₁
      have hx := w.state (x t)
      unfold Recip.speed
      rw [h₁] at hx hf ⊢
      rw [show 1+U-(1-V) = U+V by ring] at hf
      exact tube_upper w.ha w.ha' w.hd w.hb' w.hβ w.hβ' w.hβq w.hp w.hp' hu hv hv'.le
        w.hL (w.coeff_props hv hv'.le).2.2 hr hx hz.1.le hf
  intro t ht
  have he : t ∈ Icc 0 t := ⟨ht,le_rfl⟩
  have hy : ∀ s ∈ Icc 0 t, Equal.y γ (x s) ∈ Icc (1-V) (1+U) :=
    fun s hs => Ioo_subset_Icc_self (h s hs.1)
  obtain ⟨hf,hz⟩ := w.two_filters o hv' hi hy t he
  exact ⟨h t ht,hf,hz,w.compare_on o hu hv hv' hcap hi hy t he⟩

include w in
theorem stable : Stable (Recip.Orbit a b β γ p) unitState := by
  intro ε hε
  obtain ⟨δ,hδ,close⟩ := w.recover_close hε
  obtain ⟨V,U,hv,hv',hV,hu,hU,hr,hcap,hgap⟩ :=
    tube_select w.hd w.hl w.hq w.hk w.hc w.he hδ
  obtain ⟨r,hr',hstart⟩ := w.start hu hv hv' hcap
  refine ⟨r,hr',?_⟩
  intro x o hi t ht
  have hbnd (s : ℝ) (hs : s ∈ Ioo (1-V) (1+U)) : dist s 1 < δ := by
    rw [Real.dist_eq,abs_lt]
    constructor <;> linarith only [hs.1,hs.2,hV,hU]
  obtain ⟨hy,hf,hz,_⟩ := w.stay o hu hv hv' hr hcap hgap (hstart _ hi) t ht
  exact close (x t) (o.pos t ht) (hbnd _ hy) (hbnd _ hf) (hbnd _ hz)

include w in
theorem attracts : Attracts (Recip.Orbit a b β γ p) unitState :=
  w.attracts_of_y (fun _ o => w.y_tends o)

#print axioms two_filters
#print axioms compare_on
#print axioms lower_in
#print axioms stay
#print axioms stable
#print axioms attracts
end ReducedModel.Asymmetric.Rates

/- The quadratic comparison in the original forward-solution variables. -/
namespace ReducedModel
open Filter Topology
noncomputable section

def squareCondition (a b β : ℝ) : Prop :=
  a ≤ 3/7 ∧ (1-a)*(b+a*β)/a^2+a*β/b ≤ 1

/-- The full interval up to the endpoint of the quadratic family
satisfies the comparison inequality for the slow range. -/
theorem square_family {a b β : ℝ} (ha : 0 < a) (ha₁ : a ≤ 3/7)
    (hb : b = a^2) (hβ : β ≤ a^2/(2-a)) : squareCondition a b β := by
  have h := (le_div_iff₀ (show 0 < 2-a by linarith only [ha₁])).mp hβ
  refine ⟨ha₁,?_⟩
  rw [hb,← add_div]
  apply (div_le_iff₀ (sq_pos_of_pos ha)).mpr
  linarith only [mul_le_mul_of_nonneg_left h ha.le]

variable {l δ μ τ h γ p : ℝ}

/-- Transfer the comparison to the original variables for every positive
γ and nonnegative p. The high-power theorem covers p ≥ 1. -/
theorem global_square (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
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
  have w := Asymmetric.rates_of_condition (div_pos hδ hμ) hbound.1 (div_pos hq hv)
    hβ hβ' hγ hp hp₁ hbound.2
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

/-- The previous alternatives and the quadratic criterion. -/
theorem stability_square (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h))) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hs : squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h))
  · exact global_square hl hδ hμ hτ hh hγ hp hr hs
  exact stability_quarter hl hδ hμ hτ hh hγ hp hr (by tauto)

theorem stability_square_family (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (ha₁ : δ/μ ≤ 3/7)
    (hb : bridgeQ l δ μ τ h / bridgeV l δ μ τ h = (δ/μ)^2)
    (hβ : 1-1/(1+h*bridgeQ l δ μ τ h) ≤ (δ/μ)^2/(2-δ/μ)) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) :=
  global_square hl hδ hμ hτ hh hγ hp hr (square_family (div_pos hδ hμ) ha₁ hb hβ)

#print axioms square_family
#print axioms global_square
#check stability_square
#print axioms stability_square
#print axioms stability_square_family
end
end ReducedModel

/- A whole slice of the added condition is disjoint from the previous
disjunction, and its small-rate endpoint has a concrete realization. -/
namespace ReducedModel

theorem square_separation {a b β γ p h : ℝ} (ha : a ≤ 3/7) (hb : 0 < b)
    (hg : 0 < γ) (hg' : γ < 1/4) (hp : p+γ < 1) (hh : 0 < h) :
    ¬ (1 ≤ p+γ ∨ h = 0 ∨ min (1/(1+γ)) (Slower.cutoff b γ) ≤ a ∨
      boxCondition a b β γ ∨ quarterCondition a b β γ) := by
  have h₁ : a < 1/(1+γ) := by
    apply (lt_div_iff₀ (add_pos one_pos hg)).mpr
    linarith only [hg',mul_le_mul_of_nonneg_right ha (add_pos one_pos hg).le]
  have h₂ : a < Slower.cutoff b γ := by
    obtain ⟨ht,_,hm,_⟩ := Slower.facts hb hg (by linarith only [hg'])
    have hz := sq_pos_of_pos (add_pos (hg.trans_le hm) ht)
    apply lt_of_lt_of_le (show a < 1/2 by linarith only [ha])
    apply (le_div_iff₀ hz).mpr
    linarith only [sq_nonneg (Slower.weight b γ-Slower.lower b γ)]
  rintro (h₃|h₃|h₃|h₃|h₃)
  · exact hp.not_ge h₃
  · exact hh.ne' h₃
  · exact (lt_min h₁ h₂).not_ge h₃
  · linarith only [ha,hg',h₃.1]
  · exact hg'.not_ge h₃.1

/-- Here the center is (1,1,1/10000), the saturation fraction is
1/19900 and the square inequality is an equality. -/
theorem square_endpoint :
    let sol := Forward (101/10000) (1/100) 1 (19900/19899) (10000/19899) (1/100) 0
    Stable sol (1,1,1/10000) ∧ Attracts sol (1,1,1/10000) := by
  have h := stability_square_family (l := 101/10000) (δ := 1/100) (μ := 1)
    (τ := 19900/19899) (h := 10000/19899) (γ := 1/100) (p := 0)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num [bridgeQ,bridgeV]) (by norm_num [bridgeQ])
  have hc : center (101/10000) (1/100) 1 (19900/19899) (10000/19899) =
      (1,1,1/10000) := by norm_num [center,bridgeQ,bridgeV]
  rw [hc] at h
  exact h

#print axioms square_separation
#print axioms square_endpoint
end ReducedModel
