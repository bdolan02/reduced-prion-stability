import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Calculus and sign of the relative entropy for the normalized ODE, p ≥ 1.
The convergence argument and change of coordinates are in the accompanying note. -/
namespace Above
open Real MeasureTheory Set
noncomputable section

def L (q : ℝ) := q - 1 - log q
def V (p w : ℝ) := (1 + (p - 1) * w) / p
def g (p k t : ℝ) := log (V p (t ^ k))
def J (p k t : ℝ) := ∫ u in (1 : ℝ)..t, g p k u
def I (p k t : ℝ) := t * g p k t - J p k t

variable {a b β p k t r z P : ℝ}

lemma vpos (hp : 1 ≤ p) {w : ℝ} (hw : 0 < w) : 0 < V p w := by
  have : 0 < p := by linarith
  have := sub_nonneg.mpr hp
  unfold V
  positivity

lemma gcont (hp : 1 ≤ p) (ht : 0 < t) : ContinuousAt (g p k) t := by
  have h := vpos hp (rpow_pos_of_pos ht k)
  exact ContinuousAt.log (((continuousAt_const.add
    (continuousAt_const.mul (continuousAt_id.rpow_const (Or.inl ht.ne')))).div_const _)) h.ne'

lemma gint (hp : 1 ≤ p) (ht : 0 < t) : IntervalIntegrable (g p k) volume 1 t := by
  apply ContinuousOn.intervalIntegrable
  intro x hx
  exact (gcont hp (lt_of_lt_of_le (lt_min one_pos ht) hx.1)).continuousWithinAt

lemma derivJ (hp : 1 ≤ p) (ht : 0 < t) : HasDerivAt (J p k) (g p k t) t := by
  apply intervalIntegral.integral_hasDerivAt_right (gint hp ht) _ (gcont hp ht)
  exact ContinuousAt.stronglyMeasurableAtFilter isOpen_Ioi
    (fun _ hx => gcont hp hx) t ht

lemma gmono (hp : 1 ≤ p) (hk : 0 < k) {u v : ℝ} (hu : 0 < u) (huv : u ≤ v) :
    g p k u ≤ g p k v := by
  have hp' : 0 < p := by linarith
  exact log_le_log (vpos hp (rpow_pos_of_pos hu k)) (div_le_div_of_nonneg_right
    (add_le_add_right (mul_le_mul_of_nonneg_left
      (rpow_le_rpow hu.le huv hk.le) (sub_nonneg.mpr hp)) _) hp'.le)

lemma gone (hp : 1 ≤ p) : g p k 1 = 0 := by
  have hp' : p ≠ 0 := by linarith
  simp [g, V, show 1 + (p - 1) = p by ring, hp']

lemma Isign (hp : 1 ≤ p) (hk : 0 < k) (ht : 0 < t) :
    0 ≤ (t ^ k - 1) * I p k t := by
  have hi : IntervalIntegrable (g p k) volume 1 t := gint hp ht
  rcases le_total 1 t with h|h
  · have hv := gmono hp hk one_pos h
    rw [gone hp] at hv
    have hJ : J p k t ≤ (t - 1) * g p k t := by
      unfold J
      simpa only [intervalIntegral.integral_const, smul_eq_mul] using
        (intervalIntegral.integral_mono_on h hi (intervalIntegrable_const (c := g p k t))
          (fun u hu => gmono hp hk (lt_of_lt_of_le one_pos hu.1) hu.2))
    exact mul_nonneg (sub_nonneg.mpr (one_le_rpow h hk.le)) (by unfold I; linarith)
  · have hv := gmono hp hk ht h
    rw [gone hp] at hv
    have hJ : 0 ≤ J p k t := by
      unfold J
      rw [intervalIntegral.integral_symm, ← intervalIntegral.integral_neg]
      apply intervalIntegral.integral_nonneg h
      intro u hu
      have hu' := gmono hp hk (lt_of_lt_of_le ht hu.1) hu.2
      rw [gone hp] at hu'
      exact neg_nonneg.mpr hu'
    exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr (rpow_le_one ht.le h hk.le))
      (sub_nonpos.mpr ((mul_nonpos_of_nonneg_of_nonpos ht.le hv).trans hJ))

lemma same_sign (hr : 0 < r) (hz : 0 < z) (hk : 0 < k) :
    0 ≤ (r - z) * ((r / z) ^ k - 1) := by
  rcases le_total r z with h|h
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h)
      (sub_nonpos.mpr (rpow_le_one (by positivity) ((div_le_one hz).mpr h) hk.le))
  · exact mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr (one_le_rpow ((one_le_div hz).mpr h) hk.le))

lemma log_sign {v : ℝ} (hP : 0 < P) (hv : 0 < v) : 0 ≤ (P - v) * (log P - log v) := by
  rcases le_total P v with h|h
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h) (sub_nonpos.mpr (log_le_log hP h))
  · exact mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr (log_le_log hv h))

def loss (a b β p k P r z : ℝ) :=
  let w := (r / z) ^ k
  (a + b) * (P - 1)^2 / P +
    β * p * r * ((P - V p w) * (log P - log (V p w))) +
    a * β * (p - 1) / p * ((r - z) * (w - 1)) +
    β * z * ((w - 1) * I p k (r / z))

theorem loss_nonneg (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hp : 1 ≤ p)
    (hk : 0 < k) (hP : 0 < P) (hr : 0 < r) (hz : 0 < z) :
    0 ≤ loss a b β p k P r z := by
  have hp' : 0 < p := by linarith
  have hq := sub_nonneg.mpr hp
  have h₁ := log_sign hP (vpos hp (rpow_pos_of_pos (div_pos hr hz) k))
  have h₂ := same_sign hr hz hk
  have h₃ := Isign hp hk (div_pos hr hz)
  unfold loss
  dsimp only
  positivity

lemma derivL {u : ℝ → ℝ} {d : ℝ} (hu : 0 < u t) (du : HasDerivAt u d t) :
    HasDerivAt (fun s => L (u s)) ((1 - 1 / u t) * d) t := by
  apply ((du.sub_const 1).sub (du.log hu.ne')).congr_deriv
  ring

def D (β r : ℝ) := 1 + β * (r - 1)
def energy (a b β p k x y r z : ℝ) :=
  D β r * L (x / D β r) + b * L y + (a * β / p) * (L r + (p - 1) * L z) +
    β * (z * J p k (r / z))

lemma perspectiveL {x d : ℝ → ℝ} {X H : ℝ} (hx : 0 < x t) (hd : 0 < d t)
    (dx : HasDerivAt x X t) (dd : HasDerivAt d H t) :
    HasDerivAt (fun s => d s * L (x s / d s))
      ((1 - 1 / (x t / d t)) * X - H * log (x t / d t)) t := by
  apply (dd.mul (derivL (u := x / d) (div_pos hx hd) (dx.div dd hd.ne'))).congr_deriv
  simp only [Pi.div_apply, L]
  field_simp
  ring

lemma perspectiveJ {r z : ℝ → ℝ} {R Z : ℝ} (hp : 1 ≤ p)
    (hr : 0 < r t) (hz : 0 < z t) (dr : HasDerivAt r R t) (dz : HasDerivAt z Z t) :
    HasDerivAt (fun s => z s * J p k (r s / z s))
      (R * g p k (r t / z t) - Z * I p k (r t / z t)) t := by
  have hj : HasDerivAt (J p k) (g p k (r t / z t)) ((r / z) t) := derivJ hp (div_pos hr hz)
  apply (dz.mul (hj.comp t (dr.div dz hz.ne'))).congr_deriv
  simp only [Function.comp_apply, Pi.div_apply, I]
  field_simp
  ring

def xRate (a b β P y r : ℝ) := a + b - (a * D β r + b * y) * P
def rRate (p k P r z : ℝ) := p * r * (P - V p ((r / z) ^ k))

lemma cancellation {y : ℝ} (hp : 1 ≤ p) (hP : 0 < P) (hy : 0 < y) (hr : 0 < r) (hz : 0 < z) :
    (1 - 1/P) * xRate a b β P y r - β * rRate p k P r z * log P +
      b * ((1 - 1/y) * (y * (P - 1))) +
      a * β / p * ((1 - 1/r) * rRate p k P r z +
        (p - 1) * ((1 - 1/z) * (z * ((r / z) ^ k - 1)))) +
      β * (rRate p k P r z * g p k (r / z) - z * ((r / z) ^ k - 1) * I p k (r / z)) =
    -loss a b β p k P r z := by
  have hp' : 0 < p := by linarith
  unfold loss xRate rRate g D
  dsimp only
  generalize (r / z) ^ k = w
  generalize I p k (r / z) = j
  generalize log (V p w) = l
  unfold V
  field_simp
  ring

/-- The normalized system written with the redundant coordinate r.
Here k = γ / p. The hypothesis on r' is the logarithmic derivative of r = y^p z^(1-p). -/
theorem derivative {x y r z : ℝ → ℝ}
    (hp : 1 ≤ p) (hx : 0 < x t) (hy : 0 < y t) (hr : 0 < r t) (hz : 0 < z t)
    (hd : 0 < D β (r t))
    (dx : HasDerivAt x (xRate a b β (x t / D β (r t)) (y t) (r t)) t)
    (dy : HasDerivAt y (y t * (x t / D β (r t) - 1)) t)
    (dr : HasDerivAt r (rRate p k (x t / D β (r t)) (r t) (z t)) t)
    (dz : HasDerivAt z (z t * ((r t / z t) ^ k - 1)) t) :
    HasDerivAt (fun s => energy a b β p k (x s) (y s) (r s) (z s))
      (-loss a b β p k (x t / D β (r t)) (r t) (z t)) t := by
  have dd : HasDerivAt (fun s => D β (r s)) (β * rRate p k (x t / D β (r t)) (r t) (z t)) t :=
    ((dr.sub_const 1).const_mul β).const_add 1
  have d₁ := perspectiveL hx (show 0 < (fun s => D β (r s)) t from hd) dx dd
  have d₂ := (derivL hy dy).const_mul b
  have d₃ := ((derivL hr dr).add ((derivL hz dz).const_mul (p-1))).const_mul (a * β / p)
  have d₄ := (perspectiveJ (k := k) hp hr hz dr dz).const_mul β
  exact (((d₁.add d₂).add d₃).add d₄).congr_deriv (cancellation hp (div_pos hx hd) hy hr hz)

#print axioms derivative
#print axioms loss_nonneg
end
end Above

namespace Above
open Real

/-- The zero-loss locus is a curve before using invariance. -/
theorem loss_eq_zero_iff {a b β p k P r z : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hβ : 0 < β) (hp : 1 < p)
    (hk : 0 < k) (hP : 0 < P) (hr : 0 < r) (hz : 0 < z) :
    loss a b β p k P r z = 0 ↔ P = 1 ∧ r = z := by
  have hp' : 0 < p := by linarith
  have hq := sub_pos.mpr hp
  constructor
  · intro h
    have h₁ := log_sign hP (vpos hp.le (rpow_pos_of_pos (div_pos hr hz) k))
    have h₂ := same_sign hr hz hk
    have h₃ := Isign hp.le hk (div_pos hr hz)
    constructor
    · by_contra hn
      have hs : 0 < (P-1)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hn)
      have pos : 0 < loss a b β p k P r z := by
        unfold loss
        dsimp only
        positivity
      exact pos.ne' h
    · by_contra hn
      have hs : 0 < (r-z) * ((r/z)^k-1) := by
        rcases lt_or_gt_of_ne hn with hlt|hlt
        · have hw := rpow_lt_rpow (div_pos hr hz).le ((div_lt_one hz).mpr hlt) hk
          rw [one_rpow] at hw
          exact mul_pos_of_neg_of_neg (sub_neg.mpr hlt) (sub_neg.mpr hw)
        · have hw := rpow_lt_rpow zero_le_one ((one_lt_div hz).mpr hlt) hk
          rw [one_rpow] at hw
          exact mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hw)
      have pos : 0 < loss a b β p k P r z := by
        unfold loss
        dsimp only
        positivity
      exact pos.ne' h
  · rintro ⟨rfl,rfl⟩
    have he : V p 1 = 1 := by
      unfold V
      rw [mul_one, show 1+(p-1)=p by ring, div_self hp'.ne']
    simp [loss, div_self hr.ne', he]

#print axioms loss_eq_zero_iff
end Above

namespace Above
open Filter Topology

/-- A solution cannot remain on the zero-loss curve away from equilibrium.
The coordinate implication follows from r = y^p z^(1-p) on the positive orthant. -/
theorem zero_loss_orbit {a b β p k t : ℝ} {x y r z : ℝ → ℝ}
    (ha : 0 < a) (hb : 0 < b) (hβ : 0 < β) (hp : 1 < p) (hk : 0 < k)
    (dx : HasDerivAt x (xRate a b β (x t / D β (r t)) (y t) (r t)) t)
    (dy : HasDerivAt y (y t * (x t / D β (r t) - 1)) t)
    (h : ∀ᶠ u in 𝓝 t, 0 < x u ∧ 0 < D β (r u) ∧ 0 < r u ∧ 0 < z u ∧
      (r u = z u → y u = z u) ∧ loss a b β p k (x u / D β (r u)) (r u) (z u) = 0) :
    x t = 1 ∧ y t = 1 ∧ z t = 1 := by
  have curve : ∀ᶠ u in 𝓝 t, x u / D β (r u) = 1 ∧ r u = z u ∧ y u = z u ∧ x u = D β (y u) := by
    filter_upwards [h] with u hu
    obtain ⟨hx, hd, hr, hz', he, hzero⟩ := hu
    obtain ⟨hP, hrz⟩ := (loss_eq_zero_iff ha hb hβ hp hk (div_pos hx hd) hr hz').mp hzero
    refine ⟨hP, hrz, he hrz, ?_⟩
    rw [he hrz, ← hrz]
    exact (div_eq_one_iff_eq hd.ne').mp hP
  obtain ⟨hP, hrz, hyz, hxy⟩ := curve.self_of_nhds
  have heq : x =ᶠ[𝓝 t] (fun u => D β (y u)) := curve.mono (fun _ hu => hu.2.2.2)
  have dd : HasDerivAt (fun u => D β (y u)) (β * (y t * (x t / D β (r t) - 1))) t :=
    ((dy.sub_const 1).const_mul β).const_add 1
  have eq := dx.unique (dd.congr_of_eventuallyEq heq)
  rw [hP, hrz, hyz] at eq
  unfold xRate D at eq
  have key : (a * β + b) * (z t - 1) = 0 := by linarith
  have hne : a * β + b ≠ 0 := by positivity
  have hz1 := sub_eq_zero.mp ((mul_eq_zero.mp key).resolve_left hne)
  simp [hxy, hyz, hz1, D]

#print axioms zero_loss_orbit
end Above
