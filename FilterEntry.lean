import FilterDefs

/- Scalar estimates for the sum n = x + b y. Only forward trajectories are used. -/
namespace ReducedModel.Recip
open Real Set
noncomputable section

structure Rates (a b : ℝ) (x y P : ℝ → ℝ) : Prop where
  cx : ContinuousOn x (Ici 0)
  cy : ContinuousOn y (Ici 0)
  px : ∀ t ≥ 0, 0 < x t
  py : ∀ t ≥ 0, 0 < y t
  pp : ∀ t ≥ 0, 0 < P t
  dx : ∀ t > 0, HasDerivAt x (a*(1-x t)+b*(1-y t*P t)) t
  dy : ∀ t > 0, HasDerivAt y (y t*(P t-1)) t

def Inside (a b x y : ℝ) : Prop := 1+b/a < x+b*y ∧ x+b*y < a+b

lemma keep_pos {g d : ℝ → ℝ} (k : ℝ)
    (hc : ContinuousOn g (Ici 0)) (hd : ∀ t > 0, HasDerivAt g (d t) t)
    (hn : ∀ t > 0, 0 ≤ d t + k*g t) {s : ℝ} (hs : 0 ≤ s) (hi : 0 < g s) :
    ∀ t ≥ s, 0 < g t := by
  have hm : MonotoneOn (fun t => g t * exp (k*t)) (Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun t => (d t + k*g t) * exp (k*t))
      (convex_Ici _) (hc.mul (continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn)
    · intro t ht
      rw [interior_Ici] at ht
      apply HasDerivAt.hasDerivWithinAt
      apply ((hd t ht).mul ((hasDerivAt_id' t).const_mul k).exp).congr_deriv
      ring
    · intro t ht
      rw [interior_Ici] at ht
      exact mul_nonneg (hn _ ht) (exp_pos _).le
  intro t ht
  have h₁ : 0 < g t * exp (k*t) :=
    (mul_pos hi (exp_pos (k*s))).trans_le (hm hs (hs.trans ht) ht)
  exact pos_of_mul_pos_left h₁ (exp_pos _).le

private lemma reach_pos {g d : ℝ → ℝ} {c : ℝ} (hp : 0 < c)
    (hc : ContinuousOn g (Ici 0)) (hd : ∀ t > 0, HasDerivAt g (d t) t)
    (hn : ∀ t > 0, g t ≤ 0 → c ≤ d t) : ∃ t ≥ 0, 0 < g t := by
  by_contra! h
  exact StrictEnergy.Barrier.no_descent (g := fun t => -g t) (d := fun t => -d t)
    (l := 0) hp hc.neg (fun t ht => (hd t ht).neg)
    (fun t ht => neg_le_neg (hn t ht (h _ ht.le))) (fun t ht => neg_nonneg.mpr (h _ ht))

namespace Rates
variable {a b α : ℝ} {x y P : ℝ → ℝ}

lemma sum_cont (h : Rates a b x y P) : ContinuousOn (fun t => x t + b*y t) (Ici 0) :=
  h.cx.add (continuousOn_const.mul h.cy)

lemma sum_deriv (h : Rates a b x y P) (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun u => x u + b*y u) (a+b-a*x t-b*y t) t := by
  apply ((h.dx t ht).add ((h.dy t ht).const_mul b)).congr_deriv
  ring

theorem stay (h : Rates a b x y P) (ha : 1 < a) (hb : 0 < b)
    (hi : Inside a b (x 0) (y 0)) : ∀ t ≥ 0, Inside a b (x t) (y t) := by
  have ha₀ : 0 < a := one_pos.trans ha
  have hlo := keep_pos (g := fun t => x t+b*y t-(1+b/a))
    (d := fun t => a+b-a*x t-b*y t) a (h.sum_cont.sub continuousOn_const)
    (fun t ht => (h.sum_deriv t ht).sub_const _) (fun t ht => by
      have he := mul_div_cancel₀ b ha₀.ne'
      linarith only [he, mul_pos (sub_pos.mpr ha) (mul_pos hb (h.py t ht.le))])
    le_rfl (sub_pos.mpr hi.1)
  have hup := keep_pos (g := fun t => a+b-(x t+b*y t))
    (d := fun t => -(a+b-a*x t-b*y t)) 1 (continuousOn_const.sub h.sum_cont)
    (fun t ht => (h.sum_deriv t ht).const_sub _) (fun t ht => by
      linarith only [mul_pos (sub_pos.mpr ha) (h.px t ht.le)])
    le_rfl (sub_pos.mpr hi.2)
  exact fun t ht => ⟨sub_pos.mp (hlo t ht), sub_pos.mp (hup t ht)⟩

lemma bounds (h : Rates a b x y P) (ha : 1 < a) (hb : 0 < b)
    (hα : 0 < α) (hp : ∀ t ≥ 0, P t ≤ x t/α) :
    ∃ N m : ℝ, 0 < N ∧ 0 < m ∧
      ∀ t ≥ 0, x t+b*y t < N ∧ m < x t ∧ P t < N/α := by
  let N := x 0 + b*y 0 + a + b
  have ha₀ : 0 < a := one_pos.trans ha
  have hi := h.px 0 le_rfl
  have hj := mul_pos hb (h.py 0 le_rfl)
  have hN : a+b < N := by unfold N; linarith only [hi,hj]
  have hN₀ : 0 < N := (add_pos ha₀ hb).trans hN
  have hn := keep_pos (g := fun t => N-(x t+b*y t))
    (d := fun t => -(a+b-a*x t-b*y t)) 1 (continuousOn_const.sub h.sum_cont)
    (fun t ht => (h.sum_deriv t ht).const_sub _) (fun t ht => by
      linarith only [hN, mul_pos (sub_pos.mpr ha) (h.px t ht.le)])
    le_rfl (show 0 < N-(x 0+b*y 0) by unfold N; linarith only [ha₀,hb])
  let K := a + N/α
  have hK : 0 < K := add_pos ha₀ (div_pos hN₀ hα)
  let m := min (x 0/2) ((a+b)/K)
  have hm : 0 < m := lt_min (by positivity) (div_pos (add_pos ha₀ hb) hK)
  have hm' : m < x 0 := (min_le_left _ _).trans_lt (half_lt_self hi)
  have hmK : m*K ≤ a+b := (le_div_iff₀ hK).mp (min_le_right _ _)
  have hx := keep_pos (g := fun t => x t-m)
    (d := fun t => a*(1-x t)+b*(1-y t*P t)) K (h.cx.sub continuousOn_const)
    (fun t ht => (h.dx t ht).sub_const m) (fun t ht => by
      have h₁ : b*y t ≤ N := by linarith only [hn t ht.le, h.px t ht.le]
      have h₂ := mul_le_mul h₁ (hp t ht.le) (h.pp t ht.le).le hN₀.le
      rw [show N*(x t/α) = (N/α)*x t by ring] at h₂
      unfold K at hmK ⊢
      linarith only [h₂, hmK]) le_rfl (sub_pos.mpr hm')
  refine ⟨N, m, hN₀, hm, fun t ht => ⟨sub_pos.mp (hn t ht), sub_pos.mp (hx t ht), ?_⟩⟩
  refine (hp t ht).trans_lt (div_lt_div_of_pos_right ?_ hα)
  linarith only [hn t ht, mul_pos hb (h.py t ht)]

lemma ratio_deriv (h : Rates a b x y P) (ha : 1 < a) (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun u => (x u+b*y u-(1+b/a))/y u)
      (b*(a-1)-(a-1+P t)*((x t+b*y t-(1+b/a))/y t)) t := by
  have ha₀ : 0 < a := one_pos.trans ha
  have hy := h.py t ht.le
  apply (((h.sum_deriv t ht).sub_const (1+b/a)).fun_div (h.dy t ht) hy.ne').congr_deriv
  field_simp
  ring

/- A fixed positive margin at the upper face, and a margin proportional to
y at the lower face. Both are uniform along the given trajectory after T. -/
theorem margins (h : Rates a b x y P) (ha : 1 < a) (hb : 0 < b)
    (hα : 0 < α) (hp : ∀ t ≥ 0, P t ≤ x t/α) :
    ∃ T ≥ 0, ∃ ρ ε : ℝ, 0 < ρ ∧ 0 < ε ∧ ∀ t ≥ T,
      1+b/a + ρ*y t < x t+b*y t ∧ x t+b*y t + ε < a+b := by
  obtain ⟨N, m, hN, hm, hbnd⟩ := h.bounds ha hb hα hp
  have ha₀ : 0 < a := one_pos.trans ha
  have ha₁ := sub_pos.mpr ha
  let u := fun t => (x t+b*y t-(1+b/a))/y t
  have cu : ContinuousOn u (Ici 0) :=
    (h.sum_cont.sub continuousOn_const).div h.cy (fun t ht => (h.py t ht).ne')
  obtain ⟨s,hs,hu⟩ := reach_pos (g := u) (d := fun t => b*(a-1)-(a-1+P t)*u t)
    (mul_pos hb ha₁) cu (h.ratio_deriv ha) (fun t ht ht' => by
      linarith only [mul_nonpos_of_nonneg_of_nonpos
        (add_pos ha₁ (h.pp t ht.le)).le ht'])
  let K := a-1+N/α
  have hK : 0 < K := add_pos ha₁ (div_pos hN hα)
  let ρ := min (u s/2) (b*(a-1)/K)
  have hρ : 0 < ρ := lt_min (by positivity) (div_pos (mul_pos hb ha₁) hK)
  have hρu : ρ < u s := (min_le_left _ _).trans_lt (half_lt_self hu)
  have hρK : ρ*K ≤ b*(a-1) := (le_div_iff₀ hK).mp (min_le_right _ _)
  have hinit : 0 < x s+b*y s-(1+b/a)-ρ*y s :=
    sub_pos.mpr ((lt_div_iff₀ (h.py s hs)).mp hρu)
  have lower := keep_pos (g := fun t => x t+b*y t-(1+b/a)-ρ*y t)
    (d := fun t => a+b-a*x t-b*y t-ρ*(y t*(P t-1))) a
    ((h.sum_cont.sub continuousOn_const).sub (continuousOn_const.mul h.cy))
    (fun t ht => ((h.sum_deriv t ht).sub_const _).sub ((h.dy t ht).const_mul ρ))
    (fun t ht => by
      have h₁ : ρ*(a-1+P t) ≤ b*(a-1) :=
        (mul_le_mul_of_nonneg_left (add_le_add_right (hbnd t ht.le).2.2.le _) hρ.le).trans hρK
      linarith only [mul_le_mul_of_nonneg_right h₁ (h.py t ht.le).le,
        mul_div_cancel₀ b ha₀.ne']) hs hinit
  let ε := (a-1)*m/2
  have hε : 0 < ε := by unfold ε; positivity
  have hforce : ∀ t ≥ 0, 2*ε ≤ (a-1)*x t := by
    intro t ht
    unfold ε
    linarith only [mul_le_mul_of_nonneg_left (hbnd t ht).2.1.le ha₁.le]
  let v := fun t => a+b-(x t+b*y t)-ε
  have cv : ContinuousOn v (Ici 0) := (continuousOn_const.sub h.sum_cont).sub continuousOn_const
  have dv : ∀ t > 0, HasDerivAt v (-(a+b-a*x t-b*y t)) t :=
    fun t ht => ((h.sum_deriv t ht).const_sub (a+b)).sub_const ε
  obtain ⟨r,hr,hv⟩ := reach_pos (g := v) (d := fun t => -(a+b-a*x t-b*y t))
    hε cv dv (fun t ht hv => by unfold v at hv; linarith only [hforce t ht.le, hv])
  have upper := keep_pos (g := v) (d := fun t => -(a+b-a*x t-b*y t)) 1 cv dv
    (fun t ht => by unfold v; linarith only [hforce t ht.le, hε]) hr hv
  refine ⟨max s r, hs.trans (le_max_left _ _), ρ, ε, hρ, hε, ?_⟩
  intro t ht
  have h₁ := lower t ((le_max_left _ _).trans ht)
  have h₂ := upper t ((le_max_right _ _).trans ht)
  unfold v at h₂
  constructor <;> linarith only [h₁,h₂]

theorem enter (h : Rates a b x y P) (ha : 1 < a) (hb : 0 < b)
    (hα : 0 < α) (hp : ∀ t ≥ 0, P t ≤ x t/α) :
    ∃ T ≥ 0, ∀ t ≥ T, Inside a b (x t) (y t) := by
  obtain ⟨T,hT,ρ,ε,hρ,hε,hbnd⟩ := h.margins ha hb hα hp
  refine ⟨T,hT,fun t ht => ?_⟩
  obtain ⟨h₁,h₂⟩ := hbnd t ht
  unfold Inside
  constructor <;> linarith only [h₁, h₂, hε, mul_pos hρ (h.py t (hT.trans ht))]

#print axioms stay
#print axioms margins
#print axioms enter
end Rates
end
end ReducedModel.Recip
