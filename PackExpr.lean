import PackGrid

/- Signed bivariate polynomial expressions. Keep the two signs separate
until the terminal coefficient comparison, so subtraction cannot truncate. -/
namespace Packed

inductive Expr where
  | X | Y
  | const (n : ℕ)
  | plus (a d : Expr)
  | minus (a d : Expr)
  | times (a d : Expr)

namespace Expr

instance (n : ℕ) : OfNat Expr n := ⟨const n⟩
instance : Add Expr := ⟨plus⟩
instance : Sub Expr := ⟨minus⟩
instance : Mul Expr := ⟨times⟩

def power (e : Expr) : ℕ → Expr
  | 0 => 1
  | n+1 => power e n * e

instance : Pow Expr ℕ := ⟨power⟩

noncomputable def ev (x y : ℝ) : Expr → ℝ
  | X => x
  | Y => y
  | const n => n
  | plus a d => ev x y a + ev x y d
  | minus a d => ev x y a - ev x y d
  | times a d => ev x y a * ev x y d

def code (b c : ℕ) : Expr → ℕ × ℕ
  | X => (b,0)
  | Y => (c,0)
  | const n => (n,0)
  | plus a d =>
    let p := code b c a
    let q := code b c d
    (p.1+q.1,p.2+q.2)
  | minus a d =>
    let p := code b c a
    let q := code b c d
    (p.1+q.2,p.2+q.1)
  | times a d =>
    let p := code b c a
    let q := code b c d
    (p.1*q.1+p.2*q.2,p.1*q.2+p.2*q.1)

variable {x y : ℝ} {a d : Expr} {b c : ℕ}
lemma evX : ev x y X = x := rfl
lemma evY : ev x y Y = y := rfl
lemma evNum {n : ℕ} : ev x y (ofNat(n)) = (n : ℝ) := by change ev x y (const n) = _; rfl
lemma evAdd : ev x y (a+d) = ev x y a + ev x y d := rfl
lemma evSub : ev x y (a-d) = ev x y a - ev x y d := rfl
lemma evMul : ev x y (a*d) = ev x y a * ev x y d := rfl
lemma evPow {n : ℕ} : ev x y (a^n) = (ev x y a)^n := by
  change ev x y (power a n) = _
  induction n with
  | zero => simp only [power,evNum,Nat.cast_one,pow_zero]
  | succ n ih => rw [power,evMul,ih,pow_succ]

lemma sound (b c : ℕ) (x y : ℝ) (e : Expr) :
    ∃ u v : ℝ, Grid b c x y (code 1 1 e).1 (code b 1 e).1 (code b c e).1 u ∧
      Grid b c x y (code 1 1 e).2 (code b 1 e).2 (code b c e).2 v ∧ ev x y e = u-v := by
  induction e with
  | X => exact ⟨x,0,Grid.varX,Grid.nil,(sub_zero x).symm⟩
  | Y => exact ⟨y,0,Grid.varY,Grid.nil,(sub_zero y).symm⟩
  | const n => exact ⟨n,0,Grid.num n,Grid.nil,(sub_zero _).symm⟩
  | plus a d ha hd =>
    obtain ⟨u,v,A,B,e⟩ := ha
    obtain ⟨r,s,D,E,f⟩ := hd
    exact ⟨_,_,A.add D,B.add E,by rw [ev,e,f]; ring⟩
  | minus a d ha hd =>
    obtain ⟨u,v,A,B,e⟩ := ha
    obtain ⟨r,s,D,E,f⟩ := hd
    exact ⟨_,_,A.add E,B.add D,by rw [ev,e,f]; ring⟩
  | times a d ha hd =>
    obtain ⟨u,v,A,B,e⟩ := ha
    obtain ⟨r,s,D,E,f⟩ := hd
    exact ⟨_,_,(A.mul D).add (B.mul E),(A.mul E).add (B.mul D),by rw [ev,e,f]; ring⟩

def check (b c r s : ℕ) (strictX : Bool) (e : Expr) : Bool :=
  let P := code 1 1 e
  let R := code b 1 e
  let S := code b c e
  decide (P.1 < b) && decide (P.2 < b) && decide (R.1 < c) && decide (R.2 < c) &&
    rows b c r s S.1 S.2 &&
    (if strictX then S.1%c != S.2%c else S.1%c%b != S.2%c%b)

theorem positive {r s : ℕ} {strictX : Bool} {e : Expr}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hp : strictX = true → 0 < x)
    (hc : check b c r s strictX e = true) : 0 < ev x y e := by
  simp only [check,Bool.and_eq_true,decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨⟨h₁,h₂⟩,h₃⟩,h₄⟩,h₅⟩,h₆⟩ := hc
  obtain ⟨u,v,A,D,he⟩ := sound b c x y e
  obtain ⟨le,eq⟩ := Grid.compare hx hy A D h₁ h₃ h₂ h₄ h₅
  rw [he]
  apply sub_pos.mpr
  apply lt_of_le_of_ne le
  intro h
  cases strictX with
  | false => simp [(eq h).1] at h₆
  | true => simp [(eq h).2 (hp rfl)] at h₆

#print axioms positive
end Expr
end Packed
