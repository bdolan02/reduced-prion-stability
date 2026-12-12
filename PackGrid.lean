import PackRow

/- Group the coefficients by the power of y.  The three natural numbers are
the evaluations at (1,1), (b,1), (b,c).  Only the first two need carry bounds. -/
namespace Packed

inductive Grid (b c : ℕ) (x y : ℝ) : ℕ → ℕ → ℕ → ℝ → Prop where
  | nil : Grid b c x y 0 0 0 0
  | cons {m n i j k : ℕ} {v w : ℝ} (a : Row b x m n v) (d : Grid b c x y i j k w) :
      Grid b c x y (m+i) (n+j) (n+c*k) (v+y*w)

def rows (b c r : ℕ) : ℕ → ℕ → ℕ → Bool
  | 0, p, q => p == 0 && q == 0
  | k+1, p, q => digits b r (p%c) (q%c) && rows b c r k (p/c) (q/c)

namespace Grid
variable {b c i j k l m n : ℕ} {x y u v : ℝ}

lemma lift (a : Row b x i j u) : Grid b c x y i j j u := by
  simpa using cons a (nil (c := c) (y := y))

lemma num (a : ℕ) : Grid b c x y a a a a := lift (Row.num a)
lemma varX : Grid b c x y 1 b b x := lift Row.var
lemma varY : Grid b c x y 1 1 c y := by
  simpa using cons (Row.nil (b := b) (x := x)) (num (c := c) (y := y) 1)

lemma add (a : Grid b c x y i j k u) (d : Grid b c x y l m n v) :
    Grid b c x y (i+l) (j+m) (k+n) (u+v) := by
  induction a generalizing l m n v with
  | nil => simpa using d
  | cons r t ih =>
    cases d with
    | nil => simpa using cons r t
    | cons s f => convert cons (r.add s) (ih f) using 1 <;> ring

lemma scale (a : Grid b c x y i j k u) (d : Row b x l m v) :
    Grid b c x y (l*i) (m*j) (m*k) (v*u) := by
  induction a with
  | nil => simpa using (nil (b := b) (c := c) (x := x) (y := y))
  | cons r _ ih => convert cons (d.mul r) ih using 1 <;> ring

lemma mul (a : Grid b c x y i j k u) (d : Grid b c x y l m n v) :
    Grid b c x y (i*l) (j*m) (k*n) (u*v) := by
  induction a with
  | nil => simpa using (nil (b := b) (c := c) (x := x) (y := y))
  | cons r _ ih => convert (d.scale r).add (cons Row.nil ih) using 1 <;> ring

lemma split (a : Grid b c x y i j k u) (hi : i < b) (hj : j < c) :
    ∃ r w p q z, r < b ∧ p < b ∧ q < c ∧
      Row b x r (k%c) w ∧ Grid b c x y p q (k/c) z ∧ u = w+y*z := by
  cases a with
  | nil => exact ⟨0,0,0,0,0,hi,hi,hj,by simpa using (Row.nil (b := b) (x := x)),
      by simpa using (nil (b := b) (c := c) (x := x) (y := y)),by simp⟩
  | @cons s t p q z w f h d =>
    obtain ⟨e,g⟩ := parts (n := z) (show t < c by omega)
    exact ⟨s,w,p,q,f,by omega,by omega,by omega,by rw [e]; exact h,by rw [g]; exact d,rfl⟩

lemma zero_of_code (a : Grid b c x y i j k u) (hb : 0 < b) (hc : 0 < c) (hk : k = 0) : u = 0 := by
  induction a with
  | nil => rfl
  | @cons s t p q z w f h _ ih =>
    have ht : t = 0 := by omega
    have hz : z = 0 := (mul_eq_zero.mp (show c*z = 0 by omega)).resolve_left hc.ne'
    simp [h.zero_of_code hb ht,ih hz]

lemma compare {r s : ℕ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (a : Grid b c x y i j k u) (d : Grid b c x y l m n v)
    (hi : i < b) (hj : j < c) (hl : l < b) (hm : m < c) (h : rows b c r s k n = true) :
    v ≤ u ∧ (v = u → (k%c)%b = (n%c)%b ∧ (0 < x → k%c = n%c)) := by
  have hb := Nat.zero_lt_of_lt hi
  have hc := Nat.zero_lt_of_lt hj
  induction s generalizing i j k l m n u v with
  | zero =>
    simp [rows] at h
    rw [a.zero_of_code hb hc h.1,d.zero_of_code hb hc h.2,h.1,h.2]
    simp
  | succ s ih =>
    simp only [rows,Bool.and_eq_true] at h
    obtain ⟨e,w,p,q,z,he,hp,hq,A,F,rfl⟩ := a.split hi hj
    obtain ⟨f,w',p',q',z',hf,hp',hq',D,G,rfl⟩ := d.split hl hm
    have ht := mul_le_mul_of_nonneg_left (ih F G hp hq hp' hq' h.2).1 hy
    obtain ⟨le,eq⟩ := Row.compare hx A D he hf h.1
    refine ⟨add_le_add le ht,?_⟩
    intro h'
    have hw : w' = w := by linarith only [ht,h',le]
    refine ⟨?_,fun hx' => eq hx' hw⟩
    rcases hx.eq_or_lt with hx' | hx'
    · obtain ⟨_,_,_,_,e₁⟩ := A.split he
      obtain ⟨_,_,_,_,e₂⟩ := D.split hf
      rw [e₂,e₁,← hx'] at hw
      simp only [zero_mul,add_zero] at hw
      exact_mod_cast hw.symm
    · rw [eq hx' hw]

#print axioms compare
end Grid
end Packed
