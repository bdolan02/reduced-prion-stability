import BoxFamily

/- An unsigned polynomial evaluated at 1, at a natural base b and at a real x.
When the first evaluation is less than b, there are no carries. -/
namespace Packed

inductive Row (b : ℕ) (x : ℝ) : ℕ → ℕ → ℝ → Prop where
  | nil : Row b x 0 0 0
  | cons {m n : ℕ} {v : ℝ} (a : ℕ) (h : Row b x m n v) :
      Row b x (a+m) (a+b*n) ((a : ℝ)+x*v)

def digits (b : ℕ) : ℕ → ℕ → ℕ → Bool
  | 0, p, q => p == 0 && q == 0
  | k+1, p, q => decide (q%b ≤ p%b) && digits b k (p/b) (q/b)

lemma parts {a b n : ℕ} (h : a < b) :
    (a+b*n)%b = a ∧ (a+b*n)/b = n := by
  have hb := Nat.zero_lt_of_lt h
  simp [Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt h,Nat.add_mul_div_left _ _ hb,
    Nat.div_eq_of_lt h]

namespace Row
variable {b m n p q : ℕ} {x u v : ℝ}

lemma num (a : ℕ) : Row b x a a a := by
  simpa using cons a (nil (b := b) (x := x))

lemma var : Row b x 1 b x := by
  simpa using cons 0 (num (b := b) (x := x) 1)

lemma add (a : Row b x m n u) (d : Row b x p q v) : Row b x (m+p) (n+q) (u+v) := by
  induction a generalizing p q v with
  | nil => simpa using d
  | @cons i j z k h ih =>
    cases d with
    | nil => simpa using cons k h
    | @cons r s w l f =>
      convert cons (k+l) (ih f) using 1 <;> push_cast <;> ring

lemma scale (a : Row b x m n u) (l : ℕ) : Row b x (l*m) (l*n) (l*u) := by
  induction a with
  | nil => simpa using (nil (b := b) (x := x))
  | cons k _ ih => convert cons (l*k) ih using 1 <;> push_cast <;> ring

lemma mul (a : Row b x m n u) (d : Row b x p q v) : Row b x (m*p) (n*q) (u*v) := by
  induction a with
  | nil => simpa using (nil (b := b) (x := x))
  | cons k _ ih => convert (d.scale k).add (cons 0 ih) using 1 <;> push_cast <;> ring

lemma split (a : Row b x m n u) (hm : m < b) :
    ∃ r w, r < b ∧ Row b x r (n/b) w ∧ u = ((n%b : ℕ) : ℝ)+x*w := by
  cases a with
  | nil => exact ⟨0,0,hm,by simpa using (nil (b := b) (x := x)),by simp⟩
  | @cons i j z k h =>
    obtain ⟨e,f⟩ := parts (n := j) (show k < b by omega)
    exact ⟨i,z,by omega,by rw [f]; exact h,by rw [e]⟩

lemma zero_of_code (a : Row b x m n u) (hb : 0 < b) (hn : n = 0) : u = 0 := by
  induction a with
  | nil => rfl
  | @cons i j z k _ ih =>
    have hk : k = 0 := by omega
    have hj : j = 0 := (mul_eq_zero.mp (show b*j = 0 by omega)).resolve_left hb.ne'
    simp [hk,ih hj]

lemma compare {k : ℕ} (hx : 0 ≤ x) (a : Row b x m n u) (d : Row b x p q v)
    (hm : m < b) (hp : p < b) (h : digits b k n q = true) :
    v ≤ u ∧ (0 < x → v = u → n = q) := by
  have hb := Nat.zero_lt_of_lt hm
  induction k generalizing m n p q u v with
  | zero =>
    simp [digits] at h
    rw [a.zero_of_code hb h.1,d.zero_of_code hb h.2,h.1,h.2]
    simp
  | succ k ih =>
    simp only [digits,Bool.and_eq_true,decide_eq_true_eq] at h
    obtain ⟨i,z,hi,A,rfl⟩ := a.split hm
    obtain ⟨j,w,hj,D,rfl⟩ := d.split hp
    obtain ⟨le,eq⟩ := ih A D hi hj h.2
    have hc : ((q%b : ℕ) : ℝ) ≤ ((n%b : ℕ) : ℝ) := by exact_mod_cast h.1
    refine ⟨add_le_add hc (mul_le_mul_of_nonneg_left le hx),?_⟩
    intro hx' he
    have hc' : ((q%b : ℕ) : ℝ) = ((n%b : ℕ) : ℝ) := by
      linarith only [hc,he,mul_le_mul_of_nonneg_left le hx]
    have hz := eq hx' (mul_left_cancel₀ hx'.ne' (add_left_cancel (hc' ▸ he) : x*w = x*z))
    have hc'' : q%b = n%b := by exact_mod_cast hc'
    calc
      n = n%b + b*(n/b) := (Nat.mod_add_div n b).symm
      _ = q := by rw [hz,← hc'',Nat.mod_add_div]

#print axioms compare
end Row
end Packed
