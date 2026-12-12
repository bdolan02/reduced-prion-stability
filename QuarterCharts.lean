import QuarterCheck

/- The coordinate maps cover half-open intervals. Each included boundary
corresponds to zero in one of the two polynomial variables. -/
namespace ReducedModel.Quarter
open Packed Expr

private lemma chart {u : ℝ} (hu : 0 ≤ u) (hu' : u < 1) :
    ∃ x : ℝ, 0 ≤ x ∧ (0 < u → 0 < x) ∧ u = x/(1+x) := by
  have h := sub_pos.mpr hu'
  refine ⟨u/(1-u),div_nonneg hu h.le,fun h' => div_pos h' h,?_⟩
  have he : 1+u/(1-u) = 1/(1-u) := by field_simp; ring
  rw [he]
  field_simp

private lemma angular {l z h : ℝ} (hl : l ≤ z) (hh : z < h) :
    ∃ y : ℝ, 0 ≤ y ∧ z = (l+h*y)/(1+y) := by
  let y := (z-l)/(h-z)
  have hy : 0 ≤ y := div_nonneg (sub_nonneg.mpr hl) (sub_pos.mpr hh).le
  refine ⟨y,hy,?_⟩
  apply (eq_div_iff (show 0 < 1+y by positivity).ne').mpr
  have he : y*(h-z) = z-l := div_mul_cancel₀ _ (sub_pos.mpr hh).ne'
  linarith only [he]

lemma ll {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) (hz' : z < 1) :
    0 < P (1-u) (1-z) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  obtain ⟨y,hy,_,rfl⟩ := chart hz hz'
  have hc := tested hx hy (fun _ => hp hu) test_ll
  rw [evMul,evPow] at hc
  have hp₁ := pos_of_mul_pos_left hc (by norm_num [evAdd,evNum,evY]; positivity)
  have hr := pTest (h := hp₁) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp <;> ring

lemma lhi {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) (hz' : z < 1) :
    0 < P (1-u) (1+u*z) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  obtain ⟨y,hy,_,rfl⟩ := chart hz hz'
  have hc := tested hx hy (fun _ => hp hu) test_lhi
  have hr := pTest (h := hc) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp; ring

lemma lho {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) :
    0 < P (1-u) (1+u+z) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  have hc := tested hx hz (fun _ => hp hu) test_lho
  have hr := pTest (h := hc) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp <;> ring

lemma hli {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) (hz' : z < 1) :
    0 < P (1+u*z) (1-u) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  obtain ⟨y,hy,_,rfl⟩ := chart hz hz'
  have hc := tested hx hy (fun _ => hp hu) test_hli
  have hr := pTest (h := hc) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp; ring

lemma hlm {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) (hz' : z < 1) :
    0 < P (1+u*(1+z)) (1-u) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  obtain ⟨y,hy,_,rfl⟩ := chart hz hz'
  have hc := tested hx hy (fun _ => hp hu) test_hlm
  have hr := pTest (h := hc) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp <;> ring

lemma hlo {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 0 ≤ z) :
    0 < P (1+2*u+z) (1-u) := by
  obtain ⟨x,hx,hp,rfl⟩ := chart hu.le hu'
  have hc := tested hx hz (fun _ => hp hu) test_hlo
  have hr := pTest (h := hc) (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
    (by norm_num [evAdd,evMul,evNum,evX,evY]; positivity)
  norm_num [evAdd,evMul,evNum,evX,evY] at hr
  convert hr using 2 <;> field_simp <;> ring

private lemma radR {s z x y : ℝ} {a d p q : Expr} {strict : Bool}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hp : strict = true → 0 < x)
    (hc : pass strict (radial rForm a d p q) = true)
    (hd : 0 < ev x y d) (hq : 0 < ev x y q)
    (hs : s = ev x y a/ev x y d) (hz : z = ev x y p/ev x y q) :
    0 < R4 (1+s) (1+s*z) := by
  have h := tested hx hy hp hc
  unfold radial at h
  have ht := rTest hd (by rw [evMul]; exact mul_pos hd hq) h
  rw [hs,hz]
  simp only [evAdd,evMul] at ht
  convert ht using 2 <;> field_simp

private lemma radS {s z x y : ℝ} {a d p q : Expr} {strict : Bool}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hp : strict = true → 0 < x)
    (hc : pass strict (radial sForm a d p q) = true)
    (hd : 0 < ev x y d) (hq : 0 < ev x y q)
    (hs : s = ev x y a/ev x y d) (hz : z = ev x y p/ev x y q) :
    slope (1+s) (1+s*z) < 0 := by
  have h := tested hx hy hp hc
  unfold radial at h
  have ht := sTest hd (by rw [evMul]; exact mul_pos hd hq) h
  rw [hs,hz]
  simp only [evAdd,evMul] at ht
  convert ht using 2 <;> field_simp

private lemma radL {s z x y : ℝ} {a d p q : Expr} {strict : Bool}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hp : strict = true → 0 < x)
    (hc : pass strict (radial lForm a d p q) = true)
    (hd : 0 < ev x y d) (hq : 0 < ev x y q)
    (hs : s = ev x y a/ev x y d) (hz : z = ev x y p/ev x y q) :
    0 < L4 (1+s) (1+s*z) := by
  have h := tested hx hy hp hc
  unfold radial at h
  have ht := lTest hd (by rw [evMul]; exact mul_pos hd hq) h
  rw [hs,hz]
  simp only [evAdd,evMul] at ht
  convert ht using 2 <;> field_simp

lemma band0 {s z : ℝ} (hs : 0 < s) (hz : 0 ≤ z) (hz' : z < 1/4) :
    0 < R4 (1+s) (1+s*z) ∨
      slope (1+s) (1+s*z) < 0 ∧ 0 < L4 (1+s) (1+s*z) := by
  obtain ⟨y,hy,ey⟩ := angular hz hz'
  rcases lt_or_ge s (55/100) with hlo | hhi
  · left
    obtain ⟨x,hx,ex⟩ := angular hs.le hlo
    refine radR hx hy (fun _ => by
      rcases hx.eq_or_lt with e | e
      · rw [← e] at ex
        norm_num at ex
        exact False.elim (hs.ne' ex)
      · exact e) test_r0 ?_ ?_ ?_ ?_
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · rw [ex]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
    · rw [ey]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp
  · right
    constructor
    · have hx : 0 ≤ s-55/100 := sub_nonneg.mpr hhi
      refine radS hx hy (by simp) test_s0 ?_ ?_ ?_ ?_
      · norm_num [evAdd,evMul,evNum,evX,evY]
      · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
      · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · rw [ey]
        norm_num [evAdd,evMul,evNum,evX,evY]; field_simp
    · have hx : 0 ≤ s-55/100 := sub_nonneg.mpr hhi
      refine radL hx hy (by simp) test_l0 ?_ ?_ ?_ ?_
      · norm_num [evAdd,evMul,evNum,evX,evY]
      · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
      · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · rw [ey]
        norm_num [evAdd,evMul,evNum,evX,evY]; field_simp
#print axioms band0

lemma band1 {s z : ℝ} (hs : 0 < s) (hz : 1/4 ≤ z) (hz' : z < 1/2) :
    0 < R4 (1+s) (1+s*z) ∨
      slope (1+s) (1+s*z) < 0 ∧ 0 < L4 (1+s) (1+s*z) := by
  obtain ⟨y,hy,ey⟩ := angular hz hz'
  rcases lt_or_ge s (46/100) with hlo | hhi
  · left
    obtain ⟨x,hx,ex⟩ := angular hs.le hlo
    refine radR hx hy (fun _ => by
      rcases hx.eq_or_lt with e | e
      · rw [← e] at ex
        norm_num at ex
        exact False.elim (hs.ne' ex)
      · exact e) test_r1 ?_ ?_ ?_ ?_
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · rw [ex]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
    · rw [ey]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
  · right
    constructor
    · have hx : 0 ≤ s-46/100 := sub_nonneg.mpr hhi
      refine radS hx hy (by simp) test_s1 ?_ ?_ ?_ ?_
      · norm_num [evAdd,evMul,evNum,evX,evY]
      · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
      · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · rw [ey]
        norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
    · rcases lt_or_ge s (50/100) with hmid | htop
      · obtain ⟨x,hx,ex⟩ := angular hhi hmid
        refine radL hx hy (by simp) test_l1 ?_ ?_ ?_ ?_
        · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
        · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
        · rw [ex]
          norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
        · rw [ey]
          norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · have hx : 0 ≤ s-50/100 := sub_nonneg.mpr htop
        refine radL hx hy (by simp) test_l1b ?_ ?_ ?_ ?_
        · norm_num [evAdd,evMul,evNum,evX,evY]
        · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
        · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
        · rw [ey]
          norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
#print axioms band1

lemma band2 {s z : ℝ} (hs : 0 < s) (hz : 1/2 ≤ z) (hz' : z < 1) :
    0 < R4 (1+s) (1+s*z) ∨
      slope (1+s) (1+s*z) < 0 ∧ 0 < L4 (1+s) (1+s*z) := by
  obtain ⟨y,hy,ey⟩ := angular hz hz'
  rcases lt_or_ge s (46/100) with hlo | hhi
  · left
    obtain ⟨x,hx,ex⟩ := angular hs.le hlo
    refine radR hx hy (fun _ => by
      rcases hx.eq_or_lt with e | e
      · rw [← e] at ex
        norm_num at ex
        exact False.elim (hs.ne' ex)
      · exact e) test_r2 ?_ ?_ ?_ ?_
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
    · rw [ex]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
    · rw [ey]
      norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
  · right
    constructor
    · have hx : 0 ≤ s-46/100 := sub_nonneg.mpr hhi
      refine radS hx hy (by simp) test_s2 ?_ ?_ ?_ ?_
      · norm_num [evAdd,evMul,evNum,evX,evY]
      · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
      · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · rw [ey]
        norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
    · have hx : 0 ≤ s-46/100 := sub_nonneg.mpr hhi
      refine radL hx hy (by simp) test_l2 ?_ ?_ ?_ ?_
      · norm_num [evAdd,evMul,evNum,evX,evY]
      · norm_num [evAdd,evMul,evNum,evX,evY]; positivity
      · norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
      · rw [ey]
        norm_num [evAdd,evMul,evNum,evX,evY]; field_simp; ring
#print axioms band2

end ReducedModel.Quarter
