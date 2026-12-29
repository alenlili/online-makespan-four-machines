import LowerCore

/- Closed inequalities for real job lengths, using canonical binary expansions.
   At precision n, digit n is the integer part after multiplication by 2^n.
   A single decision is fixed at each finite history by keeping an unbounded
   set of precisions. The rule never sees a future job or a final horizon. -/
namespace DyadicSchedule

open FourLower

structure Time where
  digit : Nat → Nat
  low : ∀ n, 2 * digit n ≤ digit (n+1)
  high : ∀ n, digit (n+1) ≤ 2 * digit n + 1
  canonical : ∀ n, ∃ m ≥ n, digit (m+1) = 2 * digit m

def whole (x : Nat) : Time where
  digit n := 2^n * x
  low n := by rw [Nat.pow_succ, Nat.mul_comm (2^n) 2, Nat.mul_assoc]; exact Nat.le_refl _
  high n := by rw [Nat.pow_succ, Nat.mul_comm (2^n) 2, Nat.mul_assoc]; omega
  canonical n := by
    refine ⟨n, Nat.le_refl _, ?_⟩
    rw [Nat.pow_succ, Nat.mul_comm (2^n) 2, Nat.mul_assoc]

def Positive (x : Time) := ∃ n, 0 < x.digit n

theorem closed_order (x y : Time) (h : ∀ n, x.digit n ≤ y.digit n + 1) :
    ∀ n, x.digit n ≤ y.digit n := by
  intro n
  apply Classical.byContradiction
  intro bad
  have persists (m : Nat) (hm : n ≤ m) : y.digit m < x.digit m := by
    obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le hm
    clear hm
    induction k with
    | zero => exact Nat.lt_of_not_ge bad
    | succ k ih =>
      change y.digit (n+k+1) < x.digit (n+k+1)
      have hx := x.low (n+k)
      have hy := y.high (n+k)
      omega
  obtain ⟨m,hm,exactStep⟩ := y.canonical n
  have ha := persists m hm
  have hb := h (m+1)
  have hc := x.low m
  omega

theorem unique_time {x y : Time}
    (h : ∀ n, x.digit n ≤ y.digit n + 1) (g : ∀ n, y.digit n ≤ x.digit n + 1) :
    x = y := by
  have he : x.digit = y.digit :=
    funext fun n => Nat.le_antisymm (closed_order x y h n) (closed_order y x g n)
  cases x; cases y; simp only [Time.mk.injEq]; exact he

abbrev RealJobs := List Time
abbrev RealRule := RealJobs → Time → Machine

def approx (J : RealJobs) (n : Nat) := J.map fun x => x.digit n

def assignment (B : RealRule) (J : RealJobs) (k : Nat) :=
  B (J.take k) (J.getD k (whole 0))

def Fits (J : RealJobs) (f : Nat → Machine) (T : Time) :=
  ∀ i n, total (approx J n) f i ≤ T.digit n + 1

def RealCompetitive (p q : Nat) : Prop :=
  ∃ B : RealRule, ∀ J T, (∀ x ∈ J, Positive x) → (∃ f, Fits J f T) →
    ∀ i n, q * total (approx J n) (assignment B J) i ≤ p * (T.digit n + 1)

def Unbounded (P : Nat → Prop) := ∀ n, ∃ m ≥ n, P m

theorem cell {P : Nat → Prop} (h : Unbounded P) (f : Nat → Machine) :
    ∃ i, Unbounded (fun n => P n ∧ f n = i) := by
  classical
  apply Classical.byContradiction
  intro bad
  have limit (i : Machine) : ∃ k, ∀ m ≥ k, P m → f m ≠ i := by
    apply Classical.byContradiction
    intro no
    apply bad
    refine ⟨i, ?_⟩
    intro k
    apply Classical.byContradiction
    intro missing
    exact no ⟨k, fun m hm hp hi => missing ⟨m,hm,hp,hi⟩⟩
  obtain ⟨a,ha⟩ := limit 0
  obtain ⟨b,hb⟩ := limit 1
  obtain ⟨c,hc⟩ := limit 2
  obtain ⟨d,hd⟩ := limit 3
  obtain ⟨m,hm,hp⟩ := h (a+b+c+d)
  have h0 := ha m (by omega) hp
  have h1 := hb m (by omega) hp
  have h2 := hc m (by omega) hp
  have h3 := hd m (by omega) hp
  unfold Machine at *
  omega

noncomputable def pick (P : Nat → Prop) (f : Nat → Machine) : Machine := by
  classical
  exact if h : Unbounded P then Classical.choose (cell h f) else 0

theorem keep {P : Nat → Prop} (h : Unbounded P) (f : Nat → Machine) :
    Unbounded (fun n => P n ∧ f n = pick P f) := by
  unfold pick
  rw [dif_pos h]
  exact Classical.choose_spec (cell h f)

def responses (a : Rule) (pre : RealJobs) (x : Time) (n : Nat) :=
  a (approx pre n) (x.digit n)

noncomputable def pool (a : Rule) : RealJobs → Nat → Prop
  | [] => fun _ => True
  | x :: rev => fun n =>
    pool a rev n ∧ responses a rev.reverse x n = pick (pool a rev) (responses a rev.reverse x)

noncomputable def lift (a : Rule) (pre : RealJobs) (x : Time) : Machine :=
  pick (pool a pre.reverse) (responses a pre x)

theorem plenty (a : Rule) (rev : RealJobs) : Unbounded (pool a rev) := by
  induction rev with
  | nil => exact fun n => ⟨n,Nat.le_refl _,by simp [pool]⟩
  | cons x rev ih => exact keep ih (responses a rev.reverse x)

theorem written {a : Rule} {n : Nat} (tail rev : RealJobs)
    (h : pool a (tail ++ rev) n) : pool a rev n := by
  induction tail with
  | nil => exact h
  | cons x tail ih => exact ih h.1

theorem histories {a : Rule} {J : RealJobs} {n : Nat} (h : pool a J.reverse n)
    (k : Nat) (hk : k < J.length) :
    assignment (lift a) J k =
    a ((approx J n).take k) ((approx J n).getD k 0) := by
  have split : J = J.take k ++ J[k] :: J.drop (k+1) := by
    rw [← List.drop_eq_getElem_cons hk, List.take_append_drop]
  have h' : pool a ((J.drop (k+1)).reverse ++ J[k] :: (J.take k).reverse) n := by
    have eq := congrArg List.reverse split
    simp only [List.reverse_append,List.reverse_cons,List.append_assoc,
      List.singleton_append] at eq
    exact eq ▸ h
  have joint := (written _ _ h').2
  simpa only [assignment, lift, responses, approx, List.reverse_reverse, List.map_take,
    List.getD_eq_getElem?_getD, List.getElem?_map, List.getElem?_eq_getElem hk,
    Option.map_some, Option.getD_some] using joint.symm

theorem faithful {a : Rule} {J : RealJobs} {n : Nat} (h : pool a J.reverse n)
    (i : Machine) :
    total (approx J n) (assignment (lift a) J) i = loads a (approx J n) i := by
  have same : ((List.range (approx J n).length).filter fun k =>
                decide (assignment (lift a) J k = i)) =
              ((List.range (approx J n).length).filter fun k =>
                decide (a ((approx J n).take k) ((approx J n).getD k 0) = i)) := by
    apply List.filter_congr
    intro k hk
    rw [histories h k (by simpa [approx] using List.mem_range.mp hk)]
  unfold loads total
  rw [same]

theorem lookup {α β : Type} (J : List α) (f : α → β) (d : α) (k : Nat) :
    (J.map f).getD k (f d) = f (J.getD k d) := by
  simp only [List.getD_eq_getElem?_getD,List.getElem?_map]
  cases J[k]? <;> rfl

theorem small_lookup (J : RealJobs) (n k : Nat) :
    (approx J n).getD k 0 = (J.getD k (whole 0)).digit n := by
  simpa only [approx,whole,Nat.mul_zero] using
    lookup J (fun x => x.digit n) (whole 0) k

theorem twice_sum (u v : Nat → Nat) (h : ∀ k, 2 * u k ≤ v k) (ks : List Nat)
    (a b : Nat) (hab : 2 * a ≤ b) :
    2 * ks.foldl (fun s k => s + u k) a ≤ ks.foldl (fun s k => s + v k) b := by
  induction ks generalizing a b with
  | nil => exact hab
  | cons k ks ih =>
    simp only [List.foldl_cons]
    exact ih _ _ (by have := h k; omega)

theorem twice_total (J : RealJobs) (n : Nat) (g : Nat → Machine) (i : Machine) :
    2 * total (approx J n) g i ≤ total (approx J (n+1)) g i := by
  have len (r : Nat) : (approx J r).length = J.length := List.length_map _
  unfold total
  simp only [len]
  exact twice_sum (fun k => (approx J n).getD k 0) (fun k => (approx J (n+1)).getD k 0)
    (fun k => by simp only [small_lookup]; exact (J.getD k (whole 0)).low n)
    _ _ _ (Nat.le_refl 0)

/-- A one-unit closed enclosure on every grid implies the exact capacity
    comparison on each grid. The canonical expansion matters for this step. -/
theorem fits_iff (J : RealJobs) (g : Nat → Machine) (T : Time) :
    Fits J g T ↔ ∀ i n, total (approx J n) g i ≤ T.digit n := by
  constructor
  · intro h i n
    apply Classical.byContradiction
    intro bad
    have persists (m : Nat) (hm : n ≤ m) : T.digit m < total (approx J m) g i := by
      obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le hm
      clear hm
      induction k with
      | zero => exact Nat.lt_of_not_ge bad
      | succ k ih =>
        change T.digit (n+k+1) < total (approx J (n+k+1)) g i
        have ha := twice_total J (n+k) g i
        have ht := T.high (n+k)
        omega
    obtain ⟨m,hm,exactStep⟩ := T.canonical n
    have ha := twice_total J m g i
    have hb := persists m hm
    have hc := h i (m+1)
    omega
  · exact fun h i n => Nat.le.step (h i n)

theorem lower_precision {p q : Nat} {J : RealJobs} {g : Nat → Machine} {T : Time}
    {i : Machine} {m n : Nat} (hm : n ≤ m)
    (h : q * total (approx J m) g i ≤ p * (T.digit m + 1)) :
    q * total (approx J n) g i ≤ p * (T.digit n + 1) := by
  obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le hm
  clear hm
  induction k with
  | zero => exact h
  | succ k ih =>
    change q * total (approx J (n+k+1)) g i ≤ p * (T.digit (n+k+1)+1) at h
    have lo := Nat.mul_le_mul_left q (twice_total J (n+k) g i)
    rw [Nat.mul_left_comm q 2] at lo
    have hh : T.digit (n+k+1) + 1 ≤ 2 * (T.digit (n+k) + 1) := by
      have := T.high (n+k)
      omega
    have hi := Nat.mul_le_mul_left p hh
    rw [Nat.mul_left_comm p 2] at hi
    apply ih
    omega

theorem violation_persists {p q : Nat} {J : RealJobs} {g : Nat → Machine} {T : Time}
    {i : Machine} {n : Nat}
    (h : p * (T.digit n + 1) < q * total (approx J n) g i) :
    ∀ m ≥ n, p * (T.digit m + 1) < q * total (approx J m) g i := by
  intro m hm
  exact Nat.lt_of_not_ge fun hm' => Nat.not_le_of_lt h (lower_precision hm hm')

theorem eventually_good {J : RealJobs} (h : ∀ x ∈ J, Positive x) :
    ∃ b, ∀ n ≥ b, Good (approx J n) := by
  induction J with
  | nil => exact ⟨0,fun n _ x h => by simp [approx] at h⟩
  | cons x xs ih =>
    obtain ⟨a,ha⟩ := h x (by simp)
    obtain ⟨b,hb⟩ := ih (fun y hy => h y (by simp [hy]))
    refine ⟨a+b, ?_⟩
    intro n hn y hy
    have pos : 0 < x.digit n := by
      have le : a ≤ n := by omega
      obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le le
      clear hn hy le
      induction k with
      | zero => exact ha
      | succ k hk =>
        change 0 < x.digit (a+k+1)
        have := x.low (a+k)
        omega
    change y ∈ x.digit n :: approx xs n at hy
    rcases List.mem_cons.mp hy with rfl|ht
    · exact pos
    · exact hb n (by omega) y ht

theorem lift_competitive {p q : Nat} (h : Competitive p q) : RealCompetitive p q := by
  obtain ⟨a,guarantee⟩ := h
  refine ⟨lift a, ?_⟩
  intro J T valid opt i n
  obtain ⟨f,fit⟩ := opt
  obtain ⟨b,hb⟩ := eventually_good valid
  obtain ⟨m,hm,live⟩ := plenty a J.reverse (b+n)
  have result := guarantee (approx J m) (T.digit m+1) (hb m (by omega))
    ⟨f, fun j => fit j m⟩ i
  rw [← faithful live i] at result
  exact lower_precision (m:=m) (by omega) result

#print axioms unique_time
#print axioms histories
#print axioms fits_iff
#print axioms violation_persists
#print axioms lift_competitive


theorem times_sum (u v : Nat → Nat) (r : Nat) (h : ∀ k, v k = r * u k)
    (ks : List Nat) (a : Nat) :
    ks.foldl (fun s k => s + v k) (r*a) = r * ks.foldl (fun s k => s + u k) a := by
  induction ks generalizing a with
  | nil => rfl
  | cons k ks ih =>
    simp only [List.foldl_cons]
    rw [h k,← Nat.mul_add]
    exact ih _

theorem whole_total (J : Jobs) (n : Nat) (f : Nat → Machine) (i : Machine) :
    total (approx (J.map whole) n) f i = 2^n * total J f i := by
  have h (k : Nat) : (approx (J.map whole) n).getD k 0 = 2^n * J.getD k 0 := by
    rw [small_lookup,lookup]
    rfl
  have len : (approx (J.map whole) n).length = J.length := by simp [approx]
  unfold total
  rw [len]
  simpa only [Nat.mul_zero] using times_sum _ _ (2^n) h
    ((List.range J.length).filter fun k => decide (f k = i)) 0

def on_whole (B : RealRule) (J : Jobs) (x : Nat) := B (J.map whole) (whole x)

theorem lift_load (B : RealRule) (J : Jobs) (n : Nat) (i : Machine) :
    total (approx (J.map whole) n) (assignment B (J.map whole)) i =
      2^n * loads (on_whole B) J i := by
  have eq : assignment B (J.map whole) = (fun k => on_whole B (J.take k) (J.getD k 0)) := by
    funext k
    simp only [on_whole,assignment,List.map_take,lookup]
  rw [eq,whole_total]
  rfl

theorem remove_error {a b p : Nat} (h : 2^p * a ≤ 2^p * b + p) : a ≤ b := by
  apply Classical.byContradiction
  intro bad
  have hi := Nat.mul_le_mul_left (2^p) (show b+1 ≤ a by omega)
  rw [Nat.mul_add,Nat.mul_one] at hi
  have hp : p < 2^p := Nat.lt_two_pow_self
  omega

theorem restrict_competitive {p q : Nat} (h : RealCompetitive p q) : Competitive p q := by
  obtain ⟨B,bound⟩ := h
  refine ⟨on_whole B, ?_⟩
  intro J T pos off i
  have valid : ∀ x ∈ J.map whole, Positive x := by
    intro x hx
    obtain ⟨k,hk,rfl⟩ := List.mem_map.mp hx
    exact ⟨0,by simpa only [whole,Nat.pow_zero,Nat.one_mul] using pos k hk⟩
  obtain ⟨f,good⟩ := off
  have fit : Fits (J.map whole) f (whole T) := by
    intro j n
    rw [whole_total]
    exact Nat.le.step (Nat.mul_le_mul_left _ (good j))
  have raw := bound (J.map whole) (whole T) valid ⟨f,fit⟩ i p
  rw [lift_load, Nat.mul_left_comm q (2^p)] at raw
  change 2^p * (q * loads (on_whole B) J i) ≤ p * (2^p * T + 1) at raw
  rw [Nat.mul_add, Nat.mul_one, Nat.mul_left_comm p (2^p)] at raw
  exact remove_error raw

/-- The two classes of causal rules have exactly the same rational guarantees. -/
theorem guarantees (p q : Nat) : Competitive p q ↔ RealCompetitive p q :=
  ⟨lift_competitive, restrict_competitive⟩

#print axioms whole_total
#print axioms restrict_competitive
#print axioms guarantees
end DyadicSchedule
