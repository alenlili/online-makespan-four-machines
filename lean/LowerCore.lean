import Std

/- A lower-bound calculus for deterministic online scheduling on four machines.
   Time runs from left to right in the statement. The proof stores histories in
   reverse order, so extending one is a single cons operation. -/
namespace FourLower

abbrev Machine := Fin 4
abbrev Jobs := List Nat
abbrev Rule := Jobs → Nat → Machine

def total (js : Jobs) (assign : Nat → Machine) (i : Machine) : Nat :=
  ((List.range js.length).filter fun k => decide (assign k = i)).foldl
    (fun s k => s + js.getD k 0) 0

def loads (a : Rule) (js : Jobs) (i : Machine) : Nat :=
  total js (fun k => a (js.take k) (js.getD k 0)) i

def Opt (js : Jobs) (t : Nat) : Prop :=
  ∃ f : Nat → Machine, ∀ i, total js f i ≤ t

def Good (js : Jobs) : Prop := ∀ x ∈ js, 0 < x

def Competitive (p q : Nat) : Prop :=
  ∃ a : Rule, ∀ js t, Good js → Opt js t →
    ∀ i, q * loads a js i ≤ p * t

private theorem fold_agree (l : List Nat) (f g : Nat → Nat)
    (e : ∀ k ∈ l, f k = g k) (init : Nat) :
    l.foldl (fun s k => s + f k) init = l.foldl (fun s k => s + g k) init := by
  induction l generalizing init with
  | nil => rfl
  | cons k l ih =>
    simp only [List.foldl_cons, e k (by simp)]
    exact ih (fun j h => e j (by simp [h])) _

private theorem lookup_old {xs : Jobs} {k x : Nat} (h : k < xs.length) :
    (xs ++ [x]).getD k 0 = xs.getD k 0 := by
  simp only [List.getD_eq_getElem?_getD, List.getElem?_append_left h]

theorem total_snoc (xs : Jobs) (x : Nat) (f g : Nat → Machine)
    (keep : ∀ k < xs.length, g k = f k) (i : Machine) :
    total (xs ++ [x]) g i = total xs f i + (if g xs.length = i then x else 0) := by
  have old : ((List.range xs.length).filter fun k => decide (g k = i)) =
      ((List.range xs.length).filter fun k => decide (f k = i)) :=
    List.filter_congr fun k hk => by rw [keep k (List.mem_range.mp hk)]
  have pre := fold_agree ((List.range xs.length).filter fun k => decide (f k = i))
    (fun k => (xs ++ [x]).getD k 0) (fun k => xs.getD k 0)
    (fun k hk => lookup_old (List.mem_range.mp (List.mem_filter.mp hk).1)) 0
  unfold total
  rw [List.length_append, List.length_singleton, List.range_succ, List.filter_append,
    List.foldl_append, old, pre]
  by_cases hi : g xs.length = i <;> simp [hi]

def live (a : Rule) (rev : Jobs) (i : Machine) : Nat :=
  loads a rev.reverse i

theorem live_step (a : Rule) (rev : Jobs) (x : Nat) (i : Machine) :
    live a (x :: rev) i = live a rev i + (if a rev.reverse x = i then x else 0) := by
  unfold live loads
  rw [List.reverse_cons]
  let xs := rev.reverse
  let f := fun k => a (xs.take k) (xs.getD k 0)
  let g := fun k => a ((xs ++ [x]).take k) ((xs ++ [x]).getD k 0)
  have keep : ∀ k < xs.length, g k = f k := by
    intro k hk
    simp only [f, g, List.take_append_of_le_length (Nat.le_of_lt hk), lookup_old hk]
  have last : g xs.length = a xs x := by
    simp [g, List.take_append_of_le_length (Nat.le_refl xs.length)]
  exact (total_snoc xs x f g keep i).trans (by rw [last])

/-- Low base-four digits of a code place the most recent jobs first. -/
def usage : Jobs → Nat → Nat → Nat
  | [], _, _ => 0
  | x::xs, code, i =>
    usage xs (code / 4) i + if code % 4 = i then x else 0

theorem offline (rev : Jobs) (code : Nat) :
    ∃ f : Nat → Machine, ∀ i, total rev.reverse f i = usage rev code i.val := by
  induction rev generalizing code with
  | nil => exact ⟨fun _ => 0, fun _ => rfl⟩
  | cons x rev ih =>
    obtain ⟨f, hf⟩ := ih (code / 4)
    let m : Machine := ⟨code % 4, Nat.mod_lt _ (by decide)⟩
    let g := fun k => if k = rev.reverse.length then m else f k
    have keep : ∀ k < rev.reverse.length, g k = f k :=
      fun k hk => if_neg (Nat.ne_of_lt hk)
    refine ⟨g, ?_⟩
    intro i
    rw [List.reverse_cons, total_snoc _ _ f g keep, hf, usage]
    have last : g rev.reverse.length = m := if_pos rfl
    simp only [last, Fin.ext_iff, m]

structure Claim (P Q : Nat) where
  p : Nat
  q : Nat
  below : p * Q < P * q
  rule : Rule
  win : ∀ js t, Good js → Opt js t → ∀ i, q * loads rule js i ≤ p * t

def Covers (i j k l : Machine) : Prop :=
  ∀ u : Machine, u = i ∨ u = j ∨ u = k ∨ u = l

def Dead (P Q : Nat) (rev : Jobs) (a b c d : Nat) : Prop :=
  ∀ r : Claim P Q, Good rev → ∀ i j k l : Machine, Covers i j k l →
    a ≤ live r.rule rev i → b ≤ live r.rule rev j →
    c ≤ live r.rule rev k → d ≤ live r.rule rev l → False

def Stop (P Q : Nat) (rev : Jobs) (a : Nat) : Prop :=
  ∀ r : Claim P Q, Good rev → ∀ i : Machine, a ≤ live r.rule rev i → False

def Check (P Q : Nat) (rev : Jobs) (a t code : Nat) : Bool :=
  decide (0 < t) && decide (P*t ≤ Q*a) &&
  decide (usage rev code 0 ≤ t) && decide (usage rev code 1 ≤ t) &&
  decide (usage rev code 2 ≤ t) && decide (usage rev code 3 ≤ t)

variable {P Q a b c d : Nat} {rev : Jobs}

theorem stop_checked (t code : Nat) (h : Check P Q rev a t code = true) :
    Stop P Q rev a := by
  simp only [Check, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨ht, ha⟩, h0⟩, h1⟩, h2⟩, h3⟩ := h
  obtain ⟨f, hf⟩ := offline rev code
  have fit : Opt rev.reverse t := by
    refine ⟨f, fun i => ?_⟩
    rw [hf]
    match i with
    | ⟨0, _⟩ => exact h0
    | ⟨1, _⟩ => exact h1
    | ⟨2, _⟩ => exact h2
    | ⟨3, _⟩ => exact h3
  intro r good i hl
  have hwin := r.win rev.reverse t (fun x hx => good x (List.mem_reverse.mp hx)) fit i
  have le : r.q*a ≤ r.p*t := Nat.le_trans (Nat.mul_le_mul_left _ hl) hwin
  have absurdLt : r.p*Q*t < r.p*Q*t := by
    calc
      r.p*Q*t < P*r.q*t := Nat.mul_lt_mul_of_pos_right r.below ht
      _ = r.q*(P*t) := by ac_rfl
      _ ≤ r.q*(Q*a) := Nat.mul_le_mul_left _ ha
      _ = Q*(r.q*a) := by ac_rfl
      _ ≤ Q*(r.p*t) := Nat.mul_le_mul_left _ le
      _ = r.p*Q*t := by ac_rfl
  exact (Nat.lt_irrefl _) absurdLt

theorem stronger {a' : Nat} (s : Stop P Q rev a) (ha : a ≤ a') : Stop P Q rev a' :=
  fun r h i t => s r h i (Nat.le_trans ha t)

theorem step (x : Nat) (pos : 0 < x)
    (u : Stop P Q (x::rev) (a+x) ∨ Dead P Q (x::rev) (a+x) b c d)
    (v : Stop P Q (x::rev) (b+x) ∨ Dead P Q (x::rev) a (b+x) c d)
    (w : Stop P Q (x::rev) (c+x) ∨ Dead P Q (x::rev) a b (c+x) d)
    (z : Stop P Q (x::rev) (d+x) ∨ Dead P Q (x::rev) a b c (d+x)) :
    Dead P Q rev a b c d := by
  intro r good i j k l cov ha hb hc hd
  have next : Good (x::rev) := by
    intro p hp
    rcases List.mem_cons.mp hp with h|h
    · exact h ▸ pos
    · exact good p h
  have up (m : Machine) : live r.rule rev m ≤ live r.rule (x::rev) m := by
    rw [live_step]
    exact Nat.le_add_right _ _
  have got (m : Machine) (y : Nat) (eq : r.rule rev.reverse x = m)
      (before : y ≤ live r.rule rev m) : y+x ≤ live r.rule (x::rev) m := by
    rw [live_step, if_pos eq]
    exact Nat.add_le_add_right before x
  rcases cov (r.rule rev.reverse x) with hi|hj|hk|hl
  · have a' := got i a hi ha
    exact u.elim (fun s => s r next i a')
      (fun h => h r next i j k l cov a' (Nat.le_trans hb (up j)) (Nat.le_trans hc (up k)) (Nat.le_trans hd (up l)))
  · have b' := got j b hj hb
    exact v.elim (fun s => s r next j b')
      (fun h => h r next i j k l cov (Nat.le_trans ha (up i)) b' (Nat.le_trans hc (up k)) (Nat.le_trans hd (up l)))
  · have c' := got k c hk hc
    exact w.elim (fun s => s r next k c')
      (fun h => h r next i j k l cov (Nat.le_trans ha (up i)) (Nat.le_trans hb (up j)) c' (Nat.le_trans hd (up l)))
  · have d' := got l d hl hd
    exact z.elim (fun s => s r next l d')
      (fun h => h r next i j k l cov (Nat.le_trans ha (up i)) (Nat.le_trans hb (up j)) (Nat.le_trans hc (up k)) d')

theorem bound {p q : Nat} (root : Dead P Q [] 0 0 0 0) (below : p * Q < P * q) :
    ¬ Competitive p q := by
  rintro ⟨a, win⟩
  have cov : Covers 0 1 2 3 := by unfold Covers; decide
  exact root ⟨p, q, below, a, win⟩ (by simp [Good]) 0 1 2 3 cov
    (Nat.zero_le _) (Nat.zero_le _) (Nat.zero_le _) (Nat.zero_le _)

#print axioms stop_checked
#print axioms step
#print axioms bound
end FourLower
