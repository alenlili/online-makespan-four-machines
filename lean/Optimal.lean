import DyadicSchedule

/- A finite adversary theorem. Every response at an internal node has
   its own continuation. At a leaf we need an actual offline assignment
   and one overloaded machine. No computability of the optimal rule is assumed. -/
namespace FiniteAdversary
open FourLower

abbrev Load := Machine → Nat
abbrev Bad := Nat → Nat → Prop

def add (l : Load) (x : Nat) (i : Machine) : Load :=
  fun j => l j + if i = j then x else 0

inductive Tree (b : Bad) : Jobs → Load → Prop where
  | stop {rev l} (t : Nat) (i : Machine)
      (off : Opt rev.reverse t) (lose : b (l i) t) : Tree b rev l
  | ask {rev l} (x : Nat) (pos : 0 < x)
      (next : ∀ i, Tree b (x :: rev) (add l x i)) : Tree b rev l

def Safe (b : Bad) (a : Rule) : Prop :=
  ∀ J t, Good J → Opt J t → ∀ i, ¬ b (loads a J i) t

theorem excludes {b : Bad} {a : Rule} (h : Safe b a) {rev : Jobs} {l : Load}
    (tree : Tree b rev l) (eq : l = live a rev) (valid : Good rev) : False := by
  induction tree with
  | @stop rev l t i off lose =>
    rw [eq] at lose
    exact h rev.reverse t (fun x hx => valid x (List.mem_reverse.mp hx)) off i lose
  | @ask rev l x pos next ih =>
    apply ih (a rev.reverse x)
    · funext j
      rw [live_step,← eq]
      rfl
    · intro y hy
      rcases List.mem_cons.mp hy with rfl | rest
      · exact pos
      · exact valid _ rest

theorem escape {b : Bad} {rev : Jobs} {l : Load} (h : ¬ Tree b rev l)
    {x : Nat} (hx : 0 < x) :
    ∃ i, ¬ Tree b (x :: rev) (add l x i) := by
  apply Classical.byContradiction
  intro no
  exact h (.ask x hx fun i => Classical.byContradiction fun hi => no ⟨i,hi⟩)

noncomputable def choose (b : Bad) (rev : Jobs) (l : Load) (x : Nat) : Machine := by
  classical
  exact if h : ¬ Tree b rev l ∧ 0 < x then Classical.choose (escape h.1 h.2) else 0

noncomputable def history (b : Bad) : Jobs → Load
  | [] => fun _ => 0
  | x :: rev => add (history b rev) x (choose b rev (history b rev) x)

noncomputable def strategy (b : Bad) : Rule :=
  fun J x => choose b J.reverse (history b J.reverse) x

theorem consistent (b : Bad) (rev : Jobs) : history b rev = live (strategy b) rev := by
  induction rev with
  | nil => rfl
  | cons x rev ih =>
    funext i
    rw [history, live_step,← ih]
    simp only [add,strategy,List.reverse_reverse]

theorem survive {b : Bad} (start : ¬ Tree b [] (fun _ => 0))
    (rev : Jobs) (valid : Good rev) : ¬ Tree b rev (history b rev) := by
  induction rev with
  | nil => exact start
  | cons x rev ih =>
    have hx := valid x (by simp)
    have prev := ih (fun y hy => valid y (by simp [hy]))
    rw [history,choose,dif_pos (And.intro prev hx)]
    exact Classical.choose_spec (escape prev hx)

theorem sound_complete (b : Bad) :
    (∃ a, Safe b a) ↔ ¬ Tree b [] (fun _ => 0) := by
  constructor
  · rintro ⟨a,h⟩ tree
    exact excludes h tree rfl (by simp [Good])
  · intro start
    refine ⟨strategy b, ?_⟩
    intro J t valid off i bad
    have v : Good J.reverse := fun y hy => valid y (List.mem_reverse.mp hy)
    apply survive start _ v
    refine Tree.stop t i ?_ ?_
    · simpa only [List.reverse_reverse] using off
    · rw [consistent,live,List.reverse_reverse]
      exact bad

def over (p q : Nat) : Bad := fun c t => p*t < q*c

theorem witness (p q : Nat) :
    ¬ Competitive p q ↔ Tree (over p q) [] (fun _ => 0) := by
  have e : Competitive p q ↔ ∃ a, Safe (over p q) a := by
    simp only [Competitive,Safe,over,Nat.not_lt]
  rw [e,sound_complete]
  exact Classical.not_not

theorem weaken {b b' : Bad} {rev : Jobs} {l : Load} (tree : Tree b rev l)
    (inc : ∀ c t, b c t → b' c t) : Tree b' rev l := by
  induction tree with
  | stop t i off bad => exact .stop t i off (inc _ _ bad)
  | ask x pos _ ih => exact .ask x pos ih

/-- The allowed targets are all attainable rational guarantees. -/
structure Target where
  p : Nat
  q : Nat
  pos : 0 < q
  possible : Competitive p q

def Target.test (s : Target) : Bad := over s.p s.q

def Sub (u v : Target) : Prop := ∀ c t, u.test c t → v.test c t

theorem sub_of_le (u v : Target) (ord : v.p * u.q ≤ u.p * v.q) : Sub u v := by
  intro c t hi
  change u.p * t < u.q * c at hi
  change v.p * t < v.q * c
  have step := Nat.lt_of_le_of_lt (Nat.mul_le_mul_right t ord)
    (show u.p * v.q * t < u.q * c * v.q by
      rw [Nat.mul_right_comm u.p v.q t]
      exact Nat.mul_lt_mul_of_pos_right hi v.pos)
  rw [Nat.mul_right_comm v.p u.q t, Nat.mul_comm u.q c,
      Nat.mul_right_comm c u.q v.q, Nat.mul_comm c v.q] at step
  exact Nat.lt_of_mul_lt_mul_right step

theorem joint (u v : Target) : ∃ w, Sub u w ∧ Sub v w := by
  rcases Nat.le_total (v.p * u.q) (u.p * v.q) with h|h
  · exact ⟨v,sub_of_le u v h,fun _ _ e => e⟩
  · exact ⟨u,fun _ _ e => e,sub_of_le v u h⟩

def anyOver : Bad := fun c t => ∃ u : Target, u.test c t

theorem common {rev : Jobs} {l : Load} (tree : Tree anyOver rev l) :
    ∃ w : Target, Tree w.test rev l := by
  induction tree with
  | stop t i off bad =>
    obtain ⟨u,hu⟩ := bad
    exact ⟨u,.stop t i off hu⟩
  | ask x pos _ ih =>
    obtain ⟨a,ha⟩ := ih 0
    obtain ⟨b,hb⟩ := ih 1
    obtain ⟨c,hc⟩ := ih 2
    obtain ⟨d,hd⟩ := ih 3
    obtain ⟨u,hu,hv⟩ := joint a b
    obtain ⟨v,hw,hz⟩ := joint c d
    obtain ⟨w,h1,h2⟩ := joint u v
    refine ⟨w, .ask x pos ?_⟩
    intro i
    match i with
    | ⟨0,_⟩ => exact weaken (weaken ha hu) h1
    | ⟨1,_⟩ => exact weaken (weaken hb hv) h1
    | ⟨2,_⟩ => exact weaken (weaken hc hw) h2
    | ⟨3,_⟩ => exact weaken (weaken hd hz) h2

def wins (a : Rule) (p q : Nat) :=
  ∀ J t, Good J → Opt J t → ∀ i, q * loads a J i ≤ p * t

theorem optimal : ∃ a : Rule, ∀ p q, Competitive p q → wins a p q := by
  have start : ¬ Tree anyOver [] (fun _ => 0) := by
    intro h
    obtain ⟨u,hu⟩ := common h
    exact (witness u.p u.q).mpr hu u.possible
  obtain ⟨a,ha⟩ := (sound_complete anyOver).mpr start
  refine ⟨a,?_⟩
  intro p q ok J t valid off i
  cases q with
  | zero => simp
  | succ q =>
    exact Nat.le_of_not_lt fun bad =>
      ha J t valid off i ⟨⟨p,q+1,Nat.succ_pos q,ok⟩,bad⟩

open DyadicSchedule

def realWins (B : RealRule) (p q : Nat) :=
  ∀ J T, (∀ x ∈ J, Positive x) → (∃ f, Fits J f T) →
    ∀ i n, q * total (approx J n) (assignment B J) i ≤ p * (T.digit n + 1)

theorem fixed_lift {a : Rule} {p q : Nat} (guarantee : wins a p q) :
    realWins (lift a) p q := by
  intro J T valid opt i n
  obtain ⟨f,fit⟩ := opt
  obtain ⟨b,hb⟩ := eventually_good valid
  obtain ⟨m,hm,live⟩ := plenty a J.reverse (b+n)
  have result := guarantee (approx J m) (T.digit m+1) (hb m (by omega))
    ⟨f, fun j => fit j m⟩ i
  rw [← faithful live i] at result
  exact lower_precision (m:=m) (by omega) result

theorem simultaneous :
    ∃ a : Rule, ∀ p q, Competitive p q → wins a p q ∧ realWins (lift a) p q := by
  obtain ⟨a,ha⟩ := optimal
  exact ⟨a,fun p q ok => ⟨ha p q ok,fixed_lift (ha p q ok)⟩⟩

theorem real_witness (p q : Nat) :
    ¬ RealCompetitive p q ↔ Tree (over p q) [] (fun _ => 0) := by
  rw [← guarantees,witness]

#print axioms sound_complete
#print axioms witness
#print axioms common
#print axioms optimal
#print axioms simultaneous
#print axioms real_witness
end FiniteAdversary
