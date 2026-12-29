import Optimal

/- A finite search whose union covers all strict exclusions.
   This reference checker prioritizes completeness, not search speed. -/
namespace FiniteAdversary
open FourLower

def machines : List Machine := [0,1,2,3]

theorem all_machines (i : Machine) : i ∈ machines := by
  match i with
  | ⟨0,_⟩ => exact (by decide : (0 : Machine) ∈ machines)
  | ⟨1,_⟩ => exact (by decide : (1 : Machine) ∈ machines)
  | ⟨2,_⟩ => exact (by decide : (2 : Machine) ∈ machines)
  | ⟨3,_⟩ => exact (by decide : (3 : Machine) ∈ machines)

/-- Reverse the offline decoding used by the certificate checker. -/
def pack : Jobs → (Nat → Machine) → Nat
  | [], _ => 0
  | _ :: rev, f => 4 * pack rev f + (f rev.length).val

theorem pack_small (rev : Jobs) (f : Nat → Machine) : pack rev f < 4^rev.length := by
  induction rev with
  | nil => exact Nat.zero_lt_succ 0
  | cons x rev ih =>
    have lt := (f rev.length).isLt
    rw [pack,List.length_cons,Nat.pow_succ]
    omega

theorem pack_eq (rev : Jobs) (f : Nat → Machine) (i : Machine) :
    usage rev (pack rev f) i.val = total rev.reverse f i := by
  induction rev with
  | nil => rfl
  | cons x rev ih =>
    have lt := (f rev.length).isLt
    have div : pack (x :: rev) f / 4 = pack rev f := by rw [pack]; omega
    have md : pack (x :: rev) f % 4 = (f rev.length).val := by rw [pack]; omega
    rw [usage,div,md,ih,List.reverse_cons,total_snoc _ _ f f (fun _ _ => rfl)]
    simp only [List.length_reverse, Fin.ext_iff]

def fitsCheck (rev : Jobs) (t : Nat) : Bool :=
  (List.range (4^rev.length)).any fun z =>
    machines.all fun i => decide (usage rev z i.val ≤ t)

theorem fits_spec (rev : Jobs) (t : Nat) : fitsCheck rev t = true ↔ Opt rev.reverse t := by
  simp only [fitsCheck,List.any_eq_true,List.mem_range,List.all_eq_true,decide_eq_true_eq]
  constructor
  · rintro ⟨z,_,h⟩
    obtain ⟨f,hf⟩ := offline rev z
    exact ⟨f,fun i => by rw [hf]; exact h i (all_machines i)⟩
  · rintro ⟨f,h⟩
    exact ⟨pack rev f,pack_small rev f,fun i _ => by rw [pack_eq]; exact h i⟩

def stopCheck (p q N : Nat) (rev : Jobs) (l : Load) : Bool :=
  (List.range (N+1)).any fun t =>
    (machines.any fun i => decide (p*t < q*l i)) && fitsCheck rev t

theorem stop_spec (p q N : Nat) (rev : Jobs) (l : Load) :
    stopCheck p q N rev l = true ↔
    ∃ t ≤ N, (∃ i, p*t < q*l i) ∧ Opt rev.reverse t := by
  simp only [stopCheck,List.any_eq_true,List.mem_range,Bool.and_eq_true,
    decide_eq_true_eq,fits_spec,Nat.lt_succ_iff]
  exact ⟨fun ⟨t,h,⟨i,_,gt⟩,fit⟩ => ⟨t,h,⟨i,gt⟩,fit⟩,
    fun ⟨t,h,⟨i,gt⟩,fit⟩ => ⟨t,h,⟨i,all_machines i,gt⟩,fit⟩⟩

def search (p q N : Nat) : Nat → Jobs → Load → Bool
  | 0, rev, l => stopCheck p q N rev l
  | d+1, rev, l => stopCheck p q N rev l ||
    (List.range N).any fun y =>
      machines.all fun i => search p q N d ((y+1) :: rev) (add l (y+1) i)

def capped (p q N : Nat) : Bad := fun c t => t ≤ N ∧ over p q c t

theorem sound {p q N d : Nat} {rev : Jobs} {l : Load}
    (h : search p q N d rev l = true) : Tree (capped p q N) rev l := by
  have finish {r : Jobs} {s : Load} (pos : stopCheck p q N r s = true) :
      Tree (capped p q N) r s := by
    obtain ⟨t,small,⟨i,gt⟩,fit⟩ := (stop_spec ..).mp pos
    exact .stop t i fit ⟨small,gt⟩
  induction d generalizing rev l with
  | zero => exact finish h
  | succ d ih =>
    rw [search,Bool.or_eq_true,List.any_eq_true] at h
    rcases h with yes | ⟨y,_,all⟩
    · exact finish yes
    · exact .ask (y+1) (Nat.succ_pos _) fun i =>
        ih (List.all_eq_true.mp all i (all_machines i))

theorem complete {p q : Nat} {rev : Jobs} {l : Load} (tree : Tree (over p q) rev l) :
    ∃ k, ∀ N ≥ k, ∀ d ≥ k, search p q N d rev l = true := by
  induction tree with
  | @stop rev l t i fit lose =>
    refine ⟨t,?_⟩
    intro N hN d _
    have f := (stop_spec p q N rev l).mpr ⟨t,hN,⟨i,lose⟩,fit⟩
    cases d with
    | zero => exact f
    | succ d => rw [search,f,Bool.true_or]
  | @ask rev l x pos _ ih =>
    obtain ⟨a,ha⟩ := ih 0
    obtain ⟨b,hb⟩ := ih 1
    obtain ⟨c,hc⟩ := ih 2
    obtain ⟨e,he⟩ := ih 3
    refine ⟨x+a+b+c+e,?_⟩
    intro N hN d hd
    cases d with
    | zero => omega
    | succ d =>
      rw [search,Bool.or_eq_true,List.any_eq_true]
      refine Or.inr ⟨x-1,List.mem_range.mpr (by omega),List.all_eq_true.mpr ?_⟩
      intro i _
      rw [Nat.sub_add_cancel pos]
      match i with
      | ⟨0,_⟩ => exact ha N (by omega) d (by omega)
      | ⟨1,_⟩ => exact hb N (by omega) d (by omega)
      | ⟨2,_⟩ => exact hc N (by omega) d (by omega)
      | ⟨3,_⟩ => exact he N (by omega) d (by omega)

def loses (p q n : Nat) : Bool := search p q n n [] (fun _ => 0)

theorem exhaustive (p q : Nat) : ¬ Competitive p q ↔ ∃ n, loses p q n = true := by
  rw [witness]
  constructor
  · intro tree
    obtain ⟨k,h⟩ := complete tree
    exact ⟨k,h k (Nat.le_refl _) k (Nat.le_refl _)⟩
  · rintro ⟨n,h⟩
    exact weaken (sound (p:=p) (q:=q) (N:=n) (d:=n) (rev:=[]) (l:=fun _ => 0) h)
      fun _ _ pair => pair.2

theorem real_exhaustive (p q : Nat) :
    ¬ DyadicSchedule.RealCompetitive p q ↔ ∃ n, loses p q n = true := by
  rw [← DyadicSchedule.guarantees,exhaustive]

theorem gap {p q N : Nat} (h : loses p q N = true) :
    ¬ Competitive (p*(N+1)+1) (q*(N+1)) := by
  apply (witness _ _).mpr
  apply weaken (sound (p:=p) (q:=q) (N:=N) (d:=N) (rev:=[]) (l:=fun _ => 0) h)
  intro c t hyp
  have ht := hyp.1
  have step := Nat.mul_le_mul_right (N+1) (show p*t+1 ≤ q*c from hyp.2)
  change (p*(N+1)+1)*t < q*(N+1)*c
  rw [Nat.add_mul,Nat.one_mul,Nat.mul_right_comm p (N+1) t,Nat.mul_right_comm q (N+1) c]
  rw [Nat.add_mul,Nat.one_mul] at step
  omega

theorem gap_order (p : Nat) {q : Nat} (pos : 0 < q) (N : Nat) :
    p * (q*(N+1)) < (p*(N+1)+1) * q := by
  rw [Nat.add_mul,Nat.one_mul,Nat.mul_right_comm p (N+1) q,Nat.mul_assoc]
  omega

theorem tiny_controls :
    loses 0 1 1 = true ∧ loses 1 1 1 = false ∧
      fitsCheck [3,3,3,3,1] 3 = false ∧ fitsCheck [3,3,3,3,1] 4 = true := by
  decide +kernel

#print axioms fits_spec
#print axioms sound
#print axioms complete
#print axioms exhaustive
#print axioms real_exhaustive
#print axioms gap
#print axioms gap_order
#print axioms tiny_controls
end FiniteAdversary
