import Certify.Basic

namespace Certify

/-- `f` looks only at the variables in `V`. -/
def DepOn (f : Assign → Bool) (V : List Nat) : Prop :=
  ∀ σ τ : Assign, (∀ v ∈ V, σ v = τ v) → f σ = f τ

theorem upd_comm (σ : Assign) {v w : Nat} (h : v ≠ w) (b c : Bool) :
    upd (upd σ v b) w c = upd (upd σ w c) v b := by
  funext x
  unfold upd
  by_cases h1 : x = v
  · by_cases h2 : x = w
    · exact absurd (h1.symm.trans h2) h
    · simp only [h1, if_true, if_neg h]
  · by_cases h2 : x = w
    · simp only [h2, if_true, if_neg (Ne.symm h)]
    · simp only [if_neg h1, if_neg h2]

theorem DepOn.upd {f : Assign → Bool} {V : List Nat} (h : DepOn f V) {w : Nat} (hw : w ∉ V)
    (σ : Assign) (b : Bool) : f (upd σ w b) = f σ := by
  apply h
  intro v hv
  have : v ≠ w := fun e => hw (e ▸ hv)
  simp [Certify.upd, this]

/-- The variables outside `V` do not matter for the count over `V`. -/
theorem count_irrel {f : Assign → Bool} {U : List Nat} (h : DepOn f U) :
    ∀ (V : List Nat) (σ τ : Assign), (∀ v ∈ U, v ∉ V → σ v = τ v) → count V f σ = count V f τ
  | [], σ, τ, e => by
    simp only [count]
    rw [h σ τ (fun v hv => e v hv (List.not_mem_nil v))]
  | w :: V, σ, τ, e => by
    simp only [count]
    have step : ∀ b, count V f (upd σ w b) = count V f (upd τ w b) := fun b =>
      count_irrel h V _ _ (fun v hv hn => by
        by_cases hvw : v = w
        · simp [upd, hvw]
        · simp only [upd, hvw, if_false]
          exact e v hv (by simp [hvw, hn]))
    rw [step, step]

inductive Perm : List Nat → List Nat → Prop
  | nil : Perm [] []
  | cons (x : Nat) {l m : List Nat} : Perm l m → Perm (x :: l) (x :: m)
  | swap (x y : Nat) (l : List Nat) : Perm (y :: x :: l) (x :: y :: l)
  | trans {l m n : List Nat} : Perm l m → Perm m n → Perm l n

theorem Perm.mem {V W : List Nat} (p : Perm V W) (v : Nat) : v ∈ V ↔ v ∈ W := by
  induction p with
  | nil => exact Iff.rfl
  | cons x _ ih => simp only [List.mem_cons, ih]
  | swap x y l => simp only [List.mem_cons]; exact or_left_comm
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

theorem count_perm {V W : List Nat} (p : Perm V W) (f : Assign → Bool) :
    ∀ σ, count V f σ = count W f σ := by
  induction p with
  | nil => intro σ; rfl
  | cons x _ ih => intro σ; simp only [count, ih]
  | swap x y l =>
    intro σ
    by_cases h : x = y
    · subst h; rfl
    · simp only [count]
      rw [upd_comm σ h true true, upd_comm σ h true false, upd_comm σ h false true,
        upd_comm σ h false false]
      omega
  | trans _ _ ih1 ih2 => intro σ; rw [ih1, ih2]

theorem count_or {f g : Assign → Bool} (h : ∀ σ, (f σ && g σ) = false) :
    ∀ (V : List Nat) (σ : Assign),
      count V (fun σ => f σ || g σ) σ = count V f σ + count V g σ
  | [], σ => by
    have := h σ
    simp only [count]
    cases hf : f σ <;> cases hg : g σ <;> simp_all
  | v :: V, σ => by
    simp only [count, count_or h V]
    omega

theorem count_guard {f g : Assign → Bool} {V : List Nat} (hf : DepOn f V) :
    ∀ (W : List Nat) (σ : Assign), (∀ w ∈ W, w ∉ V) →
      count W (fun σ => f σ && g σ) σ = if f σ then count W g σ else 0
  | [], σ, _ => by
    simp only [count]
    cases f σ <;> cases g σ <;> rfl
  | w :: W, σ, hd => by
    have hw : w ∉ V := hd w (List.mem_cons_self _ _)
    have hW : ∀ x ∈ W, x ∉ V := fun x hx => hd x (List.mem_cons_of_mem _ hx)
    simp only [count]
    rw [count_guard hf W _ hW, count_guard hf W _ hW, hf.upd hw, hf.upd hw]
    cases f σ <;> simp

theorem count_and {f g : Assign → Bool} {W : List Nat} (hg : DepOn g W) :
    ∀ (V U : List Nat) (σ : Assign), DepOn f U → (∀ w ∈ W, w ∉ U) → (∀ v ∈ V, v ∉ W) →
      count (V ++ W) (fun σ => f σ && g σ) σ = count V f σ * count W g σ
  | [], U, σ, hf, h1, _ => by
    simp only [List.nil_append, count]
    rw [count_guard hf W σ h1]
    cases f σ <;> simp [Bool.toNat]
  | v :: V, U, σ, hf, h1, h2 => by
    have hV : ∀ x ∈ V, x ∉ W := fun x hx => h2 x (List.mem_cons_of_mem _ hx)
    have same : ∀ b, count W g (upd σ v b) = count W g σ := fun b =>
      count_irrel hg W _ _ (fun x hx hn => absurd hx hn)
    show count (V ++ W) _ (upd σ v true) + count (V ++ W) _ (upd σ v false) = _
    simp only [count]
    rw [count_and hg V U _ hf h1 hV, count_and hg V U _ hf h1 hV, same, same, Nat.add_mul]

/-- What the checker knows of a circuit node: the variables it looks at and its count over them. -/
structure Counts (f : Assign → Bool) (V : List Nat) (c : Nat) : Prop where
  dep : DepOn f V
  cnt : ∀ σ, count V f σ = c

namespace Counts

theorem true_ : Counts (fun _ => true) [] 1 := ⟨fun _ _ _ => rfl, fun _ => rfl⟩

theorem free (v : Nat) : Counts (fun _ => true) [v] 2 := ⟨fun _ _ _ => rfl, fun _ => rfl⟩

theorem lit (l : Lit) : Counts l.eval [l.var] 1 where
  dep σ τ h := by simp [Lit.eval, h l.var (by simp)]
  cnt σ := by
    simp only [count, Lit.eval, upd]
    cases l.pos <;> simp

theorem perm {f V W c} (h : Counts f V c) (p : Perm V W) : Counts f W c where
  dep σ τ e := h.dep σ τ (fun v hv => e v ((p.mem v).mp hv))
  cnt σ := by rw [← count_perm p f σ, h.cnt σ]

theorem and {f g V W c d} (hf : Counts f V c) (hg : Counts g W d) (hd : ∀ v ∈ V, v ∉ W) :
    Counts (fun σ => f σ && g σ) (V ++ W) (c * d) where
  dep σ τ e := by
    show (f σ && g σ) = (f τ && g τ)
    rw [hf.dep σ τ (fun v hv => e v (List.mem_append_of_mem_left _ hv)),
      hg.dep σ τ (fun v hv => e v (List.mem_append_of_mem_right _ hv))]
  cnt σ := by
    rw [count_and hg.dep V V σ hf.dep (fun w hw hv => hd w hv hw) hd, hf.cnt, hg.cnt]

theorem or {f g V c d} (hf : Counts f V c) (hg : Counts g V d)
    (hx : ∀ σ, (f σ && g σ) = false) : Counts (fun σ => f σ || g σ) V (c + d) where
  dep σ τ e := by
    show (f σ || g σ) = (f τ || g τ)
    rw [hf.dep σ τ e, hg.dep σ τ e]
  cnt σ := by rw [count_or hx, hf.cnt, hg.cnt]

/-- A circuit equivalent to the CNF that looks at the variables 1..n gives the CNF's count. -/
theorem modelCount_eq {f V c} {F : Cnf} {n : Nat} (h : Counts f V c)
    (p : Perm V ((List.range n).map (· + 1))) (e : ∀ σ, f σ = F.eval σ) :
    modelCount n F = c := by
  have : F.eval = f := funext fun σ => (e σ).symm
  rw [modelCount, this]
  exact (h.perm p).cnt _

end Counts
end Certify
