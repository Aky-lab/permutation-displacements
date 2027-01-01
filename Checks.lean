import Std

-- A path's steps, its start and end in the topological order.
structure Route where
  steps : Nat
  start : Nat
  finish : Nat
  rising : steps + start ≤ finish

-- Sum the bounds for separately sorted start and end lists.
-- The two sums need not be paired in the order of the actual paths.
def total (f : Route → Nat) (rs : List Route) := (rs.map f).sum

theorem telescope (rs : List Route) :
    total Route.steps rs + total Route.start rs ≤ total Route.finish rs := by
  induction rs with
  | nil => simp [total]
  | cons r rs ih =>
    simp [total] at ih ⊢
    have := r.rising
    omega

inductive Aligned (R : Nat → Nat → Prop) : List Nat → List Nat → Prop where
  | nil : Aligned R [] []
  | cons {x y xs ys} : R x y → Aligned R xs ys → Aligned R (x::xs) (y::ys)

theorem sumPerm {a b : List Nat} (h : a.Perm b) : a.sum = b.sum := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp [ih]
  | swap => simp only [List.sum_cons]; omega
  | trans _ _ h1 h2 => exact h1.trans h2

theorem sortedBound (v : Nat) (a b : List Nat) (h : Aligned (fun i j => j ≤ v+i) a b) :
    b.sum ≤ a.length*v + a.sum := by
  induction h with
  | nil => simp
  | cons h _ ih => simp only [List.sum_cons,List.length_cons,Nat.succ_mul]; omega

theorem routing (q v : Nat) (rs : List Route) (a b : List Nat)
    (starts : a.Perm (rs.map Route.start)) (ends : b.Perm (rs.map Route.finish))
    (size : a.length = q) (bounds : Aligned (fun i j => j ≤ v+i) a b) :
    total Route.steps rs ≤ q*v := by
  have h := sortedBound v a b bounds
  rw [size, sumPerm starts, sumPerm ends] at h
  have t := telescope rs
  unfold total at *
  omega
#print axioms routing

