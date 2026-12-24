-- SPDX-License-Identifier: MIT

/-
Lists of numbers as bytes, about 1 byte per number instead of 24. That unpacking gives the same list is not
proven about the code but tested for each list; `pack_list` only needs that.
-/
import Certify.Basic

namespace Certify

inductive Packed where
  | bytes (b : ByteArray)
  | plain (l : List Nat)

/-- From the largest number down, each as the difference to the one before: 7 bits per byte, low bits first,
the high bit set if more follow. No shifts: Lean does them with big integers. -/
def unpackFrom (b : ByteArray) : (fuel i unit x : Nat) → List Nat → List Nat
  | 0, _, _, _, l => l
  | k + 1, i, unit, x, l =>
    let c := (b.get! i).toNat
    if c < 128 then
      let x := x + c * unit
      unpackFrom b k (i + 1) 1 0 ((match l with | [] => x | y :: _ => y - x) :: l)
    else unpackFrom b k (i + 1) (unit * 128) (x + (c - 128) * unit) l

def Packed.list : Packed → List Nat
  | bytes b => unpackFrom b b.size 0 1 0 []
  | plain l => l

/-- About how long the list is. -/
def Packed.size : Packed → Nat
  | bytes b => b.size
  | plain l => l.length

/-- The same as a fold over `Packed.list`, in the other order and without making the list. -/
@[specialize] def eachFrom {α} (f : α → Nat → α) (b : ByteArray) : (fuel i unit x : Nat) → Option Nat → α → α
  | 0, _, _, _, _, a => a
  | k + 1, i, unit, x, last, a =>
    let c := (b.get! i).toNat
    if c < 128 then
      let x := x + c * unit
      let v := match last with | none => x | some y => y - x
      eachFrom f b k (i + 1) 1 0 (some v) (f a v)
    else eachFrom f b k (i + 1) (unit * 128) (x + (c - 128) * unit) last a

@[specialize] def Packed.each {α} (f : α → Nat → α) : Packed → α → α
  | bytes b, a => eachFrom f b b.size 0 1 0 none a
  | plain l, a => l.foldl f a

def pushNat : (fuel x : Nat) → ByteArray → ByteArray
  | 0, _, b => b
  | k + 1, x, b => if x < 128 then b.push x.toUInt8 else pushNat k (x / 128) (b.push (x % 128 + 128).toUInt8)

def packFrom : (last : Option Nat) → List Nat → ByteArray → ByteArray
  | _, [], b => b
  | last, x :: l, b => packFrom (some x) l (pushNat 10 (match last with | none => x | some y => y - x) b)

def pack (l : List Nat) : Packed :=
  let p := .bytes (packFrom none l.reverse (.mkEmpty l.length))
  if p.list = l then p else .plain l

theorem pack_list (l : List Nat) : (pack l).list = l := by
  unfold pack
  simp only
  split
  · assumption
  · rfl

end Certify
