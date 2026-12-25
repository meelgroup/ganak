-- SPDX-License-Identifier: MIT

/-
How `lake build` builds the proof checker: the library Certify with all proofs and unit tests,
and from Main.lean the program `certify`.
-/
import Lake
open Lake DSL

package certify

@[default_target]
lean_lib Certify

@[default_target]
lean_exe certify {
  root := `Main
}
