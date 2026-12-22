import Lake
open Lake DSL

package certify

@[default_target]
lean_lib Certify

@[default_target]
lean_exe certify {
  root := `Main
}
