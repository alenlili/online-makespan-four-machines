# Finite adversaries in Lean

These four modules use Lean 4.24.0 and its standard library. Compile them in this directory in dependency order. Keep the sources together. A clean scratch copy avoids leaving build products in the repository.

~~~sh
export LEAN_PATH=.
lean -j1 -o LowerCore.olean LowerCore.lean
lean -j1 -o DyadicSchedule.olean DyadicSchedule.lean
lean -j1 -o Optimal.olean Optimal.lean
lean -j1 -o BoundedGame.olean BoundedGame.lean
~~~

In PowerShell set `$env:LEAN_PATH = (Get-Location).Path` in place of the first line.

| Module | Scope |
|---|---|
| [LowerCore](LowerCore.lean) | Integer rules, histories, loads and verified stopping/extension steps. |
| [DyadicSchedule](DyadicSchedule.lean) | Transfer of rational guarantees using the module's canonical binary representation of time. |
| [Optimal](Optimal.lean) | Finite adversary soundness and completeness, and existence of a single policy meeting all attainable rational targets. The construction uses classical choice. |
| [BoundedGame](BoundedGame.lean) | Bounded integer search and eventual detection of strict exclusions, with small controls. |

The four files have been compiled together with Lean 4.24.0. The printed dependency reports include standard axioms such as classical choice. No numerical certificate in the current interval is imported here. The [analytic treatment of ordinary real inputs](../delivery/model.md) uses compactness and continuity.
