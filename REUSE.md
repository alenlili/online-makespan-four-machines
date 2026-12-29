# Reusing the methods and data

Use `python -B -S examples.py` from the repository root for a small end-to-end example. The [source](examples.py) contains three independent tasks. The commands below also work from that directory. Scripts are meant to run in separate interpreters so that parameters of one model do not alter another.

## A scheduler with an exact benchmark

Keep [the policy directory](delivery/v8407100), [common modules](delivery/v8415), [model builders](tools/src), [both fixed packets](tools/lib/bend71) and [joint certificates](tools/lib/joint71) at their relative locations. The whole checkout is the simplest runtime. To inspect tie handling, pass exact sizes one by one.

~~~python
import sys
from fractions import Fraction as F
sys.path.insert(0, "delivery/v8407100")
from online8407100 import Scheduler, rules, bound

policy = Scheduler()
jobs = [F(26715929, 3)] * 4 + [F(73284071, 3)] * 4
answers = [policy.push(p) for p in jobs]
b12 = max(sum(jobs) / 4, rules.opt4(sorted(jobs, reverse=True)[:12]))
assert max(policy.loads) == bound * b12
print(answers, policy.branch)
~~~

`push` returns a physical ID in `0..3`. `loads` is in physical order. `branch` identifies the most recent decision. The command-line version reads whitespace-separated integers or fractions and prints those fields after every job. Use positive `int` or `Fraction` values. A binary float can change decisions near a boundary and is rejected by `push`.

For a small offline packing subproblem, [rules.opt4](delivery/v8415/rules.py) needs only its own file and the standard library. Supply descending sizes. It prunes symmetric equal-load choices and stops on reaching the lower bound. Its use here is limited to twelve jobs. For longer prefixes $B_{12}$ may underestimate the full optimum. [Twelve is sharp](delivery/top12.md) for the specified comparison guarantee.

## Read a certified adaptive adversary

~~~python
import gzip, json
from fractions import Fraction
from pathlib import Path

raw = gzip.decompress(Path("delivery/mk55joint.json.gz").read_bytes())
seed, front, tail = json.loads(raw)
x, word, loads, edges = front["0"]
assert len(front) == 12379 and len(tail) == 6912
assert Fraction(seed) < Fraction(3521550838293073156, 2032244058669885625)
print(x, loads, edges)
~~~

Use arbitrary-precision integers. Numerous job sizes exceed the exact-integer range of binary64. Object keys are strings. The first field identifies the design threshold. Use [verify_mark55joint.py](delivery/verify_mark55joint.py) for the certified minimum.

| Record | Meaning |
|---|---|
| `front[id] = [x, word, H, edges]` | Issue `x` before seeing the answer. Match slots of `H` bijectively to physical loads. A negative child stops, otherwise its decimal string indexes the next node or tail. The offline word labels every job through the current arrival with one digit in `0123`. |
| `tail[id] = [x, Y, W]` | Issue `x` at job 69, then `Y[i]` where `i` is the first rank clipped to 2. A repeated machine stops. For a fresh second reply, clip its rank among unused machines to 1, obtaining `j`. |
| `W[2*i+j] = [r, e, z, b, c, s]` | The next three sizes are `r, e, z`. For the stop on job 72, `b` assigns the 68 old jobs to four bins and `0123` places the next four. For job 73, `c` assigns the old jobs to three bins. Of `x, Y[i], r`, item `s` goes to bin 1 and the other two to bin 0. Put `e` in bin 2 and `z` alone in bin 3. |
| [Edit file](delivery/edits_joint.json.gz) | `[goal, front_deltas, tail_deltas, front_words, tail_edits]` relative to mk55c. The [builder](tools/src/build_mark55d.py) transports ranks, reconstructs merged loads and computes later integer sizes after applying the changes. |

[stream73.py](tools/src/stream73.py) is a single-file traversal. It reports the minimum over all moves. The generic end-of-run comparison is to the first field, so compare its printed minimum to the target or use the joint checker. A feasible packing bounds the optimum from above. Equality to the offline optimum needs an additional lower bound, supplied here by the last job on the tight paths.

### Purpose-limited extracts

- [mk55a.extract](delivery/mk55a.extract.json.gz) stores `[null, front, entry_ids]` with each front word replaced by its length. This suffices to reconstruct the loads and largest sixteen jobs in [6,912 profiles](delivery/test_five_sixteen.py).
- [mk55b.extract](delivery/mk55b.extract.json.gz) retains the 68 nodes on the path to entry 6555 and that single entry for the [local algebraic example](delivery/local6555.md).
- [mk55e.front](delivery/mk55e.front.json.gz) has `[null, front, null]`. The original front is used by the [two-scale regression](delivery/v8407100/check_seam71.py).
- [seed.json](docs/height71/seed.json) holds the one older seven-coordinate observation used in the [polygon test](tools/src/test_interval71.py). It carries no reachability assertion.

## Extract an inequality certificate

A model orders its variables, homogeneous rows and groups of alternative row blocks. Each row is nonnegative on a feasible assignment. Fixed-tree nodes are `[group_index, children]` or `["cut", [[row_index, positive_weight], ...]]`. The direct tree checker [check.verify](delivery/v8415/check.py) can be studied with [integer replay](tools/src/independent8408.py). The latter clears denominators. Validate the box normalization independently before borrowing the multiplier bound of 100.

[The joint loader](tools/src/joint_table71.py) decodes the distinct envelopes and hashes for the eight modes. In a DAG the children are earlier node indices and the last node is the root. A shared cut records required non-base rows. At each branch the verifier subtracts rows supplied by the selected option, checks group ownership and propagates any other requirements. The root must need nothing. [Negative controls](tools/src/test_dag71.py) demonstrate invalid weights, missing branches and invalid dependencies.

- [Splitting an online decision](tools/src/split71.py) requires that hidden coordinates belong to one direction and that a disjunction does not mix private directions. First prove the ownership conditions at the relevant time.
- [Polygon intersection](tools/src/interval71.py) retains compatibility of shared first and second lengths. Intersect before eliminating a shared coordinate. Separately nonempty path projections can be incompatible. See [the example](delivery/interval71.md).
- [Five-step elimination](delivery/five_projection.py) uses strict inequalities and the hypotheses of [the theorem](delivery/five.md), including the near-equal-load window and the specified old-job packing for the converse. The [four](delivery/five_four.md), [eight](delivery/five_eight.md) and [sixteen](delivery/five_sixteen.md) versions explicitly state which smaller jobs may be changed.
- [Hidden tails](delivery/hidden_tail.md) show why fixed-length summaries cannot decide two-step safety for every history in the stated range. They do not force every optimal policy to encounter both examples.

## Construct a finite game

Copy [finite_scale.py](tools/src/finite_scale.py), [finite_counts.py](tools/src/finite_counts.py) and [finite_profile.py](tools/src/finite_profile.py) together. All three use only Python's standard library. This example computes a bound symbolically and exercises a packing transfer.

~~~python
import sys
sys.path.insert(0, "tools/src")
from finite_profile import bounds, balanced, relocate

b = bounds(8)
print(b.N, b.K, b.moves.bit_length(), b.height_bits.bit_length())
assert balanced(3, 14) == (4, 5, 5)
delta, assigned, swaps = relocate([([5, 8], [0, 3], [8, 5])])
assert (delta, swaps) == ((0, 0, 0, 0), 1)
~~~

`moves` is an upper bound on the horizon. The job-size cap is `K * 2**exponent`. `height_bits` is its bit length. Do not materialize that power just to inspect the bound. A profile record is `(age, depth, left, count, total)` in issuance units. Depth −1 denotes an exact size. For the $3W/2$ transfer bound, preserve each class count and sum, bound its diameter by $W$, and bound the **sum** of worst short-prefix discrepancies by $W$. See [the proof](delivery/finite_profile.md) before substituting another grouping scheme.

## Exact local point

From `tools/src` use `python -B -S -c "from strict36_70 import full; z,x,v=full(); print(len(x), [str(v[k]) for k in z.names[:7]])"`. The two vectors are joined by **column name**. The seven common names are `H, aU, bU, cU, gU, QU, y`. The full model and its 406 exact values can be inspected without a solver. [Experiment b](docs/height71/strict70.md) identifies the 779 strict comparisons. Other rows can be equalities. Any proposed whole-job witness must still be checked for common earlier history and online feasibility.

For attribution and the status of redistribution rights see [provenance](PROVENANCE.md).
