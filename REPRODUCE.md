# Reproducing the results

Use an unmodified copy of the repository, Python 3.12 and the standard library. Run from the repository root. Keep assertions enabled. The driver launches a fresh interpreter per script because several parameter sets build modules with the same names. The checks consume fixed data. No solver, network access or cache preparation is needed.

~~~sh
python -B -S reproduce.py hash
python -B -S reproduce.py quick
python -B -S reproduce.py lower
python -B -S reproduce.py upper
python -B -S reproduce.py finite
python -B -S reproduce.py local
python -B -S reproduce.py lemmas
~~~

For the full sequence use `python -B -S reproduce.py all`. The [driver](reproduce.py) is the list of individual commands. All groups start with a byte-for-byte [manifest](SHA256SUMS) check. The checksums detect changed files relative to that manifest. They do not authenticate a publisher. Keep original line endings. After local edits, invoke individual scripts directly.

| Group | Expected evidence |
|---|---|
| `quick` | Eight-job equality at two scales, one 20-job interaction with mk55joint, a packing exchange, the forced-prefix certificate, invalid DAG controls, and the merged strict point. |
| `lower` | A byte-exact tree reconstruction, the six-reply lower bound, all stopping edges and a separate reimplementation of the reconstruction. |
| `upper` | Foundational arithmetic, both fixed packets, support planes, all eight joint regions, policy decisions including insertions, boundary cases and the earlier 36-job regression. |
| `finite` | Exact path transformations and small auxiliary graphs for three finite-game constructions. The scale tests can take several minutes. |
| `local` | The 1.73284070 model family, separate peak parameters a and b, the rank alternative, four-way segment and six-way witness. This group makes no global bound claim. |
| `lemmas` | Smaller-denominator obstructions, five-step projections, the local cubic example, capacity and polygon tests. |
| Optional | [Compile four Lean modules](lean/README.md) independently of Python. |

## Integer lower bound

~~~sh
python -B -S delivery/verify_mark55joint.py
python -B -S tools/src/stream73.py delivery/mk55joint.json.gz
python -B -S checks/lower.py
~~~

The [reconstruction](tools/src/build_mark55d.py) combines [mk55c](delivery/mk55c.json.gz) with [edits](delivery/edits_joint.json.gz) to produce 11,579,386 uncompressed bytes. The main check compares the bytes to the supplied [joint tree](delivery/mk55joint.json.gz), including the recorded smaller threshold. It then verifies the exact claim at the larger rational target. The traversal reports its minimum, which must equal the target. The independent reconstruction also checks that its uncompressed tree matches.

| Object | SHA-256 |
|---|---|
| Base, gzip | `311aa370e62d7bfed954976f6cacbedc571e748f3dd783423da2169a179fea2f` |
| Edits, gzip | `c772c881b020cf7a529b253b3e6512d9337a460dada9456b0b22cb3cc4ae036d` |
| Joint, gzip | `0e1bbd9253bc75dd355d61e63f2ee6c17712ee5e69f9f0c0c9b51285f666f5c3` |
| Joint, raw | `1fcf4ae994f56de560bee43e0cb41ee49865e212e16f90ff219951817cc96889` |

To emit a reconstructed copy, pass a new filename to the main checker, for example `python -B -S delivery/verify_mark55joint.py rebuilt.gz`. The original inputs are still read for comparison. Compression metadata can vary. Compare decompressed bytes. See the [representative output](docs/mark55joint/verify.txt) and [stream output](docs/mark55joint/stream.txt). Expected totals are 461,659 states, 1,846,636 decisions and 1,384,889 stops. At entry 1847 there are eight tight final edges.

## General upper bound

The checks run in layers. Count only rows used by the final proof.

| Program | Contribution to the current proof |
|---|---|
| [v8415/check](delivery/v8415/check.py) | 30 bridge, 104 special-X and 32 earlier-Z systems. Their respective direct leaf counts are 2,499, 1,709 and 687. The 18 preliminary combinations are additional. The last 50 shift systems in that program verify an older rule. |
| [archive71](tools/src/archive71.py) `--fixed partial` | The 192 X systems contribute 1,788 expanded leaves. Other systems checked in this packet predate the change to the high-peak condition. |
| [bend_tables](tools/src/bend_tables.py) `fixed` | The replacement 58 systems contribute 4,915 expanded leaves. The X entries are compared to the first packet. |
| [joint_table71](tools/src/joint_table71.py) | Eight systems contribute 134,828 expanded contradiction leaves, plus 1,326 projection leaves in 88 trees. The graphs have 26,923 nodes and 13,678 leaf combinations. |
| [Scheduler](delivery/v8407100/online8407100.py) and [cross-checks](checks/upper.py) | Concrete decisions, scales, branch boundaries, common observations, insertions and ties. |

The last three certificate stages account for $192+58+8=258$ systems and $1788+4915+134828=141531$ expanded leaves, separately from the 166 inherited systems. See [full accounting](docs/height71/general.md), [integrated output](docs/height71/integrated.txt) and [proof obligations](PROOFS.md). For one region run `python -B -S tools/src/joint_table71.py high`. The high model fingerprint starts with `906c5f26d3ab`. One region alone is insufficient.

The [historical seam test](delivery/v8407100/check_seam71.py) uses the mk55e front at two scales and stops at job 36. The [current example](examples.py) uses mk55joint and stops at job 20. Their two reported gaps correspond to different lower certificates. Use only the joint gap for this edition.

## Additional checks

- [Forced prefix](delivery/verify_forced.py) checks 4,921 stopping decisions through job 89 plus the eleven- and twelve-job capacities at the repeated move. The proof is in [top12](delivery/top12.md).
- [Profile tests](tools/src/test_finite_profile.py) check packing exchanges, records at different ages, reduced graphs and lifting in both directions. The [basic](docs/finite_scale.txt), [sorted](docs/finite_counts.txt) and [profile](docs/finite_profile.txt) outputs document distinct games.
- [Experiment b](docs/height71/peak70.md) excludes one fixed pattern. [The strict witness](docs/height71/strict70.md) changes one option. The [joint recheck](checks/local.py) shares the model constructor and separately checks the bindings. A mean inequality in the row table is four times the actual mean slack.
- Limited-purpose data ending in `.extract.json.gz` or `.front.json.gz` cannot be used as complete adversaries. The [format guide](REUSE.md) identifies their scope.

The numerical bounds require the analytic reductions in the Chinese texts. A passing verification run establishes the encoded arithmetic and tested behavior. It does not mechanically establish that all possible histories have been translated into the systems.
