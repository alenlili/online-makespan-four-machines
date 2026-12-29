# Provenance and citation

This is a research snapshot of the four-machine problem. The dates below identify records in the supplied material. They are neither publication dates nor claims of priority. The mathematical results are presented at the level of the included proofs and checks.

## Record trail

| Source date | Record and contribution |
|---|---|
| 2026-12-27 | The background survey separated positive processing times, identical speeds, irrevocable placement and the absolute ratio from variants. The external pointers below come from that survey. |
| 2026-12-29 | [Model](delivery/model.md), [forced placement](delivery/forced.md), [finite-scale reduction](delivery/finite_scale.md), [sorted states](delivery/finite_counts.md) and [cohort refinement](delivery/finite_profile.md). |
| 2026-12-29, entries 53–54 | [Upper rule](delivery/upper8407100.md) and [joint lower tree](delivery/lower_mark55joint.md) form the retained general interval. The [twelve-job theorem](delivery/top12.md) uses the same upper endpoint. |
| 2026-12-29, entries 57–58 | [Three direct regions](docs/height71/direct70.md), [earlier segment](docs/height71/join36.md), and [two peak variants](docs/height71/peak70.md) at 1.73284070. These records have different conditions. |
| 2026-12-29, entries 59–60 | [Conditional U4 test](tools/lib/handoff70/u4/U4.md) and [strict six-reply point](docs/height71/strict70.md). Record 60 is the final mathematical checkpoint for this edition. |

The source snapshot had 1,549 indexed files. Its index has SHA-256 `19ebec2418f38bf61899d60ed3179cfa98291444843995753900acb5bd2e5e98`. This value identifies the upstream snapshot. Use **[SHA256SUMS](SHA256SUMS)** for this curated repository.

## Attribution by contribution

- The main analysis supplies the model, finite games, backwards history reductions, decision rule and certificate integration. Earlier structural calculations supplied the two-event construction, special X supports and parts of the row models. Their role is recorded in [the eight-block argument](delivery/upper84073.md) and [common proof](delivery/upper8415.md).
- The joint lower-bound work supplied the edits, packing changes and integer tree built from mk55c. The integrated checker and [separate lower replay](checks/lower.py) use distinct reconstruction code. The latter also enforces the raw tree hash in this edition.
- The joint high-side construction supplied [the direct high certificate](tools/lib/joint71/jb_high_direct.gz). The [integration check](checks/upper.py) tests the side selection in the assembled rule. The weak-parameter analysis supplied [the U4 lemma](tools/lib/handoff70/u4/U4.md). Its hypotheses are separate.
- The [local recheck](checks/local.py) independently checks the join of the two rational vectors while using the main row constructor. The [Lean modules](lean/README.md) come from the finite-adversary analysis. They address foundational results.

The public edition retains proof text and exact inputs. It adapts links and math formatting, labels historical lemmas, removes unrelated discovery commands and restricts two table-assembly programs to replay. The three supplemental checkers have local import paths. The numerical constants and final fixed certificates have been retained. The [extracts](REUSE.md) replace historical trees used only by local tests. The following hashes identify the original compressed inputs for the three extracts.

| Source | SHA-256 |
|---|---|
| mk55a | `b22d70050b195f8fca156e2cf18cd82a92eadcdd64009b1e0cd9b958663d6026` |
| mk55b | `383cc62f13af5b06b0db4d49667e12ba0be3eadc523da25921852caab3616697` |
| mk55e | `81c3def1b36c75e2a83a7b644250354d565922cc37ff388e634a50f7b682210a` |

## Background pointers from the survey

The following records help identify the problem and antecedents. No external proof or paper is needed for replay. These are bibliographic pointers retained from the source notes. This edition makes no assertion that the literature search is current or exhaustive.

- [Four-machine problem statement](https://lefttosolve.com/cs/p/online-makespan-four-machines) and [Open Math Agents statement](https://github.com/lefttosolve2/open-math-agents/blob/main/statements/online-makespan-four-machines.lean).
- [Chen, van Vliet and Woeginger, 1994](https://doi.org/10.1016/0167-6377%2894%2990071-X) and [the Warwick bibliographic record](https://wrap.warwick.ac.uk/id/eprint/76905/). The source notes record a bibliographic comparison, without relying on a line-by-line reconstruction of their algorithm.
- [Braun, Chung and Graham](https://link.springer.com/article/10.1007/s10951-025-00843-2) and the [Janke preprint recorded in the survey](https://arxiv.org/abs/2611.10440v1).
- [Open Math Agents proof file](https://github.com/lefttosolve2/open-math-agents/blob/main/proofs/online-makespan-four-machines.lean). The survey records an earlier replay against a copy with SHA-256 `3df3009133324ed12bb20849846dfd7774c72cf2242600bfbd5d8c6b9a9a0b21`. The upstream branch can change. That external file is excluded from this edition.

## How to cite a particular result

Use the title *Deterministic online makespan on four identical machines*, the source snapshot date, the theorem filename and section, and the exact fraction or model variant. Include the relevant file hash from [the manifest](SHA256SUMS). For a hosted copy add its immutable commit permalink. For example, the lower theorem can be identified by `delivery/lower_mark55joint.md`, entry 1847, and the joint gzip hash `0e1bbd9253bc75dd355d61e63f2ee6c17712ee5e69f9f0c0c9b51285f666f5c3`.

No personal authorship, publication identifier or redistribution license is assigned by this edition. Check the rights attached to any material you intend to redistribute.

