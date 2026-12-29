# Deterministic online makespan on four identical machines

[中文导读](README.zh-CN.md) · [Proof guide](PROOFS.md) · [Reproduction](REPRODUCE.md) · [Reuse](REUSE.md) · [Provenance](PROVENANCE.md)

## Abstract

We study the optimal absolute competitive ratio $\rho_4$ for assigning jobs on arrival to four identical machines. An adaptive integer adversary of depth at most 73 and a deterministic scheduler based on prefix load inequalities give

$$
\boxed{\frac{3521550838293073156}{2032244058669885625}
\le \rho_4 \le \frac{173284071}{100000000}}.
$$

The interval runs from approximately **1.732838545286704696** to **1.73284071**. Its width is about $2.1647132953\cdot10^{-6}$. **The exact value is open in this work.** The upper endpoint is attained by the supplied scheduler. We also determine the number of largest jobs needed in a restricted comparison denominator and give finite integer games with an explicit approximation error.

## Model

A finite nonempty sequence of positive processing times arrives one job at a time. The horizon, future sizes, total work and offline optimum are unknown. Starting empty, the scheduler assigns each new job immediately, irrevocably and without splitting. It may remember the entire history. The cost $C_A(I)$ is the largest final machine load. The benchmark $\operatorname{OPT}_4(I)$ minimizes that cost offline using the same four machines.

$$
\rho_4=\inf_{A\ \mathrm{deterministic}}\ \sup_{I}
\frac{C_A(I)}{\operatorname{OPT}_4(I)}.
$$

There is no additive term. Every prefix can be the final input. Positive integer, rational and real domains give the same optimal value. An optimal abstract rule exists by [compactness](delivery/model.md). Whether it attains its supremum on a finite input is a different question.

## Results and evidence

| Result | Quantifier and evidence |
|---|---|
| [General lower bound](delivery/lower_mark55joint.md) | Every deterministic rule faces a positive integer sequence of at most 73 jobs. The [tree](delivery/mk55joint.json.gz) has 1,384,889 stopping edges. The minimum is attained at eight depth-73 edges whose offline optima are exact. |
| [General upper bound](delivery/upper8407100.md) | One [online rule](delivery/v8407100/online8407100.py) works on every finite positive real input. The proof reduces a first violation to finitely many systems and uses exact integer combinations to exclude them. The implementation accepts integers and rational numbers. |
| [Twelve-job threshold](delivery/top12.md) | Write $B_k(I)$ for the larger of the mean load and the four-machine optimum of the largest at most $k$ jobs. For **each** factor in $[1.73284071,1.732846501)$, the least $k$ allowing that guarantee against $B_k$ is 12. This constrains the benchmark. The algorithm may retain arbitrary history. |
| [Finite approximation](delivery/finite_profile.md) | For $k\ge2$, explicit integer cutoffs on length and horizon give error below $3/k$. The state count, evaluation time, horizon and bit length per job have upper bounds of $2^{O(k^{2/3}(\log k)^3)}$. These estimates refer to decision tables and individual paths. |
| [Local feasibility at 1.73284070](docs/height71/strict70.md) | In experiment b, a six-way model has a rational point with 779 specified strict comparisons. The construction leaves both a compatible whole-job history and reachability from empty machines unproved. The general interval above is unchanged. |

## Run an exact example

From this directory, with Python 3.12 and assertions enabled, run

~~~sh
python -B -S reproduce.py quick
~~~

This verifies the file manifest, runs the tight input, follows a path in the current adversary, checks the forced prefix and several negative controls, and replays the local six-way point. It needs only the standard library. A direct run of the scheduler is also possible.

~~~sh
echo "26715929 26715929 26715929 26715929 73284071 73284071 73284071 73284071" | python -B -S delivery/v8407100/online8407100.py
~~~

The machine sequence is `2 3 0 1 1 0 2 0`. Pairing one large and one small job offline gives four loads of 100,000,000. The online maximum is 173,284,071.

For the general bounds run `python -B -S reproduce.py lower` and `python -B -S reproduce.py upper`. The [reproduction guide](REPRODUCE.md) specifies what each command checks. The mathematical reductions from arbitrary histories are in the [proof guide](PROOFS.md) and linked Chinese proofs. The optional [Lean appendix](lean/README.md) concerns abstract finite adversaries and existence. The numerical endpoints rely on mathematical arguments and executable certificate verification.

## Reading the repository

- [Proof guide](PROOFS.md) connects the algorithms, quantifiers and proof dependencies. The numbered Chinese derivations are in `delivery/`. Older parameter versions cited for lemmas have a heading note.
- [Reproduction](REPRODUCE.md) maps commands to expected counts. `tools/lib/` stores fixed tables, `tools/src/` holds model builders and checks, and `checks/` contains separate cross-checks. Saved outputs in `docs/` provide reference values.
- [Reuse](REUSE.md) describes portable algorithms, formats and examples, including limitations of projected and conditional certificates.
- [Provenance](PROVENANCE.md) gives source roles, dated record identifiers, external pointers and guidance for citation. [SHA256SUMS](SHA256SUMS) identifies the files in this edition.
