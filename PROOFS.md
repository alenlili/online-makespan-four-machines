# Proof guide

The numerical claim has two logically separate parts. The lower bound supplies an input for each deterministic policy. The upper bound supplies a single policy for all inputs. The accompanying Chinese texts contain the full derivations, including the reductions that precede exact arithmetic replay.

## 1. Domain and existence

Represent a policy by one choice of a physical machine at every nonempty history of processing times. Its own earlier actions are recovered by replay. For any finite family $E$ of input sequences, only finitely many coordinates matter. Let $v(E)$ be the least attainable maximum ratio on those tests, and set $v_*=\sup_E v(E)$. Each test defines a closed cylinder in the product of four-element discrete spaces by requiring ratio at most $v_*$. Finite intersections are nonempty by definition. Compactness gives a policy satisfying every test, and testing any policy on finite families gives the reverse bound.

For a finite real family, approximate each distinct size by a distinct positive rational while preserving all repeated sizes. This keeps the prefix tree and its deterministic policies fixed up to relabelling. Each assignment cost is continuous. Taking a finite minimum for the positive offline optimum, a finite maximum over tests and then a finite minimum over policies preserves continuity. Clear all denominators with one common multiplier. Thus the supremum over finite integer families equals that over real ones. Restricting the domain gives the remaining inequalities. This argument does not assume an individual policy is continuous or scale invariant. See [model and extremal issues](delivery/model.md) and the [Lean appendix](lean/README.md).

## 2. General lower bound

Let $L=3521550838293073156/2032244058669885625$. The [integer adversary](delivery/lower_mark55joint.md) is finite. Its front stores a job size, a packing word, four current loads and four outgoing edges per node. Match the physical machines bijectively to the indicated loads, breaking ties consistently at that node. The 12,379 front nodes cover all four replies. At a merge, the ordered list of jobs and sorted loads agree. No equality of private algorithm state is required because every subsequent reply is still covered.

On each of 30,137 early stops the receiving load exceeds $L$ times the makespan of the supplied indivisible packing. Since that makespan bounds the offline optimum from above, the claimed ratio follows. The remaining histories have 68 jobs and 6,912 possible terminal entries. Here is the reduction used by the [six-reply checker](delivery/verify_rise.py).

1. Let $A$ be the four loads in ascending order, with physical labels retained. Issue $x$. Clip the rank of the first answer to at most 2, obtaining $i$, and issue $y_i$. If the reply uses a new machine, take its rank in the remaining list clipped to at most 1, obtaining $j$. The entry indexed by $2i+j$ now fixes $r,e,z$ for jobs 71–73.
2. In a copy of $A$, remove the element at rank $i$ and then the one at rank $j$, denoting them by $h,u$. Let $k$ be the smallest remaining element. Clipping interchanges at most the two largest available positions at each step. Actual initial loads of the two chosen machines are at least $h,u$, and the smallest unused load is still $k$. The verifier checks all 41,472 representatives for the identity
$$
m=\min(h+x,u+y_i)=k+r<\min A+e .
$$
3. A first repeated machine at job 70, 71 or 72 receives a cumulative load of at least $h+x+y_i$, $m+r$ or $m+e$, respectively. For the first two cases put the three largest old jobs on separate machines and all remaining old jobs on the fourth. Place each new job on a different one of the first three. For job 72 use the stored four-bin word. In each case a checked integer inequality gives at least $L$ times the exhibited capacity.
4. If all four machines were used, each now has load at least $m$. The stored three-machine packing fits the first 72 jobs in time $z$. Job 73 alone needs time $z$, so the offline optimum is exactly $z$. The comparison $m\ge (L-1)z$ suffices for every last reply.

The choices of $x$ and $y_i$ respect the available prefix. A fixed deterministic policy therefore induces one ordinary input. At entry 1847, $i=2,j=1$, the key loads are $m=1489306779623187531$ and $z=2032244058669885625$. Eight final edges give equality. The [expanded traversal](tools/src/stream73.py) also enumerates physical rank permutations without the six-reply reduction. The first field of the JSON file is the smaller construction threshold. The [main checker](delivery/verify_mark55joint.py) audits the stronger exact $L$ and the raw reconstructed bytes.

## 3. General upper bound

Put $U=173284071/100000000$, $q_*=U-1$, and let $B$ denote the mean load or the optimum of the twelve largest jobs in the new prefix, whichever is greater. The [scheduler](delivery/v8407100/online8407100.py) retains machine labels, ordered load statistics, a list of the twelve largest sizes and finite decision records. It chooses by current comparisons and stored subproofs. Some earlier comparisons use $q=0.73284$ and $R=1+q$. Replacing those constants indiscriminately by $q_*,U$ would change the proof.

### Reduction to a load invariant

Let $S$ be the old total and $D_i$ the old sizes in descending order, padded by zero. The pivotal statement is

$$
\min_i L_i\le q_*\max(S/3,D_3+D_4).
$$

For a new job $p$, $p\le B$ and $S/3\le (4B-p)/3\le2B-p$. The subset consisting of the new job and the four largest old jobs can be packed at capacity $B$ by componentwise domination by the largest five jobs. Delete $p$ and move the residue of its machine to one other machine. Three machines at capacity $2B-p$ suffice for the four old jobs, so $D_3+D_4\le 2B-p$. Thus the lightest-machine move gives load at most $q_*(2B-p)+p\le UB$. Direct estimates or a capacity check justify the other moves. Monotonicity of $B$ completes prefix induction once the invariant is proved.

### Why a first failure is excluded

Follow [the final theorem, sections 1–4](delivery/upper8407100.md) for all parameter choices. The labels below are names in the scheduler and proofs.

| Logical step | What must be established | Where to check it |
|---|---|---|
| First violation | The first crossing is an F0 step. Trace the jobs first attaining the relevant levels through intervening assignments, including S and AH insertions. Recover four P and four earlier X jobs. | [Base lemmas](delivery/v8415/lemmas.md), [terminal comparisons](delivery/v8415/terminal842.md), [bridge sections 2–4](delivery/v8415/bridge840.md), [early Z](delivery/v8415/z840.md), [eight-block reduction](delivery/upper84073.md) |
| Earlier event | The X decision must leave an earlier Y-type event. The 192 systems correspond to eight blocks, three rows and eight height order tests. The parameters for the final row checks come from the fixed tables. | [Two placements](delivery/upper8407285.md), [immediate heights](delivery/upper8407270.md), [actual second reply](delivery/upper8407200.md), [X table](tools/lib/turn71/prefix8407100.json) |
| Choose the earliest of Y, L and H | Recover the four lifts from observable data. Width, capacity and local gates exclude all earlier exits. The remaining Y choices must admit compatible first and second sizes. | [Low-peak argument](docs/both71/README.md), [final high-peak condition](docs/bend71/README.md), [shared lengths](delivery/common71.md), [polygon intersections](delivery/interval71.md), [tie convention](delivery/farther.md) |
| Pull back to Z | Determine which old jobs must be in distinct bins, bound the two residual capacities, normalize the third height, and impose only consequences of earlier information. | [Intervening assignments](delivery/upper8407280.md), [two bins](delivery/farther_boxes.md), [height ranks](delivery/height_rank.md), [supporting planes](delivery/event_faces71.md) |
| Make an online choice | Cover cases containing L, followed by all eight remaining regions. Eliminate simultaneous continuations and split the contradiction proof at the time of each observed job. | [Short pair](delivery/early_pair71.md), [ordinary side](delivery/ordinary71.md), [low sides and DAG proof](delivery/slim71.md), [eight models](tools/src/joint_table71.py), [splitter](tools/src/split71.py) |

A certificate leaf takes a positive integer combination of allowed inequalities. After normalizing the first coordinate to one, bound each remaining private coordinate in $[0,100]$. For a combined row $c$ the value is at most $c_0+100\sum_{i>0}\max(c_i,0)$. A strictly negative upper bound contradicts nonnegativity. A projected leaf retains the shared coordinates and bounds only the hidden part. Domination of the relaxed rows is checked on the observation polytope's 24 vertices. Internal nodes cover all alternatives in a disjunction. A shared subgraph can be used only with its required premises, which must disappear at the root.

For a fixed observation, private rows separate by answer. At a contradictory leaf at least one side has a negative bound. At a disjunction owned by one side, a child excluding the other side already excludes it without that disjunction. Otherwise all children exclude the owner, and retaining the split excludes it. This gives a certified first decision without future observations. In the final Z decision, index rows and columns by alternatives on the two sides. A column excluding side 0 for every row selects 0. Failing that, each column has a row excluding side 2, so select 2. Retain the corresponding subproofs and split again on observing the actual third size. [Section 4](delivery/upper8407100.md) gives the boundary priorities and the special high-side model. This step is essential to the online quantifier.

The accounting is [258 current systems](docs/height71/general.md) and 166 unchanged systems, plus 18 preliminary combinations. Of the current systems, the first packet supplies the 192 X systems only, the second supplies 58, and the integrated checker supplies eight. The paired groups of four jobs in [the example](examples.py) show that $U$ is tight for this rule.

## 4. Exactly twelve jobs for the restricted denominator

For a positive integer $k$, let $\sigma_k$ be the infimum over full-history policies of their worst ratio against $B_k$. Increasing $k$ makes the benchmark larger, hence $\sigma_k$ cannot increase. Section 3 gives $\sigma_{12}\le U$.

The [forced prefix](delivery/forced.md) and its [packing table](delivery/forced.json) impose a dichotomy. If the adversary stops on a tested edge, the ratio to the supplied schedule is at least $1.732846501$ by cross multiplication. Since $B_{11}$ is at most the full optimum, that lower bound still holds. Otherwise at job 80 one of the machines receiving jobs 77–79 must be used again. The new online maximum is 346,215,485,698. The mean is 199,788,993,884. The eleven largest jobs admit a packing of makespan 193,817,866,518. Thus $B_{11}$ equals the mean and the ratio exceeds $1.732846501$. This proves

$$
\sigma_{11}\ge1.732846501>U\ge\sigma_{12}.
$$

The [complete proof](delivery/top12.md) includes the packing. This result gives a threshold for the denominator, with no bound on the scheduler's memory. The separate [nineteen-job obstruction](delivery/subset19.md) further limits arguments that use a truncated denominator.

## 5. Constructive approximation by a finite game

Let $v(n,H)$ be the best guarantee against at most $n$ integer jobs in $[1,H]$. The [basic construction](delivery/finite_scale.md) scores a move **before** a power-of-two rescaling, yielding a finite rational game. At a threshold, iteratively discard states where some next job defeats every response. The surviving choices form a strategy. Ranks at elimination produce a finite adversary when the start is discarded. The proof realizes that adversary with integers and conversely lifts safe virtual play to an online rule with controlled rounding error. [Sorting and counting](delivery/finite_counts.md) identify equivalent machine permutations while keeping a bijection back to physical replies.

The [profile refinement](delivery/finite_profile.md) uses counts and exact totals at several scales. For $k\ge2$, put

$$
\begin{aligned}
N&=64k^2+4,\quad K=16Nk,\quad m=\lceil k^{1/3}\rceil,\\
D&=\lfloor\log_2 k\rfloor,\quad W=2^D,\quad L'=1+\lfloor\log_2(K/W)\rfloor,\\
A&=1+L'(D+2)(K+1)(4K+1)^2,\quad J=640m^2DL',\\
n&=1+(2N)^4 A^J,\quad H=K2^{(n-2)\lfloor\log_2(16k+1)\rfloor}.
\end{aligned}
$$

One key to avoiding accumulated error is to retain original totals instead of repeatedly rounding representative jobs. A node with count $c$ and total $ac+r$ is represented by $c-r$ copies of $a$ and $r$ copies of $a+1$. In a length class consider $F(y)=\sum_x(y-x)_+$. At each depth only the interval containing $y$ can change its contribution since all other contributions are affine in the lengths. The node capacities bound the change per depth by $W/(2mD)$. Using the identity $\sum_{i\le s}x_{(i)}=\max_y(sy-F(y))$ for the smallest $s$ entries, the sum of worst prefix discrepancies across classes and ages is at most $W$. An exchange argument reducing the sum of squared load errors then transfers a packing in either direction with additional load at most $3W/2$ per machine. The proof charges this error once at scoring time.

The two lifting arguments give the profile game value $P_k$ the bounds

$$
\frac{P_k}{1+3/(32k)}\le v(n,H)\le\rho_4\le(1+8/(5k))P_k .
$$

Using $\rho_4\le 7/4$ gives $\rho_4-v(n,H)<3/k$. Counting occupied records gives the stated subexponential bounds on states, evaluation, horizon and job bit lengths. The tests cover transformations, reduced graphs and specific paths. The numerical interval in this repository comes from the direct certificates, without enumerating a standard-size profile game.

## 6. What happens at 1.73284070

[Experiment b](docs/height71/peak70.md) has certificates for 253 systems with 12,079 expanded leaves. On a particular high-side branch, six positive combinations exclude a pattern that fixes 51 choices. Changing just `01/live/02/rank` from option 2 to 0 permits a different ordering. The group index is 104 before adding the actual-reply constraints and 105 after adding them.

On four Z replies the [segment proof](docs/height71/strict70.md) keeps compatible row choices at both ends. A convex combination with positive weight on the new point gives strict slack on the specified comparisons. Only the new endpoint has been extended to the two middle replies. Seven common coordinates agree exactly, giving a 406-variable point for six Z replies and 36 Y continuations, with 3,351 base inequalities and 280 disjunctions. The 779 designated strict comparisons have minimum slack $10^{-8}$ in their specified units. The minimum mean-load slack is $1/400000000$. Equalities remain, including $m=b$. The second [implementation](checks/local.py) shares the underlying row builder and reconstructs the cross-route equalities.

These are necessary-condition models. A compatible indivisible prefix, the required online decisions from empty machines and a unified treatment of high, low, near_low, o3 and o4 remain unresolved. The older packing example uses different coordinates. The [U4 test](tools/lib/handoff70/u4/U4.md) requires a particular earlier history. Substituting just the short-pair sum cannot establish its hypotheses.
