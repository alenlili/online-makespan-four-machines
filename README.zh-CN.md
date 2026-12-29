# 四台相同机器的确定性在线调度

[英文入口](README.md) · [证明导读](PROOFS.md) · [复验](REPRODUCE.md) · [复用](REUSE.md) · [来源与引用](PROVENANCE.md)

四台机器初始为空。正时长任务逐件到达，必须立刻将整件交给一台机器，不能改派或抢占。算法不知道终点、总量、将来任务或离线最优工期，可以记住整个历史。以任意非空有限前缀上的最大负载除以其四机离线最优工期，不加常数。取所有确定性规则的最小最坏比值，得到

$$
\frac{3521550838293073156}{2032244058669885625}
\le \rho_4 \le \frac{173284071}{100000000}.
$$

两端之差为 $703876117296967007/325159049387181700000000$，约为 $2.1647132953\times10^{-6}$。**精确值仍未确定。** [模型与极值](delivery/model.md)说明正整数、有理数和实数三种输入域的最优值相同。最优规则存在，与某条有限输入能否取到它的最坏比值是两个问题。

## 读证明

1. [一般下界](delivery/lower_mark55joint.md)对任意确定性规则成立。前 68 件共 12,379 个节点，末段 6,912 个入口各有六组代表。未重复选机时末件独占一台，给出了离线最优值。第 1847 号入口有八条取等边。[整数重建器](delivery/verify_mark55joint.py)用强于生成门槛的精确分数检查。[逐边展开](tools/src/stream73.py)可另核全部 1,384,889 条停止边。
2. [一般上界](delivery/upper8407100.md)对任意长度正实数序列成立。[实现](delivery/v8407100/online8407100.py)采用整数及分数。四件 26715929 后接四件 73284071，在线最大负载为 173284071，离线恰好为 100000000。这说明该规则取到自身的最坏比值。
3. 沿上界第 1 节回读[八块归约](delivery/upper84073.md)、[首次跨越](delivery/upper8407285.md)、[即时高度](delivery/upper8407270.md)、[真实次答](delivery/upper8407200.md)与[共同基础](delivery/upper8415.md)。这些历史文本的系数各有适用范围。最后采用的分支、常量与优先级以一般上界为准。有限行的核验不能替代从任意历史到这些行的归纳。
4. [十二件恰好足够](delivery/top12.md)限制比较分母。把平均负载与最大至多 $k$ 件的离线工期取大值，保证系数在 $[1.73284071,1.732846501)$ 时最小的 $k$ 为 12。证明同时使用[第 80 件必须重复选机](delivery/forced.md)和上述规则。另见[保留十九件时的下限](delivery/subset19.md)和[二十件装箱障碍](delivery/funnel20.md)。
5. [有限尺度归约](delivery/finite_scale.md)、[排序计数](delivery/finite_counts.md)、[分组总量](delivery/finite_profile.md)给出双向构造及误差。最后一版误差小于 $3/k$，状态数、求值时间、任务数和单件整数位数均有次指数上界。验证用了小参数图及指定路径。一般精度的结论来自证明。
6. 其他可复用结论包括[五件续接判据](delivery/five.md)、[负载区域](delivery/five_shape.md)、[四件](delivery/five_four.md)、[八件](delivery/five_eight.md)与[十六件](delivery/five_sixteen.md)固定后的条件、[局部三次无理数](delivery/local6555.md)、[隐藏尾部](delivery/hidden_tail.md)、[平局与短对](delivery/farther.md)、[两箱](delivery/farther_boxes.md)及[共同来件区间](delivery/interval71.md)。

## 核验边界

用 Python 3.12 在仓库根目录运行。保留断言，各版本分进程核验。

~~~sh
python -B -S reproduce.py quick
python -B -S reproduce.py lower
python -B -S reproduce.py upper
python -B -S reproduce.py finite
python -B -S reproduce.py local
python -B -S reproduce.py lemmas
~~~

[上界统计](docs/height71/general.md)的 258 个系统合计 141,531 个展开矛盾叶，另有 1,326 个条件投影叶。早期 166 个系统和 18 项预备组合另核。既有表、后续替换表和当前八个分区不可重复计数。可选的 [Lean 附录](lean/README.md)只证明有限对手、输入表示和存在性等基础命题。

## 低目标的范围

[试验 b](docs/height71/peak70.md)在 1.73284070 通过 253 个系统。高侧 51 项指定选择中的第 104 组由 2 改成 0，可得到[四路线段与六路新端点](docs/height71/strict70.md)。单一模型有 406 个变量、3,351 条基础行和 280 组析取。779 个指定严格比较的最小余量为 $10^{-8}$，36 路最小平均余量为 $1/400000000$。仍有等式。新端点尚无真实整件排程和从空机到达的证明。此前的[条件性 U4 排除](tools/lib/handoff70/u4/U4.md)须另核历史前提。此处没有给出新的竞争比端点。
