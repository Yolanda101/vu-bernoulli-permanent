# 固定行对乘积后的反号对称性 / Sign-reversing symmetries at fixed row products

## 中文

设 $A$ 为独立均匀符号矩阵。先取偶数阶 $n=2m$，固定行配对和乘积 $T_{pj}=A_{2p-1,j}A_{2p,j}$。每个符号行按 $+1,-1$ 编为 $0,1$，再模去全一向量。令 $m-d$ 为 $T$ 的 $m$ 个行向量在 $V=\mathbb F_2^n/\langle\mathbf1\rangle$ 中的秩。固定 $T$ 后，每对第一行的 $mn$ 个符号 $U_{pj}$ 独立均匀。令 $S$ 表示存在行列置换 $\sigma,\tau$ 和符号 $u_i,v_j$，使 $\prod_i u_i\prod_j v_j=-1$，且以下两式之一对所有位置成立：

$$
A_{ij}=u_i v_j A_{\sigma(i),\tau(j)}
\qquad\text{或}\qquad
A_{ij}=u_i v_j A_{\sigma(j),\tau(i)}.
$$

这些变换分别允许行列置换及其与转置的复合。它们都强制永久式为零。对每个固定 $T$，

$$
\Pr(S\mid T)\le 2(n!)^2 2^{2n}\,2^{-3n^2/16+n(d+1)/2}.
\tag{1}
$$

特别地，秩亏 $d=o(n)$ 时，上界为 $2^{-(3/16-o(1))n^2}$，对存活项数 $L$ 没有要求。奇数阶时，两种反号对称都不可能，因为把所有格子相乘后，所得符号乘子应为 $+1$，而反号条件给出 $(-1)^n=-1$。

**证明。** 给定置换和符号，把 $A$ 用 $U,T$ 表示。每个方程规定两个 $U$ 变量的比值。把变量作为顶点、方程作为边，每个连通分量最多有两个可行赋值。含 $M$ 个顶点、$b$ 个分量的系统满足概率至多为 $2^{-(M-b)}$，出现矛盾时为零。

先考虑不含转置的情形。若 $\sigma$ 和 $\tau$ 均有不动点，把等式沿固定行和固定列分别相乘，得到 $\prod_j v_j=\prod_i u_i=1$，与反号条件矛盾。设 $\tau$ 移动 $k$ 列，组成 $h\le k/2$ 个非平凡循环。循环中一列的 $m$ 个变量确定下一列的全部变量，因为 $\sigma$ 遍历各行。因此在移动列上至少施加 $m(k-h)$ 个独立约束。若 $k=n$，这已给出 $mn/2$ 个约束。

若 $k<n$，则 $\sigma$ 无不动点。设有 $l$ 个行对被 $\sigma$ 在内部交换。对每个固定列 $j$，其余 $m-l$ 个行对顶点各有至少一条通向另一行对的边，故提供至少 $(m-l)/2$ 个约束。对内部交换的行对 $p$，两行的等式相乘给出 $T_{pj}=u_{2p-1}u_{2p}T_{p,\tau(j)}$。固定列的存在推出 $u_{2p-1}u_{2p}=1$。这些 $T$ 行在每个移动列循环上分别恒定，在固定列上均满足 $T_{pj}=u_{2p-1}v_j$。模去全一向量后，这 $l$ 行的秩至多为 $h+1$，因为固定列部分共有一个模板，每个非平凡循环还可贡献一个独立向量。因此 $l\le d+h+1$。

移动列与各固定列的变量互不重叠。代入 $h\le k/2$ 和 $k(n-k)\le n^2/4$，独立约束总数至少为

$$
m(k-h)+\frac{(n-k)(m-l)}2
\ \ge\ \frac{mn}{2}-\frac{(n-k)(d+1+k/2)}2
\ \ge\ \frac{3n^2}{16}-\frac{n(d+1)}2 .
$$

含转置时，每个源顶点 $(p,j)$ 对应的两行分别连向目标列 $\tau(2p-1)$ 和 $\tau(2p)$。两列不同，故没有单点分量，独立约束至少为 $mn/2$。最后对两种形式、置换和符号取并集，即得 (1)。

给定近满秩行对数据时，(1) 直接控制了由上述对称性解释的实际零点。缺少此类对称性的矩阵仍可能发生精确抵消。

## English

Let $n=2m$ and condition on $T_{pj}=A_{2p-1,j}A_{2p,j}$ for a matrix of iid uniform signs. Write $m-d$ for the rank of its binary ratio rows in $V=\mathbb F_2^n/\langle\mathbf1\rangle$. The $mn$ signs $U_{pj}=A_{2p-1,j}$ remain independent and uniform. Let $S$ denote the existence of either displayed symmetry above, with total sign $\prod_i u_i\prod_j v_j=-1$. Such a symmetry forces a zero permanent. Bound (1) holds for every fixed $T$. For $d=o(n)$ it is $2^{-(3/16-o(1))n^2}$, uniformly in the count $L$ of surviving terms. At odd order, multiplying over all entries rules out a reversing symmetry of either form.

**Proof.** Fix the permutations and signs. Each equation fixes the ratio of two free variables. Form the constraint graph on these variables. A component admits at most two assignments, so with $M$ vertices and $b$ components the probability of consistency and satisfaction is at most $2^{-(M-b)}$.

For a symmetry without transposition, a fixed row and a fixed column cannot coexist. Taking products along them would give $\prod_j v_j=\prod_i u_i=1$ at even order. Let $\tau$ move $k$ columns in $h\le k/2$ nontrivial cycles. On each cycle the $m$ free variables at one column determine the entire next column, as $\sigma$ covers all rows. Thus the moved columns impose at least $m(k-h)$ constraints. When $k=n$ this is at least $mn/2$.

If $k<n$, then $\sigma$ has no fixed point. Let $l$ original pairs be swapped internally by $\sigma$. At each fixed column every one of the other $m-l$ vertices has an edge to a different vertex. This gives at least $(m-l)/2$ constraints per fixed column. For an internally swapped pair $p$, multiplying its two equations gives $T_{pj}=u_{2p-1}u_{2p}T_{p,\tau(j)}$. A fixed column implies $u_{2p-1}u_{2p}=1$. Thus these $l$ rows are each constant on each nontrivial column cycle. On fixed columns they have the shared form $T_{pj}=u_{2p-1}v_j$. Modulo constant row signs, their span has dimension at most $h+1$ from one shared template and the $h$ nontrivial cycle indicators. Since total rank is $m-d$, this implies $l\le d+h+1$.

The constraints from the moved columns and each fixed column concern disjoint variables. Adding them gives the displayed lower bound $3n^2/16-n(d+1)/2$ using $h\le k/2$ and $k(n-k)\le n^2/4$. For a transpose-composed symmetry, each source vertex $(p,j)$ has edges to target columns $\tau(2p-1)$ and $\tau(2p)$. These are distinct, so no graph component is a singleton, yielding at least $mn/2$ constraints. A union bound over both forms, all permutations and all signs proves (1).

This bounds the actual zeros explained by the stated symmetries on every near-full-rank fiber. Other cancellations remain in the zero probability.
