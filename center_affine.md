# 跨列乘积约束与精确抵消 / Affine zero certificates across columns

## 中文

沿用[局部证书定理](./center_certificates.md)的模型。固定 $m=\lfloor n/2\rfloor$ 个行对的乘积 $T$，把其余自由符号写为比特向量 $x$。**仿射零点证书**指非空二进制仿射空间 $H$，使条件永久式在 $H$ 上恒等于零。其余维即独立符号乘积约束的条数；本节允许每条约束任意横跨行组与列。所有对数为自然对数。

**定理。** 对充分大的 $n$，除概率至多 $\exp[-\Omega(n^2/\sqrt{\log n})]$ 的 $T$ 以外，每个仿射零点证书的余维都大于 $10^{-8}n\log\log n$。这一结论同时覆盖观察完 $T$ 和自由符号后才选择的证书。故任何具有如此短证书的实际零点，包括存活项数接近均值时的此类零点，对总概率的贡献不超过上述例外概率。该常数未作优化。

**1. 截断较长的傅里叶关系。** 写 $P=2^{-m}\operatorname{per}A$，$L_*=n!/2^m$ 为所有候选分配数。每个存活分配 $a$ 对应不同的比特标记 $e_a$，在每列恰选择一个行组或奇数阶的未配对行，系数为 $\pm1$。$P^2$ 的非零频率是两个分配的异或差。若 $w$ 在 $t$ 列非零，则重量为 $2t$。固定这个差，给定第一个分配即可确定第二个分配。在有差异的每列，第一个分配最多有两个可能行组；行组内最多有两种行位置。按均匀排列产生候选分配，因此
$$
|\widehat{P^2}(w)|/L_* \le 4^t/(n)_t\le(4e/n)^t,\qquad (n)_t=n!/(n-t)! .
$$

设 $H=x_0+W^\perp$，$D=\dim W\le 10^{-8}n\log\log n$。按 $t$ 递增将 $W$ 中非零的分配差贪心选入一组基，直到张成所有这些差。取二次幂尺度 $M\in[n/\sqrt{\log n},\,n/100]$，其数 $J\ge(\log\log n)/(3\log 2)$ 对充分大的 $n$ 成立。令 $W_M$ 为 $t\le M$ 的差张成的空间，$F_M$ 为这些短基向量支撑的并集。长度为 $t_i$ 的基向量贡献 $2t_i$ 个坐标，且 $\sum_{M\ge t_i}t_i/M\le2$。因此某个尺度满足
$$
 |F_M|\le(4D/J)M\le10^{-7}nM.
$$
取此 $M$，记 $F=F_M$、$H_M=x_0+W_M^\perp$。在 $W$ 上取 $D$ 个坐标使投影为单射；重量 $2t$ 的向量在这组坐标中至多有 $2t$ 个 1。当 $2t\le D$，其数量至多 $(eD/(2t))^{2t}$；当 $2t>D$ 则至多 $4^t$。对 $t>M$，因 $D/t=O(\sqrt{\log n}\log\log n)$，这些数量都是 $n^{o(t)}$，且一致成立。比较两仿射空间上的字符均值，只剩下长关系，由几何级数得
$$
 \left|\mathbb E_H P^2-\mathbb E_{H_M}P^2\right|/L_* \le 2 n^{-0.8M}.
 \tag{1}
$$
这一多尺度选取延伸了[未条件化的仿射证书证明](./affine.zh.md)。

**2. 短约束还容许足够多的非零系数。** 要求 $T$ 满足局部证书定理的矩形密度条件，并将不平衡行组数的上限加强为 $10^{-5} n/\sqrt{\log n}$。独立行的二项尾界及对异常行集的并集界给出失效概率 $\exp[-\Omega(n^2/\sqrt{\log n})]$。在 $H_M$ 上进一步固定 $F$ 中所有比特，取任意相容值。由于 $W_M$ 仅涉及 $F$，其余比特仍独立均匀。把 $F$ 标为禁用位置，以便从这些自由比特中提取傅里叶系数。

局部证书证明可取更小的核心。令 $k$ 为不超过 $M/100$ 的最大 Mersenne 数，$h=(k-1)/2\ge M/400-1$。超过 $n/128$ 个禁用位置的重行组、重列各至多 $128\cdot10^{-7}M$。选择 $h$ 个完整行组包含全部重组与不平衡组，$k$ 个核心列包含全部重列，并给核心列所有其余自由符号任意固定取值。奇数阶用未配对行完成 $k\times k$ 核心。偶数阶从另一行组选择一行，并在该组保留一个匹配方向的额外列。由 Mersenne 非零性和这一行按两个方向的线性分解，核心系数非零。剩余区域有 $G$ 个行组和 $N=2G$ 列，满足 $n-N\le k+1$。局部证书证明给出一组方向，使每个尾部行组在该方向至少有 $n/5$ 个可用列，每个尾部列至少有 $n/10$ 个可用行组。[核心与方向的证明](./center_certificates.md)

为计数，将每个尾部行组复制为两个顶点。所得 $N\times N$ 二分图最小度至少 $n/5$，且含有 $d=\lfloor n/256\rfloor$ 正则生成子图。验证如下。由整数最大流最小割定理，充分必要条件为对任意两侧子集 $X,Y$ 有 $e(X,Y)\ge d(|X|+|Y|-N)$。确实，源点到每个左顶点的容量为 $d$，图边容量为 1，每个右顶点到汇点的容量为 $d$，目标流量为 $Nd$。只须检查 $|X|+|Y|>N$。若 $|X|<n/8$，则 $N-|Y|<n/8$，每个 $X$ 中顶点在 $Y$ 中的邻点数大于 $n/5-n/8>d$；$|Y|<n/8$ 同理。若两者都至少 $n/8$，$X$ 覆盖至少 $|X|/2$ 个行组。矩形密度与每组至多 $n/128$ 个禁用位置给出
$$
 e(X,Y)\ge (|X|/2)(|Y|/4-n/128)\ge (3/32)|X||Y|
 \ge d\min(|X|,|Y|).
$$
这验证了所需的割条件。

将正则子图邻接矩阵除以 $d$ 后是双随机矩阵，由 van der Waerden 永久式定理，它至少有 $N!(d/N)^N$ 个完全匹配。每个尾部行组内部的两个排列给出同一个单项式，故至少留下 $N!(d/N)^N/2^G$ 个不同的自由符号单项式。对每一个，其系数等于前述非零核心与各行组因子的乘积，再乘 $2^{-m}$。永久式的未缩放系数是非零整数，故缩放后绝对值至少 $2^{-m}$。偶数阶的额外列在所有这些单项中固定给同一行组。任何单项若在某一尾部列选择了其他变量或已固定的位置，便不可能含有指定的自由变量。因此部分固定外的其他贡献不会改变这些系数。[van der Waerden 定理](https://www.lbgi.fr/~sereni/Lectures/GC_Spring09/gc09_4.pdf)

**3. 比较。** 依正交性，在上述任意固定取值下的二阶矩至少为 $4^{-m}N!(d/N)^N/2^G$。取回平均并用 $N!/n!\ge n^{-(k+1)}$、$d/N$ 有正的绝对下界，得到
$$
 \mathbb E_{H_M}P^2/L_* \ge e^{-O(n)}n^{-(k+1)}
 \ge n^{-0.03M}
$$
对充分大的 $n$ 成立；这里 $M\log n\ge n\sqrt{\log n}$。结合 (1)，$\mathbb E_H P^2>0$。证明同时适用于全部低余维仿射空间，未对证书数作并集估计。它控制了含有短证书的零点，剩余零点的概率仍需估计。

## English

Keep the row-product profile $T$ fixed in the [local certificate model](./center_certificates.md), with $m=\lfloor n/2\rfloor$. A nonempty affine subspace of the remaining sign bits is a **zero certificate** if the permanent vanishes everywhere on it. Here each parity equation may involve arbitrary columns and row groups. Logs are natural.

**Theorem.** For all sufficiently large $n$, except on a set of profiles of probability at most $\exp[-\Omega(n^2/\sqrt{\log n})]$, every affine zero certificate has codimension greater than $10^{-8}n\log\log n$. This holds simultaneously for all certificates, including ones chosen after seeing all realized signs. The actual zero probability accounted for by certificates below this threshold obeys the same bound on any near-mean allocation event.

**Long differences.** Set $P=2^{-m}\operatorname{per}A$ and $L_*=n!/2^m$. Each surviving allocation has a distinct character $e_a$, using one variable per column, with coefficient $\pm1$. A nonzero Fourier frequency $w$ of $P^2$ is a difference of allocations. If it changes $t$ columns, its weight is $2t$. Conditional on the first allocation the difference uniquely specifies the second. In each changed column the first allocation chooses one of the two row groups indicated by $w$ (the unpaired row, if present, is also an option in the incidence indexing), with at most two slots in that group. The uniform permutation representation therefore gives $|\widehat{P^2}(w)|/L_*\le4^t/(n)_t\le(4e/n)^t$.

Write $H=x_0+W^\perp$, $D=\dim W\le10^{-8}n\log\log n$. Greedily retain an independent basis of the span of the nonzero allocation differences in $W$, ordered by nondecreasing length $t$. Among the $J\ge\log\log n/(3\log 2)$ dyadic scales $M\in[n/\sqrt{\log n},n/100]$, choose one with $|F_M|\le4DM/J\le10^{-7}nM$. Here $W_M$ is the span of all differences of length at most $M$, and $F_M$ is the support union of the corresponding short basis vectors. Such a scale exists because a vector of length $t_i$ has $2t_i$ entries and $\sum_{M\ge t_i}t_i/M\le2$. Write $H_M=x_0+W_M^\perp$ and $F=F_M$. Projection of $W$ onto some $D$ pivot coordinates is injective. At length $t$ the projection has at most $2t$ ones, giving at most $(eD/(2t))^{2t}$ choices if $2t\le D$ and at most $4^t$ otherwise. These are $n^{o(t)}$ uniformly for $t>M$. Averaging Fourier characters on the two cosets and summing the long tail gives (1). [Multiscale argument before conditioning](./affine.en.md)

**Many coefficients on the relaxed space.** Require the rectangle condition of the local certificate theorem and strengthen the cap on unbalanced groups to $10^{-5} n/\sqrt{\log n}$. The independent-row binomial bound and a union bound over exceptional rows give failure probability $\exp[-\Omega(n^2/\sqrt{\log n})]$. On $H_M$ fix any compatible values of the coordinates in $F$; all other signs are then independent. Mark $F$. Let $k$ be the largest Mersenne number at most $M/100$, and $h=(k-1)/2\ge M/400-1$. At most $128\cdot10^{-7}M$ groups and as many columns are heavy, meaning that they contain more than $n/128$ marks. Choose $h$ whole core groups to include all heavy and unbalanced groups, and $k$ core columns including all heavy columns. Fix any values of the remaining entries in those columns. Complete the core by the odd unpaired row, or by the split gate row and its extra designated column at even order, exactly as in the local certificate proof. The Mersenne permanent makes the resulting core coefficient nonzero. Among the remaining $G$ row groups and $N=2G$ columns, $n-N\le k+1$. Both orientations in each group have at least $n/5$ admissible columns. As in the local proof choose group orientations with at least $n/10$ available groups per column. [Core and orientation argument](./center_certificates.md)

The graph on $N$ left vertices obtained by duplicating each row group now has minimum degree at least $n/5$ on both sides. It has a spanning regular subgraph of degree $d=\lfloor n/256\rfloor$. Indeed, the integral max-flow criterion for such a factor is $e(X,Y)\ge d(|X|+|Y|-N)$ for all subsets of opposing sides, using capacity $d$ at vertices and unit capacity at edges. If $|X|+|Y|>N$ and $|X|<n/8$, each vertex in $X$ has at least $n/5-n/8>d$ neighbors in $Y$; the small-$Y$ case is symmetric. If both sizes are at least $n/8$, $X$ contains representatives of at least $|X|/2$ groups. Density on that group rectangle, less at most $n/128$ marks per group, gives $e(X,Y)\ge (|X|/2)(|Y|/4-n/128)\ge (3/32)|X||Y|\ge d\min(|X|,|Y|)$.

Dividing the factor's matrix by $d$ makes it doubly stochastic. Its number of perfect matchings is at least $N!(d/N)^N$ by the van der Waerden theorem. At most $2^G$ matchings give the same free tail monomial, by exchanges of the two slots of each group. Every resulting monomial coefficient of $P$ is a nonzero integer multiple of $2^{-m}$ by the core projection. A term selecting some other variable or a fixed entry in any tail column cannot contain the specified variable in that column. [Permanent lower bound](https://www.lbgi.fr/~sereni/Lectures/GC_Spring09/gc09_4.pdf)

**Comparison.** Orthogonality and averaging back give $\mathbb E_{H_M}P^2\ge4^{-m}N!(d/N)^N/2^G$. As $L_*=n!/2^m$, $n-N\le k+1$, and $d/N$ is bounded below, this gives $\mathbb E_{H_M}P^2/L_*\ge e^{-O(n)}n^{-(k+1)}\ge n^{-0.03M}$ for large $n$, using $M\log n\ge n\sqrt{\log n}$. Comparison with (1) gives $\mathbb E_H P^2>0$, uniformly over all the candidate spaces. This bounds the zero contribution admitting short affine certificates; it gives no estimate for the remaining zero evaluations.
