# 任意跨列证书的 $n\log n$ 下界 / An $n\log n$ bound for unrestricted affine certificates

## 中文

在[跨列证书证明](./center_affine.md)的模型下，固定行对乘积 $T$，记 $P=2^{-m}\operatorname{per}A$，$m=\lfloor n/2\rfloor$。将傅里叶系数和二阶矩都与 $\mu=n!/4^m$ 比较。$\mu$ 是存活分配数对 $T$ 的均值。

**定理。** 对充分大的 $n$，除概率 $\exp[-\Omega(n^{7/5})]$ 的 $T$ 以外，条件永久式在每个余维 $D\le 10^{-9}n\log n$ 的非空二进制仿射空间上均有非零取值。仿射方程可以任意跨行、跨列。故具有如此短的仿射零点证书的实际抵消，包括存活项数接近均值的此类抵消，其无条件贡献至多为 $\exp[-\Omega(n^{7/5})]$。相比基本证明，这里提高余维门槛，付出更大的例外概率，两种例外概率均超指数小。

**典型条件。** 记 $S_i=\sum_j T_{ij}$。同时要求：

- $\sum_i S_i^2/n^2\le n^{3/5}$；
- 少于 $10^{-5}n^{3/4}$ 行组的某种符号出现少于 $n/4$ 次；
- 对每个 $|I|,|J|\ge n^{7/10}$ 的矩形及每个行方向向量 $v$，$I\times J$ 中至少 $|I||J|/4$ 个位置满足 $T_{ij}=v_i$。

第一条的例外概率由 $\mathbb E e^{S_i^2/(4n)}\le\sqrt2$ 和行独立性至多为 $2^{m/2}e^{-n^{8/5}/4}$；积分一个标准高斯并用 $\cosh z\le e^{z^2/2}$ 即得该矩界。第二条失效概率 $\exp[-\Omega(n^{7/4})]$，因为每个坏行的概率至多为 $2e^{-n/8}$。第三条失效概率至多 $3^m2^n\exp(-n^{7/5}/8)$，由二项尾界得到。

**1. 长关系的比较尺度。** 对一个非零分配差 $w$，令 $t$ 为它涉及的列数，重量为 $2t$。当 $t\ge n^{3/4}$ 时有
$$
 |\widehat{P^2}(w)|/\mu \le (C/n)^t
 \tag{1}
$$
其中 $C$ 为绝对常数。若 $t>n/2$，基本证明给出相对 $L_*=n!/2^m$ 的界 $(4e/n)^t$，转换尺度只损失 $2^m\le 2^t$。若 $t\le n/2$，在每个改变的列，第一份分配有至多两种行组选择，第二份随之确定。每种选择留下 $N=n-t$ 列，至少 $q\ge m-t$ 个完整的成对行组，其余待分配位置每组至多一个。忽略这些单位置的同号条件。对其中每个完整组任选正色或负色，复制其在剩余列上的指示行两次，单位置放全一行。依 Brégman 不等式对各方向求和并除以 $2^q$，得到剩余分配数至多
$$
 \frac{N!}{4^q}\,N^{O(1)}
       \exp\!\left(\sum_{\text{完整 }i}(S_i')^2/N^2\right),
$$
其中 $S_i'$ 为保留列的符号和。具体而言，若该行两类大小为 $a,b$，则相对 $N!/4^q$ 的界为 $2^q(N!)^{-2q/N}\prod_i[f(a_i)+f(b_i)]$，$f(a)=(a!)^{2/a}$、$f(0)=0$。由 $e^2 f(a)\le a^2+a\log a+O(a)$ 和 $a^2+b^2\ge N^2/2$，乘积的相对 Stirling 修正至多 $N^{O(1)}$。利用 $2(a^2+b^2)=N^2+(S_i')^2$ 即得所示界。[Brégman 估计的推导与文献](./energy_tail_elementary.md)

由 $|S_i'-S_i|\le t$ 和 $N\ge n/2$，指数不超过 $8n^{3/5}+O(t^2/n)=O(t)$。乘上前面的 $2^t$ 种选择，用 $4^{m-q}\le4^t$ 及 $(n)_t\ge(n/e)^t$，得到 (1)。

设 $H=x_0+W^\perp$，$\dim W=D$。如基本证明，对 $W$ 中的分配差按长度增加贪心选基，在 $[n^{3/4},n^{7/8}]$ 的二次幂中选取 $M$，并取全部长度 $\le M$ 的差生成的 $W_M$。这些短基向量支撑的并集 $F$ 满足
$$
 |F|\le 10^{-7}nM.
$$
确实至少有 $(\log n)/(9\log 2)$ 个尺度，而各尺度 $|F_M|/M$ 之和不超过 $4D$。将 $W$ 投影到 $D$ 个主元坐标，长度 $t>M$ 的差至多有 $(eD/(2t))^{2t}$ 个（$2t>D$ 时改用 $4^t$）。因 $D/t=O(n^{1/4}\log n)$，这个数至多为 $n^{0.55t}$。设 $H_M=x_0+W_M^\perp$，由 (1) 及几何级数，
$$
 |\mathbb E_H P^2-\mathbb E_{H_M}P^2|/\mu\le 2n^{-0.4M}.
 \tag{2}
$$

**2. 核心与尾部。** 在 $H_M$ 上固定 $F$ 的任意相容取值，其余比特独立均匀。视 $F$ 为禁用位置。令 $k$ 为不超过 $M/100$ 的最大 Mersenne 数，$h=(k-1)/2\ge M/400-1$。采用[基本证明的核心构造](./center_affine.md)：重组、重列的阈值为 $n/128$ 个标记，二者各至多 $128\cdot10^{-7}M$ 个。$h$ 个核心行组可以包含所有重组与坏行，$k$ 个核心列可以包含全部重列。给核心列的其余符号任意固定取值。奇数阶用末行完成核心；偶数阶用另一个组的一行按两个方向拆分，并保留一个该方向的未标记列。Mersenne 非零性给出非零核心系数。剩余的 $G$ 个完整组使用 $N=2G$ 列，$n-N\le k+1$。每组、每列至多 $n/128$ 个标记。写 $f_i$ 为该组在剩余列的标记数。

取 $R=\lceil M/10\rceil$，给最后分配的 $R$ 个组保留如下性质：每个被选组的 $f_i\le5|F|/n$，且每列在这些组中至多有 $R/8$ 个标记。为此从 $f_i$ 最小的 $\lfloor G/2\rfloor$ 组中均匀选 $R$ 个。因 $G=(1/2-o(1))n$，这些组满足行界。对每列，抽样母体中被标记的比例至多 $(n/128)/\lfloor G/2\rfloor<1/20$。不放回抽样的 Chernoff 界及对 $n$ 列的并集界保证所需的选择存在。

**3. 大多数行组的计数。** 把前面的 $G-R$ 个组按 $f_i$ 递减排列，逐组从当前剩余的 $r$ 列中取一个未标记同色列对。可用列至少为 $u=r-f_i$，至多分成两类，故选择数至少 $u(u-2)/4$。全过程 $r\ge2R$。在前半程 $r\ge (0.4)n$，$f_i\le n/128$；后半程 $f_i\le 5|F|/n$。因此 $f_i/r\le1/8$。相对于基准 $r(r-1)/4$，每步所保留的比例至少 $\exp[-4(f_i+2)/r]$，可由 $-\log(1-x)\le2x$（$0\le x\le1/2$）得到。$f_i$ 递减而 $1/r$ 递增，反序均值不等式给出
$$
 \sum_{\rm 前段} f_i/r\le
 \frac{|F|}{G-R}\sum_{\rm 前段}1/r
 \le 3|F|\log n/n .
$$
这对每条贪心路径都有效，故前段选择数至少
$$
 \frac{N!}{(2R)!\,4^{G-R}}\,
 \exp[-12|F|\log n/n-O(\log n)] .
$$

**4. 在任意剩下的 $2R$ 列上完成计数。** 其中至多 $R/8$ 个晚期行组有一类少于 $R/4$ 个位置；否则以这些组的少数方向应用矩形密度条件便有矛盾。这里所有涉及的线性比例大小，例如 $R/16$，最终均超过 $n^{7/10}$。给不平衡组选多数方向，其余组独立随机选方向。扣去每组至多 $5|F|/n<R/100$ 个标记后，左侧各组仍有至少 $R/5$ 个可用列。每列有至少 $R-R/8-R/8=3R/4$ 个未标记的随机定向组，故存在一组方向使各列至少连到 $R/5$ 个行组。

复制左侧行组后得到 $2R$ 阶二分图。最小度至少 $R/5$。它有一个度为 $d=\lfloor R/256\rfloor$ 的正则生成子图：用[基本证明的最大流判据](./center_affine.md)，若两侧子集 $X,Y$ 之一大小小于 $R/8$，最小度足够。若二者至少 $R/8$，矩形密度及行标记界给出 $e(X,Y)\ge(|X|/2)(|Y|/4-R/100)\ge d\min(|X|,|Y|)$。由 van der Waerden 界，晚期组的不同尾部单项至少有 $(2R)!(d/(2R))^{2R}/2^R\ge (2R)!\,4^{-R}e^{-O(R)}$ 个。[永久式下界](https://www.lbgi.fr/~sereni/Lectures/GC_Spring09/gc09_4.pdf)

把两段计数相乘得到互异的自由单项，偶数阶的额外列使用前面指定的行组。每个系数均非零，原因是对这些列提取所选坐标只留下 Mersenne 核心系数。更重要的是规范化多项式 $P$ 在固定坐标以后仍有**整数**系数：原来的系数是 $\pm1$，代入符号后只进行带符号的合并。每个上述系数的绝对值至少为 1。由正交性，对固定值取回平均后，
$$
 \mathbb E_{H_M} P^2/\mu
 \ge n^{-(k+1)}\exp[-12|F|\log n/n-O(R+\log n)]
 \ge n^{-0.03M}.
$$
其中 $N!/n!\ge n^{-(k+1)}$ 且 $4^{m-G}\ge1$。与 (2) 合并得到 $\mathbb E_H P^2>0$，定理得证。缺乏这种低余维证书的零点，其总概率仍未得到超指数界。

## English

**Theorem.** In the [row-product model](./center_affine.md), set $m=\lfloor n/2\rfloor$, $P=2^{-m}\operatorname{per}A$, and $\mu=n!/4^m$. For all sufficiently large $n$, except on profiles of probability $\exp[-\Omega(n^{7/5})]$, $P$ is nonzero somewhere on every nonempty binary affine subspace of codimension $D\le10^{-9}n\log n$. There is no locality restriction on these constraints. Zeros admitting any such certificate therefore contribute at most the exceptional probability, including in the near-mean window. The basic proof retains a stronger exceptional probability at a lower codimension threshold.

**Good profiles.** Require $\sum_i S_i^2/n^2\le n^{3/5}$ for the full ratio row sums $S_i$, fewer than $10^{-5}n^{3/4}$ groups with either sign appearing fewer than $n/4$ times, and agreement on at least $|I||J|/4$ positions with any chosen row orientations on every rectangle with sides $|I|,|J|\ge n^{7/10}$. The bounds in the Chinese text follow from $\mathbb E e^{S_i^2/(4n)}\le\sqrt2$ (Gaussian linearization), independent-row binomial tails, and a union bound over $3^m2^n$ oriented rectangles, respectively.

**Long differences.** At any difference of two allocations changing $t\ge n^{3/4}$ columns we have (1). For $t>n/2$ the elementary ordered-slot bound relative to $L_*=n!/2^m$ loses only a factor $2^m\le2^t$ when converted to $\mu$. For $t\le n/2$, assign the first allocation in the changed columns in at most $2^t$ ways, after which the second is determined by the first. There remain $N=n-t$ unassigned columns and $q\ge m-t$ intact groups needing two slots, with single-slot groups unrestricted for this upper bound. For each choice of sign class in the intact groups duplicate its indicator row and use all-one rows for the single slots. Apply Brégman's inequality, sum the orientations and divide by $2^q$. This bounds the completion count by $(N!/4^q)N^{O(1)}\exp(\sum_i(S_i')^2/N^2)$, where the sum is over intact groups and $S_i'$ is their remaining row sum. In detail the normalized bound is $2^q(N!)^{-2q/N}\prod_i(f(a_i)+f(b_i))$, where $a_i+b_i=N$, $a_i-b_i=S_i'$, $f(a)=(a!)^{2/a}$ and $f(0)=0$. Stirling gives $e^2 f(a)\le a^2+a\log a+O(a)$, so the relative correction to $e^{-2q}\prod(a_i^2+b_i^2)$ is polynomial in $N$. As $|S_i'-S_i|\le t$, the displayed exponential costs at most $\exp(8n^{3/5}+O(t^2/n))=\exp(O(t))$. Finally $4^{m-q}\le4^t$ and $(n)_t\ge(n/e)^t$. [Brégman estimate and reference](./energy_tail_elementary.md)

Choose an increasing-length greedy basis of the span of the allocation differences in the constraint space $W$ for $H=x_0+W^\perp$. There are at least $\log n/(9\log 2)$ dyadic scales between $n^{3/4}$ and $n^{7/8}$. The sum of the short-basis support size divided by the scale is at most $4D$ by a geometric series. Choose a scale $M$ with union $F$ of the supports of the short basis satisfying $|F|\le10^{-7}nM$. Let $H_M=x_0+W_M^\perp$ retain only the span $W_M$ of differences of length at most $M$. Projection on $D$ pivot coordinates gives at most $(eD/(2t))^{2t}$ differences of length $t$ when $2t\le D$, and at most $4^t$ otherwise. Since $t>M$, these are at most $n^{0.55t}$. Summing (1) gives (2). [Details of the truncation](./affine.en.md)

**Relaxed coefficients.** Fix compatible values on $F$ and mark these positions. Choose the largest Mersenne $k\le M/100$, with $h=(k-1)/2\ge M/400-1$. At most $128\cdot10^{-7}M$ groups or columns contain more than $n/128$ marks. Use $h$ complete core groups containing all heavy and unbalanced groups and $k$ core columns containing all heavy columns. Fix any remaining free core-column entries. As in the basic proof, include the odd unpaired row or split an extra even-order gate row and choose a suitable unmarked column for it, giving a nonzero Mersenne core coefficient. The surviving tail has $G$ groups and $N=2G$ columns, $n-N\le k+1$. Write $f_i$ for tail row mark counts. Both row and column mark counts are at most $n/128$. [Core construction](./center_certificates.md)

Choose $R=\lceil M/10\rceil$ late groups uniformly among the $\lfloor G/2\rfloor$ groups with fewest marks. All of these have $f_i\le5|F|/n$, and the marked fraction of this pool for any column is less than $1/20$. A hypergeometric tail bound and a union bound give a choice with at most $R/8$ marks from each column among the late groups.

Process the first $G-R$ groups greedily in decreasing order of $f_i$. With $r$ columns remaining there are at least $(r-f_i)(r-f_i-2)/4$ available monochromatic pairs. Early in the first half $r\ge0.4n$ and $f_i\le n/128$. In the second half $f_i\le5|F|/n$ and $r\ge2R$, giving $f_i/r\le1/8$ throughout. Relative to $r(r-1)/4$ retain at least $\exp[-4(f_i+2)/r]$ per stage. Since $f_i$ decreases and $1/r$ increases, $\sum f_i/r\le 3|F|\log n/n$ by the reversed Chebyshev sum inequality. There are at least $N!/((2R)!\,4^{G-R})$ early choices multiplied by $\exp[-12|F|\log n/n-O(\log n)]$.

On any $2R$ leftover columns, at most $R/8$ late groups can have fewer than $R/4$ entries of either color by the rectangle property applied with the minority orientations; $R/16>n^{7/10}$ eventually. Choose a majority orientation for these groups, and independent uniform orientations for the others. Each group has at least $R/5$ allowed columns after removing at most $5|F|/n<R/100$ marks; each column has at least $3R/4$ unmarked groups whose orientations are still random. Choose orientations giving at least $R/5$ neighbors per column. Duplicate the groups. The graph has minimum degree at least $R/5$ and a spanning $d$-regular factor with $d=\lfloor R/256\rfloor$. To verify the cut condition for $|X|+|Y|>2R$, use the minimum degree when a side has size below $R/8$. Otherwise the density bound on at least $|X|/2$ different groups, with fewer than $R/100$ marks per group, gives $e(X,Y)\ge(|X|/2)(|Y|/4-R/100)\ge d\min(|X|,|Y|)$. By van der Waerden and division by $2^R$ for duplicate slots the factor supplies at least $(2R)!\,4^{-R}e^{-O(R)}$ distinct completions. [Factor and permanent argument](./center_affine.md)

Every early and late assignment gives its own free monomial, with the even-order gate column designated as above. The coefficient is nonzero by the core projection, and is an integer since all initial coefficients of $P$ were $\pm1$ before signs were fixed. Thus its magnitude is at least one. Orthogonality and averaging back give $\mathbb E_{H_M}P^2/\mu\ge n^{-(k+1)}\exp[-12|F|\log n/n-O(R+\log n)]\ge n^{-0.03M}$. Comparison with (2) proves $\mathbb E_H P^2>0$. A bound on all zero evaluations with only larger certificates is still missing.
