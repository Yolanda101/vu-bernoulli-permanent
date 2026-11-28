# 逐项取绝对值的障碍 / An obstruction to absolute summation

[抵消公式 / Cancellation formula](./cancellation.en.md)

## 中文

固定行对乘积 $T$，设 $L$ 为可行分配数，$B$ 为分配的关联矩阵，$D=\ker_{\mathbb F_2} B$，$b=\operatorname{rank}B\le n(n-m)$，$m=\lfloor n/2\rfloor$。记 $\beta$ 为各分配的系数符号向量。若 $L=2N>0$，重量为 $k=2j$ 的每个 $w\in D$ 在抵消公式中的项是
$$
(-1)^{j+\beta\cdot w}c_L(k),\qquad
c_L(2j)=g_L\frac{\binom Nj}{\binom{2N}{2j}},\qquad
g_s=2^{-s}\binom{s}{s/2}\quad(s\text{ 为偶数}).
$$
令 $A_k(T)$ 为这个重量层的带符号总和。当 $k$ 为奇数、$k>L$、$L=0$ 或 $L$ 为奇数时取 $A_k(T)=0$。

**1. 每个纤维的中央区间。** 对每个正偶数 $L$，仅在 $\bigl||w|-L/2\bigr|\le\sqrt L+b/2$ 的区间内，各项绝对值之和就至少为
$$
\frac34\,2^{L/2-b}g_{2\lfloor L/4\rfloor}.
$$
固定矩阵的一列，将 $B$ 中该列对应的所有自由符号坐标相加。每个分配恰选一个坐标，故得到全一向量。因此 $D$ 中每个码字重量均为偶数。均匀码字在某 $L-b$ 个坐标上的投影均匀遍历整个二元立方体。其投影重量的方差为 $(L-b)/4$，其余 $b$ 位使中心偏差至多增加 $b/2$。切比雪夫不等式表明至少 $3/4$ 的码字在所述区间内。相邻系数之比为 $c_L(2j+2)/c_L(2j)=(2j+1)/(2N-2j-1)$。在 $j=\lfloor N/2\rfloor$ 代入最小值，得 $2^{-N}g_{2\lfloor N/2\rfloor}$。乘以码字数下界即得结论。[可行分配数下界](./energy.zh.md)给出 $\log L\ge n\log n-O(n)$，所以在充分大维数下 $b=o(\sqrt L)$，上述区间宽度为 $O(\sqrt L)$。

**2. 先对 $T$ 平均后的重量层。** 设 $L_*=n!/2^m$ 为所有候选分配的总数。以同一个全局重量 $k$ 为各纤维的求和下标，则
$$
\sum_{k>(1-2/n)L_*}\big|\mathbb E_T A_k(T)\big|
\ \ge\ \exp\!\left\{(1-o(1))\frac{L_*}{n}\log n\right\}.
$$
只有每对行的乘积向量均为常向量时才有 $L=L_*$，其概率为 $\pi=2^{-m(n-1)}$。任何非常向量将 $s$ 列和 $n-s$ 列分开，均匀候选分配给该行对选中跨区列对的概率为 $2s(n-s)/(n(n-1))\ge2/n$。故所示全局区间只能收到 $L=L_*$ 的贡献。在这些纤维中 $B$ 相同，$\beta$ 在各个分配上为常数，从而 $\beta\cdot w=0$。每一层内的所有项及各个最大纤维的贡献均同号。

简记 $L=L_*$，令 $b$ 为该关联矩阵的秩。充分大时 $L$ 为偶数。在上述 $L-b$ 个独立坐标中恰选 $t=\lfloor2L/n\rfloor-b-1$ 位为零，得到 $\binom{L-b}{t}$ 个码字。它们距满重量的距离 $h=L-k$ 为偶数，满足 $t\le h\le t+b<2L/n$。由二项式系数的初等上下界，
$$
c_L(L-h)=c_L(h)\ \ge\ g_L e^{-h}(h/L)^{h/2},
\qquad
\binom{L-b}{t}\ge((L-b)/t)^t.
$$
所有这些距离均满足 $h=(2+o(1))L/n$，且 $h-t\le b=O(n^2)$。所以码字数下界的对数为 $(2+o(1))(L/n)\log n$，系数下界的对数为 $-(1+o(1))(L/n)\log n$，其中用到 $g_L\ge1/(L+1)$。乘以 $\pi$ 只在对数中增加 $-O(n^2)$，证毕。

第二条使用原始重量 $k$，各纤维有各自的满重量 $L(T)$。它说明直接对所有重量层取绝对值会失去必要的层间抵消。其证明依赖的最大纤维本身仅有概率 $\pi$，在直接估计零概率时可以将它们单独处理。

## English

For fixed row products $T$, let $L$ count feasible allocations, let $B$ be their incidence matrix, and set $D=\ker_{\mathbb F_2}B$ and $b=\operatorname{rank}B\le n(n-m)$, where $m=\lfloor n/2\rfloor$. Let $\beta$ encode the coefficient signs. For $L=2N>0$, each word $w\in D$ of weight $k=2j$ contributes $(-1)^{j+\beta\cdot w}c_L(k)$ to the cancellation formula, with $c_L(2j)=g_L\binom Nj/\binom{2N}{2j}$ and $g_s=2^{-s}\binom{s}{s/2}$ for even $s$. Write $A_k(T)$ for the signed total at weight $k$, taking it to be zero for odd $k$, for $k>L$, and for zero or odd $L$.

**1. A central window in each fiber.** For every positive even $L$, the sum of individual absolute terms with $\bigl||w|-L/2\bigr|\le\sqrt L+b/2$ is at least
$$
\frac34\,2^{L/2-b}g_{2\lfloor L/4\rfloor}.
$$
Sum the rows of $B$ belonging to a single original matrix column. Every allocation uses exactly one of these coordinates, so the sum is the all-ones vector. Thus every word in $D$ has even weight. There are $L-b$ coordinates on which a uniform word of $D$ projects uniformly onto the entire cube. Their weight has variance $(L-b)/4$, and the remaining coordinates add at most $b/2$ to the absolute deviation from the mean of these independent bits, after centering the total at $L/2$. Chebyshev's inequality places at least $3/4$ of $D$ in the stated window. The ratio of successive coefficients is $(2j+1)/(2N-2j-1)$, so the minimum is attained at $j=\lfloor N/2\rfloor$ and equals $2^{-N}g_{2\lfloor N/2\rfloor}$. Multiplying by the number of words proves the bound. Since $\log L\ge n\log n-O(n)$, one has $b=o(\sqrt L)$ uniformly and the window has width $O(\sqrt L)$. [Feasible-allocation lower bound](./energy.en.md)

**2. Shells averaged over $T$.** Let $L_*=n!/2^m$ count all candidate allocations. Index all fibers by the same global weight $k$. Then
$$
\sum_{k>(1-2/n)L_*}\big|\mathbb E_T A_k(T)\big|
\ \ge\ \exp\!\left\{(1-o(1))\frac{L_*}{n}\log n\right\}.
$$
The maximum $L=L_*$ occurs precisely when every row-product vector is constant, an event of probability $\pi=2^{-m(n-1)}$. Indeed, a nonconstant vector with class sizes $s,n-s$ excludes the fraction $2s(n-s)/(n(n-1))\ge2/n$ of candidate allocations, since that row pair receives a uniformly random column pair. Thus only maximum fibers enter the stated range of global weights. These fibers have the same matrix $B$. The coefficient sign is constant across allocations, so $\beta\cdot w=0$ on $D$ and every contribution to a fixed shell has the same sign, including across maximum fibers.

Write $L=L_*$, and let $b$ be the rank in this fiber. For large $n$, $L$ is even. Choose exactly $t=\lfloor2L/n\rfloor-b-1$ zeros in the $L-b$ independent coordinates. This gives $\binom{L-b}{t}$ words whose even deficits $h=L-k$ obey $t\le h\le t+b<2L/n$. Elementary binomial bounds yield
$$
c_L(L-h)=c_L(h)\ \ge\ g_L e^{-h}(h/L)^{h/2},
\qquad
\binom{L-b}{t}\ge((L-b)/t)^t .
$$
Uniformly here $h=(2+o(1))L/n$ and $h-t\le b=O(n^2)$. The log of the lower bound on the word count is $(2+o(1))(L/n)\log n$. The log of the coefficient lower bound is $-(1+o(1))(L/n)\log n$, using $g_L\ge1/(L+1)$. The factor $\pi$ costs only $O(n^2)$ in the logarithm. This proves the claim.

The second bound uses global weight $k$, while the endpoint $L(T)$ varies between fibers. It shows why taking absolute values of all averaged shells loses essential cancellation between weights. A probability estimate can treat the exceptional maximum fibers separately at cost at most $\pi$.
