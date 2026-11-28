# 可行分配数的上尾 / The upper tail of the feasible-allocation count

## 中文

令 $m=\lfloor n/2\rfloor$，$T_{ij}$ 为第 $i$ 对行在第 $j$ 列的符号乘积。$mn$ 个乘积独立且均匀。均匀随机排列依次给每对行分配两个不同的列，奇数阶时余下一列给未配对的行。每个候选分配来自 $2^m$ 个排列，故候选总数为 $n!/2^m$。若每对列在各自的 $T$ 行中同号，则称分配可行。令 $L$ 为可行数。每个候选以 $2^{-m}$ 的概率可行，故 $\mathbb E L=n!/4^m$。置 $F=L/\mathbb E L$，则 $0\le F\le 2^m$。条件二阶矩等于 $4^mL$，故 $F$ 也是条件二阶矩与 $n!$ 的比值。

**定理。** 对整数 $1\le k<(n-1)/4$，
$$
\mathbb E F^k\ \le\
\left(1-\frac{4k}{n-1}\right)^{-3m/4}.
\tag{1}
$$
对每个 $K=K_n\to\infty$，
$$
\Pr(F\ge K)\le \exp\!\left[-(1/4-o(1))\,n\log K\right].
\tag{2}
$$
若再有 $\log K=o(n)$，则
$$
\Pr(F\ge K)\ge \exp\!\left[-(1/2+o(1))\,n\log K\right].
\tag{3}
$$
因此在后一范围内，负对数的数量级为 $n\log K$。上界与下界的常数仍有差距。

**高阶矩。** 取 $k$ 个独立均匀排列。$E_i=(e_i^1,\dots,e_i^k)$ 记录它们给第 $i$ 对行分配的无序列对。对一个独立均匀符号行 $t$ 置
$$
G(E_i)=\mathbb E_t\prod_{\ell=1}^k
2\,{\bf1}_{\{t\text{ 在 }e_i^\ell\text{ 的两个端点同号}\}}.
$$
给定 $T$，单个均匀分配可行的概率为 $F/2^m$。展开 $k$ 次幂并对相互独立的 $T$ 行求平均，得 $\mathbb E F^k=\mathbb E\prod_i G(E_i)$。

对一个排列，Barthe、Cordero-Erausquin、Ledoux 与 Maurey 的命题 20 给出 $\mathbb E\prod_i f_i(e_i)\le\prod_i(\mathbb E f_i(e_i)^2)^{1/2}$，其中 $f_i\ge0$。对应的原像位置块为两两不交的 $\{2i-1,2i\}$。任一换位至多跨越两个块，故每个指数取 $1/2$ 满足该命题的条件。对 $k$ 个排列，先固定前 $k-1$ 个，只对最后一个使用该不等式。所得第 $i$ 个函数为 $(\mathbb E_{\sigma_k} f_i^2)^{1/2}$，仍仅依赖该块在前 $k-1$ 个排列中的像。对其余排列归纳即得相同不等式。因此 $\mathbb E F^k\le(\mathbb E G(E_1)^2)^{m/2}$。[原文，命题 20，第 17 页](https://arxiv.org/pdf/0907.2858#page=17)

将 $G^2$ 写成两个独立符号行 $t,t'$ 的期望。每列的 $(t_j,t'_j)$ 是独立均匀的四种颜色之一。若各色计数为 $N_c$，写 $D_c=N_c-n/4$，则两行同时在均匀列对上同号的概率为 $p=\sum_c\binom{N_c}{2}/\binom n2$。给定颜色，$k$ 个独立列对给出
$$
\mathbb E G(E_1)^2=\mathbb E(4p)^k,\qquad
4p=1+\frac{4\|D\|^2-3n}{n(n-1)}.
$$
对三维子空间 $H=\{v\in\mathbb R^4:\sum v_c=0\}$ 中的 $v$，将 Hoeffding 引理用于每一列独立的颜色，得
$$
\mathbb E e^{\langle v,D\rangle/\sqrt n}
\le e^{(\max v_c-\min v_c)^2/8}
\le e^{\|v\|^2/4}.
$$
取 $H$ 中独立的标准高斯向量 $Z$，以 $\sqrt{2s}Z$ 代入上式并积分，得 $\mathbb E e^{s\|D\|^2/n}\le(1-s)^{-3/2}$，$0\le s<1$。由 $(4p)^k\le e^{4k\|D\|^2/[n(n-1)]}$ 即得 (1)。在 Markov 不等式中取 $k=\lfloor(n-1)(1-1/\log K)/4\rfloor$，当 $n$ 充分大时可用。矩上界的对数至多为 $(3m/4)\log\log K=o(n\log K)$，从而得到 (2)。若 $K>2^m$，事件为空。

**换测度下界。** 现在设 $K\to\infty$ 且 $\log K=o(n)$。改取独立且均值为 $\delta>0$ 的符号 $T_{ij}$，令 $(1+\delta^2)^m=2K$。充分大时可以这样取，且 $\delta^2\sim\log(2K)/m=o(1)$。每对列的可行概率为 $(1+\delta^2)/2$，故 $\mathbb E_\delta F=2K$。从 $F\le2^m$ 得 $\Pr_\delta(F\ge K)\ge K/2^m$。相对于均匀测度的对数似然比为 $W=\sum_{ij}\log(1+\delta T_{ij})$，并且
$$
\mathbb E_\delta W=
\frac{mn}{2}\big[(1+\delta)\log(1+\delta)+(1-\delta)\log(1-\delta)\big]
=(1/2+o(1))n\log K.
$$
每个独立项的取值范围长度为 $O(\delta)$。由 Hoeffding 不等式，存在绝对常数 $C$ 使 $\Pr_\delta(W>\mathbb E_\delta W+C n\sqrt{\log(2K)})\le2^{-m-1}$。故 $F\ge K$ 与此似然比上界同时成立的概率至少为 $2^{-m-1}$。在交集上乘以 $e^{-W}$ 便回到均匀测度，误差 $O(n\sqrt{\log(2K)}+n)=o(n\log K)$，得到 (3)。

在估计精确抵消概率时，$F\ge K_n\to\infty$ 的贡献至多为 (2)。式 (3) 计算该高能量事件本身的概率下界。永久式可能在 $F$ 接近 1 的纤维内抵消，其概率仍待控制。

## English

Let $m=\lfloor n/2\rfloor$. The $mn$ entries $T_{ij}$, the products of the two signs in row pair $i$ and column $j$, are independent uniform signs. A uniform permutation assigns two columns to each row pair and, at odd order, the remaining column to the last row. Each candidate allocation comes from $2^m$ permutations. An allocation is feasible when each designated pair of columns has equal signs in its own row of $T$. Let $L$ count feasible allocations. There are $n!/2^m$ candidates and each is feasible with probability $2^{-m}$. Thus $\mathbb E L=n!/4^m$. Write $F=L/\mathbb E L$, so $0\le F\le2^m$. The conditional second moment is $4^mL$, making $F$ its ratio to $n!$.

**Theorem.** Every integer $1\le k<(n-1)/4$ satisfies
$$
\mathbb E F^k\le \left(1-\frac{4k}{n-1}\right)^{-3m/4}.
$$
Every sequence $K=K_n\to\infty$ has $\Pr(F\ge K)\le\exp[-(1/4-o(1))n\log K]$. When also $\log K=o(n)$, one has $\Pr(F\ge K)\ge\exp[-(1/2+o(1))n\log K]$. In this range the negative logarithm of the tail probability has order $n\log K$, with different constants in the two estimates.

**Moments.** Take $k$ independent uniform permutations. Let $E_i=(e_i^1,\ldots,e_i^k)$ record their unordered column pairs for row pair $i$, and define $G(E_i)=\mathbb E_t\prod_{\ell=1}^k2\,{\bf1}_{\{t\text{ agrees at the endpoints of }e_i^\ell\}}$ for one uniform sign row $t$. Given $T$, a uniform allocation is feasible with probability $F/2^m$. Expand the $k$th power and average the independent rows of $T$ to obtain $\mathbb E F^k=\mathbb E\prod_i G(E_i)$.

For one permutation, Proposition 20 of Barthe, Cordero-Erausquin, Ledoux and Maurey gives $\mathbb E\prod_i f_i(e_i)\le\prod_i(\mathbb E f_i(e_i)^2)^{1/2}$ for nonnegative $f_i$. The position blocks $\{2i-1,2i\}$ are disjoint. Any transposition crosses at most two of them, verifying the proposition's hypothesis with every exponent equal to $1/2$. For $k$ permutations, hold the first $k-1$ fixed and apply the inequality to the last. The resulting $i$th function $(\mathbb E_{\sigma_k} f_i^2)^{1/2}$ depends only on the images of block $i$ in the first $k-1$ permutations. Induction gives the same inequality on the product space. Therefore $\mathbb E F^k\le(\mathbb E G(E_1)^2)^{m/2}$. [Proposition 20, p. 17](https://arxiv.org/pdf/0907.2858#page=17)

To square $G$, use two independent sign rows $t,t'$. Their paired column values $(t_j,t'_j)$ are iid uniform on four colors. Write $D_c=N_c-n/4$ for the centered count of color $c$. The fraction of monochromatic column pairs is $p=\sum_c\binom{N_c}{2}/\binom n2$. Conditional on the colors, the $k$ pairs in $E_1$ are independent, giving
$$
\mathbb E G(E_1)^2=\mathbb E(4p)^k,\qquad
4p=1+\frac{4\|D\|^2-3n}{n(n-1)}.
$$
For $v$ in the three-dimensional space $H=\{v:\sum_c v_c=0\}$, apply Hoeffding's lemma to the independent column colors. This gives $\mathbb E e^{\langle v,D\rangle/\sqrt n}\le e^{(\max v_c-\min v_c)^2/8}\le e^{\|v\|^2/4}$. Substitute $v=\sqrt{2s}Z$ for an independent standard Gaussian $Z$ in $H$ and integrate. The result is $\mathbb E e^{s\|D\|^2/n}\le(1-s)^{-3/2}$ for $0\le s<1$. With $(4p)^k\le e^{4k\|D\|^2/[n(n-1)]}$ this proves (1). In Markov's inequality take $k=\lfloor(n-1)(1-1/\log K)/4\rfloor$, admissible for large $n$. The log moment bound is at most $(3m/4)\log\log K=o(n\log K)$, proving (2). When $K>2^m$ the event is empty.

**Lower bound by tilting.** Suppose $K\to\infty$ and $\log K=o(n)$. Give the independent signs $T_{ij}$ mean $\delta>0$ with $(1+\delta^2)^m=2K$. Such a bias exists for large $n$, and $\delta^2\sim\log(2K)/m=o(1)$. A column pair is feasible with probability $(1+\delta^2)/2$, so $\mathbb E_\delta F=2K$. The deterministic bound $F\le2^m$ gives $\Pr_\delta(F\ge K)\ge K/2^m$. The log likelihood ratio relative to uniform signs is $W=\sum_{ij}\log(1+\delta T_{ij})$. Its mean is
$$
\mathbb E_\delta W=
\frac{mn}{2}\big[(1+\delta)\log(1+\delta)+(1-\delta)\log(1-\delta)\big]
=(1/2+o(1))n\log K.
$$
Each independent summand has range of length $O(\delta)$. Hoeffding's inequality gives $\Pr_\delta(W>\mathbb E_\delta W+C n\sqrt{\log(2K)})\le2^{-m-1}$ for an absolute $C$. Thus $F\ge K$ and the indicated upper bound on $W$ hold together with tilted probability at least $2^{-m-1}$. Multiplication by $e^{-W}$ on their intersection returns to uniform signs. The error $O(n\sqrt{\log(2K)}+n)=o(n\log K)$ gives (3).

The contribution of $F\ge K_n\to\infty$ to exact cancellation is at most (2). The lower bound (3) concerns the probability of the high-energy event itself. The zero probability on fibers with $F$ near one remains to be estimated.
