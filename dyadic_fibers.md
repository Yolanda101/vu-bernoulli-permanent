# 行对乘积与零概率的二进制判据 / Dyadic tests for exact cancellation on row-pair fibers

[研究目录 / Contents](./README.md)

## 中文

用 $0,1$ 分别表示符号 $+1,-1$。第 $i$ 对行的二元向量写为 $u_i,u_i+t_i$，加法在 $\mathbb F_2$ 中进行。固定 $T=(t_i)$ 后，$u_i$ 仍独立均匀。奇数阶的最后一行 $z$ 自由。记 $q_n(T)=\Pr(\operatorname{per}A=0\mid T)$，$r=\dim_{\mathbb F_2}\operatorname{span}\{t_i\}$。翻转一整行只改变永久式的符号，因此可先选择每个 $t_i$ 或其补向量作为代表。

**三个结果。**

1. 在 $n=2^k$、$k\ge2$ 时，若所有 $t_i$ 的总重量为奇数，则 $q_n(T)=0$。独立均匀的 $T$ 恰有一半满足这个充分条件。
2. 在 $n=2^{k+1}-2$、$k\ge2$ 时，若所有 $t_i$ 均为零向量或同一个向量 $t$，令 $l$ 为取 $t$ 的行对数。若 $l\operatorname{wt}(t)$ 为偶数，则 $q_n(T)=0$。特别地，当各行对都给出同一个两侧均为偶数的划分时，所有剩余签法的永久式均非零。
3. 设 $n=2^{k+1}-1-2^a$，其中 $1\le a<k$。当 $2r+1<2^a$ 时，每种补全都满足 $v_2(\operatorname{per}A)=n-k$，故 $q_n(T)=0$。例如 $a=k-1$ 给出 $n=3\cdot2^{k-1}-1$，这时允许的秩阈值渐近为 $n/6$。

**证明。** 写 $A=J-2B$，$M_j(B)$ 为 $B$ 中选取不同行、不同列的 $j$ 个 1 的方案数，$M_0=1$。展开并数每个部分匹配的延拓，得
$$
\operatorname{per}A=\sum_{j=0}^n (-2)^j(n-j)!\,M_j(B),\qquad
v_2(2^j(n-j)!)=n-s_2(n-j),
$$
其中 $s_2$ 是二进制数位和。定义环 $R=\mathbb F_2[X_1,\ldots,X_n]/(X_1^2,\ldots,X_n^2)$，将二元行向量 $v$ 视为线性式 $L_v=\sum_jv_jX_j$。在 $\prod_{\text{行 }v}(1+L_v)$ 中，对次数为 $j$ 的单项式求系数和，就得到 $M_j(B)\bmod2$。变量平方为零自动排除重复列。每一行对贡献
$$
(1+L_{u_i})(1+L_{u_i+t_i})=1+L_{t_i}+L_{u_i}L_{t_i}.
$$
超过 $r$ 个 $L_{t_i}$ 的乘积为零，因为用一组基展开后，每一项都含有某个基线性式的平方。故对任意 $U$，
$$
 M_j(B)\equiv0\pmod2 \quad\text{当 }j>2r+(n\bmod2).
$$
特别地，偶数阶的 $M_1(B)\bmod2$ 恰为 $\sum_i\operatorname{wt}(t_i)\bmod2$。

在结果 1 中，$0\le n-j\le n$ 只有 $n-1$ 具有最大数位和 $k$，故永久式除以 $2^{n-k}$ 后的奇偶性是 $M_1$。结果 2 中，最大数位和 $k$ 出现在 $j=2^b-1$、$0\le b\le k$ 处。由于 $r\le1$，其中只有 $j=0,1$ 可能有贡献，最低位就是 $1+l\operatorname{wt}(t)\pmod2$。结果 3 中，最大数位和 $k$ 所对应的 $j$ 是 $2^b-2^a$、$a\le b\le k$。最小正 $j$ 为 $2^a$，故在秩条件下只有 $M_0=1$ 留下。

上述判据给出了满足条件的行对乘积数据上的精确抵消概率。第三项只覆盖秩较低的行对乘积数据。若要得到 Vu 猜想所要求的无条件上界，还需要控制其余数据对平均值的贡献。

## English

Encode signs $+1,-1$ by bits $0,1$. Write the two binary rows in pair $i$ as $u_i,u_i+t_i$ over $\mathbb F_2$. Conditional on $T=(t_i)$ the rows $u_i$ remain independent and uniform. At odd order the final row $z$ remains free. Let $q_n(T)=\Pr(\operatorname{per}A=0\mid T)$ and $r=\dim_{\mathbb F_2}\operatorname{span}\{t_i\}$. A whole-row sign flip preserves the absolute permanent, so one may choose either orientation of each cut before evaluating its rank.

**Three consequences.**

1. At $n=2^k$, $k\ge2$, an odd total Hamming weight of the $t_i$ implies $q_n(T)=0$. Exactly half of all uniform profiles satisfy this sufficient condition.
2. At $n=2^{k+1}-2$, $k\ge2$, suppose every $t_i$ equals either zero or a fixed vector $t$. Let $l$ count the occurrences of $t$ when $t\ne0$, and take $l=0$ if $t=0$. If $l\operatorname{wt}(t)$ is even, then $q_n(T)=0$. In particular, for a single common cut with even class sizes, every sign completion has nonzero permanent.
3. Let $n=2^{k+1}-1-2^a$ with $1\le a<k$. If $2r+1<2^a$, every completion satisfies $v_2(\operatorname{per}A)=n-k$, so $q_n(T)=0$. The case $a=k-1$ gives $n=3\cdot2^{k-1}-1$ and allows ranks up to a threshold asymptotic to $n/6$.

**Proof.** Write $A=J-2B$ and let $M_j(B)$ count size-$j$ matchings among its one entries, with $M_0=1$. Expansion gives $\operatorname{per}A=\sum_j(-2)^j(n-j)!M_j(B)$, since a size-$j$ matching extends to $(n-j)!$ permutations. Its coefficient has 2-adic valuation $n-s_2(n-j)$, where $s_2$ denotes binary digit sum.

Work in $R=\mathbb F_2[X_1,\ldots,X_n]/(X_1^2,\ldots,X_n^2)$ and set $L_v=\sum_jv_jX_j$. The sum of degree-$j$ coefficients of $\prod_{\text{rows }v}(1+L_v)$ is $M_j(B)\bmod2$. Squared variables remove repeated column choices. A row pair contributes $1+L_{t_i}+L_{u_i}L_{t_i}$, since $L_{u_i}^2=0$. Products of more than $r$ factors $L_{t_i}$ vanish upon expansion in a basis of their span, because each term repeats a basis element. Therefore $M_j(B)$ is even whenever $j>2r+(n\bmod2)$. At even order $M_1\bmod2$ is the parity of $\sum_i\operatorname{wt}(t_i)$.

At $n=2^k$ only $j=1$ maximizes $s_2(n-j)$, giving the first claim. At $n=2^{k+1}-2$ the maximizers are $j=2^b-1$ for $0\le b\le k$. With $r\le1$ the normalized lowest bit reduces to $M_0+M_1=1+l\operatorname{wt}(t)\pmod2$. Finally, at the odd dimensions in claim 3 the maximizers are $j=2^b-2^a$ for $a\le b\le k$. Every positive one is at least $2^a>2r+1$, leaving only $M_0=1$.

These are exact zero probabilities on the stated fibers. The remaining profiles still enter the average in Vu’s conjecture. In particular the rank restriction in the third claim selects a rare part of the uniform ensemble.
