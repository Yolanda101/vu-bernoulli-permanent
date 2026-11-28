# 近均值样本中的二进制抵消检验 / A two-bit cancellation test near the mean

## 中文

设 $n=2^k$、$k\ge2$、$m=n/2$。用负号的指示变量把第 $i$ 对符号行写成 $u_i,u_i+t_i\in\mathbb F_2^n$。记 $T=(t_i)$，行奇偶性为 $r_i=\operatorname{wt}(t_i)\bmod2$，$R=\sum_i r_i\bmod2$。令 $Y=\operatorname{per}(A)/2^{n-k}$。若 $L$ 为此配对中的可行分配数，则 $F=4^mL/n!$ 是其相对均值。

**结论。** 每个固定 $T$ 上都有 $Y\equiv R\pmod2$。若 $r_i$ 中既有 0 又有 1，或全一向量 $\mathbf1_m$ 不属于 $T$ 的列空间，则 $Y\bmod4$ 的两个可能取值 $R,R+2$ 各有概率 $1/2$。特别地，$R=1$ 时永久式必非零，$R=0$ 且满足上述条件时，恰有一半自由符号通过第二位的整除检验。通过此检验后是否真的为零仍取决于更高位。

**证明。** 令 $B$ 为完整矩阵的负号指示矩阵，$M_j$ 为其中 $j$ 个 1 互不同行、不同列的取法数。匹配展开给出
$$
\operatorname{per}A=\sum_{j=0}^n(-2)^j(n-j)!\,M_j,\qquad
v_2(2^j(n-j)!)=n-s_2(n-j).
$$
$s_2$ 为二进制数位和。$n-1$ 是 $[0,n]$ 中唯一有 $k$ 个 1 的整数，所以除以 $2^{n-k}$ 后只有 $M_1$ 的系数为奇数，其他 $M_j$ 的系数均为偶数。

所有 $M_j\bmod2$ 均由每列的奇偶性和列间二元内积决定。为证此事，固定 $j$ 列，将向行的单射计数在集合划分格上作容斥。大小为 $s$ 的块，其 Möbius 因子为 $(-1)^{s-1}(s-1)!$。模 2 后仅单点和二元块留下。单点贡献列奇偶性，二元块贡献两列的二元内积。等价地，可以用排列的循环展开作符号消去：对给定的行选择，循环都须落在同一行的列中；在每个重合行类上，置换符号之和只在类大小至多为一时非零。

在配对纤维内，列奇偶性固定为 $\sum_i t_{ij}\bmod2$。列 Gram 矩阵为 $T^\top T+U^\top T+T^\top U$。取 $U'=U+D$。若 $T^\top D+D^\top T=0$，列 Gram 矩阵保持，因而所有 $M_j\bmod2$ 保持。另一方面，
$$
M_1=\sum_{ij}t_{ij}+2\sum_{t_{ij}=0}u_{ij}
$$
是整数恒等式，其中比特在右侧取值于 $\{0,1\}$。故 $(M_1'-M_1)/2\bmod2=\sum_{ij}(1+t_{ij})D_{ij}$。只要后者为 1，这个平移就把 $Y$ 改变 $2\bmod4$，并且保持 $T$ 及 $F$。

若 $r_a\ne r_b$，令 $D_a=t_b,D_b=t_a$、其余行为零。两个对称外积互相消去，故 Gram 不变；上式给出 $r_a+r_b=1$。若 $\mathbf1_m\notin\operatorname{im}T$，存在 $z\in\ker T^\top$ 满足 $z\cdot\mathbf1_m=1$；任选一列令其 $D$ 值为 $z$，其余列为零，亦得到所需平移。平移是自由符号上的保测对合，故两个剩余类等概率。

**近均值所占比例。** 每个固定的行奇偶向量 $r$ 下，只要 $2s<n$，恰有 $\mathbb E(F^s\mid r)=\mathbb EF^s$。事实上，$F$ 是对均匀列排列 $\pi$ 的平均 $\mathbb E_\pi\prod_i(1+T^{\pm}_{i,\pi(2i-1)}T^{\pm}_{i,\pi(2i)})$，此处 $T^{\pm}=(-1)^T$。$s$ 次幂的每个项在每行只看至多 $2s$ 个符号，所以看不到该行的全部符号之积。$n\ge8$ 时，一阶矩为 1，二阶矩由两条随机分配在指定行组中分到相同列对得到
$$
\mathbb E(F^2\mid r)=\sum_{h=0}^m\binom mh\frac{2^h}{(n)_{2h}}
=1+\frac1{n-1}+O(n^{-2}).
$$
$(n)_s$ 为下降阶乘。第 $h+1$ 项与第 $h$ 项之比为 $1/[(h+1)(n-2h-1)]\le1/m$。因而对任意 $\varepsilon_n$ 满足 $n\varepsilon_n^2\to\infty$，切比雪夫不等式给出 $\Pr(|F-1|>\varepsilon_n\mid r)=o(1)$，且对 $r$ 一致。混合奇偶的充分条件覆盖 $1-2^{1-m}$ 的原始 $T$。令 $E=\{|F-1|\le\varepsilon_n\}$，由上述精确两位检验可得 $\Pr(Y\equiv0\pmod4\mid E)=1/4+o(1)$；不加 $E$ 时与 $1/4$ 的差至多 $2^{-m}$。这些是整除概率，不能代替永久式的零点概率。

## English

Let $n=2^k$, $k\ge2$, $m=n/2$. Encode sign rows by their negative-entry bits, so pair $i$ is $u_i,u_i+t_i$ over $\mathbb F_2$. Fix $T=(t_i)$, put $r_i=\operatorname{wt}(t_i)\bmod2$, $R=\sum_i r_i\bmod2$, and $Y=\operatorname{per}A/2^{n-k}$. Write $F=4^mL/n!$, the feasible-allocation count divided by its mean.

**Result.** $Y\equiv R\bmod2$ in every fiber. If the $r_i$ take both values or $\mathbf1_m\notin\operatorname{im}T$, the two residues $R,R+2\bmod4$ have probabilities exactly $1/2$ each. For $R=1$ the permanent is nonzero. For $R=0$ in the stated fibers, exactly half the residual inputs satisfy the next divisibility condition.

**Proof.** For the full negative-indicator matrix $B$, the rook expansion has coefficients $(-2)^j(n-j)!$ of 2-adic valuation $n-s_2(n-j)$, where $s_2$ denotes binary digit sum. Only $j=1$ has valuation $n-k$. The parities of all rook counts $M_j$ depend only on column parities and pairwise dot products over $\mathbb F_2$. Indeed, on each fixed set of $j$ columns, expand the count of injective row choices by Möbius inversion over set partitions. A block of size $s$ has factor $(-1)^{s-1}(s-1)!$, which vanishes modulo two for $s\ge3$. Singletons supply column parities and pairs supply dot products. Alternatively, the block factor counts the signed cyclic permutations of the block: for an arbitrary row assignment, the sum of permutation signs over each repeated row class is zero unless the class has size one.

Column parities are fixed. The column Gram matrix equals $T^\top T+U^\top T+T^\top U$. Therefore $U\mapsto U+D$ preserves all the rook parities whenever $T^\top D+D^\top T=0$. In ordinary integer notation $M_1=\sum t_{ij}+2\sum_{t_{ij}=0}u_{ij}$. Its change divided by two is $\sum(1+t_{ij})D_{ij}\bmod2$. A value of one toggles $Y$ by two modulo four, because its other rook coefficients are even. For $r_a\ne r_b$ set $D_a=t_b$, $D_b=t_a$, leaving all other rows zero. The Gram change is zero and the functional equals $r_a+r_b=1$. If $\mathbf1_m\notin\operatorname{im}T$, choose $z\in\ker T^\top$ of odd weight and take a single nonzero column of $D$ equal to $z$. Either translation is a measure-preserving involution within the fixed fiber and keeps $F$ unchanged.

**Central regime.** Conditioning on any parity vector $r$ preserves every moment $\mathbb EF^s$ with $2s<n$. In the uniform-permutation representation of $F$ given above, each term of the $s$th power inspects at most $2s$ entries per row. For $n\ge8$ the second moment therefore has the same exact sum displayed in the Chinese section: for two independent allocations each common pair in the same row group doubles the expectation; expand the product over subsets of common pairs. It follows that $\mathbb E(F\mid r)=1$ and $\operatorname{Var}(F\mid r)=1/(n-1)+O(n^{-2})$ uniformly in $r$. If $E=\{|F-1|\le\varepsilon_n\}$ with $n\varepsilon_n^2\to\infty$, Chebyshev gives $\Pr(E^c\mid r)=o(1)$ uniformly. The total parity is even with probability $1/2$ and the probability that all $r_i$ agree is $2^{1-m}$. Consequently $\Pr(Y\equiv0\bmod4\mid E)=1/4+o(1)$. Without the central restriction the error from $1/4$ is at most $2^{-m}$. Counting the zeros among the inputs passing both bits remains an additional problem.

**Integer check / 整数核验。** For a direct subset-DP check at each of $n=4,8,16$, 96 independent pseudorandom mixed-parity profiles and corresponding free signs were tested (one MT19937 stream, seed 731901). Exact integer permanents before and after the specified row translation differed by $2^{n-k+1}$ modulo $2^{n-k+2}$ in all 288 cases. The proof above covers every admissible input.

## 增长个数的低位 / A growing number of low bits

**中文。** 对 $n=2^k$，存在一组概率至少为 $1-ne^{-m/16}$ 的 $T$，以下结论在这组 $T$ 上同时适用于所有列及所有二次幂模数 $4\le M\le\sqrt n$。对每个 $a\equiv R\bmod2$，
$$
\left|\frac M2\Pr(Y\equiv a\bmod M\mid T)-1\right|
\le C e^{-c n/M^2}+C M e^{-m/16},
$$
其中 $c,C>0$ 为绝对常数。因此对任意 $M=o(\sqrt n)$，所有允许的剩余类的条件概率为 $(2/M)(1+o(1))$。此结论也覆盖近均值事件 $|F-1|\le\varepsilon_n$ 内除条件概率 $O(ne^{-m/16})$ 以外的 $T$，只要 $n\varepsilon_n^2\to\infty$。与前面的两位精确配平相比，这个估计允许位数随阶数增长，但有显式的误差。

固定一列 $j$，先暴露其余整列。删去列 $j$ 与行 $\ell$ 所得的每个余子式永久式，均为 $2^{n-1-k}$ 乘奇数 $b_\ell$。这是因为在 $2^k-1$ 阶的匹配展开中，只有常数项的阶乘系数取到了最低二进赋值。沿列 $j$ 展开即得
$$
Y=\sum_{i=1}^m \epsilon_i C_i,\qquad
C_i=\frac{b_{2i-1}+(-1)^{t_{ij}}b_{2i}}2,
$$
其中 $\epsilon_i$ 是该列各行对第一项的符号。给定其余列，该列未暴露的 $t_{ij}$ 独立均匀。两种 $C_i$ 相差奇数，故奇系数的个数 $h$ 恰服从 $\operatorname{Bin}(m,1/2)$。Hoeffding 不等式给出 $\Pr(h<m/4)\le e^{-m/8}$。再按完整 $T$ 取条件概率，Markov 不等式给出除至多 $e^{-m/16}$ 的 $T$ 以外，$\Pr(h<m/4\mid T)\le e^{-m/16}$。对所有列取并集即可。这里不要求各列的例外事件独立。

固定其余列和 $T$ 后，$\epsilon_i$ 仍为独立均匀符号。模 $M$ 的傅里叶反演中，频率 0 和 $M/2$ 对可取的 $a$ 合计贡献 $2/M$。对其余频率集合 $D_M$，保留 $h$ 个奇系数。每个奇数乘子都置换 $D_M$，因此 Hölder 不等式给出
$$
\sum_{t\in D_M}\prod_{i:C_i\ {\rm odd}}|\cos(2\pi t C_i/M)|
\le \sum_{t\in D_M}|\cos(2\pi t/M)|^h
\le C\sum_{\ell\ge1}\exp(-c h\,\ell^2/M^2).
$$
最后一步按到 $\{0,M/2\}$ 的循环距离分组。在 $h\ge m/4$ 且 $M\le\sqrt n$ 时，右侧至多为 $C e^{-c' n/M^2}$。再对其余列取条件平均，并给坏事件使用平凡概率上界，即得结论。零点要求所有更高位也为零，所证的低位混合只给出必要条件的概率。

**English.** For $n=2^k$ there is a set of profiles of probability at least $1-ne^{-m/16}$ on which the following holds for every choice of exposed column and every power of two $4\le M\le\sqrt n$. Uniformly for $a\equiv R\bmod2$,
$$
\left|\frac M2\Pr(Y\equiv a\bmod M\mid T)-1\right|
\le C e^{-c n/M^2}+C M e^{-m/16}.
$$
Thus every compatible residue has probability $(2/M)(1+o(1))$ for $M=o(\sqrt n)$. Restriction to $|F-1|\le\varepsilon_n$ with $n\varepsilon_n^2\to\infty$ preserves the exceptional-probability order $O(ne^{-m/16})$.

Expose all original columns except $j$. Every permanental cofactor from column $j$ is $2^{n-1-k}b_\ell$ with odd $b_\ell$, since at order $2^k-1$ only the constant factorial coefficient has minimum valuation in the rook expansion. The column expansion gives the signed sum with coefficients $C_i$ displayed above. Conditional on the exposed columns, the new independent uniform ratios switch each $C_i$ between opposite parities. The number $h$ of odd coefficients is exactly binomial with parameters $m,1/2$, so $\Pr(h<m/4)\le e^{-m/8}$. By Markov, $\Pr(h<m/4\mid T)\le e^{-m/16}$ except for profiles of mass at most $e^{-m/16}$. A union bound allows all columns.

Conditional on the other columns and the full $T$, the signs multiplying the $C_i$ remain independent. In Fourier inversion the trivial and parity characters give $2/M$ at each compatible residue. Every odd coefficient permutes the remaining frequencies under multiplication modulo $M$. Applying Hölder to the product of their absolute cosines gives the sum of the $h$th powers of the untwisted cosines, as displayed above. Grouping frequencies by their distance to the trivial and parity characters bounds this by $C e^{-c'n/M^2}$ when $h\ge m/4$ and $M\le\sqrt n$. Divide by $M$, then average over exposed columns at fixed $T$, allowing the exceptional conditional probability already bounded. This establishes equidistribution at the stated moduli; the exact zero event requires more digits than this argument controls.

An additional integer subset-DP check used 16 pseudorandom prefixes at each of $n=8,16$ (MT19937 seed 198773). It verified that every normalized cofactor was odd, counted the binomial parity histogram over all last-column ratios, and enumerated all residual column signs to compare with the finite Fourier bound at $M=4,8,16$ whenever $h>0$.
