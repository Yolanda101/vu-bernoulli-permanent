# 近均值条件下的抵消筛 / A cancellation sieve on near-mean fibers

## 中文

固定 $n=2^k+1$、$k\ge3$，令 $m=(n-1)/2$，$\nu=n-k$。把符号 $+1,-1$ 分别记作比特 $0,1$。第 $i$ 个行对写成 $u_i,u_i+t_i$，未配对的最后一行记为 $z$。给定 $T=(t_i)$ 后，各 $u_i,z$ 的比特仍独立均匀。$L$ 为行对的存活分配数，$F=4^mL/n!$；其均值为 1。

**定理。** 每个满足 $F\le e^{n/5}$ 的 $T$ 都有一列 $j$，即使固定其余各列的所有剩余符号，也有以下结论。设 $Y=\operatorname{per}(A)/2^\nu$。存在由 $T,j$ 决定的整数 $b>n/4096$，对所有 $h\ge1$ 及剩余类 $r$ 有
$$
 \left|\Pr(Y\equiv r\bmod 2^h)-2^{-h}\right|
 \le (1-2^{-h})\cos(\pi/2^h)^b,\qquad
 \sup_x\Pr(\operatorname{per}A=x)\le 2^{-b}\binom b{\lfloor b/2\rfloor}. \tag{1}
$$
特别地，所有近均值剖面均有 $q(T)=O(n^{-1/2})$。若 $h\le(1/2-\varepsilon)\log_2 n$，每个剩余类的概率与 $2^{-h}$ 的绝对误差至多 $e^{-c n^{2\varepsilon}}$。取 $h=1$ 时等概率是精确的。这里估计的是给定剖面的实际抵消。其量级仍达不到 Vu 猜想所需的平均上界。

**最低比特及整列系数。** 对负号指示矩阵 $D$，令 $M_s$ 数其 $s$ 个 1 组成的部分匹配。由行列展开，
$$
 \operatorname{per}A=\sum_s(-2)^s(n-s)!\,M_s,\qquad
 v_2(2^s(n-s)!)=n-s_2(n-s).
$$
$s_2$ 为二进制数位和。在 $[0,2^k+1]$ 中恰有 $2^k-1$ 的数位和等于 $k$，所以 $Y$ 为整数，且 $Y\bmod 2=M_2\bmod 2$。在 $\mathbb F_2[X_1,\ldots,X_n]/(X_1^2,\ldots,X_n^2)$ 中记 $L_a=\sum_j a_jX_j$。$M_2\bmod2$ 是下式所有二次项的系数和
$$
 (1+L_z)\prod_i(1+L_{t_i}+L_{u_i}L_{t_i}).
$$
因而这个比特关于全部自由比特是仿射的。$u_{ij}$ 的系数为 $c_{ij}=t_{ij}+\sum_{\ell}t_{i\ell}$，$z_j$ 的系数为 $\sum_i c_{ij}$，两式均在 $\mathbb F_2$ 中计算。

令 $w_j=\#\{i:c_{ij}=1\}$，$b_j=w_j+(w_j\bmod2)$。固定 $j$ 之外各列。永久式关于第 $j$ 列的自由符号是线性的。改以比特为自变量，整数 $Y$ 写成 $C+\sum_a B_ax_a$；取单输入为 1 与全零输入作差可见 $B_a$ 为整数。最低比特公式表明恰有 $b_j$ 个 $B_a$ 为奇数。模 $2^h$ 的任一非平凡傅里叶字符，在每个奇系数上都给出绝对值至多 $\cos(\pi/2^h)$ 的因子；傅里叶反演即给出 (1) 第一式。对这 $b_j$ 个非零系数，可用 $x_a\mapsto1-x_a$ 使权重为正；固定和的子集构成反链。Sperner 定理给出 (1) 第二式，再对被固定的其他变量取平均。[Erdős–Littlewood–Offord 不等式](https://annals.math.princeton.edu/wp-content/uploads/annals-v169-n2-p06.pdf)

**从存活项数找到一列。** 取 $\delta=1/4096$，反设每列 $w_j\le\delta n$。用 $c_i$ 表示第 $i$ 行比值的二分割；$c_i$ 与 $t_i$ 只差一个整体符号。每个行对仅允许使用该分割中较多的一类。初取 1 为禁用类，将超过半数列为 1 的行组翻转，使每行至多禁用 $n/2$ 列。初始 1 的总数至多 $\delta n^2$，故最多 $2\delta n$ 个行组翻转。将每个行组复制为两行、末行全允许，则每列禁用至多 $6\delta n$ 个位置，禁用位置总数至多 $2\delta n^2$。

先为禁用位置超过 $\sqrt\delta n$ 的行分配随机排列中的列。这样的行至多有 $t=2\sqrt\delta n$ 个；每次选到允许列的概率至少是 $1/3$。余下 $N\ge n-2\sqrt\delta n$ 行、列的禁用度均至多 $D_0=\sqrt\delta n$。在避开一部分禁用位置的均匀排列中，对一个待排除的位置 $(a,b)$，条件命中概率至多 $1/(N-2D_0)$。事实上，对任一个命中排列，可将第 $a$ 行的像与至少 $N-1-2D_0$ 个其他行的像交换，同时避开先前限制；每个交换结果通过定位列 $b$ 有唯一逆像。逐个排除至多 $ND_0$ 个禁用位置，余下成功率至少 $(1-2/n)^{ND_0}\ge e^{-4\sqrt\delta n}$。于是均匀排列给出可行分配的概率至少 $e^{-(4+2\log3)\sqrt\delta n}$。该概率等于 $F/2^m$，所以 $F\ge2^m e^{-(4+2\log3)\sqrt\delta n}> e^{n/5}$，矛盾。由此某列满足 $b_j\ge w_j>\delta n$。

## English

Take $n=2^k+1$, $k\ge3$, $m=(n-1)/2$, $\nu=n-k$. Encode signs by bits, and write the two rows in pair $i$ as $u_i,u_i+t_i$ over $\mathbb F_2$, with one extra row $z$. Conditional on $T=(t_i)$ all free bits remain independent and uniform. Let $F=4^mL/n!$ be the feasible-allocation count divided by its mean.

**Theorem.** Every $T$ with $F\le e^{n/5}$ has a column such that, even after fixing every other free column, (1) holds for $Y=\operatorname{per}(A)/2^\nu$ and an integer $b>n/4096$. Consequently all near-mean fibers obey the pointwise estimate $q(T)=O(n^{-1/2})$. For $h\le(1/2-\varepsilon)\log_2 n$ the discrepancy of each low-bit residue from $2^{-h}$ is at most $\exp(-cn^{2\varepsilon})$. This gives an exact-atom bound and a congruence estimate on this subsequence. An estimate on the average at Vu's scale remains open.

**Bit calculation.** Let $D$ encode the negative entries of $A$, and let $M_s$ count its $s$-edge matchings. The coefficient of $M_s$ in the expansion is $(-2)^s(n-s)!$, of valuation $n-s_2(n-s)$, where $s_2$ is binary digit sum. Only $s=2$ attains $n-k$, so $Y$ is an integer with lowest bit $M_2\bmod2$. In the binary commutative square-zero algebra on the column variables $X_j$, put $L_a=\sum_j a_jX_j$. The sum of degree-two coefficients in $(1+L_z)\prod_i(1+L_{t_i}+L_{u_i}L_{t_i})$ is $M_2\bmod2$. Hence this bit is affine in the free bits, with coefficients $c_{ij}=t_{ij}+\sum_\ell t_{i\ell}$ for $u_{ij}$ and $\sum_i c_{ij}$ for $z_j$.

With $w_j=\#\{i:c_{ij}=1\}$ set $b_j=w_j+(w_j\bmod2)$. Conditional on all other columns, column multilinearity writes $Y=C+\sum_a B_a x_a$ with $x_a$ independent uniform bits. The coefficients are integers by taking one-bit differences; exactly $b_j$ of them are odd by the preceding identity. At every nontrivial frequency modulo $2^h$ each odd coefficient gives a Fourier factor of magnitude at most $\cos(\pi/2^h)$. Inversion proves the residue estimate in (1). Complementing individual bits makes the $b_j$ nonzero weights positive. The subsets with a fixed weighted sum form an antichain, giving the point-mass bound by Sperner's theorem after conditioning on the remaining coordinates.

**Finding a column deterministically.** Suppose all $w_j\le\delta n$, with $\delta=1/4096$. In each group keep only its larger sign class. To describe forbidden entries, initially forbid the ones of $c_i$ and flip rows with more than $n/2$ ones. These rows differ from $t_i$ only by a constant bit, so the cuts are correct. At most $2\delta n$ rows are flipped, because the initial total number of ones is at most $\delta n^2$. Duplicate each group and append one unrestricted row. There are at most $2\delta n^2$ forbidden entries, at most $n/2$ per row and $6\delta n$ per column.

First expose the images of the at most $2\sqrt\delta n$ rows containing more than $\sqrt\delta n$ forbidden entries in a uniform permutation. Each has conditional success probability at least $1/3$. In the remaining $N\ge n-2\sqrt\delta n$ square the maximum forbidden degree is $D_0=\sqrt\delta n$. Conditional on avoiding any previously listed forbidden entries, the probability of hitting the next forbidden entry $(a,b)$ is at most $1/(N-2D_0)$. Indeed, from a hitting permutation one can swap the image of $a$ with at least $N-1-2D_0$ other images while avoiding all previous restrictions. Each image permutation has a unique inverse obtained by locating $b$. Success over at most $ND_0$ exclusions thus has probability at least $(1-2/n)^{ND_0}\ge e^{-4\sqrt\delta n}$. Every permutation passing these tests survives. Therefore $F\ge2^m e^{-(4+2\log3)\sqrt\delta n}>e^{n/5}$ for $n\ge9$, a contradiction.

**一个精确整除概率 / An exact divisibility probability.** 对任一含非恒定行的 $T$，至少一个 $c_{ij}$ 为 1，故 $Y$ 的最低比特严格均匀。若各 $t_i$ 都是常向量，把行对的第二行翻转至 $t_i=0$ 只改变永久式的整体符号；此时上面的系数积退化为 $1+L_z$，故 $Y$ 总为偶数。Consequently the unconditional first additional divisibility probability, including the exceptional profiles, is exactly
$$
\Pr(2^{\nu+1}\mid\operatorname{per}A)=\tfrac12\big(1+2^{-m(n-1)}\big).
$$
The factor $2^{-m(n-1)}$ is the probability that all $m$ ratio rows are constant. On every other profile the parity of $Y$ is exactly fair, since at least one coefficient $c_{ij}$ is nonzero. On the exceptional profiles row sign switches allow all $t_i=0$, for which the degree-two matching parity vanishes.

## 偶数阶的三次匹配判据 / The cubic matching test at even order

设 $n=2^k+2$，$k\ge3$，$m=n/2$，$\nu=n-k$，$Y=\operatorname{per}A/2^\nu$。记 $v=\sum_i t_i$，$s_x=\sum_j x_j\bmod2$，$\mathbf1$ 为全一向量。这时 $Y\bmod2=M_3\bmod2$。这是自由比特的仿射函数，$u_{ij}$ 的系数为向量 $B_v(t_i)$ 的第 $j$ 项，其中
$$
 B_v(t)=s_vt+s_t v+(s_v s_t+t\cdot v)\mathbf1.
$$
记 $D$ 为所有这些系数均为零的事件。它有精确概率
$$
 d_n=2^{2-n}-2^{3-2n}+2^{-1-(m-1)(n-2)}.
$$
$D$ 上 $Y$ 恒为偶数，其余剖面上 $Y$ 恰以各半概率取奇偶值。因此 $\Pr(2^{\nu+1}\mid\operatorname{per}A)=(1+d_n)/2$。例如十阶此概率为 $8623423489/17179869184$。

**证明。** 唯一达到最小系数赋值的匹配大小为 3。在平方零代数的三次项中，与 $u_i$ 有关的部分为 $L_{u_i}L_{t_i}L_v$。删去第 $j$ 个位置，求两个剩余位置互异的系数和，得到上式 $B_v$。给定 $v$ 后前 $m-1$ 行仍独立均匀，$B_v(v)=0$ 故最后一行没有额外约束。奇 $v$ 的核是 $\langle v,\mathbf1\rangle$；非平凡偶 $v\notin\{0,\mathbf1\}$ 的核为 $\langle v,\mathbf1\rangle^\perp$；$v=0,\mathbf1$ 时核为全空间。对应的条件概率为 $2^{-(m-1)(n-2)}$、$2^{-2(m-1)}$ 和 $1$，加权得 $d_n$。

在 $D$ 上令全部 $u_i=0$ 可求常数项。对三行 $a,b,c$，$L_aL_bL_c$ 的系数和为 $s_as_bs_c+s_a(b\cdot c)+s_b(a\cdot c)+s_c(a\cdot b)$，由排除重合位置得出。奇 $v$ 情形行空间秩至多 2，所有三次积消失。非平凡偶 $v$ 情形各行重量为偶数。若 $v=0,\mathbf1$，设奇行有 $w$ 个，其和为 $x$。常数项为 $\binom w3+x\cdot(v+x)=0\bmod2$，因为 $w$ 为偶数且 $s_x=0$。

令 $b_j$ 为第 $j$ 列为 1 的系数数目。式 (1) 仍对各列的 $b_j$ 成立。对于均匀 $T$，除去概率 $e^{-\Omega(n)}$ 的剖面，$\max_j b_j\ge (m-1)/3$。若条件为 $v$ 奇数，例外概率更小，为 $e^{-\Omega(n^2)}$。因而相应的逐剖面 $O(n^{-1/2})$ 点概率界也适用于中心窗口中除这些例外外的剖面。偶数阶尚未证明前文奇数阶的无例外结论。

**English.** For $n=2^k+2$ only the size-three matching coefficient has minimal valuation $\nu$. In the square-zero algebra the degree-three terms involving $u_i$ comprise $L_{u_i}L_{t_i}L_v$. Summing coefficients with three distinct positions gives the linear map $B_v$ above. Conditional on $v$, the first $m-1$ ratio rows are independent and the final one imposes no extra condition since $B_v(v)=0$. Its kernel is the span of $v,\mathbf1$ for odd $v$, their orthogonal complement for nonconstant even $v$, and the whole space for $v=0,\mathbf1$. These cases have weights $1/2$, $1/2-2^{1-n}$ and $2^{1-n}$, giving the stated exceptional probability $d_n$.

The constant bit on an exceptional fiber is zero. Odd $v$ forces rank at most two. Nonconstant even $v$ forces every row to have even weight, making the displayed cubic contraction zero. For $v=0,\mathbf1$, the number $w$ of odd rows is even, and their sum $x$ has even weight. The triple parity products sum to $\binom w3=0\bmod2$ and the dot-product terms sum to $x\cdot(v+x)=0$. This proves the exact unconditional divisibility probability.

The column argument for (1) applies with $b_j=\#\{i:(B_v(t_i))_j=1\}$. To see how often some $b_j$ is large, choose independent coordinate positions of the image of $B_v$. The column sums over the first $m-1$ binary rows at those positions each have the $\mathrm{Bin}(m-1,1/2)$ distribution, independently across the chosen positions. For odd $v$ there are $n-2$ such positions, and for nonconstant even $v$ there are two. Chernoff's bound therefore gives probability $e^{-\Omega(n^2)}$ and $e^{-\Omega(n)}$, respectively, that $\max_j b_j<(m-1)/3$. The two constant choices of $v$ together have probability $2^{1-n}$.

**整数检验 / Checks.** At each of $n=10,18$ the column-cofactor integer recurrence below was run for six profiles, with generic rows at $v=1$ and $v=3$ (integer bit masks), rows in the indicated kernel for each of these $v$, and unrestricted rows conditioned on each constant $v$. For the two generic profiles, exactly 16 of 32 column settings at order ten and 256 of 512 at order eighteen gave odd $Y$. Every column setting for the other four profiles gave even $Y$. The parity of every individual scaled column coefficient agreed with $B_v(t_i)$. For the generic cases one can reproduce the inputs using Python's `Random(20*n+s)`, where $s=3,5$ respectively: draw $m$ successive `getrandbits(n)` ratio masks, replace the last to obtain the required XOR, then draw $m$ free row masks and take the first column maximizing $b_j$.

## 存活项数的中心窗口 / The central window for the count

对所有阶数，$\sqrt n(F-1)\Rightarrow N(0,1)$。因此定理覆盖任意固定的正高斯质量中心窗口，而其中的算术筛不要求概率意义下的典型性。在相邻子序列 $n=2^k$ 上，总比特奇偶性为奇数时 $q(T)=0$。在 $\sqrt n(F-1)\in[a,b]$ 的每个固定窗口 $a<b$ 中，该判据仍渐近覆盖一半的剖面。[二次幂阶数的奇偶判据](./dyadic_fibers.md)

Here is the variance calculation and the limit argument. Write $S_i=\sum_j(-1)^{t_{ij}}$ and $(n)_r=n!/(n-r)!$. In the Walsh expansion of $F$ each choice of $s$ groups and disjoint unordered pairs of columns has coefficient $2^s/(n)_{2s}$. Hence
$$
 F=1+\sum_i\frac{S_i^2-n}{n(n-1)}+R,\qquad
 \mathbb E R^2=\sum_{s=2}^m\binom ms\frac{2^s}{(n)_{2s}}=O(n^{-2}).
$$
The first remainder term is $O(n^{-2})$; the ratio of successive terms, $2(m-s)/[(s+1)(n-2s)(n-2s-1)]$, is $O(1/n)$ uniformly over $2\le s<m$ (cancel the factor $2(m-s)$ with either $n-2s$ or $n-2s-1$). Each independent $S_i^2-n$ has variance $2n(n-1)$ and absolute third moment $O(n^3)$, by expanding the sixth moment of a sign sum. The Lyapunov central limit theorem therefore gives $\sqrt n(F-1)\Rightarrow N(0,1)$. Removing one row from the leading sum changes this statistic by $o_P(1)$. The total parity of all raw bits is fair and independent of the retained rows. It follows that the limiting normal variable is independent of that parity. At $n=2^k$, the odd-parity zero-exclusion criterion consequently covers asymptotically one half of any fixed positive-mass central window. This conclusion counts profiles meeting the particular criterion. [Walsh expansion](./energy_tail_elementary.md) · [Dyadic nonvanishing test](./dyadic_fibers.md)

## 整数核验 / Integer checks

以下核对固定的 $T$ 及第 2 列以外的自由符号。第 1 列取掩码最低位，1 表示负号。英文记法中，$U$ 的末个掩码是未配对行，以下 $U$ 的第 2 列位被遍历时覆盖。Each row mask uses bit zero for column one. The last free mask is the unpaired row; the second-column bits in the free masks are overwritten by enumeration.

| $n$ | $L$ | $F$ | 奇系数个数 / Odd weights | 各模 4 余类计数 / Counts of residues 0,1,2,3 of $Y$ | 精确零点 / Zeros in this column exposure |
|---|---:|---:|---:|---|---|
| 9 | 1464 | $976/945$ | 4 | 8, 8, 8, 8 | 4/32 |
| 17 | 5429497088 | $10858994176/10854718875$ | 8 | 144, 128, 112, 128 | 0/512 |

- $n=9$: $T=(208,150,66,73)$, $U=(241,164,356,119,57)$.
- $n=17$: $T=(29973,104784,81644,125945,75592,84894,37519,82871)$, $U=(80475,60257,108234,120199,93337,39568,27440,127771,29017)$.

For a direct integer check, delete column 2. For each row subset $S$ of size $r\le n-1$, compute its permanent on the first $r$ remaining columns by
$P(\varnothing)=1$, $P(S)=\sum_{i\in S}A_{i,j_r}P(S\setminus\{i\})$, with $j_r$ the $r$th remaining column. Expand along column 2 and divide its signed coefficients by $2^{\nu-1}$. The resulting integer coefficient lists are $(-9,3,3,-1,-10)$ and $(1316,-1571,-161,721,1511,781,-485,-149,-1267)$ respectively. Thus $Y$ is half the signed sum of the displayed list. Enumerating its $2^{m+1}$ sign choices gives the table. Count $L$ separately by successively choosing allowed unordered pairs from the unused columns; at one remaining column the terminal count is 1. 表中零点分母只覆盖指定一列的剩余符号，不代表整个剖面的零点概率。
