# 存活项数的二进制余数 / A dyadic residue of the surviving count

## 中文

设 $n=2^k$、$k\ge2$，按固定配对把 $n$ 行分成 $m=n/2$ 组。$T_{ij}$ 为第 $i$ 组两行在第 $j$ 列的符号乘积，$L$ 为各组均分到同号列对的分配数。若 $A$ 的元素为任意符号，则
$$
\frac{L}{2^{m-k}}\equiv
\frac{\operatorname{per} A}{2^{n-k}}\equiv
\#\{(i,j):T_{ij}=-1\}\pmod 2. \tag{1}
$$
因此只给出 $L$ 也能排除抵消：凡 $L\equiv2^{m-k}\pmod {2^{m-k+1}}$，每种剩余符号取法的永久式都非零。对独立均匀的符号矩阵，恰有一半比值剖面落在这个余数类。这里的“一半”是对所有剖面计数；中心窗口内的比例须另算。这个判据只单向排除零点。

**存活项数的整除性。** 先允许 $h$ 组配对和 $\tau\in\{0,1\}$ 行未配对，$N=2h+\tau$。对任意比值剖面，其存活项数 $L_{h,\tau}$ 满足
$$
2^{h+\tau-\lfloor\log_2(N+1)\rfloor}\mid L_{h,\tau}. \tag{2}
$$
在整数环 $\mathbb Z[x_1,\ldots,x_N]/(x_1^2,\ldots,x_N^2)$ 中取 $E=\sum_jx_j$，令 $W_i$ 为第 $i$ 组负号列对应变量之和。同色无序列对的生成多项式为
$$Q_i=E^2/2-EW_i+W_i^2.$$
$E^2/2$ 的每个无序列对系数均为 1。$L_{h,\tau}$ 是 $E^\tau\prod_i Q_i$ 的满次数单项式系数。设展开中分别取三类因子 $a,b,c$ 次，$a+b+c=h$。对任意变量子集之和 $W$，$W^r$ 的所有系数均被 $r!$ 整除。因此该项的系数至少含有
$$v_2((2a+b+\tau)!)-a+c=h+\tau-s_2(2a+b+\tau)$$
个因子 2，其中 $s_2$ 为二进制数位和。对 $u\le N$ 有 $s_2(u)\le\lfloor\log_2(N+1)\rfloor$，即得 (2)。

**比较实际符号和。** 回到偶数阶。在每个存活分配中，第 $i$ 组除去因子 2 后贡献一个符号，记为 $1-2b_i$，它只依赖该组分到的列对。求和并展开 $\prod_i(1-2b_i)$。常数项给出 $L$。其余每项指定 $s\ge1$ 组及它们的互不相交列对，带因子 $2^s$，剩余分配数适用 (2)，取 $h=m-s,\ \tau=0$。从而对所有偶数阶，
$$
2^{-m}\operatorname{per}A\equiv L\pmod{2^{m-\lfloor\log_2(n-1)\rfloor}}.
$$
当 $n=2^k$ 时，这给出 (1) 的第一个同余。为求最后的比特，写 $A=J-2B$，有 $\operatorname{per} A=\sum_{j=0}^n(-2)^j(n-j)!M_j(B)$，其中 $M_j$ 为负号位置的 $j$ 元不冲突匹配数。系数的二进赋值是 $n-s_2(n-j)$。只有 $j=1$ 达到最小值 $n-k$，故除以 $2^{n-k}$ 的奇偶性为负号总数的奇偶性，正等于 $T$ 的负号数奇偶性。

## English

Fix a row pairing at $n=2^k$, $k\ge2$, with $m=n/2$ pairs. Let $T_{ij}$ be the product of the two entries of group $i$ in column $j$. Let $L$ count the assignments of disjoint unordered column pairs on which every group has equal $T$ signs. Identity (1) shows that the count $L$ alone excludes cancellation on the residue class $L\equiv 2^{m-k}\pmod {2^{m-k+1}}$. Exactly half of all iid uniform ratio profiles have this residue, because its parity bit is the parity of $mn$ independent bits. Within a window of $L$, the frequency of this class can change. The complementary class can also contain fibers on which every completion is nonzero.

**Proof.** For $h$ pairs, $\tau$ singleton rows ($\tau=0$ or 1) and $N=2h+\tau$ columns, form the integral square-zero algebra on the column variables. Let $E$ sum all variables and $W_i$ sum those in the negative class of group $i$. The same-class pair enumerator is $Q_i=E^2/2-EW_i+W_i^2$, and $L_{h,\tau}$ is the top coefficient of $E^\tau\prod_i Q_i$. Choose the three types of terms $a,b,c$ times respectively. A sum of distinct variables raised to the power $r$ has all coefficients divisible by $r!$. Thus the coefficient has valuation at least $v_2((2a+b+\tau)!)-a+c=h+\tau-s_2(2a+b+\tau)$. The minimum integer with $d$ binary ones is $2^d-1$, proving (2).

At even order the normalized summand of $2^{-m}\operatorname{per}A$ is a product of signs, one for each group's selected edge. Write each sign as $1-2b_i$. The constant contribution is $L$. Selecting $s\ge1$ marked groups and their disjoint edges leaves $2^s$ times a completion count of type $(m-s,0)$. By (2) it is divisible by $2^{m-\lfloor\log_2(n-2s+1)\rfloor}$, hence by $2^{m-\lfloor\log_2(n-1)\rfloor}$. At $n=2^k$ this proves the first congruence in (1). In the rook expansion around the all-ones matrix, the coefficient $(-2)^j(n-j)!$ on size-$j$ negative matchings has valuation $n-s_2(n-j)$. Only $j=1$ attains $n-k$. The lowest bit is therefore the parity of the total number of negative matrix entries, also the parity of the number of negative entries of $T$.

## 均值上下 1% 的逐层精确计数 / Exact counts within 1% of the mean

$F=L/\mathbb EL$，$\mathbb EL=n!/4^{\lfloor n/2\rfloor}$。下表列出 $|F-1|\le0.01$ 的全部非空层。矩阵计数在行列符号规范化后给出，每个代表的权重相同。The table includes every occupied level. The two count columns use equally weighted normalized matrices. In particular the two adjacent occupied levels at order eight have different zero probabilities.

| $n$ | $L$ | 规范矩阵总数 / Matrices | 零点数 / Zeros | $\Pr(\operatorname{per} A=0\mid L)$ |
| --- | --- | ---: | ---: | ---: |
| 8 | 156 | 5,327,101,624,320 | 783,464,855,040 | 14.7071505% |
| 8 | 158 | 5,707,608,883,200 | 0 | 0 |
| 9 | 1404 | 98,239,645,954,867,200 | 5,139,440,345,813,760 | 5.2315339% |
| 9 | 1408 | 114,553,993,329,377,280 | 5,981,557,675,484,160 | 5.2216056% |
| 9 | 1412 | 42,081,058,774,056,960 | 2,186,658,433,290,240 | 5.1963009% |
| 9 | 1416 | 102,345,291,092,459,520 | 5,354,165,507,927,040 | 5.2314723% |
| 9 | 1420 | 61,563,030,428,712,960 | 3,185,857,207,895,040 | 5.1749519% |
| 9 | 1424 | 74,810,771,153,879,040 | 3,882,527,472,660,480 | 5.1897974% |
| 9 | 1428 | 48,704,929,136,640,000 | 2,543,720,761,451,520 | 5.2227173% |

## 八阶零点可达性的完整分类 / Complete feasibility classification at order eight

把每列比值的四个负号指示记为一个四位整数，并认同列置换、行组置换及各比值行的整体翻号。这给出 1,981 个轨道。所有奇校验剖面都由 (1) 排除。偶校验剖面中，只有下表两条轨道无零点；在这两条轨道上，每种符号补全均满足 $v_2(\operatorname{per}A)=6$。其余每个偶校验剖面都至少有一种补全令永久式为零。这是八阶的有限穷举结论。

| 四位列类型 / Column types | $L$ | 首列规范化后的剖面数 / Normalized profiles |
| --- | ---: | ---: |
| $0,0,0,0,0,1,14,15$ | 180 | 1,344 |
| $0,0,0,1,14,15,15,15$ | 108 | 2,240 |

An exhaustive Walsh enumeration of the 1,981 column-type orbits at order eight gives the following criterion. An odd total ratio parity always rules out zero. At even parity, a zero completion exists except in the two orbits shown above, under column permutations, permutations of the four groups, and whole-group ratio flips. Every input in the two exceptional orbits has permanent of valuation six. Of all $2^{28}$ normalized profiles exactly $134{,}214{,}144$ admit a zero completion. For any rank-four even-parity profile in the 1% window, the conditional zero probability ranges from $265/2048$ to $5753/32768$. The full sweep is reproduced with **--profiles 1600**.

运行八阶程序的默认模式按前六行分轨；参数 **--profiles 1** 则按比值剖面分轨，在窗口内直接计算余下 $2^{21}$ 种符号的 Walsh 和。两种方法给出的中心矩阵数和零点数完全相同。九阶程序按前六行分轨并对 15 种配对取平均，再枚举后三行；它核对总零点数、$\mathbb EL$、永久式的二阶及四阶矩。The default order-eight calculation averages the 15 pairings of the first six rows. Its independent profile mode computes the Walsh spectrum on all $2^{21}$ normalized remaining signs within the requested window. The order-nine program stratifies the three-row completion counts by the fourth cut and averages the 15 pairings. [八阶 / Order eight](./centered_eight.cpp) · [九阶 / Order nine](./centered_nine.cpp)
