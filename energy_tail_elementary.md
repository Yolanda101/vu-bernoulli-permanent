# 行对展开中存活项数的上尾 / Upper tail of the number of surviving terms

## 中文

设原矩阵的元素独立，取 $+1,-1$ 各半。将前 $2m$ 行两两配对，其中 $m=\lfloor n/2\rfloor$。记 $T_{ij}$ 为第 $i$ 对在列 $j$ 上的两个元素之积。整个 $m\times n$ 数组 $T$ 仍由独立均匀符号组成。把列分给各行对，每对得到两个无序列，奇数阶还给末行留一列。若每个行对得到的两个列上 $T$ 同号，这一分配就贡献一项。记这样的分配数为 $L$，总分配数为 $n!/2^m$，所以 $\mathbb E L=n!/4^m$。令 $X=L/\mathbb E L$。它也等于 $\mathbb E(\operatorname{per}(A)^2\mid T)/n!$，因为不同分配给出正交的符号单项式，每个存活项系数的绝对值为 $2^m$。

### 任意增长阈值

若 $n\ge8$，$p$ 是满足 $1\le p<n/(2e^2)$ 的整数，则对 $h>0$ 有

$$
\Pr(X\ge h)\le h^{-p}\exp(-e^2pm/n)
                    (1-2e^2p/n)^{-m/2}. \tag{1}
$$

于是对任意确定的 $h_n\to\infty$，

$$
\Pr(X\ge h_n)\le
\exp\!\left[-\left(\frac{1}{2e^2}-o(1)\right)n\log h_n\right]. \tag{2}
$$

**证明。** 以 $\pi$ 表示独立的均匀列排列，则

$$
X=\mathbb E_\pi\prod_{i=1}^m
(1+T_{i,\pi(2i-1)}T_{i,\pi(2i)}).
$$

在符号立方体的 Walsh 展开中，选定 $k$ 个行对，再为每对指定两个无序列。若所用 $2k$ 列各异，该单项式的系数是 $2^k/(n)_{2k}$，其中 $(n)_r=n(n-1)\cdots(n-r+1)$。其余非常数项系数为零。由于 $(n)_r^{1/r}\ge(n!)^{1/n}\ge n/e$，全部系数逐项不超过

$$
Y=\prod_{i=1}^m\left(1+\frac{2e^2}{n^2}
                      \sum_{j<\ell}T_{ij}T_{i\ell}\right)
$$

的对应系数。两个展开的系数全都非负。Walsh 字符相乘对应指标集的对称差，所以相乘时的系数卷积保留逐项不等式。比较 $X^p$ 和 $Y^p$ 的常数项得到 $\mathbb E X^p\le\mathbb E Y^p$。

写 $S_i=\sum_jT_{ij}$，则 $Y$ 的第 $i$ 个因子为 $1+e^2(S_i^2-n)/n^2>0$。对 $0\le t<1/2$ 和独立标准正态变量 $G$，

$$
\mathbb E e^{tS_i^2/n}
=\mathbb E_G\cosh(\sqrt{2t/n}\,G)^n
\le \mathbb E_G e^{tG^2}=(1-2t)^{-1/2}.
$$

对每个因子用 $1+u\le e^u$，取 $t=e^2p/n$，再用各行独立性和 Markov 不等式即得 (1)。对充分大的 $n$，令 $\delta=1/\log h_n$，$p=\lfloor(1-\delta)n/(2e^2)\rfloor$。式 (1) 中正的对数误差至多 $(m/2)\log\log h_n=o(n\log h_n)$，得到 (2)。

### 大幅多项式偏差

对固定 $\eta>0$ 还有

$$
\Pr(X\ge n^{1/2+\eta})\le
\exp[-(\eta/2-o(1))\,n\log n]. \tag{3}
$$

记 $a_i$ 和 $b_i=n-a_i$ 为第 $i$ 个符号行的正、负列数，令 $f(a)=(a!)^{2/a}$、$f(0)=0$。给每个行对选择正类或负类，构造一个零一矩阵，将相应列集合的指示行重复两次，奇数阶再添一行全一。该矩阵的永久式数出了每对内部已经排序的可行分配。对符号类求和并应用 Brégman 永久式不等式，得到

$$
X\le 2^m(n!)^{-2m/n}\prod_{i=1}^m[f(a_i)+f(b_i)].
$$

Stirling 公式给出一致估计 $e^2 f(a)\le a^2+a\log a+C a$（$a\ge1$）。由 $a_i^2+b_i^2\ge n^2/2$ 及 $S_i=a_i-b_i$，各括号至多为 $e^{-2}(a_i^2+b_i^2)\exp[2(\log n+C)/n]$。代回并用 $(n/e)^{2m}/(n!)^{2m/n}\le Cn^{-m/n}$，即得

$$
X\le C\sqrt n\exp\!\left(\sum_{i=1}^m S_i^2/n^2\right).
$$

在 $X\ge n^{1/2+\eta}$ 上，$\sum_i S_i^2/n^2\ge\eta\log n-\log C$。对上面的高斯积分估计取 $t=(1-1/\log n)/2$，再用指数 Markov 不等式即得 (3)。

若 $\log n=o(\log h_n)$ 且 $\log h_n=o(n)$，同一确定性界在 $X\ge h_n$ 上给出 $\sum_i S_i^2/n^2\ge (1-o(1))\log h_n$。取 $t=(1-1/\log h_n)/2$，得到 $\Pr(X\ge h_n)\le\exp[-(1/2-o(1))n\log h_n]$。结合换测度下界，在这一区间有 $-\log\Pr(X\ge h_n)\sim\tfrac12n\log h_n$。上述概率都针对随机剖面 $T$ 的存活项数。给定 $T$ 后各项符号之和等于零的概率仍需单独估计。[换测度下界](energy_tail.md)

## English

Let the entries of $A$ be independent uniform signs. Pair the first $2m$ rows, where $m=\lfloor n/2\rfloor$, and let $T_{ij}$ be the product of the two entries of pair $i$ in column $j$. The $mn$ entries of $T$ are independent uniform signs. Assign an unordered pair of columns to each row pair and, for odd $n$, the remaining column to the last row. An assignment survives if both selected columns have the same sign in each corresponding row of $T$. Write $L$ for the number that survive. There are $n!/2^m$ assignments, so $\mathbb E L=n!/4^m$. Set $X=L/\mathbb E L$. Orthogonality of the distinct surviving sign monomials, each of coefficient magnitude $2^m$, gives $X=\mathbb E(\operatorname{per}(A)^2\mid T)/n!$.

### Every diverging threshold

For $n\ge 8$, every integer $1\le p<n/(2e^2)$ and $h>0$, inequality (1) holds. Consequently (2) holds along every deterministic sequence $h_n\to\infty$, including thresholds that grow more slowly than any power of $n$.

**Proof.** With $\pi$ an independent uniform permutation of the columns, $X$ is the permutation average of $\prod_i(1+T_{i,\pi(2i-1)}T_{i,\pi(2i)})$. Its Walsh expansion has constant coefficient one. A choice of $k$ distinct row pairs and an unordered column pair for each has coefficient $2^k/(n)_{2k}$ if the $2k$ columns are distinct. Every other nonconstant coefficient vanishes. Because $(n)_r^{1/r}\ge(n!)^{1/n}\ge n/e$, each coefficient is at most the corresponding coefficient of $Y$ in the display above. Both Walsh expansions have nonnegative coefficients. Multiplication convolves these coefficients under symmetric difference of index sets. Thus taking positive integer powers preserves coefficient domination, and comparing constant coefficients gives $\mathbb E X^p\le \mathbb E Y^p$.

The factors of $Y$ are independent and equal to $1+e^2(S_i^2-n)/n^2$, where $S_i=\sum_j T_{ij}$. They are positive when $n\ge8$. For $0\le t<1/2$, integrating against a standard Gaussian and using $\cosh x\le e^{x^2/2}$ gives $\mathbb E e^{tS_i^2/n}\le (1-2t)^{-1/2}$. Applying $1+u\le e^u$ to each factor, taking $t=e^2p/n$, and using Markov's inequality proves (1). Take $p=\lfloor(1-1/\log h_n)n/(2e^2)\rfloor$ for all sufficiently large $n$. The positive logarithmic error from the last factor in (1) is at most $(m/2)\log\log h_n=o(n\log h_n)$, which proves (2).

### Large polynomial deviations

For every fixed $\eta>0$, (3) gives a second bound at $h=n^{1/2+\eta}$. Let $a_i,b_i$ be the positive and negative class sizes in row $i$ of $T$. For each choice of one class per row pair, form a zero-one matrix with two copies of the chosen indicator row per pair and, for odd $n$, one additional all-ones row. Its permanent counts the assignments with the two columns of each pair ordered. Summing over class choices and applying Brégman's permanent inequality gives $X\le 2^m(n!)^{-2m/n}\prod_i(f(a_i)+f(b_i))$, where $f(a)=(a!)^{2/a}$ for $a\ge1$ and $f(0)=0$.

Uniformly in $a\ge1$, Stirling's formula gives $e^2 f(a)\le a^2+a\log a+Ca$. Since $a_i^2+b_i^2\ge n^2/2$, the $i$th bracket is at most $e^{-2}(a_i^2+b_i^2)\exp[2(\log n+C)/n]$. Use $2(a_i^2+b_i^2)=n^2+S_i^2$ and $(n/e)^{2m}/(n!)^{2m/n}\le Cn^{-m/n}$ to get $X\le C\sqrt n\exp(\sum_i S_i^2/n^2)$. On the event in (3) the sum in the exponent is at least $\eta\log n-\log C$. The Gaussian bound with $t=(1-1/\log n)/2$, independence, and exponential Markov give (3).

If $\log n=o(\log h_n)$ and $\log h_n=o(n)$, the deterministic bound gives $\sum_i S_i^2/n^2\ge (1-o(1))\log h_n$ whenever $X\ge h_n$. Taking $t=(1-1/\log h_n)/2$ gives $\Pr(X\ge h_n)\le\exp[-(1/2-o(1))n\log h_n]$. The matching lower bound by tilting then yields $-\log\Pr(X\ge h_n)\sim\tfrac12n\log h_n$ throughout this range. These estimates concern the number of surviving terms. Their signed sum at fixed $T$ requires a separate cancellation estimate. [Lower bound by tilting](energy_tail.md)

永久式不等式的参考文献 / Reference for the permanent inequality: Jaikumar Radhakrishnan, *An Entropy Proof of Bregman's Theorem*, Journal of Combinatorial Theory, Series A **77** (1997), 161–164. [DOI](https://doi.org/10.1006/jcta.1996.2727)
