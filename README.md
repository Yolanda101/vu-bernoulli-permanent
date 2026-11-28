# Vu 随机永久式猜想研究笔记 / Research notes on Vu’s random permanent conjecture

对元素独立且等概率取 $+1$ 或 $-1$ 的 $n\times n$ 矩阵 $A_n$，Vu 猜想断言：每给定 $c>0$，对充分大的 $n$ 均有 $\Pr(\operatorname{per}A_n=0)\le e^{-cn}$。以下是第八题的阶段性研究笔记，原猜想仍然开放。

For an $n\times n$ matrix $A_n$ of independent uniform signs, Vu’s conjecture asks whether $\Pr(\operatorname{per}A_n=0)\le e^{-cn}$ for every fixed $c>0$ and all sufficiently large $n$. These notes present partial results on Problem 8. The conjecture remains open.

**研究状态**　已精确计算八、九阶永久式为零的概率，分别为 $708361394335/8796093022208$ 和 $61333984227906999/1152921504606846976$。任意阶均有计入项间依赖的条件概率公式。可行分配数超过均值任意发散倍数的样本，其贡献已压到超指数尺度。一般阶数中，通常分配数下的抵消仍待控制。

**Research status**　Exact counts give the order-eight and order-nine zero probabilities above. A conditional formula accounts for all dependencies between the surviving terms. Profiles whose feasible-allocation count exceeds its mean by any diverging factor contribute super-exponentially little. The conjecture remains open for profiles within the retained range.

**近均值窗口 / Near the mean**　在均值上下 1% 内，八阶、九阶的精确抵消概率分别为 7.1000037% 和 5.2137183%（四舍五入）。二次幂阶数下，存活项数的一个余数类排除了全部剖面中的一半。在比二次幂大一的阶数，每个中心剖面都有一列给出 $O(1/\sqrt n)$ 的条件点概率上界。

Within 1% of the mean surviving count, exact enumeration gives zero probabilities of 7.1000037% at order eight and 5.2137183% at order nine (rounded). At powers of two, a residue test excludes cancellation on exactly half of all profiles. For orders one above a power of two, every central profile admits a deterministic column test yielding a point-mass bound of order $1/\sqrt n$. The new results and the remaining average are in the bilingual article.

| 内容 / Contents | 文件 / File |
| --- | --- |
| 存活项数接近均值时的零概率 / Exact cancellation near the mean | [双语主文 / Bilingual article](./near_mean.md) |
| 余数判据与中心窗口逐层计数 / Residue test and stratified counts | [证明与数据 / Proof and data](./count_residue.md) · [8 阶](./centered_eight.cpp) · [9 阶](./centered_nine.cpp) |
| 固定行对乘积后的逐列反集中 / Anticoncentration on a fixed profile | [Dyadic orders](./center_even_bits.md) · [Adjacent orders](./center_dyadic.md) |
| 反号对称与仿射约束 / Sign-reversing symmetries and affine constraints | [Symmetry](./center_symmetry.md) · [Rank](./center_rank.md) · [Affine](./center_affine.md) · [Higher codimension](./center_affine_refinement.md) · [Column constraints](./center_certificates.md) |
| 八阶近均值零点的 Lean 检验源码 / Lean computation for an order-eight central zero | [CenterExample.lean](./CenterExample.lean) |
| 中文全文 | [research.zh.md](./research.zh.md) |
| Full English text | [research.en.md](./research.en.md) |
| Tao–Vu 逐行暴露、末行抵消与六阶精确概率 / Row exposure and exact prefix counts | [中文](./exposure.zh.md) · [English](./exposure.en.md) |
| 最大子永久式共同为零的概率界 / Simultaneous vanishing of maximal minors | [中文](./flat.zh.md) · [English](./flat.en.md) |
| 八行十列的精确概率 / The exact eight-by-ten probability | [中文](./eight.zh.md) · [English](./eight.en.md) |
| 行配对与可行匹配 / Pairing rows and feasible matchings | [中文](./pairing.zh.md) · [English](./pairing.en.md) |
| 行配对后的条件二阶矩下界 / Lower bounds for the conditional second moment | [中文](./energy.zh.md) · [English](./energy.en.md) |
| 精确抵消概率、两端估计与近均值构造 / Exact cancellation, endpoint bounds and a near-mean example | [中文](./cancellation.zh.md) · [English](./cancellation.en.md) |
| 存活项数的高阶矩与上尾 / High moments and tail of the surviving count | [双语](./energy_tail.md) · [初等另证 / Elementary proof](./energy_tail_elementary.md) |
| 条件零概率的算术判据 / Dyadic nonvanishing tests | [双语 / Bilingual](./dyadic_fibers.md) |
| 傅里叶展开逐项取绝对值的障碍 / Absolute sums of the Fourier terms | [双语 / Bilingual](./absolute_sums.md) |
| 八、九阶独立计数 / Two exact enumerations at each size | [8A](./order_eight.cpp) · [8B](./order_eight_crosscheck.cpp) · [9A](./order_nine.cpp) · [9B](./order_nine_crosscheck.cpp) |
| 对偶公式与六阶反例剖面的精确检验 / Fiber formula and a six-row example | [check_cancellation.py](./check_cancellation.py) |
| 仿射约束下界的证明 | [affine.zh.md](./affine.zh.md) |
| Proof of the bound for affine constraints | [affine.en.md](./affine.en.md) |
| 整数穷举与构造检验 / Exact enumeration and construction checks | [verify.py](./verify.py) |
| 二进整除与八阶精确计数 / Dyadic divisibility and order-eight counts | [dyadic.py](./dyadic.py) |
| 末行补全穷举 / Exact enumeration of last-row completions | [prefixes.cpp](./prefixes.cpp) |
| 符号和配平与中间重量引理 / Sign-sum completion and middle-weight lemmas in Lean 4 | [Verify.lean](./Verify.lean) |

**本轮概率上界 / Probability bounds in this revision**

令 $r$ 为不超过 $n-2$ 的最大二次幂。存在某组 $r$ 行已经强迫任意补全永久式为零的概率至多为 $2^{-7n^2/32+O(n)}$。在固定的八行十列矩形中，45 个八阶子永久式同时为零的精确概率是 $26775/2^{53}$。

For $r$ the largest power of two at most $n-2$, the probability that some $r$ rows already force every completion to have zero permanent is at most $2^{-7n^2/32+O(n)}$. For a fixed eight-by-ten rectangle, the exact probability that all 45 order-eight permanents vanish is $26775/2^{53}$.

固定行配对后，偶数阶 $n=2m\ge6$ 的条件永久式多项式恒为零的概率是 $2^{-1-(m-1)(2m-1)}$。其余情况下，条件二阶矩至少为 $c n!m^{-3/2}$。奇数阶无条件退化分支。非退化剖面的条件抵消概率由陪集的中间重量层给出。对任意发散的 $K_n$，令 $F$ 为存活项数与其均值之比，则 $\Pr(F\ge K_n)\le\exp[-(1/4-o(1))n\log K_n]$。即使 $F\to1$，仍存在条件抵消概率至少为 $2^{1-n/2}$ 的特殊剖面。

For a fixed row pairing at even order $n=2m\ge6$, the probability that the conditional permanent polynomial vanishes identically is $2^{-1-(m-1)(2m-1)}$. Otherwise its conditional second moment is at least $c n!m^{-3/2}$. At odd order this degeneracy never occurs. The conditional probability is the middle-weight fraction of a binary affine code. If $F$ denotes the surviving count divided by its mean, then $\Pr(F\ge K_n)\le\exp[-(1/4-o(1))n\log K_n]$ for any diverging $K_n$. Special profiles with $F\to1$ can still have conditional zero probability at least $2^{1-n/2}$.

**复核 / Reproduce**

```sh
python3 verify.py
python3 dyadic.py
python3 check_cancellation.py
c++ -std=c++17 -O2 prefixes.cpp -o /tmp/vu-prefixes && /tmp/vu-prefixes
for src in order_eight order_eight_crosscheck order_nine order_nine_crosscheck centered_eight centered_nine
do
  c++ -std=c++17 -O3 "$src.cpp" -o "/tmp/vu-$src" && "/tmp/vu-$src" || exit 1
done
/tmp/vu-centered_eight --profiles 1
# 全部 1,981 个八阶轨道 / All 1,981 order-eight orbits
/tmp/vu-centered_eight --profiles 1600
lean CenterExample.lean
lean Verify.lean
```

Python 3.10 及以上版本只需标准库。C++ 程序使用 Clang 或 GCC，较大计数使用 128 位整数。分别以两种行分组方式计算八、九阶，八阶两个分数一致，九阶末行补全数分布的全部 52 个非空类别一致。Lean 4 文件使用 `Std`，包括整数符号和配平计数及“精确抵消等价于中间重量”的有限列表引理。当前环境没有 Lean 编译器，形式化文件尚待编译核验。渐近界的证明见文章。

The Python checks use the standard library. The C++ programs use Clang or GCC with 128-bit integer support. The two order-eight methods agree on both probabilities, and the two order-nine methods match bin by bin across all 52 occupied completion counts. The Lean 4 source uses `Std` for integer sign completions and the finite-list middle-weight criterion. The current environment lacks a Lean compiler. The asymptotic arguments are proved in the articles.
