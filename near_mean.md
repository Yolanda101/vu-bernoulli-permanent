# 存活项接近均值时的精确抵消 / Exact cancellation near the mean count

## 中文

固定相邻的 $m=\lfloor n/2\rfloor$ 对行，把每对在同一列的两个符号相乘，记所得矩阵为 $T$。把列分给各行对后，若每组拿到的两列在其 $T$ 行中同号，则相应单项存活。设 $L$ 是这样的分配数，$F=4^mL/n!$，$q(T)=\Pr(\operatorname{per} A=0\mid T)$。本稿对有限阶采用均值上下 1% 的窗口 $W=\{|F-1|\le0.01\}$。渐近界另行注明窗口宽度。

### 八阶与九阶

| 阶数 | $\mathbb EL$ | $\Pr(\operatorname{per}A=0\mid W)$ | 再给定 $T$ 满秩 |
| --- | ---: | ---: | ---: |
| 8 | 157.5 | $4857793/68419584$，约 7.1000% | $502673/7864320$，约 6.3918% |
| 9 | 1417.5 | $1051857418323/20174803566592$，约 5.2137% | $2320673625/44526731264$，约 5.2119% |

秩取二元比值行模去全一向量后的秩。按原始矩阵的均匀分布加权。八阶中心窗口仅有 $L=156,158$ 两种值。前者抵消概率为 $4857793/33030144$，约 14.7072%；后者严格为零。九阶有七个取值，逐层零点概率为 5.17495% 至 5.23154%。对八阶的全部 1,981 个比值剖面轨道进一步穷举，可得满秩时存在零点的充要条件为 $4\mid L$。在中心窗口中，满秩且通过这一判据的每个剖面都有真实零点，逐剖面条件概率介于 $265/2048$ 与 $5753/32768$ 之间。在所有八阶剖面上，“存在一种补全使永久式被 128 整除”与“存在一种补全使永久式为零”等价；这两个存在量词允许选择不同的补全。[八阶全轨道核验](./count_residue.md)

C++ 程序可输出 1%、5%、10%、25% 窗口以及逐层的整数计数。[计数与余数证明](./count_residue.md)

在八阶，下面按顺序给出每一行的负号位置掩码，最低位对应第 1 列：
$$ (0,\ 204,\ 228,\ 116,\ 102,\ 198,\ 164,\ 100). $$
这组矩阵有 $L=156$，比值行满秩，永久式恰为零。将每行与其他七行的内积取绝对值并排序，得到的八个列表两两不同；对列也成立，且行列表集与列列表集不同。因此保持矩阵的带符号行列置换只能逐行逐列固定，也不能带转置。剩下的纯符号保持变换总符号为正。这给出了普通数值抵消的显式例子。C++ 用全部 $8!$ 个排列和两组内积列表核验。[可运行的示例检验](./centered_eight.cpp) · [Lean 计算表述](./CenterExample.lean)

### 直接作用于抵消概率的算术界

- **$n=2^k$，$k\ge2$。** 给定 $L$ 即可知道永久式的最低可能非零比特。确切地说，$L/2^{m-k}$ 和 $\operatorname{per}A/2^{n-k}$ 同奇偶。因此 $L\equiv2^{m-k}\pmod{2^{m-k+1}}$ 时 $q(T)=0$。全部剖面恰有一半满足该判据。在每个固定的正高斯质量窗口 $a\le\sqrt n(F-1)\le b$ 中，满足判据的比例也趋于一半。另一半的实际抵消要继续计算。[余数恒等式](./count_residue.md) · [中心极限定理](./center_dyadic.md) · [更多低位的分布](./center_even_bits.md)
- **$n=2^k+1$，$k\ge3$。** 对每个 $F\le e^{n/5}$ 的固定剖面都有 $q(T)\le C/\sqrt n$。证明找出一列，在其他所有列的自由符号任意固定后，归一化永久式仍是独立比特的线性和，其中至少 $n/4096$ 个系数为奇数。对这些系数用反链计数即可得到点概率上界。模 $2^h$ 的傅里叶反演还给出约 $(1/2-\varepsilon)\log_2 n$ 个低位上的近均匀分布。附稿也给出了 $2^k+2$ 阶的最低位分析。[逐剖面证明及整数核验](./center_dyadic.md)

### 已控制的零点及余项

令 $H_n$ 表示由保持矩阵且总符号为负的带符号行列置换（允许转置）强制的零点。奇数阶没有这类零点。偶数阶时，$H_n$ 与 $|F-1|\le n^{-1/4}$、比值行秩至多亏一三者的联合概率为 $2^{-n^2/2+O(n\log n)}$；全部 $H_n$ 也服从相同的对数量级。故这些中心零点确实存在，但总贡献已可控制。[构造与计数](./center_symmetry.md) · [固定秩下的条件界](./center_rank.md)

更一般地，给定 $T$，若对剩余符号加上一组相容的符号乘积方程能强迫永久式恒为零，就称这些方程为零点证书。令 $C_n$ 表示实际矩阵具有至多 $10^{-8}n\log\log n$ 条独立方程的这种证书，允许跨任意行列，也允许看到矩阵之后再选证书。对充分大 $n$，
$$\Pr(C_n)\le \exp[-\Omega(n^2/\sqrt{\log n})].$$
若把跨列方程数提高到 $10^{-9}n\log n$，加强的计数论证仍给出 $\exp[-\Omega(n^{7/5})]$ 的上界。若方程各自只涉及一列，阈值还可提高到 $2^{-17}n^2$，例外概率为 $e^{-\Omega(n^2)}$。证明在典型 $T$ 上，对每个候选仿射空间构造非零补全。[跨列方程](./center_affine.md) · [跨列方程的加强证明](./center_affine_refinement.md) · [逐列方程](./center_certificates.md)

对任意只依赖 $T$ 的中心窗口 $W_n$，上述估计给出
$$
\Pr(\operatorname{per}A=0,W_n)
=\Pr(\operatorname{per}A=0,W_n,H_n^c,C_n^c)
+O\!\left(e^{-\Omega(n^2/\sqrt{\log n})}\right).
$$
余项估计是对真实概率的加性控制。八阶显式例子已经证明单靠对称性不能覆盖全部零点。若 $W_n=\{a\le\sqrt n(F-1)\le b\}$、$a<b$ 固定，其概率趋于 $\Phi(b)-\Phi(a)>0$。用 Hunter、Kwan 和 Sauermann 的定理可得整个窗口内的条件零点概率为 $O_{a,b}(e^{-c_0 n})$。要改进到 Vu 的尺度，需要证明剩余项 $\Pr(\operatorname{per}A=0,W_n,H_n^c,C_n^c)$ 对每个固定 $c>0$ 都小于 $e^{-cn}$。目前尚无这样的估计。[Hunter、Kwan、Sauermann，定理 1.1](https://arxiv.org/abs/2509.22577)

## English

For a fixed adjacent row pairing write $T$ for its entrywise sign products and $L$ for the number of surviving assignments of columns. A group survives when its two assigned columns have equal signs in the corresponding row of $T$. Set $F=4^{\lfloor n/2\rfloor}L/n!$ and $q(T)=\Pr(\operatorname{per}A=0\mid T)$. The table above uses $|F-1|\le0.01$ and the uniform matrix measure. Rank is taken on the binary ratio rows modulo the all-ones vector.

At order eight the only occupied counts in that window are 156 and 158, with conditional zero probabilities $4857793/33030144$ and zero. At order nine all seven occupied counts permit cancellation, with probabilities between 5.17495% and 5.23154%. The listed eight-row matrix has zero permanent, 156 surviving allocations and full ratio rank. Across all 1,981 order-eight ratio-profile orbits, a full-rank profile has at least one zero completion exactly when $4$ divides $L$. For individual full-rank profiles in the 1% window satisfying this condition, $q(T)$ ranges from $265/2048$ to $5753/32768$. Across all order-eight profiles, the existence of a completion with permanent divisible by 128 is equivalent to the existence of a zero completion. The two completing inputs need not coincide. The example’s distinct row and column fingerprints (sorted absolute inner products within each set) exclude any sign-reversing symmetry, including a signed transpose. The finite computations include full weighted orbit counts and checks of the unconditional zero probabilities. [Numerical strata and count residues](./count_residue.md) · [Order eight](./centered_eight.cpp) · [Order nine](./centered_nine.cpp)

For $n=2^k$, $k\ge2$, $L/2^{m-k}$ and $\operatorname{per}A/2^{n-k}$ have identical parity. An odd quotient of the count therefore rules out a zero for every remaining sign input. This occurs in exactly half of all profiles, and in an asymptotic fraction one half in each window $a\le\sqrt n(F-1)\le b$ with fixed $a<b$. At $n=2^k+1$, $k\ge3$, every fixed $T$ with $F\le e^{n/5}$ satisfies $q(T)\le C/\sqrt n$. Even after arbitrarily fixing the other free columns, one column has at least $n/4096$ odd integer coefficients in a linear bit expansion. The antichain bound gives the pointwise exact-atom estimate. [Parity proof](./count_residue.md) · [Column bound and central limit theorem](./center_dyadic.md) · [Higher residues at powers of two](./center_even_bits.md)

Let $H_n$ be the zero event forced by a signed row-column permutation, possibly combined with transpose, that preserves the matrix and has total sign $-1$. At odd order this is impossible. At even order the event has probability $2^{-n^2/2+O(n\log n)}$, including when restricted to $|F-1|\le n^{-1/4}$ and rank deficit at most one (joint probability). For the event $C_n$ that the realized zero is certified by at most $10^{-8}n\log\log n$ independent affine sign constraints after fixing $T$, the probability is at most $\exp[-\Omega(n^2/\sqrt{\log n})]$. The constraints can be chosen adaptively and can involve any rows and columns. Allowing up to $10^{-9}n\log n$ cross-column constraints still yields an exceptional probability of $\exp[-\Omega(n^{7/5})]$. Column-by-column constraints have an even higher threshold. [Symmetry](./center_symmetry.md) · [Conditional rank estimate](./center_rank.md) · [Affine certificate bound](./center_affine.md) · [Higher codimension threshold](./center_affine_refinement.md) · [Columnwise certificates](./center_certificates.md)

Consequently the joint zero mass in any $T$-measurable central window agrees, up to an additive $\exp[-\Omega(n^2/\sqrt{\log n})]$ error, with its zero mass outside $H_n\cup C_n$. For a fixed positive Gaussian-mass window, the full conditional probability satisfies the exponential bound by Hunter, Kwan and Sauermann. Super-exponential decay of the remaining zero mass is unresolved. [Theorem 1.1](https://arxiv.org/abs/2509.22577)

C++ enumerations were run in this revision. The companion Lean 4 file states the two integer checks for the explicit matrix. It has not been compiled in this environment.
