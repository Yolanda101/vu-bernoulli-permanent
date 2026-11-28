# 近均值窗口中的对称性零点 / Symmetry-forced zeros at mean energy

## 中文

设 $n=2m$，固定原始行配对 $P_i=\{2i-1,2i\}$。以 $T_{ij}=A_{2i-1,j}A_{2i,j}$ 表示组内符号乘积，以 $L$ 表示存活的列分配数。记 $F=L/\mathbb EL=4^mL/n!$，并令 $R$ 为 $m$ 个二元符号乘积行模去全一向量后的秩。各矩阵元素均独立、等概率取 $\pm1$。

令 $H_n$ 表示存在一组行列置换和行列符号变换，允许同时转置，使矩阵保持原样，且所用的全部行列符号乘积为 $-1$。行列置换和转置保持永久式，故 $H_n$ 上永久式必为零。奇数阶 $\Pr(H_n)=0$。在偶数阶 $n\to\infty$ 时，
$$
(1-O(n^{-1/2}))\,2^{-n^2/2}
\le \Pr\!\left(H_n,\ |F-1|\le n^{-1/4},\ R\ge m-1\right)
\le \Pr(H_n)\le 2^{-n^2/2+O(n\log n)}. \tag{1}
$$
因此即使同时要求存活项数接近均值、行秩至多亏一，仍能找到具有此类对称性的实际零点。式 (1) 也将这整个零点机制的无条件贡献压到超指数尺度。其他原因产生的零点未计入 $H_n$。

**近均值构造。** 另取行配对 $\sigma$，使 $P$ 与 $\sigma$ 的边合起来形成一个经过全部 $n$ 行的交替圈。例如用 $\sigma=(2,3)(4,5)\cdots(n,1)$。取 $c_1=-1$，其余 $c_j=1$，规定事件 $B$ 上有 $A_{\sigma(i),j}=c_j A_{ij}$。每列施加 $m$ 个独立条件，故 $\Pr(B)=2^{-n^2/2}$，且 $B\subset H_n$。

给定 $B$ 后，各列仍独立。第 $j$ 列的 $m$ 个 $T$ 符号必须满足 $\prod_i T_{ij}=c_j^m$，并在满足此式的配置上均匀分布。证明方法是沿交替圈从任意一个起始符号出发，依次用 $\sigma$ 边上规定的乘积和 $P$ 边上给定的 $T_{ij}$ 恢复整列。乘积条件恰好保证首尾一致；每种可行配置有两种起始符号。

用独立均匀列排列 $\pi$ 可写出
$$
 F=\mathbb E_\pi\prod_{i=1}^m(1+T_{i,\pi(2i-1)}T_{i,\pi(2i)}).
$$
展开后每个单项式至多使用每列中的一个符号。$F^d$ 中每列至多有 $d$ 个符号出现奇数次。若 $d<m$，均匀的固定奇偶性列与完全独立的列对这些单项式有相同期望，因为其任意真子集的符号仍独立均匀。因此
$$
\mathbb E[F^d\mid B]=\mathbb E F^d,\qquad 0\le d<m. \tag{2}
$$
无条件下 $\mathbb EF=1$。按正交符号单项式计算，若 $(n)_j=n!/(n-j)!$，则
$$
\mathbb E F^2=\sum_{k=0}^m\binom mk\frac{2^k}{(n)_{2k}}=1+O(1/n).
$$
确实，选 $k$ 个组并给它们分配互不相交的列对，得到一个系数为 $2^k/(n)_{2k}$ 的单项式。系数平方求和即得公式，求和项的后项与前项之比为 $1/[(k+1)(n-2k-1)]\le1/m$。由 (2) 及切比雪夫不等式，$\Pr(|F-1|>n^{-1/4}\mid B)=O(n^{-1/2})$。此外，给定 $B$ 时前 $m-1$ 个 $T$ 行仍是独立均匀行。模去全一向量后，任一非空行子集的和为零的概率为 $2^{-(n-1)}$。联合界给出 $\Pr(R<m-1\mid B)\le(2^{m-1}-1)2^{-(n-1)}$，从而证明 (1) 的下界。

**所有对称性的上界。** 先考虑 $A_{\sigma(i),\tau(j)}=r_i c_j A_{ij}$。取长度 $a,b$ 的行、列置换圈，令 $u,v$ 为相应圈上行、列符号的乘积。沿一个单元格轨道相乘得到 $u^{b/g}v^{a/g}=1$，其中 $g=\gcd(a,b)$。若两边都有奇圈，则全部奇圈乘积相同，全部偶圈乘积为正。行、列置换的奇圈数都与 $n$ 同奇偶，所以全部符号的乘积为正。因此符号反转要求至少一边只有偶圈。此时没有固定单元格，轨道数至多为 $n^2/2$。固定置换和符号后每条轨道至多有一个独立符号，故不变概率至多为 $2^{-n^2/2}$。

允许转置时，重标列后单元格变换为 $(i,j)\mapsto(j,\pi(i))$，条件可写成 $A_{j,\pi(i)}=r_i c_j A_{ij}$。将第 $i$ 行乘以 $c_i$ 得 $D_{j,\pi(i)}=a_iD_{ij}$，其中 $a_i=r_ic_i$，且 $\prod_i a_i=-1$。作用两次后，得到行、列均由 $\pi$ 置换且使用同一组符号 $a_i$ 的条件。若 $\pi$ 有奇圈，前面的圈关系表明所有奇圈乘积相同、所有偶圈乘积为正。在任一长度 $\ell$ 的奇圈上取 $2d\equiv1\bmod\ell$。单元格 $(i,\pi^d(i))$ 经过 $\ell$ 步回到原处，其行坐标遍历全圈，故该奇圈乘积也必须为正。这与总符号乘积为负矛盾。因此 $\pi$ 只有偶圈，单元格轨道长度至少为四，固定变换的不变概率至多为 $2^{-3n^2/4}$。两类变换在奇数阶都不能反转符号。每类至多有 $2^{2n}(n!)^2$ 个选择，联合界给出 (1) 的上界。

## English

Let the entries of $A$ be iid uniform signs. At even order $n=2m$, fix the row pairs $P_i=\{2i-1,2i\}$ and write $T_{ij}=A_{2i-1,j}A_{2i,j}$. Let $L$ count surviving assignments, set $F=L/\mathbb EL=4^mL/n!$, and let $R$ be the binary rank of the $m$ ratio rows modulo the all-ones vector.

Let $H_n$ mean that a signed permutation of the rows and columns, possibly composed with transpose, preserves $A$ and has total row and column sign product $-1$. This implies $\operatorname{per} A=0$. The event is impossible at odd order. At even orders, inequality (1) holds. Thus actual symmetry-forced zeros occur even in the shrinking mean window with rank deficit at most one, and the entire symmetry contribution has super-exponentially small probability. Other sources of cancellation remain.

**Mean-window construction.** Choose a row matching $\sigma$ whose union with $P$ is an alternating Hamilton cycle, for example $(2,3)(4,5)\cdots(n,1)$. Set $c_1=-1$ and every other $c_j=1$. The event $B$ that $A_{\sigma(i),j}=c_jA_{ij}$ costs $m$ independent sign constraints per column, so $\Pr(B)=2^{-n^2/2}$ and $B\subset H_n$. Conditional on $B$, the columns of $T$ are independent. Each column is uniform on the slice $\prod_iT_{ij}=c_j^m$. Indeed, prescribing its $T$ values and one starting sign determines the column along the alternating cycle, with consistency precisely when the slice equation holds. Every admissible configuration has two preimages.

For a uniform permutation $\pi$, $F=\mathbb E_\pi\prod_i(1+T_{i,\pi(2i-1)}T_{i,\pi(2i)})$. Every expanded monomial uses at most one sign from each column. A monomial of $F^d$ uses at most $d$ distinct signs to odd powers in each column. Every proper subset of a parity-constrained column is uniform and independent, proving (2) for every integer $0\le d<m$. The first unconditional moment is one. For the second, a choice of $k$ groups and specified disjoint column pairs gives a monomial with coefficient $2^k/(n)_{2k}$. Summing squared coefficients gives $\mathbb E F^2=\sum_{k=0}^m\binom mk2^k/(n)_{2k}=1+O(n^{-1})$; successive terms have ratio $1/[(k+1)(n-2k-1)]\le1/m$. Chebyshev under $B$ gives the claimed window with failure probability $O(n^{-1/2})$. The first $m-1$ ratio rows remain iid under $B$. For each nonempty selection of these rows, its sum modulo the all-ones vector is zero with probability $2^{-(n-1)}$. A union bound gives the rank claim and the lower bound in (1).

**Upper bound for the entire class.** For a signed symmetry $A_{\sigma(i),\tau(j)}=r_ic_jA_{ij}$, consider cycles of lengths $a,b$ in the two permutations, with sign products $u,v$. Following a cell orbit gives $u^{b/g}v^{a/g}=1$, $g=\gcd(a,b)$. If both permutations have odd cycles, every odd-cycle product is the same and every even-cycle product is positive. On both sides the number of odd cycles has the parity of $n$, so the total sign product is positive. Reversal thus requires at least one side to have only even cycles. There is no fixed cell, so there are at most $n^2/2$ cell orbits. For fixed permutations and signs only one entry per orbit can be freely chosen.

If a transpose occurs, relabel columns to express the cell map as $(i,j)\mapsto(j,\pi(i))$. Multiplying row $i$ by $c_i$ changes the relation to $D_{j,\pi(i)}=a_iD_{ij}$ with $a_i=r_ic_i$ and $\prod_i a_i=-1$. Squaring this relation gives the preceding cycle constraints with the same $\pi$ and $a_i$ on both axes. If $\pi$ has any odd cycles, their sign products are equal and all even-cycle products are positive. On an odd cycle of length $\ell$, choose $2d\equiv1\bmod\ell$. In the orbit of $(i,\pi^d(i))$ the first coordinate runs through that whole cycle in $\ell$ steps; multiplying the relations forces its sign product to be positive. This contradicts reversal. Thus all cycles of $\pi$ are even. No cell has orbit length one, two or three: the square maps $(i,j)$ to $(\pi(i),\pi(j))$, and an odd orbit length $h$ would force an even cycle length to divide $h$. There are at most $n^2/4$ orbits. At odd orders both types of reversal are impossible. A union bound over at most $2^{2n}(n!)^2$ choices of signs and permutations for each type yields the stated upper bound.
