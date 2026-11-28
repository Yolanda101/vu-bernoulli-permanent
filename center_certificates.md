# 接近均值时的局部零点证书 / Local zero certificates on typical row-product profiles

## 中文

设 $A$ 为 $n\times n$ 独立均匀符号矩阵，$m=\lfloor n/2\rfloor$，$\sigma=n-2m$。把每对行写为 $U_{ij},T_{ij}U_{ij}$；奇数阶末行另记为 $w_j$。固定 $T$ 后，第 $j$ 列的自由变量为 $x_j=(U_{1j},\ldots,U_{mj})$，奇数阶再附上 $w_j$。以 $\mathbb F_2$ 比特表示这些符号。**逐列仿射零点证书**指非空乘积 $V=\prod_{j=1}^n V_j$，各 $V_j$ 为该列比特的仿射子空间，且其上的每个补全均使永久式为零。记总余维为 $D=\sum_j\operatorname{codim}V_j$。

**定理。** 存在绝对常数 $b>0$，使充分大 $n$ 时，除概率至多 $e^{-bn^2}$ 的 $T$ 以外，任何上述证书都有 $D>2^{-17}n^2$。因此，即使先观察整个 $T$ 和所有自由符号，再针对当前零点选择最有利的证书，具有低余维证书的实际零点对总概率的贡献仍至多为 $e^{-bn^2}$。再与存活项数接近其均值的事件相交，同一上界仍成立。常数未作优化。

固定任意自由坐标是逐列仿射约束的一个特例。更一般地，即使一条规则在不同列之间使用任意关系，只要它仅读取至多 $2^{-17}n^2$ 个自由符号，这些符号的实取值便给出同样小的坐标证书。因此定理也排除了这类规则。上一稿的双列对称构造满足一组跨列方程；实现该构造后固定这两列即可证明抵消。定理给出包括该机制在内的所有这类简短证书的总概率界。[近均值构造](./cancellation.zh.md)

**1. 指定一组典型的 $T$。** 记行组 $i$ 为不平衡，若其 $T$ 行任一符号的个数少于 $n/4$。要求不平衡行组少于 $n/512$。另外，对任意行组集 $I$、列集 $J$ 满足 $|I|,|J|\ge n/16$，以及任意各行组的方向 $v_i\in\{\pm1\}$，要求
$$
\#\{(i,j)\in I\times J:T_{ij}=v_i\}\ \ge\ |I||J|/4.
$$
固定行不平衡的概率至多 $2e^{-n/8}$。各行独立，故第一条失效的概率至多 $2^m(2e^{-n/8})^{\lceil n/512\rceil}$。对固定矩形及方向，匹配数是 $\operatorname{Bin}(|I||J|,1/2)$，低于四分之一的概率至多 $e^{-|I||J|/8}$。可能的矩形与方向不超过 $3^m2^n$。两条条件同时成立的概率至少 $1-e^{-\Omega(n^2)}$。

**2. 只标记会混淆行组的坐标。** 任取满足 $D\le2^{-17}n^2$ 的 $V$。在每列上，将限制到 $V_j$ 后相差一个固定符号的自由坐标归入同一类，并标记大小至少为二的类的全部成员。若类大小为 $s$，其中 $s-1$ 个独立的两坐标比特差在该仿射空间上恒定。不同类产生的这些等式线性独立。每列标记数至多 $2\operatorname{codim}V_j$，合计至多 $2^{-16}n^2$。在均匀的 $V_j$ 上，未标记的坐标与每个其他坐标正交，即乘积的期望为零。这对恰有一个坐标为常数的列也成立。奇数阶的 $w_j$ 同样参与分类。

**3. 保留一个永久式必非零的小方阵。** 把有超过 $n/128$ 个标记的行组或列称为重。重行组和重列分别不超过 $n/512$ 个。令 $k$ 为不超过 $n/32$ 的最大 $2^a-1$，$h=(k-1)/2$。充分大时 $h\ge n/128-1$。取 $k$ 列组成 $K$，包含全部重列。在其中各选一个 $V_j$ 允许的完整列取值。再取 $h$ 个完整行组，包含所有重行组与不平衡行组。

使用如下算术事实：任意 $k\times k$ 符号矩阵的永久式非零。确实，写作 $\mathbf1-2B$ 后，大小为 $r$ 的匹配计数的系数为 $(-2)^r(k-r)!$。其二进赋值为 $k-s_2(k-r)$，其中 $s_2$ 为二进制数位和。$k=2^a-1$ 时只有常数项 $r=0$ 达到最低赋值。[完整推导](./research.zh.md)

在奇数阶，用上述 $2h$ 行和末行 $w$ 在 $K$ 上组成 $k\times k$ 符号矩阵。其永久式非零。在偶数阶，另选一个未用行组 $g$，用它的上行 $U_{gj}$ 补成 $k$ 行。把这一行分成两个向量 $U_{gj}{\bf1}_{T_{gj}=\tau}$，$\tau=+1,-1$。两个永久式之和等于原非零永久式，故可选一个使其非零的 $\tau$。行组 $g$ 平衡且轻，存在 $c\notin K$ 使 $T_{gc}=\tau$ 且 $U_{gc}$ 未标记，因为候选数至少为 $n/4-k-n/128>0$。将列 $c$ 留给行组 $g$。

**4. 给剩余列分配可区分的符号。** 余下 $G$ 个行组和 $N=2G$ 个列。每个行组的两种符号原来都至少出现 $n/4$ 次，可排除 $K$、可能的 $c$ 和全部标记后，每种符号仍至少有 $n/5$ 个可用列，充分大时成立。独立随机给各组选择一个方向，在其所选方向与未标记列的交集上连边。每个剩余列至多有 $n/128$ 个标记，故其邻接行组数服从 $\operatorname{Bin}(d,1/2)$，其中 $d\ge G-n/128$。由于 $G\ge0.47n$ 对充分大 $n$ 成立，Chernoff 界与对至多 $n$ 列的并集界保证存在一组方向使每列有至少 $n/10$ 个邻接行组。

对任意非空行组集 $I$，记其邻域为 $\Gamma(I)$。当 $|I|\le n/10$ 时有 $|\Gamma(I)|\ge n/5\ge2|I|$。当 $|I|>G-n/10$ 时每列均有邻点在 $I$ 中。中间情形若 $|\Gamma(I)|<2|I|$，令 $J$ 是剩余列中不在邻域的一组全体，则 $|J|>2(G-|I|)\ge n/5$。第一步的矩形条件给出至少 $|I||J|/4$ 个符合方向的位置，而 $I$ 中合计最多 $|I|n/128$ 个标记，矛盾。故 Hall 条件 $|\Gamma(I)|\ge2|I|$ 总成立。将每个行组复制两次后作完全匹配，就给每组分到两个同方向的不同列，且所用坐标均未标记。

**5. 提取一个非零系数。** 在 $K$ 外每列，乘以分给它的那一行组的未标记坐标 $U_{ij}$，再对这些列在各自 $V_j$ 上独立取均值。按置换展开，正交性恰好留下那些在每个这样的列使用指定行组的项。完整分配到两列 $a,b$ 的行组贡献 $T_{ia}+T_{ib}=\pm2$。奇数阶时余下因子正是第三步的非零小方阵永久式。偶数阶时，行组 $g$ 与列 $c$ 配合，潜在的另一个列 $j\in K$ 的行系数为 $(T_{gj}+T_{gc})U_{gj}=2\tau U_{gj}{\bf1}_{T_{gj}=\tau}$，故又得到第三步选择的非零永久式及非零因子。提取结果非零，说明 $V$ 中存在非零补全。定理得证。

## English

Let $A$ be an iid sign square, $m=\lfloor n/2\rfloor$, and write a row pair as $U_{ij},T_{ij}U_{ij}$. At odd order write the unpaired row as $w_j$. For a fixed $T$, the free signs in column $j$ are the $U_{ij}$ and, if present, $w_j$. Encode these as bits. A **columnwise affine zero certificate** is a nonempty product $V=\prod_j V_j$ of affine subspaces of the respective columns on which the permanent vanishes everywhere. Write $D=\sum_j\operatorname{codim}V_j$.

**Theorem.** There is an absolute $b>0$ such that, for all sufficiently large $n$, outside an event of probability at most $e^{-bn^2}$ over $T$, every columnwise affine zero certificate has $D>2^{-17}n^2$. This applies even if the certificate is selected after observing $T$ and the realized free signs. The probability of an actual zero admitting a certificate of the indicated small size is at most $e^{-bn^2}$, also after intersection with the near-mean allocation event. The constant is not optimized.

Fixing any set of free coordinates produces a product affine subspace. Hence a zero witness involving at most $2^{-17}n^2$ observed signs, with arbitrary relations across columns, is also excluded: fix the realized signs in its support. This covers the earlier near-mean two-column example, since fixing both of its columns after the cross-column relation holds certifies the zero. [Near-mean example](./cancellation.en.md)

**Typical row products.** Fewer than $n/512$ row groups have a ratio row with fewer than $n/4$ entries of either sign, except with probability $e^{-\Omega(n^2)}$. Each individual row fails with probability at most $2e^{-n/8}$, and the rows are independent. Also, with the same exceptional probability, every rectangle $I\times J$ with $|I|,|J|\ge n/16$ has at least $|I||J|/4$ positions matching any prescribed row orientations $v_i$. For fixed sets and orientations use the binomial tail $e^{-|I||J|/8}$, then sum over at most $3^m2^n$ possibilities. Assume both properties from now on.

**Marking coordinates.** Take any $V$ with $D\le 2^{-17}n^2$. In each column put two coordinates in the same class when their restrictions differ by a constant sign. Mark every member of each class of size at least two. A class of size $s$ contributes $s-1$ independent fixed bit differences, and classes have disjoint supports. Thus there are at most $2D\le 2^{-16}n^2$ marked coordinates. Under uniform sampling on $V_j$, an unmarked coordinate is orthogonal to every other coordinate in column $j$. This remains valid for a singleton constant character. Include $w_j$ in this test when present.

**Choosing the small square.** Call a row group or column heavy if it contains more than $n/128$ marks. Each type has at most $n/512$ heavy members. Let $k$ be the largest Mersenne number $2^a-1$ at most $n/32$ and $h=(k-1)/2\ge n/128-1$. Select a set $K$ of $k$ columns containing all heavy columns, and fix an arbitrary permitted column vector in $V_j$ for each $j\in K$. Select $h$ complete row groups containing all heavy or unbalanced groups. Every sign matrix of order $k$ has nonzero permanent: in the expansion of $\operatorname{per}(\mathbf1-2B)$ by rook placements, the coefficients $(-2)^r(k-r)!$ have valuations $k-s_2(k-r)$, uniquely minimized at $r=0$. [Valuation proof](./research.en.md)

At odd order use the $2h$ selected rows and the last row $w$ on $K$ to form the small square. At even order use the upper row of an additional unused group $g$ to complete the square. Split this last row as the sum of the two rows $U_{gj}{\bf1}_{T_{gj}=\tau}$ for $\tau=\pm1$. Linearity lets us choose $\tau$ giving a nonzero permanent. Since $g$ is balanced and light there is an unmarked $U_{gc}$ outside $K$ with $T_{gc}=\tau$, with at least $n/4-k-n/128$ choices. Reserve $c$ for this group.

**Matching the remaining columns.** There are $G$ groups remaining, with $N=2G$ remaining columns. Each possible sign in each group has at least $n/5$ unmarked remaining positions, since at most $k+1$ columns were removed and at most $n/128$ positions were marked in that group. Choose each group's orientation independently and uniformly. Connect its unmarked positions of the chosen sign. For each column the number of adjacent groups is binomial with mean at least $(G-n/128)/2$. As $G\ge0.47n$ for large $n$, a Chernoff bound and a union bound give orientations with at least $n/10$ neighbors at every column.

We need $|\Gamma(I)|\ge 2|I|$ for all subsets of groups. For $0<|I|\le n/10$ this follows from the group degrees. For $|I|>G-n/10$ every column has a neighbor in $I$. For an intermediate $I$ violating the inequality, the unconnected columns $J$ satisfy $|J|>2(G-|I|)\ge n/5$. The rectangle property supplies at least $|I||J|/4$ positions of the designated orientations and at most $|I|n/128$ positions are marked. This contradicts the absence of edges. Hall's theorem applied to two copies of each group now assigns each group two distinct unmarked columns of the same sign.

**Projection.** In each column outside $K$ multiply the permanent by its assigned unmarked coordinate $U_{ij}$, then average those columns independently over their $V_j$. Orthogonality kills every permutation term failing to use the designated group in some such column. Each fully assigned two-column group contributes $T_{ia}+T_{ib}=\pm2$. At odd order this leaves exactly the nonzero small permanent. At even order the remaining contribution from group $g$ at a candidate column $j\in K$ is $(T_{gj}+T_{gc})U_{gj}=2\tau U_{gj}{\bf1}_{T_{gj}=\tau}$. The selected small permanent again gives a nonzero result. Thus $V$ contains a nonzero completion, proving the theorem.

The theorem bounds zeros admitting these certificates. A zero with no short certificate might still be common, so the upper bound for all exact cancellations on the near-mean event remains open.
