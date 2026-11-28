# Row pairs and the conditional second moment of the permanent

[中文](./pairing.zh.md) · [Main note](./research.en.md)

Let $n=2m$ with $m\ge3$, and fix a pairing of the rows of an iid uniform sign matrix $A$. Write the two entries of pair $i$ in column $j$ as $X_{ij}$ and $X_{ij}D_{ij}$. The arrays $X,D$ consist of mutually independent uniform signs. Condition on $D$. An allocation $M=(e_1,\ldots,e_m)$ partitions the $n$ columns into unordered pairs labeled by the row pairs. Grouping the permutations according to their allocation gives

$$
\operatorname{per}A=\sum_M\prod_{i=1}^m
 (D_{iu}+D_{iv})X_{iu}X_{iv},\qquad e_i=\{u,v\}\text{ in factor }i.
$$

For each $i$, its two sign classes define an unordered bipartition of the columns, allowing an empty class. Call $M$ feasible if the endpoints of every $e_i$ have the same sign in row $i$ of $D$. Feasible allocations are precisely the rainbow perfect matchings obtained by choosing one edge from each of these unions of two cliques. Each allocation has a distinct monomial in $X$, and each feasible monomial has coefficient $+2^m$ or $-2^m$.

### Exactly when the conditional polynomial vanishes identically

**Proposition.** There is no feasible allocation if and only if all $m$ unordered bipartitions agree and both classes have odd size.

**Proof.** For a common partition, a matching covers both classes exactly when each class has even size. Otherwise choose two different partitions $P,Q$. One of their four intersection cells has at least two vertices since $2m>4$. The intersecting classes are different sets, so one contains a point outside the other. Interchanging $P,Q$ if needed, we obtain three vertices in one class of $P$, with both $Q$-classes represented. Reserve these three. For each of the other $m-2$ colors, select two available outside vertices in the same class of that color. At least three outside vertices are available before each selection. The one remaining outside vertex has a partner of its $Q$-class among the reserved three. Use this edge for $Q$ and the remaining pair for $P$. ∎

For a fixed row pairing, the $m$ cuts are independent and uniform on the $2^{n-1}$ unordered bipartitions. Half have odd classes. Hence

$$
\Pr_D(\text{no feasible allocation})=2^{-1-(m-1)(2m-1)}.
$$

On this event $D_{ij}=\varepsilon_i v_j$ with $\prod_j v_j=-1$. Swapping the paired rows gives the signed symmetry described in the main note. The proposition identifies all fixed-pairing obstructions to feasibility. For any fixed matrix, a bad pairing must join rows with opposite row products in every pair. Its fraction among all pairings is therefore at most $m!/(2m-1)!!$, and is zero unless exactly $m$ rows have each product. Cancellation at the realized signs can still occur. For example, a matrix with one balanced sign row and all other entries $+1$ has a feasible allocation for every pairing and permanent $(n-1)!\sum_j a_{ij}=0$ for its balanced row $i$.

### Conditional second moment

Let $N(D)$ count feasible allocations and $Z(D)=\mathbb E_X[(\operatorname{per}A)^2\mid D]$. Orthogonality of distinct sign monomials gives the Parseval identity $Z=4^m N$. There are $n!/2^m$ labeled allocations, each feasible with probability $2^{-m}$, so $\mathbb E_D N=n!/4^m$ and $\mathbb E_D Z=n!$.

Take two independent uniform labeled allocations $M,M'$ and let $K$ count labels at which the assigned edges agree. For any label, distinct edges impose two independent sign equalities even if they share a vertex. Equal edges impose one equality. Different labels use independent rows of $D$. The joint feasibility probability given the two allocations is therefore $4^{-m}2^K$. For $r$ fixed labels, the chance that all $r$ edges agree is $2^r(n-2r)!/n!$. Expanding $2^K=\sum_r\binom Kr$ gives

$$
\frac{\mathbb E_D[Z^2]}{(\mathbb E_D Z)^2}
=\mathbb E_{M,M'}2^K
=\sum_{r=0}^m\binom mr\frac{2^r(n-2r)!}{n!}
=\sum_{r=0}^m\frac{1}{r!\prod_{j=1}^r(n-2j+1)}.
$$

The empty product is one. Consecutive summands have ratio $1/[(r+1)(n-2r-1)]\le1/m$ for $0\le r<m$. Thus $\operatorname{Var}_D(Z)/(n!)^2=1/(n-1)+O(n^{-2})$, and $Z/n!\to1$ in mean square. This estimates the squared permanent averaged over $X$; the probability of cancellation at a particular draw of $X$ remains open at the scale in Vu’s conjecture.
