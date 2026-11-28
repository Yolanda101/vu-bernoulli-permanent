# Simultaneous vanishing of permanent minors at a power-of-two order

Let $r=2^k$ with $k\ge3$, let $w\ge r+2$, and write an $r\times w$ sign matrix as $A=J-2B$, where $J$ is all ones. Regard the columns $v_0,\ldots,v_{w-1}$ of $B$ as binary vectors. For a set $S$ of $r$ columns, let $P_S$ be the permanent of the resulting square matrix. Every $P_S$ is divisible by $2^{r-k}$. We call the rectangle **flat** if every $P_S$ is exactly zero.

The two lowest binary digits of all $P_S/2^{r-k}$ vanish simultaneously exactly when the binary linear code

$$
C=\operatorname{span}_{\mathbb F_2}\{v_i+v_0:1\le i<w\}
$$

is **doubly even**, meaning every codeword has Hamming weight divisible by four. Such a code is self-orthogonal under the binary dot product. The span is independent of the base column because it also equals the span of all pairwise column differences. For independent fair signs this characterization bounds the probability of flatness by $2^{-r(w-1)/2+r^2/8+O(r)}$. It concerns a simultaneous obstruction during row exposure. A square permanent can vanish even when its exposed minors include nonzero entries.

## 1. The two divisibility tests

First take $B$ square of order $r$. Write $M_j(B)$ for the number of matchings of size $j$ among its one entries and $M_0=1$. Expanding the permanent and choosing those factors contributed by $-2B$ gives the integer identity

$$
\operatorname{per}(J-2B)=\sum_{j=0}^r (-2)^j(r-j)!M_j(B).
$$

Each matching of size $j$ extends to $(r-j)!$ permutations. Let $s_2(a)$ be the number of ones in the binary expansion of $a$. Counting multiples of powers of two in $a!$ gives $v_2(a!)=\sum_{h\ge1}\lfloor a/2^h\rfloor=a-s_2(a)$, including $a=0$. Thus the coefficient of $M_j$ has valuation $r-s_2(r-j)$. Among $0,\ldots,r$, only $r-1$ has $k$ ones. Exactly the numbers $r-1-2^a$, $0\le a<k$, have $k-1$ ones; here $k\ge3$ excludes $r$ itself. Hence

$$
 \operatorname{per}(J-2B)/2^{r-k}\equiv M_1(B)\pmod2.
$$

Suppose now that every column has even weight. In particular $M_1$ is even. At the next digit the odd parts of all nonzero contributing coefficients reduce to one, and we obtain

$$
 \operatorname{per}(J-2B)/2^{r-k+1}
 \equiv M_1(B)/2+\sum_{a=0}^{k-1}M_{1+2^a}(B)\pmod2.
$$

For odd $j$, fix any $j$ columns. For each distinguished column, sum the entry products of assignments to rows that are injective on the remaining $j-1$ columns, allowing the distinguished column any row. This sum is even because the distinguished column has even weight. Sum this argument over the $j$ possible distinguished columns. Each injective assignment is counted $j$ times, and each assignment with a single colliding pair is counted twice. All other assignments contribute zero. Since $j$ is odd, the number of matchings on the chosen columns is even. Summing over column choices proves $M_j(B)=0\pmod2$ for all odd $j$.

Only $M_2$ survives in the displayed sum. For distinct columns $v_i,v_j$ the number of ways to select ones in different rows is $\operatorname{wt}(v_i)\operatorname{wt}(v_j)-|\operatorname{supp}(v_i)\cap\operatorname{supp}(v_j)|$. Its parity equals $v_i\cdot v_j$. On the even-weight subspace set $q(x)=\operatorname{wt}(x)/2\pmod2$. The weight formula for a symmetric difference gives $q(x+y)=q(x)+q(y)+x\cdot y$. Since $M_1/2=\sum_i\operatorname{wt}(v_i)/2$, the second test is

$$
\boxed{\operatorname{per}(J-2B)/2^{r-k+1}\equiv q\!\left(\sum_i v_i\right)\pmod2.}
$$

The sum inside $q$ is over $\mathbb F_2$.

## 2. Characterizing simultaneous divisibility

Assume $2^{r-k+2}$ divides all $P_S$. The first test shows that the sum of the column-weight parities is even on each $r$-subset. Exchanging one column while keeping $r-1$ common columns shows all columns have the same parity. If this parity is odd, negate a single entire row of $A$. This operation makes every binary column even, multiplies each $P_S$ by $-1$, and preserves all differences $v_i+v_j$.

Start with $w=r+2$. Put $u_i=v_i+v_0$ (so $u_0=0$) and $W=\sum_i u_i=\sum_i v_i$, because $r+2$ is even. Keeping all columns except $i,j$, the second test says $q(W+u_i+u_j)=0$ for every distinct pair. Define $\beta_i=q(u_i)+W\cdot u_i$. Pairs with index zero give $\beta_i=q(W)$ for $i\ne0$. Expanding the other equations then gives $u_i\cdot u_j=q(W)$ for distinct nonzero indices.

If $q(W)=1$, the Gram matrix of the $r+1$ vectors with nonzero indices is $I+J$ over $\mathbb F_2$. Its diagonal entries vanish since each $u_i$ has even weight. In its odd dimension $r+1$ the kernel of $I+J$ consists of the constant vectors, so its rank is $r$. But all the $u_i$ lie in the $(r-1)$-dimensional even-weight subspace. This contradiction gives $q(W)=0$. The differences are pairwise orthogonal, $W\cdot u_i=0$, and $q(u_i)=0$. Polarization now shows $q$ vanishes on their entire span.

For $w>r+2$, apply the result to an $r+2$ column subset containing the base column and any chosen pair of other columns. This proves $q(u_i)=0$ for all differences and $u_i\cdot u_j=0$ for all pairs, hence double evenness on the full span.

Conversely, if the differences span a doubly even code, all columns have common weight parity. Normalize one row if necessary. The sum of any $r$ columns is a sum of differences, because $r$ is even. It belongs to $C$, so its $q$ value is zero. Both tests apply and give the required divisibility on every $r$-subset. This equivalence determines two binary digits. Higher digits remain relevant to the exact zero event.

## 3. Probability under independent signs

Conditional on $v_0$, the $w-1$ differences are independent uniform elements of $\mathbb F_2^r$. Bound the probability that they all lie in some self-orthogonal subspace of dimension $d\le r/2$. To count such spaces, form an ordered basis. After $j$ independent vectors have been chosen, their orthogonal complement has size $2^{r-j}$ by nondegeneracy of the ambient dot product. The number of admissible ordered bases is at most $2^{rd-\binom d2}$. Each space has exactly $2^{d^2}\prod_{i=1}^d(1-2^{-i})$ ordered bases, and the product is bounded below by a positive absolute constant. A union bound gives

$$
 \Pr(\text{flat})\le C_0\sum_{0\le d\le r/2}
  2^{rd-\binom d2-d^2-(r-d)(w-1)}.
$$

The exponent increases to the endpoint: its increment from $d$ to $d+1$ is $r+w-2-3d>0$ for $d<r/2$ and $w\ge r+2$. At $d=r/2$ it equals $-r(w-1)/2+r^2/8+r/4$. Absorbing the number of terms gives

$$
 \Pr(\text{flat})\le 2^{-r(w-1)/2+r^2/8+O(r)},\qquad
 \Pr(\text{flat at }w=r+2)\le 2^{-3r^2/8+O(r)} .
$$

In an $n\times n$ matrix choose $r$ to be the largest power of two at most $n-2$, for sufficiently large $n$. For a specified set of $r$ rows use $w=n$; a union over every choice of rows costs at most $2^n$. Since $r>(n-2)/2$ and $-r(n-1)/2+r^2/8$ decreases over this range, the probability that **some** such row set is flat is at most $2^{-7n^2/32+O(n)}$.

## Relation to previous work

Tao and Vu study random permanents by exposing rows and tracking minors. Wanless discusses exact nonvanishing phenomena for sign permanents, including Mersenne orders. MacWilliams, Sloane and Thompson study doubly even self-dual binary codes. These works motivate the questions here. The matching parity argument, rectangular two-digit criterion and counting estimates above include their own derivations. The superexponential zero-probability conjecture for the full square permanent remains unresolved by these estimates.

- T. Tao and V. Vu (2009), *On the permanent of random Bernoulli matrices*. [Journal](https://doi.org/10.1016/j.aim.2008.09.006)
- I. M. Wanless (2005), *Permanents of matrices of signed ones*. [Journal](https://doi.org/10.1080/03081080500093990)
- F. J. MacWilliams, N. J. A. Sloane and J. G. Thompson (1972), *Good self dual codes exist*. [Journal](https://doi.org/10.1016/0012-365X(72)90030-1)
