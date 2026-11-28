# Zero permanents of random sign matrices and partial assignments

28 November 2026 · Research notes on Problem 8 · [中文](./research.zh.md)

## 1. The conjecture and the probability bound

Let the $n^2$ entries of $A_n$ be independent, each uniform on $\{-1,+1\}$. Write
$$
p_n=\Pr(\operatorname{per}A_n=0),\qquad
\operatorname{per}A_n=\sum_{\pi\in S_n}\prod_{i=1}^n a_{i,\pi(i)}.
$$
Vu conjectured that for every $c>0$, all sufficiently large $n$ satisfy $p_n\le e^{-cn}$. Theorem 1.1 of Hunter, Kwan and Sauermann gives an absolute $c_0>0$ such that $\Pr(\operatorname{per}A_n=x)\le e^{-c_0n}$ for every real $x$. The general case of Vu’s conjecture remains open in the literature verified for this note. Wanless records the exact existence criterion, giving $p_n=0$ if and only if $n+1$ is a power of two. To refute the conjecture, one would need a constant $C$ and infinitely many orders with $p_n\ge e^{-Cn}$. The sources are listed in Section 5.

## 2. How many entries does it take to force a zero?

A **zero certificate** specifies positions and their signs so that every sign completion has zero permanent. Let $s_n$ be the smallest number of specified entries in such a certificate, with $s_n=+\infty$ if none exists. Any one certificate specifying $s$ entries occurs with probability $2^{-s}$ in the independent model.

**Theorem 1.** Set $r=2^{\lfloor\log_2(n+1)\rfloor}$ and $m=r-1$. If $m<n$, then $s_n\ge nr$. More precisely, if the free entries contain $n-m$ positions in distinct rows and columns, then every assignment to the other positions has a completion with nonzero permanent.

**Proof.** First consider any sign matrix $D$ of order $m=2^k-1$. Write $D=J-2B$, where $J$ is the all-ones matrix and $B$ has entries in $\{0,1\}$. Let $R_j(B)$ be the number of ways to choose $j$ ones in distinct rows and columns, with $R_0=1$. Each such choice extends to $(m-j)!$ permutations, so
$$
\operatorname{per}D=\sum_{j=0}^m(-2)^j(m-j)!\,R_j(B).
$$
Write $s_2(u)$ for the number of ones in the binary expansion of $u$. By $v_2(u!)=u-s_2(u)$, the coefficient $2^j(m-j)!$ has 2-adic valuation $m-s_2(m-j)$. Exactly one integer in $[0,m]$ has $k$ ones, namely $m$. Thus $j=0$ contributes the unique term with the smallest valuation, giving $v_2(\operatorname{per}D)=m-k$.

Take a matching of $d=n-m$ free entries, assign signs to every other entry, and denote the matching signs by $z_1,\ldots,z_d$. The permanent is a multilinear polynomial $P(z)$. Permutations using the entire matching restrict to all permutations between the remaining $m$ rows and columns. For their submatrix $D$,
$$
[z_1\cdots z_d]P=\operatorname{per}D
=2^{-d}\sum_{z\in\{\pm1\}^{d}}P(z)\prod_i z_i\ne0 .
$$
Hence $P(z)\ne0$ for some choice of signs.

Finally, if $s<nr$ entries are specified, the expected number of specified entries hit by a uniformly random permutation is $s/n<r=m+1$. Some permutation therefore hits at most $m$ specified entries, furnishing the required free matching. When $m=n$, the first part of the proof gives $s_n=+\infty$. ∎

**Theorem 2.** For $k\ge1$, let $r=2^k$. Every $n=r+j$ with $0\le j<k$ satisfies $s_n=nr$.

**Proof.** Specify the first $r$ rows and index them by $x\in\mathbb F_2^k$. On those rows the first $r-1$ columns are all ones. The final $j+1$ columns are the distinct coordinate characters $(-1)^{x_1},\ldots,(-1)^{x_{j+1}}$. Any choice of $r$ columns includes a character column $i$. The row permutation $x\mapsto x+e_i$ flips precisely that column among the chosen columns. The permutation preserves the permanent and the sign flip negates it. Therefore every such square submatrix has zero permanent. Expanding along the first $r$ rows gives zero for every completion of the remaining rows. This fixes exactly $nr$ entries. Throughout the stated range the largest Mersenne number at most $n$ is $r-1$, so Theorem 1 supplies the matching lower bound. ∎

For $n=4,5,8,9,10$, the respective minima are $16,20,64,72,80$. At $n=5$, use three constant columns and the two coordinate characters on the four prescribed rows. Every fifth row is allowed. This one certificate occurs with probability $2^{-20}$. Counting all five-by-five matrices instead gives total zero probability $2525/8192$.

## 3. Sign-reversing row and column symmetries

Some zero certificates impose relations between entries. Suppose row and column permutations $\pi,\sigma$ and fixed signs $u_i,v_j$ satisfy
$$
a_{\pi(i),\sigma(j)}=u_i v_j a_{ij},
\qquad \prod_i u_i\prod_j v_j=-1.
$$
The permanent then equals its own negative. Let $S_n$ be the event that at least one such symmetry exists. For odd $n$, $\Pr(S_n)=0$. For even $n$,
$$
2^{-n^2/2}\ \le\ \Pr(S_n)\ \le\ (n!)^2\,2^{2n-n^2/2}.
$$

**Proof.** Multiplying over all cells gives $(\prod u_i\prod v_j)^n=1$, ruling out odd $n$. Suppose the permutations have fixed points $i_0,j_0$, respectively. Multiplying down the fixed column and across the fixed row gives $\prod u_i=v_{j_0}^n$ and $\prod v_j=u_{i_0}^n$. The fixed cell requires $u_{i_0}v_{j_0}=1$. This contradicts the stipulated total sign. The permutation of cells therefore has no fixed point and has at most $n^2/2$ orbits. Each orbit allows at most one free sign. A union bound over the permutations and sign choices gives the upper bound. For the lower bound, pair the rows and fix a vector $v$ whose entries multiply to $-1$. Require the second row of each pair to be the first multiplied entrywise by $v$. This imposes $n^2/2$ independent binary constraints and exchanging all the row pairs gives the required symmetry. ∎

## 4. The remaining probability estimate

There is also a bound for constraints prescribing products of arbitrarily placed signs. For sufficiently large $n$, any consistent collection of $D\le10^{-5}n\ln n$ independent constraints of this type allows a nonzero permanent. Even the union of $e^{Cn}$ affine subspaces contained in the zero set has super-exponentially small probability for fixed $C$. The proof compares conditional second moments. [Full proof of the affine bound](./affine.en.md)

Expose the first $n-1$ rows, forming a matrix $B$. Let $b_j$ be the permanent after deleting column $j$ from $B$. Let $Z(B)$ count sign rows satisfying $\sum_j\varepsilon_j b_j=0$, and put $q_n=\Pr_B(Z(B)>0)$. The last row is independent and uniform, so
$$
p_n=2^{-n}\mathbb E Z(B),\qquad 2^{1-n}q_n\le p_n\le q_n .
$$
Every successful sign row occurs together with its negative. Thus Vu’s conjecture is equivalent to super-exponential decay of $q_n$. At $n=2^k$, an all-ones prefix has $b_j=(n-1)!$ for every $j$. Its conditional zero probability is $2^{-n}\binom{n}{n/2}$. The prefix itself is rare. The outstanding estimate concerns the probability that a *random* prefix admits even one exact sign balance. The preceding results control specific classes of events and leave that estimate open.

## 5. Finite checks and references

Run `python3 verify.py` to recompute the zero probabilities for $2\le n\le5$ and to check the character construction at all the indicated sizes for $r=2,4,8$. The script also enumerates all order-four matrices and checks the Fourier calculation on four affine cosets, giving conditional second moments 18, 22, 22 and 34. All calculations use integers. The Lean source treats the sign-sum counting lemma for arbitrary lists of integers. The README gives its scope.

- V. H. Vu (2021), *Recent progress in combinatorial random matrix theory*, Conjecture 6.12. [Paper](https://arxiv.org/pdf/2005.02797)
- Z. Hunter, M. Kwan, L. Sauermann (2025), *Exponential anticoncentration of the permanent*, Theorem 1.1 and §1.4. [Paper](https://arxiv.org/abs/2509.22577)
- I. M. Wanless (2005), *Permanents of matrices of signed ones*, Linear and Multilinear Algebra 53, 427–433. [Journal](https://doi.org/10.1080/03081080500093990)
- A. Crespi (2015), *Suppression laws for multi-particle interference in Sylvester interferometers*. Propositions 5–7 give the XOR vanishing criterion for Sylvester character matrices, including the character minors in Theorem 2. [Paper](https://arxiv.org/abs/1502.06372)
