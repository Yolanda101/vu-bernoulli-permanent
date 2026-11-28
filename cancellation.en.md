# Exact cancellation in the permanent of a random sign matrix

For an $n\times n$ matrix $A$ of independent uniform signs, set $p_n=\Pr(\operatorname{per}A=0)$ and $m=\lfloor n/2\rfloor$. Fix the pairs of rows $(1,2),(3,4),\ldots$. Write $T_{ij}=A_{2i-1,j}A_{2i,j}$ and $U_{ij}=A_{2i-1,j}$. The arrays $T,U$ and the possible unpaired row are independent. Write $q(T)=\Pr(\operatorname{per}A=0\mid T)$. Distinguish the unconditional mass $r_n$ of zero evaluations of a **nonzero** conditional polynomial from the conditional probability $r_n/\Pr(G)$ given that this polynomial is nonzero (event $G$).

## 1. Finite counts

| $n$ | $p_n$ | $r_n$ | $\Pr(\operatorname{per}A=0\mid G)$ |
| --- | --- | --- | --- |
| 8 | $708361394335/8796093022208$ | $708359297183/8796093022208$ | $708359297183/8796090925056$ |
| 9 | $61333984227906999/1152921504606846976$ | same as $p_9$ | same as $p_9$ |

The fixed-pair structural probability is $z_n=2^{-1-(m-1)(n-1)}$ for even $n\ge6$ and zero for odd $n$. Thus $r_n=p_n-z_n$. In particular, $r_8$ counts exactly $1{,}485{,}537{,}116{,}805{,}922{,}816$ of the $2^{64}$ square matrices. The structural classification holds for the designated pairing. A zero explained by a different pairing can contribute to $r_n$. [Pairing proof](./energy.en.md)

For order eight, normalizing the first row and column to $+1$ gives $2^{49}$ equally weighted matrices. Compress the first six rows by permuting rows and columns, then restore their order with orbit weights. This produces 27,008 orbits covering $2^{35}$ normalized six-row prefixes. The last two rows have $2^{14}$ choices. If $H_{ab}$ is the six-row permanent omitting columns $a,b$ for $a\ne b$, and $H_{aa}=0$, the final permanent is $x^\top H y$. A second implementation groups five prefix rows and completes three rows. The two algorithms agree on both $p_8$ and the fraction of prefixes admitting some zero last row. [Six-row program](./order_eight.cpp) · [Five-row cross-check](./order_eight_crosscheck.cpp)

For order nine, normalize the first row by column signs, encoding each six-row prefix column by a five-bit type. Flipping the other five prefix rows translates all nine types by a common vector. Nine is odd, so exactly one translate has XOR zero. The $8{,}544{,}965$ centered multisets give $18{,}366$ orbits under permutations of the first six rows (the group $S_6$). Weight by orbit size and the number of orderings of the multiset. These weights sum to $2^{40}$. Each of the final three rows has $2^8$ choices after fixing its first sign. Expansion over the three columns they occupy counts all $2^{64}$ normalized matrices. The zero count is $981{,}343{,}747{,}646{,}511{,}984$. An independent five-plus-four-row implementation uses 1,221 prefix orbits and agrees on all 52 occupied bins of the last-row completion histogram. [Five-row cross-check](./order_nine_crosscheck.cpp) The second and fourth moments computed from the cofactor vectors reproduce $362{,}880$ and $1{,}372{,}232{,}171{,}520$. The second moment follows from orthogonality. An independent reference for the moment enumeration through order nine is Facchi et al., Table II and Fig. 3. [Order-nine program](./order_nine.cpp) · [Facchi et al., arXiv:2610.27872](https://arxiv.org/abs/2610.27872)

If only the first $n-1$ rows are revealed, the probabilities of **existence** of at least one completing last row with zero permanent are $134492692693/137438953472$ at $n=8$ and $4402954823039427/4503599627370496$ at $n=9$. Both exceed $97\%$. In each case an independent last row chooses only one of the $2^n$ possible completions.

## 2. A finite formula for every fixed $T$

Assign a distinct unordered column pair to each labeled group, without reusing any column. At odd order the last column goes to the unpaired row. A group assigned columns $a,b$ contributes $U_{ia}U_{ib}(T_{ia}+T_{ib})$. Keep assignments where every such bracket is nonzero and let $L$ be their number. Every surviving summand has absolute coefficient $2^m$. Let $\beta_s\in\mathbb F_2$ record whether the coefficient is negative and $e_s\in\mathbb F_2^d$ record its free sign variables, including the unpaired entry if present. Here $d=n(n-m)$. The $e_s$ are distinct. Define $B=[e_1\;\cdots\;e_L]$, $C=\operatorname{im}B^\top$, and $D=\ker B$, all over $\mathbb F_2$. With $x$ uniform on $\mathbb F_2^d$,
$$
2^{-m}\operatorname{per}A=L-2\,\operatorname{wt}(\beta+B^\top x).
$$
Each word of the coset $\beta+C$ occurs with equal probability. Thus $q(T)=1$ at $L=0$, $q(T)=0$ at odd $L$, and otherwise $q(T)$ is the fraction of that coset of weight exactly $L/2$.

For even $L>0$, put $g_L=2^{-L}\binom{L}{L/2}$. Then
$$
q(T)=g_L\sum_{j=0}^{L/2}(-1)^j
\frac{\binom{L/2}{j}}{\binom L{2j}}
\sum_{\substack{w\in D\\ |w|=2j}}(-1)^{\beta\cdot w}. \tag{1}
$$
Indeed, expand the indicator of the middle layer in Walsh characters. Averaging a character over $\beta+C$ keeps exactly those indexed by $D$, with multiplier $(-1)^{\beta\cdot w}$. For $k=|w|$, the remaining coefficient divided by $g_L$ is $[t^k](1-t)^{L/2}(1+t)^{L/2}/\binom Lk$. This follows by double counting pairs of words with weights $k,L/2$, weighted by the parity of their intersection. The polynomial is $(1-t^2)^{L/2}$, giving (1). Averaging (1) over $L>0$, with odd $L$ contributing zero, gives $r_n$ exactly. The sum can be large to evaluate.

## 3. A bound on the two ends of the sum

Fix $0<\varepsilon<1/2$ and $J=\lfloor(1/2-\varepsilon)\log n/\log\log n\rfloor$. Uniformly for even $L>0$, the total of the absolute individual summands of (1) with $j\le J$ or $L/2-j\le J$ is at most
$$
\exp\{(-\varepsilon+o(1))\,n\log n\}.
$$
These are terms in a signed expansion. Only their combined magnitude, not the whole zero probability, is bounded here.

For the proof let $\chi_e(x)=(-1)^{e\cdot x}$ and $S=\sum_s\chi_{e_s}$. Orthogonality gives $\|S\|_2=\sqrt L$. Each summand has degree $n$ in the free signs. For $j\ge1$, let $M_{2j}(h)$ count size-$2j$ subsets of the allocations whose incidence vectors sum to $h$ in $\mathbb F_2^d$. Expanding the even power counts all ordered tuples with this sum, including repetitions, so
$$
(2j)!\,M_{2j}(h)\le\mathbb E[\chi_h S^{2j}]
\le \mathbb E S^{2j}\le (2j-1)^{jn}L^j .
$$
The final inequality is degree-$n$ hypercontractivity. [O'Donnell, Corollary 1.3](https://www.cs.cmu.edu/~odonnell/boolean-analysis/lecture16.pdf)

For the low layers take $h=0$. For the high layers take complements, which gives $h=\sum_s e_s$. The magnitude of the middle-layer Fourier coefficient agrees at weights $2j$ and $L-2j$. Also
$$
\frac{\binom{L/2}{j}}{\binom L{2j}}\frac{L^j}{(2j)!}
=\frac{1}{2^j j!}\prod_{i=1}^j\frac{L}{L-(2i-1)}.
$$
The conditional energy bound gives $\log L\ge n\log n-O(n)$ uniformly, so $g_L\le\exp(-\tfrac12 n\log n+O(n))$. The product is $1+o(1)$ uniformly for $j\le J$. The $j=0$ contribution at either end is at most $g_L$ and $j\log(2j-1)\le(1/2-\varepsilon+o(1))\log n$ for $1\le j\le J$. Summing proves the estimate. [Uniform energy bound](./energy.en.md)

## 4. An obstruction to a uniform conditional upper bound

Let $n=2m\ge6$. Set $T_{i1}=T_{i2}=s_i$, where both signs occur among the $s_i$. For $j\ge3$ take $T_{ij}=v_j$ independently of $i$, with $\prod_{j\ge3}v_j=-1$. Two groups have different unordered cuts, so $L>0$. For either global $\delta=\pm1$, impose $U_{i2}=\delta s_iU_{i1}$ for every $i$. Swap the two rows of every pair and interchange columns 1 and 2. The resulting first two columns equal the original ones multiplied by $\delta$; each remaining column is multiplied by $v_j$. Permuting rows and columns preserves the permanent, whereas multiplying the columns multiplies it by $\delta^2\prod_{j\ge3}v_j=-1$. Hence the permanent vanishes. The two choices of $\delta$ are disjoint and each has probability $2^{-m}$. Therefore
$$
q(T)\ge 2^{1-m}.
$$
For these two designated columns the probability over $T$ of the specified family is $(1-2^{1-m})2^{-m-1-(m-1)(n-2)}$. This follows by requiring equality in the first two columns, mixed $s_i$, common signs across all groups in the tail, and an odd number of negative tail columns. Thus the example rules out a pointwise super-exponential estimate over all nondegenerate $T$. Its probability under the original experiment is small enough to be consistent with Vu's conjecture.

This obstruction persists at the mean energy. Let $m$ be even, with $m/2$ positive leading signs. In the tail use $a=m-1-d$ plus signs and $b=m-1+d$ minus signs, where $d$ is even. The tail class sizes are odd. The two leading columns must go to groups of opposite signs and take one tail column each. The remaining groups split between the two tail classes. Consequently
$$
 L=2(m/2)^2 a b\binom{m-2}{(a-1)/2}
       \frac{(a-1)!(b-1)!}{2^{m-2}} .
$$
At $d=0$, $L/\mathbb E L=2^{m+1}\binom{m-2}{m/2-1}/\binom{2m}{m}\to1/\sqrt2$. For $d=O(\sqrt m)$ the ratio $L(d)/L(0)$ is $\exp(d^2/(2m)+o(1))$ by Stirling's formula: the product of the two tail factorials contributes $\exp(d^2/m+o(1))$, and the central binomial factor contributes $\exp(-d^2/(2m)+o(1))$. Taking the nearest even integer to $\sqrt{m\log 2}$ gives $L/\mathbb E L\to1$ while $q(T)\ge2^{1-m}$. Thus a fiber with essentially the mean number of assignments can still have exponentially frequent exact cancellation.

For $n=6$, take $s=(+,+,-)$ and $v=(-,+,+,+)$. In this fiber $q(T)=3/8$. Column 3 must be paired with one of columns 1 and 2 by group 3. Write $J_0=\{4,5,6\}$. Whichever of groups 1 and 2 takes the other leading column has coefficients
$c_1=(\prod_{j\in J_0}U_{2j})\sum_{j\in J_0}U_{1j}U_{2j}$ and $c_2$ with groups 1 and 2 interchanged. Hence $|c_1|=|c_2|>0$. Up to a common factor, the permanent is $U_{31}(c_1U_{12}+c_2U_{22})+U_{32}(c_1U_{11}+c_2U_{21})$. Conditional on the tails and the signs of group 3, the two independent symmetric sums have three atoms, with masses $1/4,1/2,1/4$. The collision probability is $3/8$. The verifier also checks all $2^{18}$ free sign choices and compares (1) with direct permutation expansion in every raw fiber at orders three and four. [Exact checks](./check_cancellation.py)

## 5. The remaining estimate

For any sequence $h_n\to\infty$, the high-allocation event $L>h_n n!/4^m$ has super-exponentially small probability. In particular its **actual** contribution to $r_n$ is super-exponentially small. The moment proof and a separate proof using positive Fourier coefficients are provided below. Inside the retained range even profiles with $L/\mathbb E L\to1$ may have the behavior of Section 4. [High-moment bound](./energy_tail.md) · [Elementary bound](./energy_tail_elementary.md)

One can also remove the displayed low-rank obstruction in the original probability space. Let $R$ be the rank of the $m$ binary ratio rows modulo the all-ones vector. These rows are independent uniform vectors in dimension $n-1$. If $m-R\ge s$, the left kernel contains an $s$-dimensional subspace of $\mathbb F_2^m$. For any fixed such subspace the probability of containment is $2^{-s(n-1)}$. A union bound over subspaces gives
$$
\Pr(m-R\ge s)\le {m\brack s}_2\,2^{-s(n-1)}
\le C\,2^{-s(n-1-m+s)}
$$
for $1\le s\le m$, since the Gaussian binomial is at most $2^{s(m-s)}\prod_{j\ge1}(1-2^{-j})^{-1}$. In particular, a rank deficit at least $s_n\to\infty$ has super-exponentially small probability. The example in Section 4 has rank at most two. Both cutoffs may be applied together. They give no pointwise estimate on the remaining conditional probabilities. Some fibers also admit an exact arithmetic test for $q(T)=0$. [Dyadic tests](./dyadic_fibers.md)


Let $H(T)$ be the sum in (1), **including** $g_L$, over $J<j<L/2-J$; set $H=0$ for $L=0$ or odd $L$. The endpoint estimate and nonnegativity of $q$ on $G$ imply
$$
\left|r_n-\mathbb E_T|H(T)|\right|
\le \exp\{(-\varepsilon+o(1))n\log n\}.
$$
Taking absolute values word by word in the middle layers creates a sum of size at least $2^{L/2-O(n^2)}/O(\sqrt L)$ even in a central window of width $O(\sqrt L)$. Signs within the expansion matter. [Proof for absolute sums](./absolute_sums.md)

Thus what remains is to control the signed sum within those middle layers after averaging over $T$. Hunter, Kwan and Sauermann prove $p_n\le e^{-c_0 n}$ for an absolute $c_0>0$. The argument above supplies neither a super-exponential upper bound on this average nor a counterexample to the conjecture. [Hunter, Kwan and Sauermann, Theorem 1.1](https://arxiv.org/abs/2509.22577)
