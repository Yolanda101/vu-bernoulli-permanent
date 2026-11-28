# The exact simultaneous zero probability for an $8\times10$ sign matrix

Let $A$ have 80 independent uniform entries in $\{-1,1\}$. Among its 45 choices of eight labeled columns, let $F$ be the event that every resulting permanent is zero. Then

$$
\Pr(F)=\frac{26775}{9007199254740992}.
$$

### 1. Two low bits restrict the columns to a binary code

Multiply each row by its first entry. This changes each minor's permanent by the same sign and makes the first column all ones. Encode negative entries of each column by a bit vector. The ten vectors are now $0,v_1,\ldots,v_9$; conditional on the original first column, the nine vectors are still independent and uniform in $\mathbb F_2^8$.

For any eight columns $T$, let $m_i$ count the matchings of size $i$ in their binary indicator matrix. Expansion of the signs $1-2b$ gives $P_T=\sum_{i=0}^8(-2)^i(8-i)!m_i$. Reducing the integer coefficients yields

$$
P_T/32\equiv m_1+2(m_2+m_3+m_5)\pmod4.
$$

If all $P_T$ vanish, every eight-column total weight is even. Swapping one selected column shows that all ten column weights have the same parity. The first column has weight zero, so they are all even.

For even columns the odd matching counts $m_3,m_5$ are even. To see this, fix an odd number $d$ of columns, distinguish one column, place a one in it and injectively place ones from the others into rows. The count summed over the distinguished column is even by the even column weights. Each injective placement has been counted $d$ times, and each placement with a single colliding pair twice. Also $m_2\equiv\sum_{i<j}v_i\cdot v_j\pmod2$ on the selected columns. Thus with $q(x)=\mathrm{wt}(x)/2\pmod2$ on the even-weight space $E$,

$$
P_T/64\equiv q\left(\bigoplus_{j\in T}v_j\right)\pmod2.
$$

Here the first, zero column is included in the notation. The polar form of $q$ is the binary dot product. Let $S=\sum_{i=1}^9v_i$. Omitting two columns gives $q(S+v_i)=q(S+v_i+v_j)=0$ for all distinct positive indices. Polarization gives $v_i\cdot v_j=q(S)$ for $i\ne j$. Each $v_i\cdot S=8q(S)=0$, whence $q(v_i)=q(S)$. If $q(S)=1$, the nine vectors would have Gram matrix $J+I$ of binary rank eight. Their dot products factor through $V=E/\langle\mathbf1\rangle$, of dimension six, a contradiction. Consequently their span is *doubly even*: every word has weight divisible by four. Conversely this condition makes all 45 permanents divisible by 128.

### 2. Why the possible codes give Walsh columns

The form $q$ descends to $V$, since $\mathbf1$ has weight eight and is orthogonal to $E$. It is nonsingular there. Index the eight coordinates by $x\in\mathbb F_2^3$. The evaluations of affine functions $a\cdot x+b$ form a doubly-even four-dimensional code; its image in $V$ is a three-dimensional totally singular subspace. Thus $V$ is a sum of three hyperbolic planes. Every totally singular subspace extends to dimension three, by splitting off hyperbolic pairs. In hyperbolic dimension $2h$, the form $x\cdot y$ has $(2^{h-1}+1)(2^h-1)$ nonzero zeros. Counting ordered bases of maximal totally singular subspaces gives $35\,(2\cdot9)\,(4\cdot2)$ choices. Dividing by $7\cdot6\cdot4$ gives 30 subspaces.

The coordinate permutations preserving the affine-function code are precisely the affine bijections of $\mathbb F_2^3$: the three coordinate functions must remain affine, and conversely each affine bijection preserves the code. The orbit therefore has $8!/(8\cdot168)=30$ members, including all maximal subspaces after quotienting by $\mathbf1$. Up to a row permutation and column signs, every candidate for $F$ consequently has columns $\chi_a(x)=(-1)^{a\cdot x}$.

For eight such columns the permanent vanishes exactly when their labels have nonzero XOR. Indeed a nonzero XOR permits a translation of the rows that reverses the product of the column signs. For the converse, fix seven columns. Their cofactor vector is nonzero: the matching expansion for order seven has its constant coefficient $7!$ of 2-adic valuation four, and all higher matching coefficients have valuation at least five. Pair the cofactor vector with each of the eight orthogonal characters. The translation argument makes seven of these projections zero, leaving a nonzero projection at the unique label giving total XOR zero. This is Crespi's Sylvester suppression criterion (Propositions 5 and 6). [Crespi, *Physical Review A* 91, 013811 (2015)](https://doi.org/10.1103/PhysRevA.91.013811)

### 3. Counting the label sequences

The ten labels include the initial zero. Let $g$ be their total XOR and $h$ the dimension of their span. All eight-column permanents vanish precisely when no pair of distinct positions has labels summing to $g$. If $g=0$, a repeated label violates the condition; repetition is unavoidable with ten labels in an eight-element space. For $g\ne0$ the support takes at most one member from each pair $\{x,x+g\}$ in its span. It contains zero and a basis, so $h+1\le2^{h-1}$. This excludes dimensions one and two. In dimension three the four types must be $0,a,b,c$ with $a,b,c$ a basis. The possible two-position sums are zero (by repetition), the three basis vectors, and their three pairwise sums. Thus $g=a+b+c$, equivalent to all three nonzero labels having odd multiplicities. This condition is sufficient as well.

Each successful tuple spans its unique maximal subspace. There are 30 such spaces and $168/6=28$ unordered bases per space. After the prescribed initial zero, the number of ordered nine-label tails on a fixed basis with the three required parities is

$$
\frac18\sum_{u,v,w=\pm1}uvw(1+u+v+w)^9
=\frac{4^9-2\cdot2^9}{8}=32640.
$$

The nine columns have even weight with probability $2^{-9}$. Conditional on this event, their images are independent and uniform in the 64-element space $V$; lifts differ only by column signs. The required probability is therefore $30\cdot28\cdot32640/128^9$.

Run `python3 dyadic.py` to check the finite counts. It checks all 6,435 eight-label multisets by integer permanent computation and all 11,440 nine-label tail multisets with their ordered multiplicities. [Verification script](./dyadic.py)
