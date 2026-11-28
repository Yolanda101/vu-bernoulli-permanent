# Row exposure and exact cancellation in the last row

[中文](./exposure.zh.md) · [Contents](./README.md)

### Extending a minor by one row

Let $P_k(S)$ be the permanent of the square submatrix in the first $k$ rows and the columns in $S$. After those rows are revealed, the values $P_k(S)$ are fixed. The signs $\varepsilon_j$ in the next row are still independent and uniform. Expansion along that row gives, for $|T|=k+1$,
$$
P_{k+1}(T)=\sum_{j\in T}\varepsilon_jP_k(T\setminus\{j\}).
$$
Fix $S$ of size $k$ with $b=P_k(S)\ne0$, and reveal the new entries on $S$. Each new column $j\notin S$ gives $P_{k+1}(S\cup\{j\})=C_j+\varepsilon_j b$ for an already determined $C_j$. The two values differ by $2b$, so at least one has magnitude at least $|b|$. Distinct new columns use distinct independent signs. The probability that every one of these $n-k$ extensions has magnitude below $|b|$ is at most $2^{-(n-k)}$. This is the content of Lemmas 4.1–4.2 of Tao and Vu. Their proof also tracks the number of large minors, the contributions of several smaller minors to one extension, and anticoncentration near the last row. They obtain typical magnitude $n^{(1/2+o(1))n}$. [Tao and Vu](https://arxiv.org/pdf/0804.2362)

For example, start with an all-ones first row in order four. Starting from the first column, if the first entry of the second row is $+1$, the three two-column extensions have permanents $1+\varepsilon_j$ for $j=2,3,4$. All three vanish with conditional probability $1/8$.

### The final cancellation

For the first $n-1$ rows $B$, let $b_j$ be the permanent after deleting column $j$. At the last step there is one full square and we must estimate the probability of $\sum_j\varepsilon_j b_j=0$. For even $n$, an all-ones prefix has $b_j=(n-1)!$ for every $j$ and conditional zero probability $\binom n{n/2}2^{-n}$. Even large nonzero cofactors can cancel. The prefix itself has probability $2^{-n(n-1)}$, illustrating why the distribution of the random prefix matters.

Let $Z(B)$ count sign rows giving zero, $q_n=\Pr(Z(B)>0)$, and $p_n=2^{-n}\mathbb E Z(B)$. Exact prefix enumeration and an independent full-matrix count agree on $p_n$. [C++ verification](./prefixes.cpp)

| $n$ | A zero completion exists $q_n$ | Zero probability of the square $p_n$ |
| --- | --- | --- |
| 2 | $1$ | $1/2$ |
| 3 | $0$ | $0$ |
| 4 | $1$ | $21/64$ |
| 5 | $495/512$ | $2525/8192$ |
| 6 | $487493/524288$ | $1093415/4194304$ |

### A barrier for an absolute-value estimate

For integer $b$, set $\phi_b(\theta)=\prod_j\cos(b_j\theta)$. Its mean on $[0,2\pi]$ is the conditional zero probability of the sign sum. Taking the absolute value inside the integral yields an upper bound that is **at least $2^{-n}$ for every prefix**. Indeed, $|\phi_b|\ge|\phi_b|^2$, and the mean of the square is the probability of a collision of two independent sign sums. Identical sign rows alone have probability $2^{-n}$. A super-exponential Fourier estimate must retain cancellation across frequencies or exploit randomness of the prefix before taking absolute values.

### Which part of the zero probability do the bounds control?

If every maximal minor of an exposed row set has zero permanent, then every completion has zero permanent. Conversely, a nonzero minor is the coefficient of the product along any fixed matching of the remaining rows and columns in the completion polynomial, so a nonzero completion exists. The power-of-two row bound concerns exactly this event. [Simultaneous vanishing](./flat.en.md)

Pairing rows and exposing only the entrywise products within each pair gives another view. Its conditional second moment measures the mean square over the remaining signs. The pairing chapter counts the event where the expansion vanishes identically. Surviving terms may still cancel at the realized signs. [Row pairing](./pairing.en.md) · [Conditional second moment](./energy.en.md)
