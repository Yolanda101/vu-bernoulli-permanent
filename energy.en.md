# Conditional second moments after pairing the rows

Let $A$ be an $n\times n$ matrix of independent uniform signs and put $m=\lfloor n/2\rfloor$. For its first $2m$ rows write $A_{2i-1,j}=U_{ij}$ and $A_{2i,j}=T_{ij}U_{ij}$. The entries of $U,T$ are independent uniform signs. Write $E_n(T)=\mathbb E[\operatorname{per}(A)^2\mid T]$. The unconditional second moment equals $n!$ by orthogonality of the distinct permutation monomials.

**Theorem.** There is an absolute $c>0$ with the following properties.

- For $n=2m$, $m\ge3$, either $E_n(T)=0$ or $E_n(T)\ge c\,n!m^{-3/2}$. The zero case has probability exactly $2^{-1-(n-1)(m-1)}$.
- For $n=2m+1$, every $T$ satisfies $E_n(T)\ge4^m(m!)^2$, which is asymptotic to $n!\sqrt{\pi}/(2\sqrt m)$ as $m\to\infty$.

**Expansion.** At even order assign one unordered pair of columns to each labelled row group. For group $i$ and columns $j,k$, summing the two orders gives $U_{ij}U_{ik}(T_{ij}+T_{ik})$. Let $Z(T)$ count the assignments using matching signs in each group. Distinct assignments give distinct products of the independent $U$ variables. Orthogonality gives $E_{2m}(T)=4^m Z(T)$. At odd order expand along the unpaired row. Its independent signs eliminate cross terms, yielding $E_{2m+1}(T)=4^m Z_*(T)$, where $Z_*$ counts assignments of one pair per group with one column left over.

**Odd order.** Process the groups in any fixed order. Whenever $2k+1$ columns remain, the current group has at least $k^2$ monochromatic pairs: for a split into classes of sizes $a,2k+1-a$, the sum of their two binomial coefficients of order two is smallest at $a=k$ or $k+1$. Multiplying the numbers of choices for $k=m,\ldots,1$ gives $Z_*\ge(m!)^2$. Stirling's formula gives the stated ratio.

**Even order with a common bipartition.** View each row of $T$ as an unordered bipartition of the columns, allowing an empty class. If all bipartitions coincide, every chosen pair removes two elements of one class. Odd class sizes make a complete assignment impossible. If both sizes are even, any monochromatic choice preserves their parity. With $2k$ columns remaining there are at least $k(k-1)$ choices, and the final two columns are monochromatic. Thus $Z\ge m!(m-1)!$. Conditional on the first row, the probability that every remaining row induces the same bipartition is $(2^{1-n})^{m-1}$. The first row has an odd positive class with probability $1/2$.

**Even order with two different bipartitions.** Choose two such groups $P,Q$. Their four intersections include a largest cell $U_0$ of size at least $\lceil m/2\rceil$. Let $X,Y$ be its two parent classes, so $U_0=X\cap Y$. Their symmetric difference is nonempty, since $X=Y$ would make the bipartitions identical. Fix $w\in X\mathbin{\triangle}Y$. For each pair $\{u,v\}\subset U_0$, reserve the three columns $u,v,w$. One special group is constant on this triple and the other uses both signs.

Use the other $m-2$ groups on the unreserved columns. The odd-order count gives at least $((m-2)!)^2$ ways to do this, leaving one more column $z$. In the special group that uses both signs, pair $z$ with a reserved column of the same sign. The other two reserved columns form a valid pair in the constant group. Fix any deterministic rule for ties. In any completed assignment the four columns given to $P,Q$ are determined. Since $w$ is fixed, at most three choices of $\{u,v\}$ could have produced it. Thus
$$
Z(T)\ge\frac13\binom{\lceil m/2\rceil}{2}((m-2)!)^2.
$$
After multiplication by $4^m/(2m)!$, this lower bound is asymptotic to $\sqrt{\pi}\,m^{-3/2}/24$. The common even-class case gives a larger order of magnitude. This also completes the classification needed for the zero probability.

The count can keep every $w\in X\mathbin{\triangle}Y$. Each reserved triple inside the final four columns identifies its unique member outside $U_0$, so the overcount is at most four. Consequently $Z\ge |X\mathbin{\triangle}Y|\binom{|U_0|}{2}((m-2)!)^2/4$. In particular, if some two unordered bipartitions differ in at least $\alpha m$ positions under either alignment, then $E_{2m}(T)\ge c_\alpha(2m)!\,m^{-1/2}$.

**A small positive energy.** For odd $m\ge3$, let the first $m-1$ groups all induce a common cut of sizes $m,m$. In the last group flip one distinguished positive column $w$. The last group must remove one column from each original class so both remaining sizes are even. Its pair therefore consists of $w$ and one of the $m$ original negative columns. Exactly half of the other groups must take positive columns. Counting their assignments gives
$$
Z=m\binom{m-1}{(m-1)/2}\frac{((m-1)!)^2}{2^{m-1}},\qquad
\frac{E_{2m}(T)}{(2m)!}
=\frac{2^{m+1}}{m}\frac{\binom{m-1}{(m-1)/2}}{\binom{2m}{m}}
\sim \frac{\sqrt2}{m}.
$$
Thus the uniform lower bound on positive energies and this upper example differ by a factor of order $\sqrt m$.

**Remaining cancellation.** Put $G_n=\{E_n(T)>0\}$ and $q(T)=\Pr(\operatorname{per}(A)=0\mid T)$. For sufficiently large $n$,
$$
\Pr(\operatorname{per}(A)=0)=\mathbb E_T[q(T)\mathbf1_{G_n}]+\Pr_T(G_n^c).
$$
The second term vanishes at odd order and equals $2^{-1-(n-1)(m-1)}$ at even order. In particular, for each fixed $\eta>0$, $\Pr(E_n(T)<e^{-\eta n}n!)$ equals that same exceptional probability for all sufficiently large $n$. Vu's conjecture is equivalent to super-exponential decay of the first term. The polynomial lower bound on the conditional second moment allows exact cancellation at individual choices of the remaining signs.
