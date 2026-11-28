# How many parity equations can force a zero permanent?

[中文](./affine.zh.md) · [Main note](./research.en.md)

Write $a_{ij}=(-1)^{x_{ij}}$, with $x\in\mathbb F_2^{n\times n}$. Fixing the product of the entries in any set of positions is one affine linear equation on $x$. A nonempty simultaneous solution set to $D$ independent equations has probability $2^{-D}$.

**Proposition.** For all sufficiently large $n$, every nonempty affine subspace of codimension $D\le 10^{-5}n\ln n$ contains a matrix with nonzero real permanent. Consequently every affine subspace contained in the zero set has probability at most $2^{-10^{-5}n\ln n}$. For each fixed $C$, the union of at most $\exp(Cn)$ such subspaces still has super-exponentially small probability. This places no bound on the number of subspaces needed to cover all zero matrices. The constant is chosen for the estimates below.

### 1. Fourier coefficients of the square

Write the affine subspace as $H=x_0+W^\perp$, where $\dim W=D$, with the entrywise binary dot product. For $w$ let $\chi_w(x)=(-1)^{w\cdot x}$. Its mean on $H$ is $\chi_w(x_0)$ for $w\in W$, and zero otherwise. If $P_\pi$ is a permutation matrix over $\mathbb F_2$, the permanent is $f(x)=\sum_\pi\chi_{P_\pi}(x)$. The coefficient of $\chi_w$ in $f^2$ is the number of ordered pairs with $P_\pi+P_\tau=w$.

For a nonzero difference $w$ let $t(w)$ be the number of rows where the permutations differ. The support is a union of $b(w)$ disjoint alternating cycles on $t(w)$ rows and the same number of columns. Every cycle has at least two rows. Each cycle allows two alternating assignments to the first permutation, and the two permutations agree off those cycles. The coefficient is exactly $2^{b(w)}(n-t(w))!$. In particular the normalized coefficient is at most $(e\sqrt2/n)^{t(w)}$, since $b(w)\le t(w)/2$ and $n!/(n-t)!\ge(n/e)^t$. The latter inequality follows by averaging logs of the largest $t$ integers in $[n]$ and using $n!\ge(n/e)^n$.

### 2. Select a scale for the short differences

Order all nonzero permutation differences in $W$ by increasing $t$. Greedily keep an independent basis of their span in this order. Let its lengths be $t_i$. For dyadic $L=2^j$ in $[n^{3/4},n^{7/8}]$, let $W_L$ be the span of differences with $t\le L$. The selected vectors with $t_i\le L$ are a basis for $W_L$. Their supports have union $F_L$ of size at most $2\sum_{t_i\le L}t_i$. For each $i$, $\sum_{L\ge t_i}t_i/L\le2$ over these scales. There are $J\ge(\ln n)/(9\ln 2)$ scales for large $n$. Therefore some $L$ satisfies
$$
|F_L|\le (4D/J)L\le nL/3000.
$$
Fix this $L$, put $F=F_L$ and relax $H$ to $H_L=x_0+W_L^\perp$. Its equations involve only entries of $F$. Every contributing difference in $W\setminus W_L$ has length greater than $L$. We will use
$$
\left|\mathbb E_H f^2-\mathbb E_{H_L} f^2\right|
\le 2n!\,n^{-0.4L}.
$$
To see this, choose $D$ matrix coordinates on which projection from $W$ is injective (pivot columns of a basis matrix). A difference of length $t$ has exactly $2t$ ones, so its projection has at most $2t$ ones. If $2t\le D$, the number of such projections is bounded by $\sum_{j\le2t}\binom Dj\le(eD/(2t))^{2t}$ by taking $(1+z)^D$ at $z=2t/D$. If $2t>D$, there are at most $2^D\le4^t$ projections. Uniformly for $t\ge n^{3/4}$ and large $n$, each estimate is at most $n^{0.55t}$ since $D/t\le10^{-5}n^{1/4}\ln n$. Multiplying by the normalized coefficient from Section 1 bounds the total at length $t$ by $n^{-0.4t}$. Sum the geometric series over $t>L$.

### 3. A lower bound on the relaxed second moment

On each side at most $8|F|/n\le8L/3000$ rows or columns contain more than $n/8$ entries of $F$. Delete all of them and add arbitrary rows or columns until both deletion counts equal $s$, the smallest positive Mersenne number $2^j-1$ at least as large as both original counts. If their maximum is $h$, then $s\le2h+1$, so $s\le L/100$ for large $n$. In the remaining $N\times N$ block, $N=n-s$, each row and column contains at most $n/8\le N/4$ entries of $F$.

We count perfect matchings avoiding the $K\le |F|$ forbidden entries of this block. Forbid them one at a time. Just before forbidding cell $(i,j)$, consider an eligible permutation with $\pi(i)=j$. Swap its assigned columns at $i$ and another row. Apart from $i$, at most $2(N/4)$ choices are ruled out by a previously forbidden cell at one of the two endpoints. At least $N-1-N/2$ swaps therefore give permutations avoiding the new cell. Each output has at most one preimage since the new row assigned column $j$ determines the inverse swap. Hence each step retains at least $1-2/N$ of the eligible permutations. The final matching count $a_0$ satisfies $a_0\ge N!(1-2/N)^K\ge N!e^{-4K/N}$ for $N\ge4$.

On $H_L$, condition on any compatible assignment to $F$ and all entries outside the $N\times N$ block. The other entries in the block are still independent uniform signs. For each of its $a_0$ allowed matchings, the coefficient of the product of all $N$ matching signs in $f$ is the permanent of the deleted $s\times s$ submatrix. This integer is nonzero by the Mersenne-order lemma in the main note. Distinct matchings give distinct monomials. Orthogonality of sign monomials gives a second moment of at least $a_0$ under every such assignment. Averaging, we obtain
$$
\mathbb E_{H_L} f^2/n!\ \ge\ e^{-4K/N}N!/n!\ \ge\ e^{-4K/N}n^{-s}.
$$

### 4. Compare the two estimates

Here $4K/N\le8L/3000$ for large $n$, and $s\le L/100$. The normalized relaxed moment is therefore at least $n^{-0.02L}$ for sufficiently large $n$. The normalized error is at most $2n^{-0.4L}$. Their difference is positive, proving $\mathbb E_H f^2>0$. The argument bounds the measure of a single affine subspace contained in the zero set. Vu’s conjecture concerns the measure of that entire set.

### 5. Why the total probability needs a separate argument

For comparison, let $M$ be even and take the event $\sum_{j=1}^M a_j=0$ for independent signs. Its probability is $2^{-M}\binom{M}{M/2}\sim\sqrt{2/(\pi M)}$, yet any binary affine subspace inside the event has dimension at most $M/2$. Parameterize such a space by $y\in\mathbb F_2^h$, writing $a_j=\delta_j(-1)^{v_j\cdot y}$. If the sum vanishes identically, every nonzero character that appears must be contributed by at least two coordinates for its Fourier coefficient to cancel. The $v_j$ must span $h$ dimensions for the parameterization to be injective, so $2h\le M$. Transferring the affine bound to the entire zero set requires more information specific to the permanent.
