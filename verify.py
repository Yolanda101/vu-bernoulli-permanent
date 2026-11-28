"""Exact finite checks for Vu's random-sign permanent problem (Python 3.10+).

有限核验：数出 n=2 至 5 的全部零点，检验 r=2,4,8 时字符构造的每个方形子矩阵。
These computations concern the specified finite orders. The asymptotic conjecture is open.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, prod


def permanent(matrix):
    """Integer subset DP. State S assigns the first |S| rows to columns S."""
    size = 1 << len(matrix)
    values = [1] + [0] * (size - 1)
    for mask in range(1, size):
        row = matrix[mask.bit_count() - 1]
        unused = mask
        while unused:
            bit = unused & -unused
            values[mask] += row[bit.bit_length() - 1] * values[mask ^ bit]
            unused ^= bit
    return values[-1]


def count_by_normalized_core(n):
    """Every matrix with first row/column all +1 has 2^(2n-1) preimages."""
    normalized_zeros = 0
    for mask in range(1 << ((n - 1) ** 2)):
        matrix = [[1] * n for _ in range(n)]
        for i in range(1, n):
            for j in range(1, n):
                bit = (n - 1) * (i - 1) + j - 1
                if mask & (1 << bit):
                    matrix[i][j] = -1
        normalized_zeros += permanent(matrix) == 0
    return normalized_zeros, normalized_zeros * (1 << (2 * n - 1))


def count_by_row_multiset(n):
    """Independently use Ryser's formula, row signs, and row multinomial weights."""
    # Orient only the first column. Each row retains n-1 independent signs.
    rows = [[1] + [1 - 2 * ((word >> j) & 1) for j in range(n - 1)]
            for word in range(1 << (n - 1))]
    masks = range(1, 1 << n)
    ryser_sign = [(-1) ** (n - mask.bit_count()) for mask in masks]
    row_sums = [
        [sum(row[j] for j in range(n) if mask & (1 << j)) for mask in masks]
        for row in rows
    ]
    zero_count = total = 0
    for types in combinations_with_replacement(range(len(rows)), n):
        value = sum(sign * prod(terms) for sign, terms in
                    zip(ryser_sign, zip(*(row_sums[t] for t in types))))
        counts = Counter(types)
        orderings = factorial(n) // prod(factorial(m) for m in counts.values())
        weight = orderings * (1 << n)
        total += weight
        if value == 0:
            zero_count += weight
    assert total == 1 << (n * n)
    return zero_count


def check_character_minors(k, j):
    """Check each labeled r-column selection, including repeated all-ones columns."""
    r = 1 << k
    n = r + j
    # Rows x=0,...,r-1 are the binary vectors of length k. The final j+1
    # columns evaluate distinct coordinate characters (-1)^x_i.
    rows = [[1] * (r - 1) + [1 - 2 * ((x >> i) & 1) for i in range(j + 1)]
            for x in range(r)]
    selected_counts = Counter()
    for cols in combinations(range(n), r):
        characters = tuple(c - (r - 1) for c in cols if c >= r - 1)
        selected_counts[characters] += 1
        assert characters, "an r-subset cannot fit into r-1 constant columns"
        minor = [[row[c] for c in cols] for row in rows]
        assert permanent(minor) == 0, (r, j, cols)
    # For a fixed character subset, the other selected columns may be chosen
    # in this many distinct ways from the r-1 labeled constant columns.
    for count in range(1, j + 2):
        for characters in combinations(range(j + 1), count):
            assert selected_counts[characters] == comb(r - 1, r - count)
    total = sum(selected_counts.values())
    assert total == comb(n, r)
    return total, len(selected_counts)


def check_row_pairings(n):
    """Check all labelled unordered cuts and the surviving matching count.

    偶数阶核对无匹配的精确分类和条件矩公式，奇数阶核对确定性的匹配数下界。
    """
    m = n // 2
    allocations = sorted({
        tuple(tuple(sorted(order[2*i:2*i+2])) for i in range(m))
        for order in permutations(range(n))
    })
    allowed = []
    for i in range(m):
        masks = []
        for cut in range(1 << (n - 1)):
            mask = 0
            for index, assignment in enumerate(allocations):
                a, b = assignment[i]
                if (cut >> a) & 1 == (cut >> b) & 1:
                    mask |= 1 << index
            masks.append(mask)
        allowed.append(masks)
    total = total_count = total_square = impossible = 0
    for cuts in product(range(1 << (n - 1)), repeat=m):
        feasible = (1 << len(allocations)) - 1
        for i, cut in enumerate(cuts):
            feasible &= allowed[i][cut]
        count = feasible.bit_count()
        if n % 2:
            assert count >= factorial(m) ** 2
        else:
            assert (count == 0) == (len(set(cuts)) == 1 and cuts[0].bit_count() % 2 == 1)
        total += 1
        total_count += count
        total_square += count * count
        impossible += count == 0
    assert total_count * 4 ** m == total * factorial(n)
    if n % 2 == 0:
        ratio = sum(Fraction(1, factorial(j) * prod(n - 2*i + 1 for i in range(1, j+1)))
                    for j in range(m+1))
        assert Fraction(total_square * total, total_count**2) == ratio
        assert Fraction(impossible, total) == Fraction(1, 2 ** (1 + (m-1)*(n-1)))
    return total, impossible


def check_affine_second_moment():
    """Compare direct counting and a Fourier expansion on all four cosets.

    逐个检验两个局部乘积方程的四组右端，以及全部非零排列差的傅里叶系数。
    """
    n = 4
    permutation_masks = [
        sum(1 << (i * n + j) for i, j in enumerate(order))
        for order in permutations(range(n))
    ]
    # Each difference describes a union of cycles in a bipartite graph.
    coefficients = Counter(p ^ q for p in permutation_masks for q in permutation_masks)
    for mask, count in coefficients.items():
        rows = [j for j in range(n) if (mask >> (n * j)) & ((1 << n) - 1)]
        neighbours = {
            i: {n + j for j in range(n) if mask & (1 << (i * n + j))}
            for i in rows
        }
        for i in rows:
            for j in neighbours[i]:
                neighbours.setdefault(j, set()).add(i)
        unseen = set(neighbours)
        cycles = 0
        while unseen:
            cycles += 1
            pending = [unseen.pop()]
            while pending:
                adjacent = neighbours[pending.pop()] & unseen
                unseen -= adjacent
                pending.extend(adjacent)
        assert count == (1 << cycles) * factorial(n - len(rows))

    # The first two adjacent 2-by-2 squares overlap in one cell.
    def square(start):
        return sum(1 << (i * n + j)
                   for i in range(start, start + 2) for j in range(start, start + 2))

    u, v = square(0), square(1)
    totals = Counter()
    sizes = Counter()
    for bits in range(1 << (n * n)):
        signs = tuple(1 - 2 * ((bits & w).bit_count() % 2) for w in (u, v))
        matrix = [[1 - 2 * ((bits >> (n * i + j)) & 1)
                   for j in range(n)] for i in range(n)]
        totals[signs] += permanent(matrix) ** 2
        sizes[signs] += 1
    assert len(totals) == 4
    for (a, b), total in totals.items():
        moment = coefficients[0] + a * coefficients[u] + b * coefficients[v]
        moment += a * b * coefficients[u ^ v]
        assert sizes[a, b] == 1 << (n * n - 2)
        assert total == sizes[a, b] * moment
    return len(coefficients), {s: totals[s] // sizes[s] for s in sorted(totals)}


if __name__ == "__main__":
    print("Exact zero counts / 永久式零点精确计数")
    print(" n  normalized zeros  zero matrices  total matrices  probability")
    for n in range(2, 6):
        normalized, raw = count_by_normalized_core(n)
        independent = count_by_row_multiset(n)
        assert raw == independent, (n, raw, independent)
        total = 1 << (n * n)
        print(f"{n:2}  {normalized:16}  {raw:13}  {total:14}  {Fraction(raw, total)}")

    print("\nCharacter certificates / 字符构造的方形子永久式")
    print(" r  j   n  labeled minors checked  distinct character subsets")
    for k in range(1, 4):
        for j in range(k):
            r = 1 << k
            minors, subsets = check_character_minors(k, j)
            print(f"{r:2} {j:2} {r+j:3}  {minors:22}  {subsets:26}")

    differences, cosets = check_affine_second_moment()
    print("\nAffine second moments / 仿射条件二阶矩")
    print(f"n=4: {differences} distinct differences, conditional moments {cosets}")

    print("\nRow-pair expansion / 行配对展开")
    for n in (5, 6):
        total, impossible = check_row_pairings(n)
        print(f"n={n}: {impossible} impossible profiles out of {total}")
