"""Two low binary digits of order-eight sign permanents / 八阶永久式的低两位。

Run with python3 dyadic.py (standard library, Python 3.10+).
Integer subset DP checks every eight-column minor of the listed finite samples.
The modulo-128 probabilities for 8x9 and 8x10 matrices are exact finite counts.
样本检验与精确计数分别输出。此处计算整除概率，不是永久式恰为零的概率。
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod
from random import Random

R = 8
ALL_ONES = (1 << R) - 1


def xor_sum(values):
    total = 0
    for value in values:
        total ^= value
    return total


def quadratic(word):
    """q(x) = wt(x)/2 mod 2 on even-weight words."""
    assert word.bit_count() % 2 == 0
    return (word.bit_count() // 2) % 2


def span(words):
    space = {0}
    for word in words:
        if word not in space:
            space |= {x ^ word for x in space}
    return space


def signed_minors(columns):
    """Return each labeled 8-column minor's integer permanent in one subset DP."""
    n = len(columns)
    signs = [[1 - 2 * ((column >> i) & 1) for column in columns] for i in range(R)]
    values = [0] * (1 << n)
    values[0] = 1
    minors = {}
    for mask in range(1, 1 << n):
        size = mask.bit_count()
        if size > R:
            continue
        pending = mask
        while pending:
            bit = pending & -pending
            values[mask] += signs[size-1][bit.bit_length()-1] * values[mask ^ bit]
            pending ^= bit
        if size == R:
            minors[mask] = values[mask]
    return minors


def verify_sample(columns):
    """Normalize for the bit prediction but compute permanents on the original signs."""
    n = len(columns)
    assert n in (9, 10)
    v = [x ^ columns[0] for x in columns]
    even_columns = all(x.bit_count() % 2 == 0 for x in v)
    minors = signed_minors(columns)
    assert len(minors) == comb(n, R)
    first_zero = all(p % 64 == 0 for p in minors.values())
    assert first_zero == even_columns
    for mask, p in minors.items():
        chosen = [x for j, x in enumerate(v) if (mask >> j) & 1]
        assert p % 32 == 0
        assert (p // 32) % 2 == sum(x.bit_count() for x in chosen) % 2
        if even_columns:
            assert (p // 64) % 2 == quadratic(xor_sum(chosen))

    two_zero = all(p % 128 == 0 for p in minors.values())
    if n == 10:
        code = span(v)
        doubly_even = all(x.bit_count() % 4 == 0 for x in code)
        assert two_zero == doubly_even
        if doubly_even:
            assert all((x & y).bit_count() % 2 == 0 for x, y in combinations(v, 2))
    return two_zero, sum(p != 0 for p in minors.values())


def finite_samples():
    # Negative-entry indicators of three coordinate characters on the cube F_2^3.
    basis = [sum(((x >> i) & 1) << x for x in range(R)) for i in range(3)]
    affine_code = sorted(span([*basis, ALL_ONES]))
    assert len(affine_code) == 16
    assert all(x.bit_count() % 4 == 0 for x in affine_code)

    # All maximal minors vanish in the coordinate-character example. In the
    # second example a repeated pair of each coordinate gives nonzero multiples of 128.
    examples = {
        "coordinate characters": [0] * 7 + basis,
        "nonzero multiples of 128": [0, 0, basis[0], basis[0], basis[1], basis[1],
                                     basis[2], basis[2], ALL_ONES, 0],
        "self-orthogonal with a weight-two word": [0] * 9 + [3],
        "weight-four generators with odd intersection": [0] * 8 + [15, 113],
    }
    for name, columns in examples.items():
        hit, nonzero = verify_sample(columns)
        print(f"  {name}: all divisible by 128={hit}, nonzero minors={nonzero}/45")
        if name == "coordinate characters":
            assert hit and nonzero == 0
        elif name == "nonzero multiples of 128":
            assert hit and nonzero > 0
        else:
            assert not hit

    even = [x for x in range(256) if x.bit_count() % 2 == 0]
    # Distinct deterministic streams. Sampling checks identities, not rare event rates.
    streams = [("uniform columns", 902117, range(256)),
               ("common parity", 288439, even),
               ("affine character code", 734620, affine_code)]
    for name, seed, pool in streams:
        rng = Random(seed)
        checks = 0
        hits = 0
        for n in (9, 10):
            for _ in range(48):
                shift = rng.randrange(256)
                columns = [shift] + [shift ^ rng.choice(pool) for _ in range(n-1)]
                hit, _ = verify_sample(columns)
                hits += int(hit)
                checks += comb(n, R)
        print(f"  {name}: seed={seed}, 96 prefixes, {checks} minors checked, {hits} hits")


def exact_counts():
    # V = even-weight words / <11111111>. Set bit 7 to 0 and use bit 6
    # for parity. The other six bits then give additive coordinates on V.
    representatives = [x | ((x.bit_count() % 2) << 6) for x in range(64)]
    assert all(quadratic(x) == quadratic(x ^ ALL_ONES) for x in representatives)
    zeros = [x for x, v in enumerate(representatives) if quadratic(v) == 0]

    # For 8x9 set S=sum_i v_i and y_i=S+v_i on the eight variable columns.
    # This bijection transforms all nine conditions into y_i in D and sum_i y_i in D.
    fourier = [sum((-1) ** ((u & x).bit_count() % 2) for x in zeros) for u in range(64)]
    assert Counter(fourier) == {36: 1, 4: 35, -4: 28}
    convolution = [1] + [0] * 63
    for _ in range(8):
        convolution = [sum(convolution[x ^ y] for y in zeros) for x in range(64)]
    ways = sum(convolution[x] for x in zeros)
    assert 64 * ways == sum(value**9 for value in fourier)
    # Each of the eight unrestricted normalized columns independently has even weight with prob. 1/2.
    probability_9 = Fraction(ways, (2 * 64)**8)
    print(f"  8x9: Walsh coefficients={dict(sorted(Counter(fourier).items()))}")
    print(f"  8x9: Pr(all 8-minors divisible by 128)={probability_9}")

    # For 8x10 enumerate exactly the subspaces on which q vanishes. Count each
    # nine-tuple by its unique span of dimension d, using full-rank d-by-9 matrices.
    seen = {frozenset([0])}
    pending = list(seen)
    while pending:
        space = pending.pop()
        for x in zeros:
            if x in space:
                continue
            extension = space.union(y ^ x for y in space)
            if extension.issubset(zeros) and extension not in seen:
                seen.add(extension)
                pending.append(extension)
    by_dimension = Counter(len(space).bit_length()-1 for space in seen)
    assert by_dimension == {0: 1, 1: 35, 2: 105, 3: 30}
    maximal = {space for space in seen if len(space) == 8}
    assert all(any(space <= top for top in maximal) for space in seen)
    # Every maximal quotient code is a coordinate permutation of the affine
    # character code. Translations of the cube preserve that code, so its
    # coordinate-permutation orbit is exhausted even when coordinate 0 is fixed.
    walsh_orbit = set()
    for tail in permutations(range(1, 8)):
        vertices = (0, *tail)
        generators = []
        for bit in range(3):
            word = sum(((x >> bit) & 1) << pos for pos, x in enumerate(vertices))
            representative = word ^ ALL_ONES if word & 128 else word
            generators.append(representative & 63)
        walsh_orbit.add(frozenset(span(generators)))
    assert walsh_orbit == maximal
    ways = sum(count * prod(2**9 - 2**i for i in range(d))
               for d, count in by_dimension.items())
    probability_10 = Fraction(ways, (2 * 64)**9)
    print(f"  8x10: totally singular subspaces by dimension={dict(sorted(by_dimension.items()))}")
    print(f"  8x10: all such subspaces lie in the {len(walsh_orbit)} permuted Walsh codes")
    print(f"  8x10: Pr(all 8-minors divisible by 128)={probability_10}")

    # Independently check the Walsh permanent criterion on every eight-label
    # multiset before using it to count actual simultaneous zeros at width ten.
    characters = [sum(((a & x).bit_count() % 2) << x for x in range(8)) for a in range(8)]
    for labels in combinations_with_replacement(range(8), 8):
        p = signed_minors([characters[a] for a in labels])[255]
        assert (p != 0) == (xor_sum(labels) == 0)
    ordered_tails = 0
    for tail in combinations_with_replacement(range(8), 9):
        counts = Counter((0, *tail))
        total = xor_sum(tail)
        # An eight-label zero sum exists exactly when its omitted pair sums to total.
        has_pair = any(counts[x ^ total] > (x == (x ^ total)) for x in counts)
        if has_pair:
            continue
        support = set(counts)
        assert len(support) == 4 and len(span(support)) == 8
        assert all(multiplicity % 2 for multiplicity in counts.values())
        ordered_tails += factorial(9) // prod(factorial(m) for m in Counter(tail).values())
    assert ordered_tails == 28 * 32640
    actual = Fraction(by_dimension[3] * ordered_tails, (2 * 64)**9)
    print(f"  8x10: Pr(all 8-minors equal zero)={actual}")


if __name__ == "__main__":
    print("Finite integer checks / 整数子永久式核验")
    finite_samples()
    print("Exact finite probabilities / 全模型有限阶整除概率")
    exact_counts()
