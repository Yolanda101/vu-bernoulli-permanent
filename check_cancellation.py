"""Exact tests for conditioned row-pair cancellation, using only the standard library.
逐个核对三、四阶的全部原始行对剖面，再验证正条件二阶矩下的抵消例。
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb


def row(mask, i, n):
    return (mask >> (n*i)) & ((1 << n) - 1)


def ratio_profile(matrix, n):
    return sum((row(matrix, 2*i, n) ^ row(matrix, 2*i+1, n)) << (n*i)
               for i in range(n//2))


def enumerate_squares(n):
    """Count every sign matrix via its original signed permutation expansion."""
    diagonals = [sum(1 << (i*n+j) for i,j in enumerate(order))
                 for order in permutations(range(n))]
    hits = Counter()
    for matrix in range(1 << (n*n)):
        negatives = sum((matrix & diagonal).bit_count() % 2 for diagonal in diagonals)
        if 2*negatives == len(diagonals):
            hits[ratio_profile(matrix,n)] += 1
    return hits


def monomials(profile, n):
    """Binary incidence columns and coefficient signs, after removing the common 2^m."""
    m = n // 2
    exponents = []
    negative_flags = 0
    for order in permutations(range(n)):
        if any(order[2*i] > order[2*i+1] for i in range(m)):
            continue
        incidence = 0
        sign = 0
        for i in range(m):
            j, k = order[2*i:2*i+2]
            cut = row(profile, i, n)
            if ((cut >> j) ^ (cut >> k)) & 1:
                break
            sign ^= (cut >> j) & 1
            incidence |= (1 << (n*i+j)) | (1 << (n*i+k))
        else:
            if n % 2:
                incidence |= 1 << (n*m+order[-1])
            negative_flags |= sign << len(exponents)
            exponents.append(incidence)
    return exponents, negative_flags


def middle_weight_dual(exponents, flags):
    """Exact Krawtchouk sum on the kernel of the monomial incidence matrix."""
    length = len(exponents)
    if length == 0:
        return Fraction(1)
    if length % 2:
        return Fraction(0)
    signed_counts = Counter()
    for chosen in range(1 << length):
        relation = 0
        for j, column in enumerate(exponents):
            if (chosen >> j) & 1:
                relation ^= column
        if relation == 0:
            signed_counts[chosen.bit_count()] += (-1) ** ((chosen & flags).bit_count() % 2)
    factor = Fraction(comb(length, length//2), 1 << length)
    return factor * sum(
        (-1)**j * Fraction(comb(length//2, j), comb(length, 2*j)) * signed_counts[2*j]
        for j in range(length//2 + 1)
    )


def check_all_profiles(n):
    hits = enumerate_squares(n)
    inputs = 1 << (n * (n - n//2))
    profiles = 1 << (n * (n//2))
    for t in range(profiles):
        exponents, flags = monomials(t,n)
        assert middle_weight_dual(exponents,flags) == Fraction(hits[t],inputs), (n,t)
    return profiles


def check_endpoints():
    # The only nonempty dual word here is the full word. Both signs matter.
    for length in (4,6):
        columns = [1 << i for i in range(length-1)] + [(1 << (length-1))-1]
        for flags in (0,1):
            hits = 0
            for inputs in range(1 << (length-1)):
                negatives = sum((((inputs & col).bit_count() + ((flags >> j) & 1)) % 2)
                                for j, col in enumerate(columns))
                hits += 2*negatives == length
            assert middle_weight_dual(columns,flags) == Fraction(hits,1 << (length-1))
    assert middle_weight_dual([],0) == 1
    assert middle_weight_dual([1],0) == 0


def check_two_column_obstruction():
    n = 6
    m = n//2
    # First two columns share the mixed signs s=(+,+,-). In the common tail,
    # just the third column is negative, making the product of the tail signs -1.
    s = (0,0,1)
    t = sum(((s_i * 3) | (1 << 2)) << (n*i) for i,s_i in enumerate(s))
    exponents, flags = monomials(t,n)
    assert exponents
    total = 1 << (n*m)
    hits = witness_count = 0
    for bits in range(total):
        negative_terms = sum(((bits & col).bit_count() + ((flags >> j) & 1)) % 2
                             for j,col in enumerate(exponents))
        vanishes = 2*negative_terms == len(exponents)
        hits += vanishes
        deltas = {((row(bits,i,n) ^ (row(bits,i,n) >> 1)) & 1) ^ s[i]
                  for i in range(m)}
        if len(deltas) == 1:
            witness_count += 1
            assert vanishes
    assert Fraction(witness_count,total) == Fraction(1, 1 << (m-1))
    assert hits >= witness_count
    return len(exponents), Fraction(hits,total), Fraction(witness_count,total)


if __name__ == "__main__":
    check_endpoints()
    for n in (3,4):
        print(f"n={n}: verified all {check_all_profiles(n)} raw profiles")
    terms, prob, lower = check_two_column_obstruction()
    print(f"n=6 mixed profile: {terms} surviving terms, Pr(zero)={prob}, witness={lower}")
