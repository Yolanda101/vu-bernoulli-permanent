// Last-row completions for independent uniform sign matrices, orders 2 through 6.
// 随机符号矩阵最后一行的精确补全数。穷举前缀，独立复核整矩阵的零点数。
// c++ -std=c++17 -O2 prefixes.cpp -o /tmp/permanent-prefixes && /tmp/permanent-prefixes
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Coefficients = std::array<int, 6>;
using Subsets = std::array<int, 64>;
constexpr int factorial[] = {1, 1, 2, 6, 24, 120, 720};

void check(bool correct, const char* message) {
    if (!correct) throw std::logic_error(message);
}

std::string fraction(Count a, Count b) {
    if (!b) return "undefined";
    Count d = std::gcd(a, b);
    return b == d ? std::to_string(a/d) : std::to_string(a/d) + "/" + std::to_string(b/d);
}

struct Enumeration {
    int n, full;
    std::vector<Coefficients> row_types;
    std::vector<Subsets> row_sums;
    std::array<std::vector<int>, 7> masks;
    std::map<Coefficients, Count> shapes;
    Count raw_zeros = 0, raw_total = 0;

    explicit Enumeration(int order) : n(order), full((1 << n)-1) {
        for (int s=0; s<=full; ++s) masks[__builtin_popcount(s)].push_back(s);
        for (int t=0; t<(1 << (n-1)); ++t) {
            Coefficients row{};
            row[0] = 1;
            for (int j=1; j<n; ++j) row[j] = (t & (1 << (j-1))) ? -1 : 1;
            row_types.push_back(row);
            Subsets sums{};
            for (int s=1; s<=full; ++s) {
                sums[s] = sums[s & (s-1)] + row[__builtin_ctz(s)];
            }
            row_sums.push_back(sums);
        }
    }

    // First row and column all +1. Every core has 2^(2n-2) preimages, and sign
    // switching permutes last rows bijectively, preserving Z and all moments.
    void prefixes(int row_count, const Subsets& minors) {
        if (row_count == n-1) {
            Coefficients b{};
            for (int j=0; j<n; ++j) b[j] = std::abs(minors[full ^ (1 << j)]);
            // Sign changes and permutations preserve sign-balance and pair distances.
            std::sort(b.begin(), b.begin()+n);
            ++shapes[b];
            return;
        }
        const int choices = row_count ? static_cast<int>(row_types.size()) : 1;
        for (int t=0; t<choices; ++t) {
            Subsets next{};
            for (int s : masks[row_count+1]) {
                for (int left=s; left; left &= left-1) {
                    const int bit = left & -left;
                    next[s] += row_types[t][__builtin_ctz(bit)] * minors[s ^ bit];
                }
            }
            prefixes(row_count+1, next);
        }
    }

    // Independent square-matrix check. Normalize only the first column, then
    // weight unordered row types by their multinomial factor. Use Ryser's formula.
    void squares(int depth, int first_type, int run_length, int multiplicity_factor,
                 const Subsets& products) {
        if (depth == n) {
            int value = 0;
            for (int d=1; d<=n; ++d) {
                const int sign = (n-d)%2 ? -1 : 1;
                for (int s : masks[d]) value += sign * products[s];
            }
            const Count weight = (Count{1} << n) * (factorial[n] / multiplicity_factor);
            raw_total += weight;
            if (value == 0) raw_zeros += weight;
            return;
        }
        for (int t=first_type; t<static_cast<int>(row_types.size()); ++t) {
            int next_run = (depth && t == first_type) ? run_length+1 : 1;
            Subsets next{};
            for (int s=1; s<=full; ++s) next[s] = products[s] * row_sums[t][s];
            squares(depth+1, t, next_run, multiplicity_factor*next_run, next);
        }
    }

    void report() {
        Subsets initial{};
        initial[0] = 1;
        prefixes(0, initial);
        initial.fill(1);
        squares(0, 0, 0, 1, initial);

        std::map<int,Count> histogram;
        std::vector<Count> distance_pairs(n+1);
        Count prefix_count=0, sum_z=0, sum_z2=0, cofactor_energy=0, flat=0;
        for (const auto& [b, weight] : shapes) {
            Subsets sum{};
            for (int s=1; s<=full; ++s) sum[s] = sum[s&(s-1)] + b[__builtin_ctz(s)];
            std::vector<int> balances;
            for (int s=0; s<=full; ++s) {
                if (2*sum[s] == sum[full]) balances.push_back(s);
            }
            int z = static_cast<int>(balances.size());
            check(z%2 == 0, "completion sign pairs");
            check((z == full+1) == (sum[full] == 0), "all cofactors vanish iff every row balances");
            histogram[z] += weight;
            prefix_count += weight;
            sum_z += weight*z;
            sum_z2 += weight*z*z;
            if (!sum[full]) flat += weight;
            for (int j=0; j<n; ++j) cofactor_energy += weight*b[j]*b[j];

            // Count ordered pairs in two ways: direct Hamming distance, or
            // independent balances on the disagreement coordinates and their complement.
            std::vector<int> direct(n+1), split(n+1);
            for (int x : balances) for (int y : balances) ++direct[__builtin_popcount(x^y)];
            Subsets restricted{};
            for (int s=0; s<=full; ++s) {
                for (int t=s; ; t=(t-1)&s) {
                    if (2*sum[t] == sum[s]) ++restricted[s];
                    if (t == 0) break;
                }
            }
            for (int s=0; s<=full; ++s) {
                split[__builtin_popcount(s)] += restricted[s]*restricted[full^s];
            }
            check(direct == split, "Hamming-distance pair counts");
            for (int d=0; d<=n; ++d) distance_pairs[d] += weight*split[d];
        }
        check(prefix_count == (Count{1} << ((n-2)*(n-1))), "normalized prefix count");
        check(raw_total == (Count{1} << (n*n)), "raw matrix count");
        check(raw_zeros == (sum_z << (2*n-2)), "independent square enumeration");
        check(cofactor_energy == prefix_count*factorial[n], "E sum b_j^2 = n!");
        check(std::accumulate(distance_pairs.begin(),distance_pairs.end(),Count{0}) == sum_z2,
              "Z second moment");

        Count zero_fiber = histogram.count(0) ? histogram.at(0) : 0;
        Count admissible = prefix_count-zero_fiber;
        std::cout << "n=" << n << "  normalized prefixes=" << prefix_count << "\n";
        std::cout << "  Z | normalized prefix count | Pr(Z) | Pr(per=0 given this Z)\n";
        for (const auto& [z, count] : histogram) {
            std::cout << "  " << z << " | " << count << " | " << fraction(count,prefix_count)
                      << " | " << fraction(z,full+1) << "\n";
        }
        std::cout << "  q_n=" << fraction(admissible,prefix_count)
                  << "  p_n=" << fraction(raw_zeros,raw_total)
                  << "  Pr(per=0 | Z>0)=" << fraction(sum_z,admissible*(full+1)) << "\n"
                  << "  Pr(Z=0)=" << fraction(zero_fiber,prefix_count)
                  << "  Pr(all cofactors zero)=" << fraction(flat,prefix_count)
                  << "  E[Z^2]=" << fraction(sum_z2,prefix_count) << "\n"
                  << "  E[ordered zero-row pairs by distance d=0,...,n]:";
        for (Count count : distance_pairs) std::cout << " " << fraction(count,prefix_count);
        std::cout << "\n  full matrices with zero permanent=" << raw_zeros << "/" << raw_total << "\n";
    }
};

int main() {
    std::cout << "Exact finite counts / 最后一行符号补全精确分布\n";
    for (int n=2; n<=6; ++n) Enumeration(n).report();
    std::cout << "All independent counts and second-moment checks agree. / 全部核验通过。\n";
}
