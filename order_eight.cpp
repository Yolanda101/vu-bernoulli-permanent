// Exact order-eight permanent cancellation, by the first-six-row symmetry.
// 八阶精确计数：按前六行及非首列的置换分轨，逐一统计末两行。
// c++ -std=c++17 -O3 order_eight.cpp -o /tmp/vu-eight && /tmp/vu-eight
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using Count = std::uint64_t;
using Columns = std::array<int, 7>;
constexpr int n = 8, prefix_rows = 6, types = 32;
constexpr std::array<int, 9> factorial{1,1,2,6,24,120,720,5040,40320};

void require(bool condition, const char* what) {
    if (!condition) throw std::logic_error(what);
}

class Enumeration {
    std::array<std::array<int, 8>, 39> binomial{};
    std::vector<std::array<int, types>> row_actions;
    std::vector<bool> seen;
    std::array<std::array<int, n>, 128> last_row{};
    std::array<int, 129> signed_steps{};
    Columns columns{};
    std::array<Count, 257> histogram{};
    Count orbit_count=0, sum_weights=0, seen_multisets=0;

    // Sorted multiset c[0] <= ... <= c[6] maps to the seven-set {c[i]+i}.
    int rank(const Columns& c) const {
        int result=0;
        for (int i=0; i<7; ++i) result+=binomial[c[i]+i][i+1];
        return result;
    }

    void prepare_row_actions() {
        std::array<int, prefix_rows> order{0,1,2,3,4,5};
        do {
            std::array<int,types> action{};
            for (int c=0; c<types; ++c) {
                const int six_bits=c<<1;  // First row has sign +1.
                int first=(six_bits>>order[0])&1;
                for (int i=1; i<prefix_rows; ++i) {
                    int bit=((six_bits>>order[i])&1)^first;
                    action[c]|=bit<<(i-1);
                }
            }
            row_actions.push_back(action);
        } while (std::next_permutation(order.begin(),order.end()));
    }

    void process_multiset() {
        if (seen[rank(columns)]) return;
        int orbit_size=0;
        for (const auto& action : row_actions) {
            Columns transformed{};
            for (int i=0; i<7; ++i) transformed[i]=action[columns[i]];
            std::sort(transformed.begin(),transformed.end());
            int index=rank(transformed);
            if (!seen[index]) {
                seen[index]=true;
                ++orbit_size;
            }
        }
        require(orbit_size && factorial[6]%orbit_size==0, "orbit size");
        int repeated=1;
        for (int i=0; i<7;) {
            int j=i+1;
            while (j<7 && columns[i]==columns[j]) ++j;
            repeated*=factorial[j-i];
            i=j;
        }
        const Count weight=Count(orbit_size)*(factorial[7]/repeated);
        ++orbit_count;
        seen_multisets+=orbit_size;
        sum_weights+=weight;

        // Each top six-row minor is computed by expansion along its last row.
        std::array<int,256> minor{};
        minor[0]=1;
        for (int mask=1; mask<256; ++mask) {
            int row=__builtin_popcount((unsigned)mask)-1;
            if (row>=prefix_rows) continue;
            for (int rest=mask; rest; rest&=rest-1) {
                int col=__builtin_ctz((unsigned)rest);
                int bit=(col && row) ? (columns[col-1]>>(row-1))&1 : 0;
                minor[mask]+=(bit ? -1 : 1)*minor[mask^(1<<col)];
            }
        }
        std::array<std::array<int,n>,n> cofactors{};
        for (int i=0; i<n; ++i)
            for (int j=0; j<n; ++j)
                if (i!=j) cofactors[i][j]=minor[255^(1<<i)^(1<<j)];

        // Last-two-row expansion gives x^T H y, where H is hollow and symmetric.
        // The first entry of each row equals +1. Visiting y in binary Gray order
        // changes x^T H y by a signed 2(x^T H)_j at each step.
        for (const auto& x : last_row) {
            std::array<int,n> b{};
            for (int i=0; i<n; ++i)
                for (int j=0; j<n; ++j) b[j]+=x[i]*cofactors[i][j];
            int value=std::accumulate(b.begin(),b.end(),0), zeros=(value==0);
            for (int t=1; t<128; ++t) {
                const int step=signed_steps[t];
                if (step>0) value+=2*b[step]; else value-=2*b[-step];
                zeros+=(value==0);
            }
            // For a free (un-normalized) last row, the opposite row also balances.
            histogram[2*zeros]+=weight;
        }
    }

    void multisets(int index, int lowest) {
        if (index==7) { process_multiset(); return; }
        for (int c=lowest; c<types; ++c) {
            columns[index]=c;
            multisets(index+1,c);
        }
    }

public:
    Enumeration() {
        binomial[0][0]=1;
        for (int i=1; i<=38; ++i) {
            binomial[i][0]=1;
            for (int j=1; j<=7; ++j)
                binomial[i][j]=binomial[i-1][j]+binomial[i-1][j-1];
        }
        seen.resize(binomial[38][7]);
        prepare_row_actions();
        for (int mask=0; mask<128; ++mask) {
            last_row[mask][0]=1;
            for (int j=1; j<n; ++j) last_row[mask][j]=(mask>>(j-1))&1 ? -1 : 1;
            if (mask) {
                int bit=__builtin_ctz((unsigned)mask);
                int gray=mask^(mask>>1);
                signed_steps[mask]=((gray>>bit)&1 ? -1 : 1)*(bit+1);
            }
        }
    }

    void run() {
        multisets(0,0);
        require(seen_multisets==seen.size(), "multiset total");
        require(sum_weights==(Count{1}<<35), "six-row weight");
        Count prefixes=0, zeros=0;
        for (int z=0; z<=256; ++z) {
            prefixes+=histogram[z];
            zeros+=(z/2)*histogram[z];
        }
        require(prefixes==(Count{1}<<42), "seven-row weight");
        require(histogram[256]==0, "order-seven minors cannot vanish");
        const Count total=Count{1}<<49, reduction=std::gcd(zeros,total);
        const Count forced=total>>22;  // n=8, m=4: 1+(m-1)(n-1)=22.
        require(zeros>=forced, "forced events form a subset");
        const Count genuine=zeros-forced, g=std::gcd(genuine,total);
        const Count conditional_den=total-forced, g_cond=std::gcd(genuine,conditional_den);
        const Count completion=prefixes-histogram[0], gq=std::gcd(completion,prefixes);
        std::cout<<"multisets "<<seen_multisets<<", orbits "<<orbit_count
                 <<", normalized six-row prefixes "<<sum_weights<<"\n"
                 <<"normalized zero matrices "<<zeros<<" / "<<total<<"\n"
                 <<"p8 "<<zeros/reduction<<"/"<<total/reduction<<"\n"
                 <<"conditional cancellation given a feasible allocation "
                 <<genuine/g_cond<<"/"<<conditional_den/g_cond<<"\n"
                 <<"unconditional genuine cancellation "<<genuine/g<<"/"<<total/g<<"\n"
                 <<"q8 "<<completion/gq<<"/"<<prefixes/gq<<"\n";
        for (int z=0; z<=256; ++z)
            if (histogram[z]) std::cout<<"Z="<<z<<" "<<histogram[z]<<"\n";
    }
};
}

int main() { Enumeration().run(); }
