// Exact order-nine permanent cancellation, 6+3 row enumeration.
// 九阶精确计数：前六行分轨，后三行逐一配平。C++17 with a 128-bit integer type.
// c++ -std=c++17 -O3 order_nine.cpp -o /tmp/vu-nine && /tmp/vu-nine
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using U64 = std::uint64_t;
using U128 = __uint128_t;
using Columns = std::array<int,9>;
using Row = std::array<int,9>;
using Matrix = std::array<Row,9>;
constexpr std::array<int,10> fact{1,1,2,6,24,120,720,5040,40320,362880};
void check(bool ok, const char* why) { if (!ok) throw std::logic_error(why); }
std::string decimal(U128 x) {
    if (x < 10) return std::string(1, char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
void fraction(U128 x, U128 y) {
    U128 a=x, b=y;
    while (b) { U128 r=a%b; a=b; b=r; }
    std::cout<<decimal(x/a)<<"/"<<decimal(y/a);
}
class Enumeration {
    std::array<std::array<int,10>,41> binomial{};
    std::vector<std::array<int,32>> actions;
    std::vector<bool> seen;
    std::array<Row,256> signs{};
    Columns columns{};
    std::array<U64,513> histogram{};
    U128 second=0, fourth=0;
    U64 orbit_count=0, multiset_count=0, mass=0;
    int rank(const Columns& c) const {
        int r=0;
        for (int i=0;i<9;++i) r+=binomial[c[i]+i][i+1];
        return r;
    }
    // The first sign of the last row is +. Split its eight free signs in half.
    // Six-row minors have been divided by 16, so each dot product fits in int16.
    static void signed_sums(const int* c, int offset, std::int16_t* result) {
        result[0]=static_cast<std::int16_t>(offset);
        for (int j=0;j<4;++j) {
            for (int i=0;i<(1<<j);++i) {
                int old=result[i];
                result[i]=static_cast<std::int16_t>(old+c[j]);
                result[i+(1<<j)]=static_cast<std::int16_t>(old-c[j]);
            }
        }
    }
    static int completions(const Row& b) {
        std::int16_t left[16], right[16];
        signed_sums(&b[1],b[0],left);
        signed_sums(&b[5],0,right);
        // The list of right-hand sums is invariant under negation.
        int total=0;
        for (int i=0;i<16;++i) {
            int count=0;
            for (int j=0;j<16;++j) count+=left[i]==right[j];
            total+=count;
        }
        return total;
    }
    // First-six-row permanents on selected columns, computed by last-row expansion.
    std::array<int,512> minors() const {
        std::array<int,512> dp{};
        dp[0]=1;
        for (int m=1;m<512;++m) {
            int i=__builtin_popcount(static_cast<unsigned>(m))-1;
            if (i>=6) continue;
            for (int rest=m;rest;rest&=rest-1) {
                int j=__builtin_ctz(static_cast<unsigned>(rest));
                int a=i && ((columns[j]>>(i-1))&1) ? -1 : 1;
                dp[m]+=a*dp[m^(1<<j)];
            }
            if (i==5) {
                check(dp[m]%16==0,"sixth-order divisor");
                dp[m]/=16;
            }
        }
        return dp;
    }
    void count_tails(U64 weight) {
        const auto dp=minors();
        std::array<std::array<int,7>,36> cols{}, vals{};
        int pair=0;
        for (int a=0;a<9;++a) for (int b=a+1;b<9;++b,++pair) {
            int index=0;
            for (int j=0;j<9;++j) if (j!=a && j!=b) {
                cols[pair][index]=j;
                vals[pair][index++]=dp[511^(1<<a)^(1<<b)^(1<<j)];
            }
        }
        U128 m4=0;
        U64 m2=0;
        std::array<unsigned,513> counts{};
        // Swapping the seventh and eighth rows preserves the last-row cofactors.
        for (int x=0;x<256;++x) {
            Matrix h{};
            pair=0;
            for (int a=0;a<9;++a) for (int b=a+1;b<9;++b,++pair) {
                int t=0;
                for (int j=0;j<7;++j) t+=signs[x][cols[pair][j]]*vals[pair][j];
                h[a][b]=h[b][a]=t;
            }
            // Visit the eighth rows in Gray order. Hence x and y below denote
            // Gray indices of sign vectors, and y<=x selects one order per pair.
            Row b{};
            for (int a=0;a<9;++a)
                for (int j=0;j<9;++j) b[j]+=h[a][j];
            for (int y=0;y<=x;++y) {
                if (y) {
                    int j=1+__builtin_ctz(static_cast<unsigned>(y));
                    int step=2*signs[y][j];
                    for (int a=0;a<9;++a) b[a]+=step*h[j][a];
                }
                int multiplicity=(x==y)?1:2;
                counts[2*completions(b)]+=multiplicity;
                U64 squares=0, fourths=0;
                for (int v:b) {
                    U64 v2=static_cast<U64>(v*v);
                    squares+=v2;
                    fourths+=v2*v2;
                }
                m2+=multiplicity*squares;
                m4+=multiplicity*(3*squares*squares-2*fourths);
            }
        }
        second+=U128(weight)*m2;
        fourth+=U128(weight)*m4;
        for (int z=0;z<=512;++z) histogram[z]+=weight*counts[z];
    }
    void process() {
        if (seen[rank(columns)]) return;
        int orbit=0;
        for (const auto& f:actions) {
            Columns d{};
            for (int i=0;i<9;++i) d[i]=f[columns[i]];
            std::sort(d.begin(),d.end());
            int r=rank(d);
            if (!seen[r]) { seen[r]=true; ++orbit; }
        }
        check(orbit>0 && 720%orbit==0,"row orbit");
        int repeated=1;
        for (int i=0;i<9;) {
            int j=i+1;
            while (j<9 && columns[i]==columns[j]) ++j;
            repeated*=fact[j-i];
            i=j;
        }
        U64 weight=U64(orbit)*(fact[9]/repeated);
        mass+=weight;
        multiset_count+=orbit;
        ++orbit_count;
        count_tails(weight);
    }
    void visit(int i, int smallest, int parity) {
        // A translation x -> x XOR h changes the XOR of nine columns by h.
        // Thus each row-switching orbit has exactly one XOR-zero multiset.
        if (i==8) {
            if (parity>=smallest) { columns[i]=parity; process(); }
            return;
        }
        for (int j=smallest;j<32;++j) {
            columns[i]=j;
            visit(i+1,j,parity^j);
        }
    }
public:
    Enumeration() {
        binomial[0][0]=1;
        for (int i=1;i<=40;++i) {
            binomial[i][0]=1;
            for (int j=1;j<=9;++j) binomial[i][j]=binomial[i-1][j]+binomial[i-1][j-1];
        }
        seen.resize(binomial[40][9]);
        std::array<int,6> p{0,1,2,3,4,5};
        do {
            std::array<int,32> f{};
            for (int c=0;c<32;++c) for (int i=1;i<6;++i)
                f[c]|=((((c<<1)>>p[i])^((c<<1)>>p[0]))&1)<<(i-1);
            actions.push_back(f);
        } while (std::next_permutation(p.begin(),p.end()));
        for (int x=0;x<256;++x) {
            signs[x][0]=1;
            int gray=x^(x>>1);
            for (int j=1;j<9;++j) signs[x][j]=(gray>>(j-1))&1 ? -1 : 1;
        }
    }
    void run() {
        visit(0,0,0);
        check(multiset_count*32==U64(binomial[40][9]),"multiset coverage");
        check(mass==(U64{1}<<40),"six-row mass");
        U64 prefixes=0;
        U128 zeros=0;
        for (int z=0;z<=512;++z) {
            prefixes+=histogram[z];
            zeros+=U128(z/2)*histogram[z];
        }
        check(prefixes==(U64{1}<<56),"eight-row mass");
        // Conditional second and fourth moments of sum b_i eps_i are
        // sum b_i^2 and 3(sum b_i^2)^2-2 sum b_i^4. Restore the scale 16.
        check(second*256==U128(prefixes)*362880,"second moment");
        // (9!)^2 [z^9] exp(-2z)/(1-z)^3 = 1372232171520.
        check(fourth*65536==U128(prefixes)*1372232171520ULL,"fourth moment");
        std::cout<<"centered multisets "<<multiset_count<<", orbits "<<orbit_count
                 <<", six-row mass "<<mass<<"\nnormalized zero matrices "
                 <<decimal(zeros)<<" / "<<decimal(U128{1}<<64)<<"\np9 ";
        fraction(zeros,U128{1}<<64);
        std::cout<<"\nq9 ";
        fraction(prefixes-histogram[0],prefixes);
        std::cout<<"\nsecond moment 362880, fourth moment 1372232171520\n";
        for (int z=0;z<=512;++z) if (histogram[z])
            std::cout<<"Z="<<z<<" "<<histogram[z]<<"\n";
    }
};
}
int main() { Enumeration().run(); }
