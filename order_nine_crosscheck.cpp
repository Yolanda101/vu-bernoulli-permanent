// Independent exact order-nine check. Split 5+4, orbit all nine column types
// by the 16 translations and 120 permutations of the first five rows.
// 九阶独立核验：前五行分轨，后四行穷举，利用后四行中前三行的置换。
// c++ -std=c++17 -O3 order_nine_crosscheck.cpp -o /tmp/vu-nine-check && /tmp/vu-nine-check
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using U64=std::uint64_t;
using U128=__uint128_t;
using Columns=std::array<int,9>;
using Row=std::array<int,9>;
using TypeMap=std::array<int,16>;
constexpr int fact[]{1,1,2,6,24,120,720,5040,40320,362880};
std::array<Row,256> signs{};
std::array<int,256> flipped{}, delta{};
std::unordered_set<U64> visited;
std::vector<TypeMap> group;
U64 prefix_mass=0, orbits=0;
std::array<U64,513> histogram{};

std::string decimal(U128 x) {
    if (x<10) return std::string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
void check(bool test, const char* label) { if (!test) throw std::logic_error(label); }
U64 key(Columns x) {
    std::sort(x.begin(),x.end());
    U64 v=0;
    for (int c:x) v=(v<<4)|c;
    return v;
}
U64 weight(const Columns& c) {
    int orbit=0;
    for (const auto& map:group) {
        Columns d{};
        for (int i=0;i<9;++i) d[i]=map[c[i]];
        orbit+=visited.insert(key(d)).second;
    }
    int m[16]{};
    for (int t:c) ++m[t];
    int labelled=fact[9];
    for (int v:m) labelled/=fact[v];
    return U64(labelled)*orbit;
}
// b is the vector of order-eight minors, divided by 8.  Each partial sum
// on at most five entries fits in int16.  Compare two Gray walks on a 4-cube.
int count_last(const Row& b) {
    std::int16_t residual[16];
    int r=b[5]+b[6]+b[7]+b[8];
    residual[0]=static_cast<std::int16_t>(-r);
    for (int i=1;i<16;++i) {
        r+=delta[i]*b[4+flipped[i]];
        residual[i]=static_cast<std::int16_t>(-r);
    }
    int l=b[0]+b[1]+b[2]+b[3]+b[4], zeros=0;
    for (int i=0;i<16;++i) {
        if (i) l+=delta[i]*b[flipped[i]];
        int count=0;
        for (int j=0;j<16;++j) count+=l==residual[j];
        zeros+=count;
    }
    return zeros;
}
void enumerate_tails(const Columns& c, U64 w) {
    std::array<int,512> dp{};
    dp[0]=1;
    for (int i=0;i<5;++i) for (int mask=0;mask<512;++mask) {
        if (__builtin_popcount(static_cast<unsigned>(mask))!=i+1) continue;
        for (int j=0;j<9;++j) if (mask&(1<<j)) {
            bool minus=i && ((c[j]>>(i-1))&1);
            dp[mask]+=(minus?-1:1)*dp[mask^(1<<j)];
        }
        if (i==4) {
            check(dp[mask]%8==0,"fifth-order divisor");
            dp[mask]/=8;
        }
    }
    std::array<U64,513> local{};
    std::array<int,512> six{};
    for (int x=0;x<256;++x) {
        for (int m=0;m<512;++m) if (__builtin_popcount(static_cast<unsigned>(m))==6) {
            int p=0;
            for (int j=0;j<9;++j) if (m&(1<<j)) p+=signs[x][j]*dp[m^(1<<j)];
            six[m]=p;
        }
        for (int y=0;y<=x;++y) {
            std::array<Row,9> h{};
            for (int a=0;a<9;++a) for (int b=a+1;b<9;++b) {
                int m=511^(1<<a)^(1<<b), p=0;
                for (int t=m;t;t&=t-1) {
                    int j=__builtin_ctz(static_cast<unsigned>(t));
                    p+=signs[y][j]*six[m^(1<<j)];
                }
                h[a][b]=h[b][a]=p;
            }
            Row cof{};
            for (int j=0;j<9;++j) cof[j]=std::accumulate(h[j].begin(),h[j].end(),0);
            for (int z=0;z<=y;++z) {
                if (z) for (int j=0;j<9;++j) cof[j]+=delta[z]*h[flipped[z]][j];
                int ways=x==z ? 1 : ((x==y || y==z) ? 3 : 6);
                local[2*count_last(cof)]+=ways;
            }
        }
    }
    check(std::accumulate(local.begin(),local.end(),U64{0})==(U64{1}<<24),"tail mass");
    for (int z=0;z<=512;++z) histogram[z]+=w*local[z];
}
void generate(Columns& c, int i, int lo) {
    if (i==9) {
        if (!visited.count(key(c))) {
            U64 w=weight(c);
            prefix_mass+=w;
            ++orbits;
            enumerate_tails(c,w);
        }
        return;
    }
    for (int j=lo;j<16;++j) { c[i]=j; generate(c,i+1,j); }
}
}
int main() {
    std::array<int,5> p{0,1,2,3,4};
    do {
        for (int tr=0;tr<16;++tr) {
            TypeMap f{};
            for (int c=0;c<16;++c) {
                int base=(c<<1)>>p[0], code=0;
                for (int j=1;j<5;++j) code|=((((c<<1)>>p[j])^base)&1)<<(j-1);
                f[c]=tr^code;
            }
            group.push_back(f);
        }
    } while (std::next_permutation(p.begin(),p.end()));
    for (int i=0;i<256;++i) {
        int g=i^(i>>1);
        signs[i][0]=1;
        for (int j=1;j<=8;++j) signs[i][j]=1-2*((g>>(j-1))&1);
        if (i) {
            flipped[i]=1+__builtin_ctz(static_cast<unsigned>(i));
            delta[i]=2*signs[i][flipped[i]];
        }
    }
    visited.reserve(1307504);
    Columns c{};
    generate(c,0,0);
    check(visited.size()==1307504,"coverage of column multisets");
    check(prefix_mass==(U64{1}<<36),"five-row mass");
    U64 prefixes=std::accumulate(histogram.begin(),histogram.end(),U64{0});
    check(prefixes==(U64{1}<<60),"eight-row mass");
    U128 zeros=0;
    std::cout<<"orbits "<<orbits<<", five-row mass "<<prefix_mass<<"\n";
    for (int z=0;z<=512;++z) if (histogram[z]) {
        zeros+=U128(z/2)*histogram[z];
        std::cout<<"Z="<<z<<" "<<histogram[z]<<"\n";
    }
    std::cout<<"p9 "<<decimal(zeros)<<" / 2^68\nq9 "<<prefixes-histogram[0]<<" / 2^60\n";
}
