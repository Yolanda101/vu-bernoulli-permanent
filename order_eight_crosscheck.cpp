// Independent 5+3 enumeration for the order-eight sign permanent.
// 八阶独立核验：将前五行的列类型分轨，遍历末三行，同时核对二阶矩。
// c++ -std=c++17 -O3 order_eight_crosscheck.cpp -o /tmp/vu-eight-check && /tmp/vu-eight-check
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
using Columns=std::array<int,8>;
using Row=std::array<int,8>;
using TypeMap=std::array<int,16>;
constexpr int fact[]{1,1,2,6,24,120,720,5040,40320};
std::array<Row,128> sign_rows{};
std::array<int,128> flip{}, step{};
std::array<std::vector<int>,9> subsets;
std::vector<TypeMap> group;
std::unordered_set<std::uint32_t> visited;
U64 orbits=0, mass=0, zeros=0, solvable=0;
U128 energy=0;

void prepare() {
    for (int mask=0;mask<128;++mask)
        for (int j=0;j<8;++j) sign_rows[mask][j]=mask&(128>>j) ? -1 : 1;
    for (int mask=0;mask<256;++mask)
        subsets[__builtin_popcount(static_cast<unsigned>(mask))].push_back(mask);
    for (int i=1;i<128;++i) {
        int bit=__builtin_ctz(static_cast<unsigned>(i)), gray=i^(i>>1);
        flip[i]=bit+1;
        step[i]=(gray>>bit)&1 ? -2 : 2;
    }
    std::array<int,5> p{0,1,2,3,4};
    do {
        for (int shift=0;shift<16;++shift) {
            TypeMap f{};
            for (int c=0;c<16;++c) {
                int code=0;
                for (int j=1;j<5;++j)
                    code|=((((c<<1)>>p[j])^((c<<1)>>p[0]))&1)<<(j-1);
                f[c]=code^shift;
            }
            group.push_back(f);
        }
    } while (std::next_permutation(p.begin(),p.end()));
}
std::uint32_t key(Columns x) {
    std::sort(x.begin(),x.end());
    std::uint32_t v=0;
    for (int j:x) v=(v<<4)|j;
    return v;
}
U64 weight(const Columns& c) {
    int size=0;
    for (const auto& f:group) {
        Columns y{};
        for (int a=0;a<8;++a) y[a]=f[c[a]];
        size+=visited.insert(key(y)).second;
    }
    int m[16]{}, labelled=fact[8];
    for (int t:c) ++m[t];
    for (int count:m) labelled/=fact[count];
    return U64(size)*labelled;
}
void count(const Columns& c, U64 w) {
    std::array<int,256> dp{};
    dp[0]=1;
    for (int i=0;i<5;++i) for (int m:subsets[i+1]) {
        for (int t=m;t;t&=t-1) {
            int j=__builtin_ctz(static_cast<unsigned>(t));
            int s=i && (c[j]&(1<<(i-1))) ? -1 : 1;
            dp[m]+=s*dp[m^(1<<j)];
        }
    }
    U64 nzero=0, moment=0, feasible=0;
    for (const Row& y:sign_rows) {
        std::array<Row,8> h{};
        for (int a=0;a<8;++a) for (int b=a+1;b<8;++b) {
            int m=255^(1<<a)^(1<<b), sum=0;
            for (int t=m;t;t&=t-1) {
                int j=__builtin_ctz(static_cast<unsigned>(t));
                sum+=y[j]*dp[m^(1<<j)];
            }
            h[a][b]=h[b][a]=sum;
        }
        for (const Row& z:sign_rows) {
            Row v{};
            for (int i=0;i<8;++i) for (int j=0;j<8;++j) v[i]+=h[i][j]*z[j];
            int sum=std::accumulate(v.begin(),v.end(),0), balanced=(sum==0);
            for (int i=1;i<128;++i) {
                sum+=step[i]*v[flip[i]];
                balanced+=(sum==0);
            }
            nzero+=balanced;
            feasible+=(balanced>0);
            for (int u:v) moment+=128*U64(u*u);
        }
    }
    zeros+=w*nzero;
    solvable+=w*feasible;
    energy+=U128(w)*moment;
    mass+=w;
    ++orbits;
}
void generate(Columns& c, int at, int low) {
    if (at==8) {
        if (!visited.count(key(c))) count(c,weight(c));
        return;
    }
    for (int j=low;j<16;++j) { c[at]=j; generate(c,at+1,j); }
}
std::string decimal(U128 x) {
    if (x<10) return std::string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
}
int main() {
    prepare();
    Columns c{};
    generate(c,0,0);
    if (visited.size()!=490314 || mass!=(U64{1}<<32) ||
        energy!=U128(40320)*(U64{1}<<53))
        throw std::logic_error("multiset coverage, probability mass or second moment");
    std::cout<<"orbits "<<orbits<<", multisets "<<visited.size()<<", mass "<<mass
             <<"\np8 "<<zeros<<" / 2^53\nq8 "<<solvable<<" / 2^46\nsecond-moment total "
             <<decimal(energy)<<"\n";
}
