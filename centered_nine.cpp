// Ninth-order joint distribution of the exact zero event, surviving allocations and rank.
// 九阶存活项数及比值秩的联合分布；第七、八行配对，第九行独立。
// c++ -std=c++17 -O3 centered_nine.cpp -o /tmp/vu-centered-nine
// bin L rank matrix_count zero_count (all counts normalized).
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
    using RatioTable=std::array<int,256>;
    using Matching=std::array<std::pair<int,int>,3>;
    struct Bin {U128 matrices=0,zeros=0;};
    std::vector<std::array<Bin,5>> histogram=std::vector<std::array<Bin,5>>(22681);
    std::vector<Matching> matchings;
    std::array<std::array<int,256>,36> allowed{};
    std::array<std::array<int,15>,512> contained{};
    std::array<int,512> counts{};
    std::array<int,36> edge_masks{};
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
    RatioTable count_tails(U64 weight) {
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
        RatioTable zero_by_cut{};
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
                int t=x^y;
                t^=t>>1;   // XOR of Gray-coded sign masks for the last pair
                zero_by_cut[t]+=multiplicity*completions(b);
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
        return zero_by_cut;
    }
    void prepare_matching_data() {
        int e=0;
        for(int a=0;a<9;++a) for(int b=a+1;b<9;++b) {
            int mask=(1<<a)|(1<<b);
            edge_masks[e]=mask;
            for(int t=0;t<256;++t) allowed[e][t]=!__builtin_parity(unsigned(mask&(t<<1)));
            for(int s=0;s<512;++s) {
                const int k=__builtin_popcount(unsigned(s));
                if((k==2 || k==4 || k==6) && (mask&s)==mask)
                    contained[s][counts[s]++]=e;
            }
            ++e;
        }
        std::array<int,6> r{0,1,2,3,4,5};
        do {
            if(r[0]<r[1] && r[2]<r[3] && r[4]<r[5] && r[0]<r[2] && r[2]<r[4])
                matchings.push_back(Matching{{{r[0],r[1]},{r[2],r[3]},{r[4],r[5]}}});
        } while(std::next_permutation(r.begin(),r.end()));
        check(matchings.size()==15,"three-pair matchings");
    }
    // First count ways for the first three groups to use an exact six-set.
    // For each fourth pair, sum those counts over the possible singletons.
    RatioTable allocations(const std::array<int,3>& cuts) const {
        std::array<int,512> dp{};
        dp[0]=1;
        for(int mask=1;mask<512;++mask) {
            int group=__builtin_popcount(unsigned(mask))/2-1;
            for(int j=0;j<counts[mask];++j) {
                int e=contained[mask][j];
                if(allowed[e][cuts[group]]) dp[mask]+=dp[mask^edge_masks[e]];
            }
        }
        RatioTable l{};
        for(int e=0;e<36;++e) {
            int ways=0;
            for(int rem=511^edge_masks[e];rem;rem&=rem-1)
                ways+=dp[511^edge_masks[e]^(rem&-rem)];
            for(int t=0;t<256;++t) l[t]+=ways*allowed[e][t];
        }
        return l;
    }
    void count_matchings(U64 weight,const RatioTable& zeros) {
        std::array<int,6> bits{};
        for(int row=1;row<6;++row) {
            for(int col=0;col<9;++col) bits[row]|=((columns[col]>>(row-1))&1)<<col;
            if(bits[row]&1) bits[row]^=511;
            bits[row]>>=1;
        }
        for(const auto& matching:matchings) {
            std::array<int,3> cuts{};
            for(int i=0;i<3;++i) cuts[i]=bits[matching[i].first]^bits[matching[i].second];
            auto l=allocations(cuts);
            std::array<bool,256> in_span{};
            for(int choice=0;choice<8;++choice) {
                int v=0;
                for(int j=0;j<3;++j) if(choice&(1<<j))v^=cuts[j];
                in_span[v]=true;
            }
            int span_size=std::count(in_span.begin(),in_span.end(),true);
            int r=__builtin_ctz(unsigned(span_size));
            for(int t=0;t<256;++t) {
                auto& bin=histogram[l[t]][r+!in_span[t]];
                bin.matrices+=U128(weight)*65536;  // 256 seventh rows and 256 singleton rows
                bin.zeros+=U128(weight)*zeros[t];
            }
        }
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
        count_matchings(weight,count_tails(weight));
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
        prepare_matching_data();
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
        U128 matrices=0,zeros=0,moment=0;
        for(int l=0;l<=22680;++l) for(int r=0;r<=4;++r) {
            auto& b=histogram[l][r];
            check(b.matrices%15==0 && b.zeros%15==0,"matching symmetry");
            b.matrices/=15; b.zeros/=15;
            matrices+=b.matrices; zeros+=b.zeros; moment+=l*b.matrices;
            if(b.matrices) std::cout<<"bin "<<l<<" "<<r<<" "<<decimal(b.matrices)<<" "<<decimal(b.zeros)<<"\n";
            if(!l) check(!b.matrices,"odd order is nondegenerate");
        }
        check(matrices==(U128{1}<<64),"matrix total");
        check(zeros==981343747646511984ULL,"known zero frequency");
        check(moment*2==2835*matrices,"mean L=1417.5");
        check(second*256==(U128{1}<<56)*362880,"second moment");
        check(fourth*65536==(U128{1}<<56)*1372232171520ULL,"fourth moment");
        std::cout<<"orbits "<<orbit_count<<" matrices "<<decimal(matrices)<<" zeros "<<decimal(zeros)<<"\n";
        for(int pct:{1,5,10,25}) {
            Bin central{}, full{};
            for(int l=0;l<=22680;++l) if(100*std::abs(2*l-2835)<=2835*pct) {
                for(int r=0;r<=4;++r) {
                    auto& b=histogram[l][r];
                    central.matrices+=b.matrices; central.zeros+=b.zeros;
                    if(r==4) {full.matrices+=b.matrices; full.zeros+=b.zeros;}
                }
            }
            std::cout<<"center "<<pct<<"% "<<decimal(central.zeros)<<"/"<<decimal(central.matrices)<<" = ";
            fraction(central.zeros,central.matrices);
            std::cout<<"; full-rank "<<decimal(full.zeros)<<"/"<<decimal(full.matrices)<<" = ";
            fraction(full.zeros,full.matrices); std::cout<<"\n";
        }
    }
};
}
int main() { Enumeration().run(); }
