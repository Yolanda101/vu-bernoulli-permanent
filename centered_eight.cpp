// Joint distribution of surviving paired allocations and zero permanents at order eight.
// 八阶存活项数、比值行秩、奇偶性和永久式精确零点的联合计数。
// c++ -std=c++17 -O3 centered_eight.cpp -o /tmp/vu-centered-eight
// Output: bin L ratio_rank parity matrix_count zero_count (first row and column normalized).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <string>
#include <unordered_set>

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
    struct Bin { Count matrices=0, zeros=0; };
    using RatioTable = std::array<int,128>;
    using Matching = std::array<std::pair<int,int>,3>;
    std::array<std::array<std::array<Bin,2>,5>,2521> histogram{};
    std::vector<Matching> matchings;
    std::array<std::array<int,128>,28> tail_pair_allowed{};
    std::array<std::array<int,15>,256> contained_pairs{};
    std::array<int,256> pair_counts{};
    std::array<int,28> edge_masks{};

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

    RatioTable balance_counts() const {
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

        // Given both row masks, their XOR is the cut of the fourth row pair.
        RatioTable balanced{};
        for (int xmask=0; xmask<128; ++xmask) {
            const auto& x=last_row[xmask];
            std::array<int,n> b{};
            for (int i=0; i<n; ++i)
                for (int j=0; j<n; ++j) b[j]+=x[i]*cofactors[i][j];
            int value=std::accumulate(b.begin(),b.end(),0);
            balanced[xmask]+=(value==0);
            for (int y=1; y<128; ++y) {
                const int step=signed_steps[y];
                value+=(step>0 ? 2*b[step] : -2*b[-step]);
                balanced[xmask^(y^(y>>1))]+=(value==0);
            }
        }
        return balanced;
    }

    // Cut encodings omit column zero, whose entries have been set to +1.
    std::array<int,6> prefix_masks() const {
        std::array<int,6> mask{};
        for (int i=1; i<6; ++i)
            for (int j=1; j<8; ++j)
                mask[i]|=((columns[j-1]>>(i-1))&1)<<(j-1);
        return mask;
    }

    void prepare_pairs() {
        int e=0;
        for (int a=0; a<n; ++a) for (int b=a+1; b<n; ++b) {
            const int mask=(1<<a)|(1<<b);
            edge_masks[e]=mask;
            for (int cut=0; cut<128; ++cut)
                tail_pair_allowed[e][cut]=(__builtin_popcount(unsigned(mask&(cut<<1)))!=1);
            for (int m=0; m<256; ++m) {
                int size=__builtin_popcount(unsigned(m));
                if ((size==2 || size==4 || size==6) && (m&mask)==mask)
                    contained_pairs[m][pair_counts[m]++]=e;
            }
            ++e;
        }
        std::array<int,6> rows{0,1,2,3,4,5};
        do {
            if (rows[0]<rows[1] && rows[2]<rows[3] && rows[4]<rows[5] &&
                rows[0]<rows[2] && rows[2]<rows[4])
                matchings.push_back(Matching{{{rows[0],rows[1]},{rows[2],rows[3]},{rows[4],rows[5]}}});
        } while (std::next_permutation(rows.begin(),rows.end()));
        require(matchings.size()==15, "six-row matchings");
    }

    // dp[mask] assigns the first |mask|/2 labeled groups to exactly mask.
    RatioTable allocations(const std::array<int,3>& cuts) const {
        std::array<int,256> dp{};
        dp[0]=1;
        for (int mask=1; mask<256; ++mask) {
            const int group=__builtin_popcount(unsigned(mask))/2-1;
            for (int i=0; i<pair_counts[mask]; ++i) {
                int e=contained_pairs[mask][i];
                if (tail_pair_allowed[e][cuts[group]])
                    dp[mask]+=dp[mask^edge_masks[e]];
            }
        }
        RatioTable totals{};
        for (int e=0; e<28; ++e)
            for (int cut=0; cut<128; ++cut)
                totals[cut]+=dp[255^edge_masks[e]]*tail_pair_allowed[e][cut];
        return totals;
    }

    void register_matching(const std::array<int,3>& cuts,const RatioTable& balanced,Count weight) {
        const auto lengths=allocations(cuts);
        std::array<bool,128> in_span{};
        for (int chosen=0; chosen<8; ++chosen) {
            int v=0;
            for (int j=0; j<3; ++j) if (chosen&(1<<j)) v^=cuts[j];
            in_span[v]=true;
        }
        int span_size=std::count(in_span.begin(),in_span.end(),true);
        int prefix_rank=__builtin_ctz(unsigned(span_size));
        const int joint=cuts[0]^cuts[1]^cuts[2];
        for (int t=0; t<128; ++t) {
            int rank=prefix_rank+!in_span[t];
            int parity=__builtin_parity(unsigned(joint^t));
            auto& bin=histogram[lengths[t]][rank][parity];
            bin.matrices+=128*weight;
            bin.zeros+=balanced[t]*weight;
        }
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

        // Row permutations of the first six send the designated three pairs
        // uniformly through all their 15 perfect matchings. Keep the common
        // multiplicity of 15 until all orbits have been summed.
        const auto balanced=balance_counts();
        const auto masks=prefix_masks();
        for (const Matching& matching : matchings) {
            std::array<int,3> cuts{};
            for (int i=0; i<3; ++i) {
                const auto [a,b]=matching[i];
                cuts[i]=masks[a]^masks[b];
            }
            register_matching(cuts, balanced, weight);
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
        prepare_pairs();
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
        Count total=0, zeros=0, first_moment=0, structural=0;
        for (int l=0; l<=2520; ++l) for (int rank=0; rank<=4; ++rank)
            for (int parity=0; parity<=1; ++parity) {
                Bin& bin=histogram[l][rank][parity];
                require(bin.matrices%15==0 && bin.zeros%15==0,"matching multiplicity");
                bin.matrices/=15;
                bin.zeros/=15;
                total+=bin.matrices; zeros+=bin.zeros; first_moment+=l*bin.matrices;
                if (!l) {structural+=bin.matrices; require(bin.zeros==bin.matrices,"L=0");}
                if (parity) require(!bin.zeros,"first dyadic bit");
                if (bin.matrices)
                    std::cout<<"bin "<<l<<" "<<rank<<" "<<parity<<" "<<bin.matrices<<" "<<bin.zeros<<"\n";
            }
        require(total==(Count{1}<<49),"normalized matrix count");
        require(zeros==45335129237440ULL,"known zero count");
        require(2*first_moment==315*total,"mean L");
        require(structural==(total>>22),"structural mass");
        std::cout<<"orbits "<<orbit_count<<" normalized matrices "<<total<<" zeros "<<zeros<<"\n";
        for (int pct : {1,5,10,25}) {
            Bin central{}, full{}, dyadic{};
            for (int l=0;l<=2520;++l) {
                if (100*std::abs(2*l-315)>315*pct) continue;
                for (int r=0;r<=4;++r) for (int b=0;b<2;++b) {
                    auto v=histogram[l][r][b];
                    central.matrices+=v.matrices; central.zeros+=v.zeros;
                    if(r==4) {full.matrices+=v.matrices; full.zeros+=v.zeros;}
                    if(r==4 && !b) {dyadic.matrices+=v.matrices; dyadic.zeros+=v.zeros;}
                }
            }
            auto show=[](const Bin& b) {
                Count g=std::gcd(b.matrices,b.zeros);
                if (!g) {std::cout<<"empty"; return;}
                std::cout<<b.zeros<<"/"<<b.matrices<<" = "<<b.zeros/g<<"/"<<b.matrices/g;
            };
            std::cout<<"center "<<pct<<"% "; show(central);
            std::cout<<"; full-rank "; show(full);
            std::cout<<"; full-rank parity-even "; show(dyadic); std::cout<<"\n";
        }
    }
};
// This square has no nontrivial row or column permutation compatible with
// sign switching, since all row fingerprints and all column fingerprints differ.
// The unequal fingerprint sets also exclude a signed transpose symmetry.
void verify_asymmetric_example() {
    using Profile=std::array<int,8>;
    const Profile rows{0,204,228,116,102,198,164,100};
    Profile columns{};
    for(int i=0;i<8;++i) for(int j=0;j<8;++j)
        columns[j]|=((rows[i]>>j)&1)<<i;

    auto fingerprints=[](const Profile& lines) {
        std::array<std::array<int,7>,8> result{};
        for(int i=0;i<8;++i) {
            int k=0;
            for(int j=0;j<8;++j) if(i!=j)
                result[i][k++]=std::abs(8-2*__builtin_popcount(unsigned(lines[i]^lines[j])));
            std::sort(result[i].begin(),result[i].end());
        }
        std::sort(result.begin(),result.end());
        require(std::adjacent_find(result.begin(),result.end())==result.end(),"distinct fingerprints");
        return result;
    };
    require(fingerprints(rows)!=fingerprints(columns),"transpose obstruction");

    int l=0,permanent=0;
    Profile assignment{0,1,2,3,4,5,6,7};
    do {
        int sign=0; bool feasible=true;
        for(int i=0;i<8;++i) sign^=(rows[i]>>assignment[i])&1;
        permanent+=sign ? -1 : 1;
        for(int i=0;i<8;i+=2) {
            int cut=rows[i]^rows[i+1], a=assignment[i], b=assignment[i+1];
            if(a>b || (((cut>>a)^(cut>>b))&1)) feasible=false;
        }
        l+=feasible;
    } while(std::next_permutation(assignment.begin(),assignment.end()));
    std::array<bool,128> in_span{};
    for(int subset=0;subset<16;++subset) {
        int cut=0;
        for(int i=0;i<4;++i) if(subset&(1<<i)) cut^=rows[2*i]^rows[2*i+1];
        in_span[cut>>1]=true;
    }
    require(std::count(in_span.begin(),in_span.end(),true)==16,"example rank");
    require(l==156 && permanent==0,"asymmetric example");
}

class ProfileEnumeration {
    using Profile=std::array<int,8>; // eight sorted columns, four group bits each
    using Cuts=std::array<int,4>;
    using TypeMap=std::array<int,16>;
    std::vector<TypeMap> actions;
    std::unordered_set<std::uint32_t> seen;
    std::vector<int> spectrum=std::vector<int>(1<<21);
    Profile columns{};
    Count covered=0, all_orbits=0, central_orbits=0;
    struct Summary {
        Count profiles=0, matrices=0, zeros=0, solvable_profiles=0;
        int minimum=(1<<21)+1, maximum=-1;
        Profile maximizer{};
        void include(int z, Count weight, const Profile& example) {
            profiles+=weight; solvable_profiles+=(z!=0)*weight;
            matrices+=weight*(1<<21); zeros+=weight*z;
            minimum=std::min(minimum,z);
            if (z>maximum) { maximum=z; maximizer=example; }
        }
    };
    std::array<Summary,3> centers{};
    int percent;
    static std::uint32_t key(Profile p) {
        std::sort(p.begin(),p.end());
        std::uint32_t result=0;
        for(int x:p) result=(result<<4)|x;
        return result;
    }
    static int parity(int x) { return __builtin_parity(unsigned(x)); }
    static bool agrees(int cut,int edge) { return !parity(cut&edge); }
    static int negative(int cut,int edge) { return !!(cut&(edge&-edge)); }
    static int exponents(int e1,int e2,int e3) {
        return (e1>>1)|((e2>>1)<<7)|((e3>>1)<<14);
    }
    static int rank(const Cuts& cuts) {
        std::array<bool,128> span{};
        for(int mask=0; mask<16; ++mask) {
            int x=0;
            for(int i=0;i<4;++i) if(mask&(1<<i)) x^=cuts[i];
            span[x>>1]=true;
        }
        return __builtin_ctz(unsigned(std::count(span.begin(),span.end(),true)));
    }
    void calculate(Count weight) {
        Cuts cuts{};
        for(int i=0;i<4;++i) {
            for(int j=0;j<8;++j) cuts[i]|=((columns[j]>>i)&1)<<j;
            if(cuts[i]&1) cuts[i]^=255; // choose the representative positive in column zero
        }
        std::array<std::vector<int>,4> edges;
        for(int a=0;a<8;++a) for(int b=a+1;b<8;++b) {
            int edge=(1<<a)|(1<<b);
            for(int i=0;i<4;++i) if(agrees(cuts[i],edge)) edges[i].push_back(edge);
        }

        // Normalize all eight first-group U signs and the first U sign in each
        // other group using whole-row and whole-column sign changes. There
        // remain 3*7 independent bits. Feasible allocations specify their
        // Walsh characters; no expectation or approximation enters this step.
        std::vector<std::pair<int,int>> terms;
        for(int a:edges[0]) for(int b:edges[1]) if(!(a&b))
            for(int c:edges[2]) if(!((a|b)&c)) {
                int d=255^(a|b|c);
                if(!agrees(cuts[3],d)) continue;
                int sign=negative(cuts[0],a)^negative(cuts[1],b)
                        ^negative(cuts[2],c)^negative(cuts[3],d);
                terms.emplace_back(exponents(b,c,d),sign ? -1 : 1);
            }
        const int l=static_cast<int>(terms.size());
        if(100*std::abs(2*l-315)>315*percent) return;
        ++central_orbits;
        int r=rank(cuts), p=parity(cuts[0]^cuts[1]^cuts[2]^cuts[3]), z=0;
        if(!p && l%2==0) {
            std::fill(spectrum.begin(),spectrum.end(),0);
            for(auto [character,sign]:terms) spectrum[character]+=sign;
            for(int step=1;step<int(spectrum.size());step*=2)
                for(int j=0;j<int(spectrum.size());j+=2*step)
                    for(int h=0;h<step;++h) {
                        int lo=spectrum[j+h],hi=spectrum[j+h+step];
                        spectrum[j+h]=lo+hi; spectrum[j+h+step]=lo-hi;
                    }
            z=std::count(spectrum.begin(),spectrum.end(),0);
            if (!z) {
                for (int value:spectrum)
                    require(std::abs(value)%8==4,"exceptional-fiber valuation");
                std::cout<<"parity-even fiber with no zero: rank "<<r<<", L "<<l
                         <<", profiles "<<weight<<", column types";
                for (int col:columns) std::cout<<" "<<col;
                std::cout<<"\n";
            }
        }
        centers[0].include(z,weight,columns);
        if(r==4) centers[1].include(z,weight,columns);
        if(r==4 && !p) centers[2].include(z,weight,columns);
    }
    void visit(int j,int lowest) {
        if(j<8) {
            for(int x=lowest;x<16;++x) { columns[j]=x;visit(j+1,x); }
            return;
        }
        if(seen.count(key(columns))) return;
        ++all_orbits;
        int orbit_size=0;
        for(const auto& action:actions) {
            Profile y{};
            for(int i=0;i<8;++i)y[i]=action[columns[i]];
            orbit_size+=seen.insert(key(y)).second;
        }
        std::array<int,16> counts{};
        for(int c:columns) ++counts[c];
        int ordered=factorial[8];
        for(int a:counts) ordered/=factorial[a];
        const Count raw=Count(orbit_size)*ordered;
        require(raw%16==0,"four row flips");
        covered+=raw/16;
        calculate(raw/16);
    }
public:
    explicit ProfileEnumeration(int pct):percent(pct) {
        std::array<int,4> perm{0,1,2,3};
        do {
            for(int h=0;h<16;++h) {
                TypeMap action{};
                for(int a=0;a<16;++a) {
                    int b=0;
                    for(int j=0;j<4;++j)b|=((a>>perm[j])&1)<<j;
                    action[a]=b^h;
                }
                actions.push_back(action);
            }
        } while(std::next_permutation(perm.begin(),perm.end()));
    }
    void run() {
        visit(0,0);
        require(covered==(Count{1}<<28),"centered profiles");
        require(seen.size()==490314,"all column multisets");
        std::cout<<"all orbits "<<all_orbits<<"; central orbits "<<central_orbits
                 <<"; covered normalized profiles "<<covered<<"\n";
        for(int g=0;g<3;++g) {
            const auto& c=centers[g];
            if(!c.matrices) { std::cout<<"group "<<g<<" empty\n";continue;}
            std::cout<<"group "<<g<<" matrices "<<c.matrices<<" zeros "<<c.zeros
                     <<" solvable profiles "<<c.solvable_profiles<<"/"<<c.profiles
                     <<" q(T) range ["<<c.minimum<<","<<c.maximum<<"] / 2^21; max columns";
            for(int b:c.maximizer) std::cout<<" "<<b;
            std::cout<<"\n";
        }
    }
};

}

int main(int argc,char** argv) {
    verify_asymmetric_example();
    if(argc==1) { Enumeration().run(); return 0; }
    if(argc==3 && std::string(argv[1])=="--profiles") {
        int percent=std::stoi(argv[2]);
        require(0<=percent && percent<=10000,"percent must be in [0,10000]");
        ProfileEnumeration(percent).run(); return 0;
    }
    throw std::invalid_argument("usage: centered_eight [--profiles integer_percent]");
}
