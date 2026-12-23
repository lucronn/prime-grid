// Host replay of the 128 x 16384 partition. The oracle keeps B's 512 x 4096 split.
#include <type_traits>
#include "oracle.hpp"

namespace {
namespace local128 {
using oriented::Root;
using oriented::W;
constexpr int height = 128, columns = 16384;
constexpr int group = height*8, lanes = 1024;
static_assert(height*columns == length && blocks == 40);
using Registers = std::array<transform::Lane,lanes>;
using Arena = std::array<U,fields*group>;

int offset(int field, int prefix, int column) {
    const int change = ((column>>3)^(column>>10))&3;
    const int packed = column^(change<<3)^(change<<10);
    return ((packed/32*fields+field)*height+prefix)*32 + packed%32;
}

bool direct_node(int depth) {
    return depth%4==1 || depth%4==2;
}

// Slots [0,128) are the proposed shared roots. The rest serve only the middle.
struct Weights {
    Root node[512];

    void prepare(U q) {
        const auto n = pair_transform::length;
        const U generator = dither_ntt::detail::root_of_order(2*n,q);
        U powers[512];
        powers[0] = 1;
        node[0] = {S(q),-S(q)};
        for (int span=1; span<512; span*=2) {
            const W factor = dither_ntt::detail::power(generator,n/(2*span),q);
            for (int i=0; i<span; ++i) {
                powers[span+i] = U(factor*powers[i]%q);
                node[span+i] = oriented::encode(powers[span+i],q);
            }
        }
    }

    Root get(int depth, int prefix, bool inverse) const {
        const int span = 1<<depth;
        if (!depth || (inverse ? (prefix&1) : !(prefix&2))) return node[span+prefix];
        const auto mirror = node[2*span-1-prefix];
        if (direct_node(depth)) return {-mirror.value,-mirror.quotient};
        return mirror;
    }

    template<bool Back>
    void pair(S& a, S& b, int depth, int prefix) const {
        const S q = node[0].value;
        const Root w = get(depth,prefix,Back);
        const bool odd = depth&1;
        if constexpr (Back) {
            if (!depth) {
                tr::join<true>(a,b,w,q,-q,false,false,false,false);
            } else {
                // The inverse scratch address absorbs the d4 exchange.
                const bool swap = depth!=4 && (prefix&1);
                const bool direct = direct_node(depth) || (depth==4 && (prefix&1));
                tr::join<false>(a,b,w,q,-q,swap,direct,odd,odd);
            }
        } else if (depth==4) {
            const U sign = 1u-U(prefix&2);
            const U plain = U(a);
            const U term = U(oriented::times(b,w,q));
            a = S(plain+sign*term);
            b = S(sign*plain-term);
        } else {
            if ((depth==2 || depth==6) && (prefix&2)) std::swap(a,b);
            tr::split(a,b,w,q,-q,!direct_node(depth) && (prefix&2),!odd);
        }
    }

    template<bool Back, int First, int Count>
    void levels(S* x, int prefix) const {
        for (int step=0; step<Count; ++step) {
            const int layer = Back ? Count-1-step : step;
            const int half = 1<<(Count-1-layer);
            for (int unit=0; unit<(1<<layer); ++unit) {
                S* v = x+2*half*unit;
                for (int i=0; i<half; ++i)
                    pair<Back>(v[i],v[i+half],First+layer,(prefix<<layer)+unit);
            }
        }
    }
};
using Roots = std::array<Weights,fields>;

struct Checks {
    int roots = 0, ties4 = 0, ties8 = 0;
    int bad_map = 0, bad_edge = 0;
};

template<bool Back, int Base, int Layer=0>
void check_roots(const Weights& weights, const Bank* bank, Checks& checks) {
    constexpr int depth = (Base==2 ? 1 : 5)+Layer;
    const S q = bank->first[0].value;
    for (int i=0; i<Base; ++i) {
        const auto reference = tr::layer_roots<Back,Base,Layer>(bank,Base+i);
        for (int j=0; j<(1<<Layer); ++j) {
            const int p = (i<<Layer)+j;
            const Root w = weights.get(depth,p,Back);
            const Root expected = reference.group[j];
            assert(w.value==expected.value && w.quotient==expected.quotient);
            ++checks.roots;
            if constexpr (!Back && (depth==4 || depth==8)) {
                if (!(p&2)) continue;
                // Negating the root before a half tie gives a different signed word.
                const W tie = (W(1)<<31)/std::gcd(W(1)<<32,W(std::abs(w.quotient)));
                if (tie>=U(q)) continue;
                for (S input : {S(tie),-S(tie)}) {
                    S a = input, b = 0;
                    tr::split(a,b,expected,q,-q,true,true);
                    S left = depth==4 ? 0 : input, right = depth==4 ? input : 0;
                    weights.pair<false>(left,right,depth,p);
                    assert(left==a && right==b);
                    const S damaged = oriented::times(input,{-w.value,-w.quotient},q);
                    assert(std::abs(I(damaged)-left)==q);
                    ++(depth==4 ? checks.ties4 : checks.ties8);
                }
            }
        }
    }
    if constexpr (Layer<3) check_roots<Back,Base,Layer+1>(weights,bank,checks);
}

int edge_slot(int row) { return row^((row>>5)<<2); }

template<int Width>
int handoff(int field, int row, int c) {
    if constexpr (Width==8) return field*group+8*(row^(row>>5))+c;
    return 3072+512*(field/2)+32*(row/8)+2*((edge_slot(row)&15)^(8*(field&1)))+c;
}

template<int Width>
int scratch(int field, int p, int a, int c) {
    if constexpr (Width==8) return field*group+64*p+8*(a^(p&3))+c;
    return 512*(field/2)+32*p+16*(field&1)+2*(a^(p&7))+c;
}

// Buffer all lanes' reads before overwriting the same region at a fence.
template<bool Back, int Width>
void four(Arena& data, const Roots& roots) {
    for (int f=0; f<fields; ++f) {
        transform::Lane words[8*Width];
        for (int lane=0; lane<8*Width; ++lane) {
            const int a = lane/Width, c = lane%Width;
            for (int i=0; i<16; ++i)
                words[lane][i] = S(data[Back ? scratch<Width>(f,i,a,c) : handoff<Width>(f,8*i+a,c)]);
            roots[f].levels<Back,0,4>(words[lane].data(),0);
        }
        for (int lane=0; lane<8*Width; ++lane) {
            const int a = lane/Width, c = lane%Width;
            for (int i=0; i<16; ++i)
                data[Back ? handoff<Width>(f,8*i+a,c) : scratch<Width>(f,i,a,c)] = U(words[lane][i]);
        }
    }
}

template<bool Back, int Width>
void three(Image& work, Arena& data, const Roots& roots, int first) {
    for (int f=0; f<fields; ++f) {
        for (int lane=0; lane<8*Width; ++lane) {
            const int c = lane%Width;
            for (int p : {lane/Width,lane/Width+8}) {
                const int mask = Back ? 4*(p&1) : 2*(p&3);
                S x[8];
                for (int j=0; j<8; ++j) {
                    x[j] = Back ? S(work[offset(f,8*p+j,first+c)])
                                : S(data[scratch<Width>(f,p,j^mask,c)]);
                }
                roots[f].levels<Back,4,3>(x,p);
                for (int j=0; j<8; ++j) {
                    if constexpr (Back) data[scratch<Width>(f,p,j^mask,c)] = U(x[j]);
                    else work[offset(f,8*p+j,first+c)] = U(x[j]);
                }
            }
        }
    }
}

void initial(Image& work, const Image& ordinary, const Roots& roots) {
    Arena data;
    for (int first=0; first<columns; first+=8) {
        for (int f=0; f<fields; ++f)
            for (int i=0; i<group; ++i)
                data[handoff<8>(f,i/8,i%8)] = ordinary[f*length+i/8*columns+first+i%8];
        four<false,8>(data,roots);
        three<false,8>(work,data,roots,first);
    }
}

struct Outer {
    int u, r, c;
    explicit Outer(int lane) : u(lane/8%4), r(lane/64), c(8*(lane/32%2)+lane%8) {}
    int column(int strip, int g) const { return 4096*strip+256*g+16*r+c; }
};

int flip(int u) { return 2*(u&1)+u/2; }

void enter(Registers& x, const Image& work, int f, int p, const Weights& roots) {
    for (int lane=0; lane<lanes; ++lane) {
        const Outer sender(lane);
        for (int j=0; j<4; ++j) {
            S v[4];
            for (int s=0; s<4; ++s) {
                const int col = sender.column(s,4*sender.u+j);
                v[s] = S(work[offset(f,p,col)]);
            }
            roots.levels<false,7,2>(v,p);
            for (int d=0; d<4; ++d)
                x[lane^(8*d)][4*d+j] = v[sender.u^d];
        }
    }
}

void leave(const Registers& x, Image& work, int f, int p, const Weights& roots) {
    for (int lane=0; lane<lanes; ++lane) {
        const Outer receiver(lane);
        for (int j=0; j<4; ++j) {
            S v[4];
            for (int d=0; d<4; ++d) {
                const int b = receiver.u^d;
                v[b] = x[lane^(8*d)][4*((b/2)^flip(d))+j];
            }
            roots.levels<true,7,2>(v,p);
            for (int s=0; s<4; ++s) {
                const int col = receiver.column(s,4*flip(receiver.u)+j);
                work[offset(f,p,col)] = U(v[s]);
            }
        }
    }
}

template<int Stride, bool Boundary>
int slot(int lane, int digit) {
    const Outer outer(lane);
    const int b = Stride==256 ? outer.u : lane/256;
    const int g = Stride==256 ? digit : lane/16%16;
    const int r = Stride==256 ? outer.r : (Stride==16 ? digit : lane%16);
    const int c = Stride==256 ? outer.c : (Stride==16 ? lane%16 : digit);
    const int h = 4*(g%2)+r/4;
    const int j = c%8;
    const int strip = j<7 ? h+9*j : (9*h+63)%64;
    const int vector = 128*(g/2)+64*(c/8)+strip;
    return 4096*b+4*vector+((r%4)^(Boundary ? b : 0));
}

template<int From, int To>
void transpose(Registers& x) {
    constexpr bool boundary = From==256 || To==256;
    S shared[columns];
    static_assert(sizeof(shared)==65536);
    for (int l=0; l<lanes; ++l) {
        const int mask = From<To ? transform::mask<From,false>(l) : 0;
        for (int i=0; i<16; ++i) shared[slot<From,boundary>(l,i^mask)] = x[l][i];
    }
    for (int l=0; l<lanes; ++l) {
        const int mask = From>To ? transform::mask<To,true>(l) : 0;
        for (int i=0; i<16; ++i) x[l][i] = shared[slot<To,boundary>(l,i^mask)];
    }
}

void inner(Registers& x, const Bank* bank, int p) {
    const S q = bank->first[0].value;
    const int root = 512+4*p;
    for (int l=0; l<lanes; ++l) tr::run<false,4,512>(x[l].data(),q,bank,root+Outer(l).u);
    transpose<256,16>(x);
    for (int l=0; l<lanes; ++l) tr::run<false,4,8192>(x[l].data(),q,bank,16*root+l/16);
    transpose<16,1>(x);
    for (int l=0; l<lanes; ++l) {
        const int leaf = 256*root+l;
        tr::run<false,1,131072>(x[l].data(),q,bank,leaf);
        tr::terminal(x[l].data(),q,bank,leaf);
    }
    transpose<1,16>(x);
    for (int l=0; l<lanes; ++l) tr::run<true,4,8192>(x[l].data(),q,bank,16*root+l/16);
    transpose<16,256>(x);
    for (int l=0; l<lanes; ++l) tr::run<true,4,512>(x[l].data(),q,bank,root+Outer(l).u);
}

void compare(const Registers& x, const Image& reference, int f, int p, bool back, Checks& checks) {
    for (int l=0; l<lanes; ++l) {
        const Outer owner(l);
        const int child = 4*p+owner.u;
        const int physical = 32*(child%16)+child/16;
        const int mask = back ? 8*(child&1) : 4*(child&3);
        for (int i=0; i<16; ++i) {
            const int position = physical*pitch+owner.column(0,i^mask);
            const U word = U(x[l][i]);
            assert(word==reference[Grid::source(position)+f*plane]);
            if (f==0 && p==0)
                checks.bad_map += word!=reference[Grid::source(position^256)+f*plane];
        }
    }
}

// An extra forward-only replay verifies every final output, including sparse cases.
void middle128(Image& work, const Banks& banks, const Roots& roots, Checks& checks,
               const Image* forward, const Image* backward) {
    for (int f=0; f<fields; ++f) {
        for (int p=0; p<height; ++p) {
            Registers x;
            enter(x,work,f,p,roots[f]);
            if (forward) compare(x,*forward,f,p,false,checks);
            if (forward && !backward) continue;
            inner(x,&banks[f],p);
            if (backward) compare(x,*backward,f,p,true,checks);
            leave(x,work,f,p,roots[f]);
        }
    }
}

int begin_strip(int id) { return 8*(51*id+std::min(id,8)); }

int side(int i) {
    const int row = i/columns, col = i%columns;
    return (col/8)*group+32*(row%32)+16*(row/32%2)+2*(col%8)+row/64;
}

struct Packed {
    Bits old, next;
    Draws draws;
    Packed(const Bits& bits, const Draws& source) : old(length), next(length,2), draws(length) {
        for (int i=0; i<length; ++i) {
            old[side(i)] = bits[i];
            draws[side(i)] = source[i];
        }
    }
    U diagonal(int i) const {
        return (i&1) ? 0u : U(old[side(i/2)]^old[side(i/2+length/2)]);
    }
};

struct Edge {
    S sent[6], h;

    Edge(const direct::First& x, S slope, bool wrap=false) : h(wrap ? -slope : slope) {
        for (int j=0; j<6; ++j) sent[j] = wrap ? -x.sent[j] : x.sent[j];
    }

    bool operator==(const Edge& other) const {
        return h==other.h && std::equal(sent,sent+6,other.sent);
    }
};

struct Edges {
    S word[7][height];
    void put(int row, const Edge& edge) {
        const int k = edge_slot(row);
        for (int j=0; j<6; ++j) word[j][k] = edge.sent[j];
        word[6][k] = edge.h;
    }
    Edge read(int row) const {
        const int k = edge_slot(row);
        Edge out({},word[6][k]);
        for (int j=0; j<6; ++j) out.sent[j] = word[j][k];
        return out;
    }
};

static_assert(sizeof(Arena)+sizeof(Edges)+fields*height*sizeof(Root)==59904);

template<int A>
Edge reference_edge(const Image& inverse, const Bits& bits, const Draws& draws, int end) {
    const auto recover = [&](int i) {
        return direct::recover<A>(inverse.data()+Grid::source(i),plane,bits.data(),i);
    };
    const auto x = recover(end);
    const auto y = direct::project<A>(x,recover(end-1).sent,draws[end]);
    return Edge(x,y.h);
}

template<int A>
void seed(Edges& edges, Image& work, Arena& data, const Roots& roots, int first,
          const Packed& packed, const Image& inverse, const Bits& bits, const Draws& draws) {
    const int prior = (first+columns-2)%columns;
    three<true,2>(work,data,roots,prior);
    four<true,2>(data,roots);
    for (int w=0; w<8; ++w) {
        for (int j=0; j<16; ++j) {
            const int row = 4*w+j%4+32*(j/4);
            const int source = (row+height-(first==0))%height;
            const int start = row*columns+first;
            const int i = source*columns+prior;
            assert(i==(start+length-2)%length);
            direct::First x[2];
            for (int c=0; c<2; ++c) {
                U words[fields];
                for (int f=0; f<fields; ++f) {
                    words[f] = data[handoff<2>(f,source,c)];
                    assert(words[f]==inverse[Grid::source(i+c)+f*plane]);
                }
                x[c] = direct::resident_recover<A>(words,1,packed.diagonal(i+c));
            }
            const auto y = direct::project<A>(x[1],x[0].sent,packed.draws[side(i+1)]);
            const Edge edge(x[1],y.h,start==0);
            edges.put(row,edge);
            auto want = reference_edge<A>(inverse,bits,draws,(start+length-1)%length);
            if (start==0) {
                want.h = -want.h;
                for (auto& v : want.sent) v = -v;
            }
            assert(edge==want);
        }
    }
}

template<int A>
void damage(const direct::First& x, const Edge& edge, const Edges& seeds,
            U draw, const Image& ordinary, const Bits& next, Checks& checks) {
    auto reject = [&](const Edge& bad, bool flip) {
        assert(!(bad==edge));
        auto y = direct::project<A>(x,bad.sent,draw);
        U words[fields];
        const auto bit = direct::emit<A>(y,bad.h,words,1);
        if (flip) assert(bit!=next[0]);
        bool changed = false;
        for (int f=0; f<fields; ++f)
            changed |= (I(S(words[f]))-S(ordinary[f*length]))%ref::prime[f]!=0;
        if (changed) ++checks.bad_edge;
        return changed;
    };
    auto bad = edge;
    bad.h ^= 1;
    assert(reject(bad,true));
    bad = edge;
    const S q = direct::parameters<A>().q[5];
    bad.sent[0] += bad.sent[0]<0 ? q : -q;
    assert(reject(bad,true));
    bad = edge;
    for (auto& word : bad.sent) word = -word;
    assert(reject(bad,false));
    bad = edge;
    bad.h = -bad.h;
    assert(reject(bad,false));
    int stale = 0, visible = 0;
    for (int r=1; r<height; ++r) {
        const auto other = seeds.read(r);
        if (other==edge) continue;
        ++stale;
        visible += reject(other,false);
    }
    assert(stale>0);
    std::cout << "Multiplier, stale records differing, visible in output "
              << A << " " << stale << " " << visible << std::endl;
}

template<int A>
void boundary128(Image& work, const Roots& roots, const Image& inverse, const Image& ordinary,
                 const Bits& bits, const Bits& expected, const Draws& draws, Checks& checks,
                 bool dense) {
    Arena data;
    Packed packed(bits,draws);
    Edges seeds[blocks];
    std::array<int,blocks> order;
    std::iota(order.begin(),order.end(),0);
    std::mt19937 rng(uint32_t(20261223098ULL+A));
    std::shuffle(order.begin(),order.end(),rng);
    for (int id : order)
        seed<A>(seeds[id],work,data,roots,begin_strip(id),packed,inverse,bits,draws);

    // One grid fence after all predecessor reads, then independent strips.
    std::shuffle(order.begin(),order.end(),rng);
    for (int id : order) {
        auto& edges = seeds[id];
        for (int first=begin_strip(id); first<begin_strip(id+1); first+=8) {
            three<true,8>(work,data,roots,first);
            four<true,8>(data,roots);
            for (int sub=0; sub<height; ++sub) {
                const int row = sub/4+32*(sub%4);
                const int start = row*columns+first;
                const auto edge = edges.read(row);
                direct::First x[8];
                direct::Projection y[8];
                for (int c=0; c<8; ++c) {
                    const auto* input = data.data()+handoff<8>(0,row,c);
                    for (int f=0; f<fields; ++f)
                        assert(input[f*group]==inverse[Grid::source(start+c)+f*plane]);
                    x[c] = direct::resident_recover<A>(input,group,packed.diagonal(start+c));
                }
                if (!start && dense)
                    damage<A>(x[0],edge,edges,packed.draws[0],ordinary,expected,checks);
                // Each subgroup has eight lanes. Lane seven sends its saved
                // incoming edge to lane zero on each of the seven shuffles.
                for (int c=0; c<8; ++c) {
                    const S* sent = c ? x[c-1].sent : edge.sent;
                    y[c] = direct::project<A>(x[c],sent,packed.draws[side(start+c)]);
                }
                for (int c=0; c<8; ++c) {
                    const S previous = c ? y[c-1].h : edge.h;
                    U* output = data.data()+handoff<8>(0,row,c);
                    packed.next[side(start+c)] = direct::emit<A>(y[c],previous,output,group);
                    for (int f=0; f<fields; ++f)
                        assert(output[f*group]==ordinary[f*length+start+c]);
                }
                edges.put(row,Edge(x[7],y[7].h));
                assert(edges.read(row)==reference_edge<A>(inverse,bits,draws,start+7));
            }
            four<false,8>(data,roots);
            three<false,8>(work,data,roots,first);
        }
    }
    for (int i=0; i<length; ++i) assert(packed.next[side(i)]==expected[i]);
    std::cout << "Multiplier, inverse + emitted words, parity, seeds, group edges "
              << A << " " << 2*fields*length << " " << length << " "
              << blocks*height << " " << length/8 << std::endl;
}

template<int Step, int A>
void step(Image& work, Image& inverse, Image& ordinary, const Banks& banks,
          const Roots& roots, Bits& bits, Bits& next, Draws& draws, Checks& checks) {
    edge_columns<false>(inverse,ordinary,banks);
    ordinary = inverse;
    middle(inverse,banks);
    middle128(work,banks,roots,checks,&ordinary,&inverse);
    Image staged;
    if constexpr (Step==1) staged = inverse;
    edge_columns<true>(inverse,inverse,banks);
    verify<Step,true>(inverse,bits);
    if constexpr (Step==1) transfer_controls(inverse,bits,draws);
    standalone<A>(inverse,draws,ordinary,bits,next);
    verify<Step,false>(ordinary,next);
    if constexpr (Step==1) {
        Bits bits_b(length,2);
        boundary<A>(staged,inverse,ordinary,banks,draws,bits,bits_b);
        assert(bits_b==next);
    }
    boundary128<A>(work,roots,inverse,ordinary,bits,next,draws,checks,true);
    if constexpr (Step==1) middle128(work,banks,roots,checks,&staged,nullptr);
    bits.swap(next);
}
} // namespace local128
} // namespace

int main() {
    using namespace local128;
    const Banks banks = pair_transform::roots();
    Roots roots;
    Checks checks;
    for (int f=0; f<fields; ++f) {
        auto& weights = roots[f];
        const auto* bank = &banks[f];
        weights.prepare(ref::prime[f]);
        for (int i=0; i<2; ++i) {
            assert(weights.node[i].value==bank->first[i].value);
            assert(weights.node[i].quotient==bank->first[i].quotient);
        }
        check_roots<false,2>(weights,bank,checks);
        check_roots<true,2>(weights,bank,checks);
        check_roots<false,32>(weights,bank,checks);
        check_roots<true,32>(weights,bank,checks);
    }
    assert(checks.ties4 && checks.ties8);
    std::cout << "Root pairs, rejected depth 4 and 8 half ties " << checks.roots
              << " " << checks.ties4 << " " << checks.ties8 << std::endl;
    Image ordinary(fields*length), inverse(fields*length), work(fields*length);
    Bits current(length), next(length,2);
    Draws draws(length);
    populate(ordinary,current);
    initial(work,ordinary,roots);
    fill(draws,uint32_t(20261221947ULL));
    step<1,1>(work,inverse,ordinary,banks,roots,current,next,draws,checks);
    fill(draws,uint32_t(20261221948ULL));
    step<2,3>(work,inverse,ordinary,banks,roots,current,next,draws,checks);
    edge_columns<false>(inverse,ordinary,banks);
    middle128(work,banks,roots,checks,&inverse,nullptr);
    assert(checks.bad_map && checks.bad_edge>=8);
    std::cout << "Dense damaged map and edge differences " << checks.bad_map
              << " " << checks.bad_edge << std::endl;
    fill(draws,uint32_t(20261221949ULL));
    parity_restart::check(ordinary,current,draws);
    verify<2,false>(ordinary,current);
    witness_wrap(ordinary,inverse,current,next,draws,[&](bool setup) {
        if (setup) {
            initial(work,ordinary,roots);
            middle128(work,banks,roots,checks,nullptr,nullptr);
        } else {
            Image trial = work;
            boundary128<1>(trial,roots,inverse,ordinary,current,next,draws,checks,false);
            Image reference(fields*length);
            edge_columns<false>(reference,ordinary,banks);
            middle128(trial,banks,roots,checks,&reference,nullptr);
        }
    });
}
