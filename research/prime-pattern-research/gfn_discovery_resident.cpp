// Replay the actual eight-column kernel in shuffled strip order on a full image.
#include <type_traits>
#include "oracle.hpp"
#include "gfn_discovery_resident.cuh"

namespace {
namespace rs = resident;

template<int W>
void mapping() {
    constexpr int lanes = 32*W;
    static_assert(rs::rows == rows && rs::pitch == pitch && rs::plane == plane);
    int requests = 0, wrong = 0;
    for (bool inverse : {false,true}) {
        std::array<int,rows*W> owners{};
        owners.fill(-1);
        for (bool inner : {false,true}) {
            std::array<bool,rows*W> seen{};
            for (int warp=0; warp<lanes; warp+=32) {
                for (int i=0; i<16; ++i) {
                    U banks = 0, row_banks = 0;
                    for (int id=warp; id<warp+32; ++id) {
                        const int lane = rs::logical<W>(id);
                        assert((lane^16) == rs::logical<W>(id^16));
                        assert(lane%16 == id%W && lane < 512);
                        const int outer = tr::column_lane(lane)/16;
                        const int row = lane/16;
                        const int mask = inverse ? tr::inverse_mask(32+row) : tr::forward_mask(32+row);
                        const int stripe = rs::slot<W>(outer+32*i,id%W);
                        assert(stripe == rs::slot<W>(outer,id%W) + 32*W*i);
                        row_banks |= 1u<<(stripe&31);
                        const int raw = inner ? 16*row+(i^mask) : 256*(outer/16)+16*i+outer%16;
                        const int address = inner
                            ? rs::transpose<W,16>(lane,mask)^rs::transpose<W,16>(0,i)
                            : rs::transpose<W,256>(tr::column_lane(lane),0)^rs::transpose<W,256>(0,i);
                        assert(address>=0 && address<rows*W && !seen[address]);
                        seen[address] = true;
                        banks |= 1u<<(address&31);
                        if (!inner) owners[address] = raw*W + id%W;
                        else assert(owners[address] == raw*W + id%W);
                        wrong += (rs::logical<W>(id^8) != (lane^16));
                    }
                    assert(banks == ~0u && row_banks == ~0u);
                    ++requests;
                }
            }
            assert(std::all_of(seen.begin(),seen.end(),[](bool x){ return x; }));
        }
    }
    std::array<bool,rows*W> seen{};
    for (int warp=0; warp<rows; warp+=32) {
        for (int col=0; col<W; ++col) {
            U banks = 0;
            for (int row=warp; row<warp+32; ++row) {
                const int i = rs::slot<W>(row,col);
                assert(i>=0 && i<rows*W && !seen[i]);
                seen[i] = true;
                banks |= 1u<<(i&31);
            }
            assert(banks == ~0u);
        }
    }
    assert(wrong>0);
    std::cout << "Width, transpose warp sets, wrong partners detected "
              << W << " " << requests << " " << wrong << std::endl;
}

template<int A>
rs::Edge expected_edge(const Image& inverse, const Bits& bits, const Draws& draws, int start) {
    const auto recover = [&](int i) {
        return direct::recover<A>(inverse.data()+Grid::source(i),plane,bits.data(),i);
    };
    const int last = (start+length-1)%length;
    const auto x = recover(last);
    const auto prior = recover(last-1);
    const auto y = direct::project<A>(x,prior.sent,draws[last]);
    rs::Edge edge;
    for (int j=0; j<6; ++j) edge.sent[j] = start ? x.sent[j] : -x.sent[j];
    edge.slope = start ? y.h : -y.h;
    return edge;
}

void check_staging() {
    // Decode the physical offsets independently of the carry. Require that
    // every write lands inside this group's original eight-column footprint.
    std::vector<bool> seen(fields*length);
    for (int first=0; first<pitch; first+=8) {
        for (int f=0; f<rs::staged_fields; f+=2) {
            for (int row=0; row<rows; ++row) {
                for (int c=0; c<8; ++c) {
                    const int i = rs::pair_offset(first,f,row,c);
                    const int field = i/plane%fields;
                    const int col = i/(plane*fields)*width+i%width;
                    assert(i%2==0 && i>=0 && i+1<fields*length);
                    assert(col/8==first/8 && field/2==f/2);
                    assert(!seen[i] && !seen[i+1]);
                    seen[i] = seen[i+1] = true;
                }
            }
        }
    }
    assert(std::count(seen.begin(),seen.end(),true)==rs::staged_fields*length);
    std::cout << "Disjoint work slots " << rs::staged_fields*length << std::endl;
}

U read_field(const U* work, const rs::Local& local, const S* data,
             int first, int row, int col, int f) {
    if (f<rs::staged_fields) return work[rs::pair_offset(first,f&~1,row,col)+(f&1)];
    if (f<8) return local.digit[col][f-rs::staged_fields];
    return U(data[rs::shared_field(f)+rs::slot<8>(row,col)]);
}

void compare_edge(const rs::Edge& edge, const rs::Edge& reference) {
    for (int j=0; j<6; ++j) assert(edge.sent[j] == reference.sent[j]);
    assert(edge.slope == reference.slope);
}

// Corrupt a predecessor record in the real carry, leaving the reference
// untouched. The two bit faults must change both the parity and the value.
template<int A>
void check_damage(const Image& work, const rs::Local& first, const rs::Edge* seeds,
                  const std::vector<S>& scratch, const Draws& draws,
                  const Bits& bits, const Image& ordinary, const Bits& expected) {
    Image copy(rs::staged_fields*plane);
    const auto affected = [&](rs::Edge record, bool flips) {
        std::copy_n(work.begin(),copy.size(),copy.begin());
        auto local = first;
        auto data = scratch;
        alignas(8) uint8_t out[8];
        rs::carry<A>(copy.data(),local,record,data.data(),0,0,draws.data(),bits.data(),out);
        if (flips) assert(out[0]!=expected[0]);
        int changed = 0;
        for (int c=0; c<8; ++c) {
            for (int f=0; f<fields; ++f) {
                const U x = read_field(copy.data(),local,data.data(),0,0,c,f);
                changed += (I(S(x))-S(ordinary[f*length+c]))%ref::prime[f]!=0;
            }
        }
        return changed>0;
    };
    auto bad = seeds[0];
    bad.slope ^= 1;
    assert(affected(bad,true));
    bad = seeds[0];
    const S q = direct::parameters<A>().q[5];
    bad.sent[0] += bad.sent[0]<0 ? q : -q;
    assert(affected(bad,true));
    bad = seeds[0];
    for (S& x : bad.sent) x = -x;
    assert(affected(bad,false));
    bad = seeds[0];
    bad.slope = -bad.slope;
    assert(affected(bad,false));
    // An intact record can have cancelling contributions. Check the
    // incoming record itself even when the emitted digits happen to agree.
    int different = 0, visible = 0;
    for (int r=1; r<rows; ++r) {
        const auto& other = seeds[r];
        if (other.slope==seeds[0].slope &&
            std::equal(other.sent,other.sent+6,seeds[0].sent)) continue;
        ++different;
        visible += affected(other,false);
    }
    assert(different>0);
    std::cout << "Four faults detected, multiplier, distinct stale inputs, changed results "
              << A << " " << different << " " << visible << std::endl;
}

template<int A>
void check_boundary(Image& work, const Image& inverse, const Image& ordinary,
                    const Banks& table, const Draws& draws, const Bits& bits,
                    const Bits& expected, bool dense) {
    std::vector<rs::Edge> seeds(rs::blocks*rows);
    std::vector<rs::Local> local(rows);
    std::vector<S> scratch(rs::shared_words);
    rs::Block block{work.data(),table.data(),scratch.data()};
    std::array<int,rs::blocks> order{};
    std::iota(order.begin(),order.end(),0);
    std::mt19937 rng(uint32_t(20261222083ULL+A));
    std::shuffle(order.begin(),order.end(),rng);
    for (int id : order) {
        const int first = rs::begin(id);
        block.seed(first);
        for (int row=0; row<rows; ++row) {
            const int start = row*pitch + first;
            auto& edge = seeds[id*rows+row];
            edge = rs::bootstrap<A>(block.data,first,row,draws.data(),bits.data());
            compare_edge(edge,expected_edge<A>(inverse,bits,draws,start));
        }
    }
    // Reordering blocks across the grid fence cannot affect any strip.
    std::shuffle(order.begin(),order.end(),rng);
    std::vector<uint8_t> next(length,2);
    std::array<unsigned, pitch> owners{};
    int groups_done = 0;
    for (int id : order) {
        auto* edge = seeds.data()+id*rows;
        for (int first=rs::begin(id); first<rs::begin(id+1); first+=8) {
            assert(first%8==0 && first+8<=pitch);
            for (int c=0; c<8; ++c) assert(++owners[first+c]==1);
            ++groups_done;
            block.inverse(first,local.data());
            if (dense && first==0)
                check_damage<A>(work,local[0],edge,scratch,draws,bits,ordinary,expected);
            for (int row=0; row<rows; ++row) {
                const int start = row*pitch+first;
                const auto check = [&](bool before) {
                    for (int c=0; c<8; ++c) {
                        for (int f=0; f<fields; ++f) {
                            const U actual = read_field(work.data(),local[row],block.data,first,row,c,f);
                            const U want = before ? inverse[Grid::source(start+c)+f*plane]
                                                  : ordinary[f*length+start+c];
                            assert(actual==want);
                        }
                    }
                };
                check(true);
                rs::carry<A>(work.data(),local[row],edge[row],block.data,row,first,
                             draws.data(),bits.data(),next.data());
                check(false);
            }
            block.forward(first,local.data());
        }
    }
    assert(groups_done == pitch/8 && next == expected);
    assert(std::all_of(owners.begin(),owners.end(),[](unsigned count){return count==1;}));
    std::cout << "Multiplier, matched inverse + emitted words, parity, predecessor records "
              << A << " " << 2*fields*length << " " << length << " "
              << seeds.size() << std::endl;
}

void verify_forward(const Image& work, const Image& ordinary, const Banks& table) {
    U comparison[plane];
    for (int f=0; f<fields; ++f) {
        for (int c=0; c<pitch; c+=width) {
            for (int half : {0,16})
                column_pair<false,pitch>(comparison+half,ordinary.data()+f*length+c+half,&table[f]);
            const auto offset = (c/width*fields+f)*plane;
            assert(std::equal(comparison,comparison+plane,work.data()+offset));
        }
    }
    std::cout << "Next forward matches " << work.size() << " words" << std::endl;
}

template<int Step, int A>
void run_step(Image& work, Image& inverse, Image& ordinary, const Banks& table,
              Draws& draws, Bits& current, Bits& next) {
    tile(ordinary,inverse);
    square(inverse);
    verify<Step,true>(inverse,current);
    if constexpr (Step==1) transfer_controls(inverse,current,draws);
    middle(work,table);
    if constexpr (Step==2) {
        // Verify the normal exit path directly from the preceding resident step.
        Image end = work;
        edge_columns<true>(end,end,table);
        assert(end==inverse);
        standalone<A>(end,draws,ordinary,current,next);
    } else {
        standalone<A>(inverse,draws,ordinary,current,next);
    }
    verify<Step,false>(ordinary,next);
    if constexpr (Step==1) {
        // Run the original cooperative dispatch on precisely the same inputs.
        Image original = work;
        Bits comparison(length,2);
        boundary<A>(original,inverse,ordinary,table,draws,current,comparison);
        assert(comparison==next);
        check_boundary<A>(work,inverse,ordinary,table,draws,current,next,true);
        assert(work==original);
    } else {
        check_boundary<A>(work,inverse,ordinary,table,draws,current,next,true);
    }
    verify_forward(work,ordinary,table);
    current.swap(next);
}
} // namespace

int main() {
    mapping<2>();
    mapping<8>();
    check_staging();
    const Banks table = pair_transform::roots();
    Image ordinary(fields*length), inverse(fields*length), work(fields*length);
    Bits current(length), next(length,2);
    Draws draws(length);
    populate(ordinary,current);
    edge_columns<false>(work,ordinary,table);
    fill(draws,uint32_t(20261221947ULL));
    run_step<1,1>(work,inverse,ordinary,table,draws,current,next);
    fill(draws,uint32_t(20261221948ULL));
    run_step<2,3>(work,inverse,ordinary,table,draws,current,next);
    fill(draws,uint32_t(20261221949ULL));
    parity_restart::check(ordinary,current,draws);
    verify<2,false>(ordinary,current);
    // Run the same sparse inverse through both draw decisions before the
    // separate restart oracle changes the ordinary representation.
    witness_wrap(ordinary,inverse,current,next,draws,[&](bool initial) {
        if (initial) {
            edge_columns<false>(work,ordinary,table);
            middle(work,table);
        } else {
            Image test = work;
            check_boundary<1>(test,inverse,ordinary,table,draws,current,next,false);
            verify_forward(test,ordinary,table);
        }
    });
}
