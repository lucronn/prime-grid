// Replay two consecutive d=484 squares and both decisions of the sparse wrap.
#include <cstring>
#include <type_traits>
#include "oracle.hpp"
#include "packed.cuh"

namespace {
struct Index { int x, y, z; };
Index blockIdx{};
bool capture;
int shuffle_fault_from = 7;
int altered_inputs;
int ready, site;
unsigned messages[1024][7];

unsigned __shfl_xor_sync(unsigned mask, unsigned word, int delta) {
    const unsigned lane = threadIdx.x;
    assert(mask==~0u && lane<1024 && delta==1 && site<7);
    const int j = site++;
    if (j>=ready) {
        messages[lane][j] = word;
        return 0;
    }
    assert(messages[lane][j]==word);
    const auto expected = messages[lane^delta][j];
    if (j<shuffle_fault_from) return expected;
    const auto wrong = messages[lane^3][j];
    if (ready==7) altered_inputs += wrong!=expected;
    return wrong;
}
} // namespace

#define __global__
#define __launch_bounds__(...)
#define __shared__ static
#define __syncthreads() do { if (capture) return; } while (false)
#include "exterior.hpp"
#undef __syncthreads
#undef __shared__
#undef __launch_bounds__
#undef __global__

namespace paired_exterior {
struct Trace {
    int slot[32], count = 0;
    int operator()(int address) {
        assert(count<32 && address>=0 && address<group);
        slot[count++] = address;
        return address;
    }
};
#include "trace_phase.inc"
} // namespace paired_exterior

using Tile = std::array<std::array<oriented::S,16>,256>;
#include "middle.inc"

namespace {
namespace ex = paired_exterior;
namespace mt = packed_transform::detail;
using PackedBanks = std::vector<packed_transform::Bank>;
static_assert(rows==ex::rows && fields==ex::fields && pitch==ex::columns_per_row);

// Decode a logical row directly. The skew layout inserts one empty row
// after each group of sixteen and one more after the first 256 rows.
int address(int row, int col) {
    const int padded = row+row/16+row/256;
    const int compact = row^((row/16)%16)^(row/256);
    return 2*(ex::group==1088 ? padded : compact)+col;
}

using Owners = std::array<int,ex::group>;

template<bool Inverse>
Owners check_transpose(const Bank* table) {
    Owners inner, outer;
    inner.fill(-1);
    outer.fill(-1);
    tr::ColumnWords sent[512]{};
    U work[4*rows]{}, slab[ex::group]{};
    for (int warp=0; warp<2; ++warp) {
        U in_banks[16]{}, out_banks[16]{};
        for (int tx=32*warp; tx<32*warp+32; ++tx) {
            const int row = 16*warp+(tx&14)+((tx/16)&1);
            const int col = tx&1;
            const int lane = ex::logical(tx);
            assert(lane==16*row+col && ex::logical(tx^16)==(lane^16));
            ex::Trace a, b;
            ex::trace_phase<Inverse,Inverse>(work,slab,table,lane,2,sent,false,a);
            ex::trace_phase<!Inverse,Inverse>(work,slab,table,lane,2,sent,false,b);
            assert(a.count==16 && b.count==32);
            for (int i=0; i<16; ++i) {
                const int mask = Inverse ? 8*(row&1) : 4*(row&3);
                const int inside = 16*row+(i^mask);
                const int outside = 256*(row&1)+16*i+(row&14)+warp;
                const int src = a.slot[i], dst = b.slot[i];
                assert(src==address(inside,col) && dst==address(outside,col));
                // Both unfenced read-then-write phases must keep lane ownership.
                assert(b.slot[16+i]==dst && inner[src]<0 && outer[dst]<0);
                inner[src] = outer[dst] = tx;
                in_banks[i] |= 1u<<(src%32);
                out_banks[i] |= 1u<<(dst%32);
            }
        }
        for (int i=0; i<16; ++i) assert(in_banks[i]==~0u && out_banks[i]==~0u);
    }
    for (int i=0; i<ex::group; ++i) assert((inner[i]<0)==(outer[i]<0));
    return inner;
}

void check_addresses(const Bank* table) {
    static_assert(ex::group%32==0 && sizeof(ex::Storage)==4*(fields*ex::group+7*rows));
    const auto owners = check_transpose<false>(table);
    // The last forward read and the next inverse write have no fence.
    assert(owners==check_transpose<true>(table));
    assert(std::count(owners.begin(),owners.end(),-1)==ex::group-2*rows);
    // A halo starting in column zero takes its input from the previous row.
    for (int shift : {0,1}) {
        std::array<bool,ex::group> seen{};
        std::array<bool,rows> edges{};
        for (int warp=0; warp<32; ++warp) {
            U banks = 0, saved = 0;
            for (int lane=32*warp; lane<32*warp+32; ++lane) {
                const int row = warp+32*((lane%32)/2);
                const int col = lane%2;
                assert(ex::carry_row(lane)==row && ex::carry_row(lane^1)==row);
                const int input = (row+rows-shift)%rows;
                const int logical = 256*((input/16)%2)+16*(input/32)+input%16;
                const int slot = ex::handoff(input,col);
                assert(slot==address(logical,col) && owners[slot]>=0 && !seen[slot]);
                seen[slot] = true;
                banks |= 1u<<(slot%32);
                if (col) {
                    const int k = ex::edge_slot(row);
                    assert(k==16*warp+(lane%32)/2 && !edges[k]);
                    edges[k] = true;
                    assert(!(saved&(1u<<(k%32))));
                    saved |= 1u<<(k%32);
                }
            }
            assert(banks==~0u);
        }
        for (int i=0; i<ex::group; ++i) assert(seen[i]==(owners[i]>=0));
        assert(std::count(edges.begin(),edges.end(),true)==rows);
    }
    // The 1,024-byte side pitch stays independent of the shared field stride.
    for (int i=0; i<length; ++i) {
        const int slot = ex::side(i);
        const int row = 256*(slot%2)+32*((slot/2)%8)+(slot/32)%32;
        const int col = 2*(slot/1024)+(slot/16)%2;
        assert(row*pitch+col==i);
    }
    std::cout << "Shared pitch, used words, padding words, storage bytes "
              << ex::group << " " << 2*rows << " " << ex::group-2*rows << " "
              << sizeof(ex::Storage) << std::endl;
}

// Independently permute just the two middle root planes. Require the entire
// bank to agree, including every column coefficient and the deep planes.
Banks connected_roots(const PackedBanks& packed) {
    static_assert(sizeof(Bank)==sizeof(Pair::Bank));
    static_assert(std::is_trivially_copyable_v<Bank> && std::is_trivially_copyable_v<Pair::Bank>);
    Banks result = pair_transform::roots();
    for (int f=0; f<fields; ++f) {
        auto& ref_bank = result[f];
        assert(ref_bank.first[0].value==ref::prime[f]);
        assert(direct::parameters<1>().q[f]==ref::prime[f]);
        assert(direct::parameters<3>().q[f]==ref::prime[f]);
        for (int width : {512,8192}) {
            const int high = width/16;
            const int prior = (width-2)/15;
            for (int i=1; i<width; i+=2) {
                if (i&high) continue;
                const int j = i-1+high;
                for (int k=0; k<2; ++k) {
                    auto* plane = ref_bank.first+2+2*prior+k*width;
                    std::swap(plane[i],plane[j]);
                }
                for (int k=0; k<7; ++k) {
                    auto* plane = ref_bank.twins+7*prior+k*width;
                    std::swap(plane[i],plane[j]);
                }
            }
        }
        assert(std::memcmp(&ref_bank,&packed[f],sizeof(Bank))==0);
    }
    std::cout << "Identical root bank bytes " << fields*sizeof(Bank) << std::endl;
    return result;
}

void paired_middle(Image& image, const PackedBanks& banks) {
    Pair::Word arena[2180];
    Tile tiles[2][2];
    for (int f=0; f<fields; ++f) {
        for (int group=0; group<rows/4; ++group) {
            blockIdx = {group,f,0};
            for (threadIdx.x=0; threadIdx.x<512; ++threadIdx.x)
                mt::transfer<true>(image.data(),tiles);
            for (int pass=0; pass<2; ++pass) {
                for (int b=0; b<2; ++b) {
                    const int physical = 4*group+2*b;
                    const int row = mt::row_start(physical)+16*pass;
                    assert(row==tr::row_start(physical+pass));
                    Pair::square(tiles[pass][b],arena+1092*b,&banks[f],row);
                }
            }
            for (threadIdx.x=0; threadIdx.x<512; ++threadIdx.x)
                mt::transfer<false>(image.data(),tiles);
        }
    }
}

template<bool Unpack>
void convert_image(Image& dst, const Image& src) {
    for (blockIdx.z=0; blockIdx.z<fields; ++blockIdx.z)
        for (blockIdx.y=0; blockIdx.y<rows/8; ++blockIdx.y)
            for (blockIdx.x=0; blockIdx.x<pitch/32; ++blockIdx.x)
                for (bool initial : {true,false}) {
                    capture = initial;
                    for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x)
                        ex::convert_image<Unpack>(dst.data(),src.data());
                }
}

template<bool Unpack, class T>
void convert_side(std::vector<T>& dst, const std::vector<T>& src) {
    for (blockIdx.y=0; blockIdx.y<32; ++blockIdx.y)
        for (blockIdx.x=0; blockIdx.x<pitch/32; ++blockIdx.x)
            for (bool initial : {true,false}) {
                capture = initial;
                for (threadIdx.x=0; threadIdx.x<512; ++threadIdx.x)
                    ex::convert_side<Unpack>(dst.data(),src.data());
            }
}

template<bool Inverse>
void columns(Image& image, ex::Storage& state, const Banks& table, int first) {
    for (int f=0; f<fields; ++f) {
        tr::ColumnWords sent[512];
        auto half = [&](auto before) {
            for (int collect=int(bool(before)!=Inverse); collect>=0; --collect)
                for (int tx=63; tx>=0; --tx)
                    ex::phase<decltype(before)::value,Inverse>(
                        image.data()+f*length,state.data+f*ex::group,&table[f],
                        ex::logical(tx),first,sent,collect);
        };
        half(std::true_type{});
        half(std::false_type{});
    }
}

// Collect the six independent broadcasts before deriving the slope. Replay
// each pass from the same input and commit only after all partners are known.
template<int A, bool Halo>
void exchange(ex::Storage& state, int first, const Draws& draws,
              const Bits& old, Bits& next) {
    const auto initial = state;
    for (int pass : {0,6,7}) {
        if (Halo && pass==7) break;
        ready = pass;
        state = initial;
        for (threadIdx.x=0; threadIdx.x<ex::threads; ++threadIdx.x) {
            site = 0;
            if constexpr (Halo)
                ex::bootstrap<A>(state,first,draws.data(),old.data(),threadIdx.x);
            else
                ex::advance<A>(state,first,draws.data(),old.data(),next.data(),threadIdx.x);
            assert(site==(Halo ? 6 : 7));
        }
    }
}

template<int A>
void check_edges(const ex::Storage& state, int first, const Image& inverse,
                 const Draws& draws, const Bits& old) {
    const auto recover = [&](int i) {
        return direct::recover<A>(inverse.data()+Grid::source(i),plane,old.data(),i);
    };
    for (int row=0; row<rows; ++row) {
        const int start = row*pitch+first;
        const int last = (start+length-1)%length;
        const auto x = recover(last);
        const auto y = direct::project<A>(x,recover(last-1).sent,draws[last]);
        const int k = ex::edge_slot(row);
        for (int j=0; j<6; ++j) assert(state.edge[j][k]==(start ? x.sent[j] : -x.sent[j]));
        assert(state.edge[6][k]==(start ? y.h : -y.h));
    }
}

template<int A>
void check_damage(const ex::Storage& state, const Draws& draws, Bits& old,
                  const Image& ordinary, const Bits& expected) {
    Bits next(length,2);
    const auto detect = [&](ex::Storage broken, const char* fault, bool flip=false) {
        exchange<A,false>(broken,0,draws,old,next);
        if (flip) assert(next[ex::side(0)]!=expected[0]);
        int changed = 0;
        for (int row=0; row<rows; ++row)
            for (int col=0; col<2; ++col)
                for (int f=0; f<fields; ++f) {
                    const S got = S(broken.data[f*ex::group+ex::handoff(row,col)]);
                    const S want = S(ordinary[f*length+row*pitch+col]);
                    changed += (I(got)-want)%ref::prime[f]!=0;
                }
        std::cout << "Multiplier, damage, changed residues " << A << " "
                  << fault << " " << changed << std::endl;
        return changed;
    };
    auto bad = state;
    bad.edge[6][0] ^= 1;
    assert(detect(bad,"slope-bit",true)>0);
    bad = state;
    const S q = direct::parameters<A>().q[5];
    bad.edge[0][0] += bad.edge[0][0]<0 ? q : -q;
    assert(detect(bad,"lift",true)>0);
    bad = state;
    for (int j=0; j<6; ++j) bad.edge[j][0] = -bad.edge[j][0];
    assert(detect(bad,"transfer-sign")>0);
    bad = state;
    bad.edge[6][0] = -bad.edge[6][0];
    assert(detect(bad,"slope-sign")>0);
    old[ex::side(length/2)] ^= 1;
    assert(detect(state,"upper-parity")>0);
    old[ex::side(length/2)] ^= 1;
    // A complete stale predecessor can cancel internally. Isolate the last
    // transfer, then record visibility when all seven use the wrong partner.
    shuffle_fault_from = 6;
    assert(detect(state,"slope-shuffle")>0);
    shuffle_fault_from = 0;
    altered_inputs = 0;
    const int visible = detect(state,"all-shuffles");
    assert(altered_inputs>0 && (A==1 ? visible>0 : visible==0));
    std::cout << "Wrong partner, altered incoming words " << A << " "
              << altered_inputs << std::endl;
    shuffle_fault_from = 7;
}

template<int A>
void check_boundary(Image& work, const Image& inverse, const Image& ordinary,
                    const Banks& table, const Draws& draws, const Bits& bits,
                    const Bits& expected, Bits& old, bool dense) {
    Draws packed(length);
    convert_side<false>(packed,draws);
    for (int i=0; i<length; ++i) {
        const int slot = ex::side(i);
        assert(packed[slot]==draws[i] && old[slot]==bits[i]);
        const U diagonal = i&1 ? 0 : bits[i/2]^bits[i/2+length/2];
        assert(ex::diagonal(old.data(),i)==diagonal);
    }
    std::vector<ex::Storage> strips(ex::blocks);
    std::array<int,ex::blocks> order{};
    std::iota(order.begin(),order.end(),0);
    std::mt19937 rng(uint32_t(20261224001ULL+A));
    std::shuffle(order.begin(),order.end(),rng);
    Bits next(length,2);
    for (int id : order) {
        const int first = ex::begin_strip(id);
        auto& state = strips[id];
        columns<true>(work,state,table,(first+pitch-2)%pitch);
        exchange<A,true>(state,first,packed,old,next);
        check_edges<A>(state,first,inverse,draws,bits);
    }
    // The grid barrier separates every previous-pair read from all writes.
    std::shuffle(order.begin(),order.end(),rng);
    std::array<int,pitch> visits{};
    for (int id : order) {
        auto& state = strips[id];
        for (int first=ex::begin_strip(id); first<ex::begin_strip(id+1); first+=2) {
            assert(first%2==0 && first>=0 && first+2<=pitch);
            ++visits[first];
            ++visits[first+1];
            const auto compare = [&](bool before) {
                for (int row=0; row<rows; ++row)
                    for (int c=0; c<2; ++c) {
                        const int i = row*pitch+first+c;
                        for (int f=0; f<fields; ++f) {
                            const U actual = state.data[f*ex::group+ex::handoff(row,c)];
                            const U want = before ? inverse[Grid::source(i)+f*plane]
                                                  : ordinary[f*length+i];
                            assert(actual==want);
                        }
                    }
            };
            columns<true>(work,state,table,first);
            compare(true);
            if (dense && !first) check_damage<A>(state,packed,old,ordinary,expected);
            exchange<A,false>(state,first,packed,old,next);
            compare(false);
            columns<false>(work,state,table,first);
        }
    }
    assert(std::all_of(visits.begin(),visits.end(),[](int x) {return x==1;}));
    for (int i=0; i<length; ++i) assert(next[ex::side(i)]==expected[i]);
    convert_side<true>(old,next);
    assert(old==expected);
    old.swap(next);
    std::cout << "Multiplier, inverse + emitted words, parity, predecessor records "
              << A << " " << 2*fields*length << " " << length << " "
              << strips.size()*rows << std::endl;
}

void verify_forward(const Image& work, const Image& ordinary, const Banks& table) {
    U comparison[plane];
    for (int f=0; f<fields; ++f)
        for (int first=0; first<pitch; first+=width) {
            for (int half : {0,16})
                column_pair<false,pitch>(comparison+half,ordinary.data()+f*length+first+half,&table[f]);
            for (int row=0; row<rows; ++row)
                for (int c=0; c<width; ++c)
                    assert(work[ex::image(f,row,first+c)]==comparison[row*width+c]);
        }
    std::cout << "Next forward matches " << work.size() << " words" << std::endl;
}

template<int Step, int A>
void run_step(Image& work, Image& inverse, Image& ordinary, const Banks& table,
              const PackedBanks& banks, Draws& draws, Bits& current, Bits& next, Bits& old) {
    paired_middle(work,banks);
    Image original;
    if constexpr (Step==1) {
        // The original materialized forward still occupies the inverse buffer.
        middle(inverse,pair_transform::roots());
        original.resize(fields*length);
        convert_image<true>(original,work);
        assert(original==inverse);
        std::cout << "Original tiled middle matches " << work.size() << " words" << std::endl;
    }
    tile(ordinary,inverse);
    square(inverse);
    verify<Step,true>(inverse,current);
    if constexpr (Step==1) transfer_controls(inverse,current,draws);
    standalone<A>(inverse,draws,ordinary,current,next);
    verify<Step,false>(ordinary,next);
    if constexpr (Step==1) {
        Bits check(length,2);
        boundary<A>(original,inverse,ordinary,table,draws,current,check);
        assert(check==next);
    }
    check_boundary<A>(work,inverse,ordinary,table,draws,current,next,old,true);
    if constexpr (Step==1) {
        convert_image<true>(inverse,work);
        assert(inverse==original);
    }
    verify_forward(work,ordinary,table);
    current.swap(next);
}
} // namespace

int main() {
    const auto banks = packed_transform::roots();
    const auto table = connected_roots(banks);
    check_addresses(table.data());
    Image ordinary(fields*length), inverse(fields*length), work(fields*length);
    Bits current(length), next(length,2), old(length);
    Draws draws(length);
    populate(ordinary,current);
    edge_columns<false>(inverse,ordinary,table);
    convert_image<false>(work,inverse);
    convert_side<false>(old,current);
    fill(draws,uint32_t(20261221947ULL));
    run_step<1,1>(work,inverse,ordinary,table,banks,draws,current,next,old);
    fill(draws,uint32_t(20261221948ULL));
    run_step<2,3>(work,inverse,ordinary,table,banks,draws,current,next,old);
    witness_wrap(ordinary,inverse,current,next,draws,[&](bool initial) {
        if (initial) {
            edge_columns<false>(inverse,ordinary,table);
            convert_image<false>(work,inverse);
            paired_middle(work,banks);
        } else {
            Image test = work;
            convert_side<false>(old,current);
            check_boundary<1>(test,inverse,ordinary,table,draws,current,next,old,false);
            verify_forward(test,ordinary,table);
        }
    });
}
