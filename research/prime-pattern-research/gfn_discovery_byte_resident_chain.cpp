// Full physical replay, with the actual resident slots, carries and checkpoints.
#include <algorithm>
#include <cassert>
#include <cstring>
#include <iostream>
#include <vector>
#define COLUMN_KERNELS
// Select the generated header beside the staged four- or six-product fan.
#include <gfn_discovery_byte_resident.cuh>
#include "gfn_reuse_transform.cuh"
#include "gfn_discovery_boundary.cuh"
#include "checks.hpp"

namespace {
using Packed = std::vector<folded_transform::Bank>;
constexpr U routes[blocks][words_per_block] =
#include "gfn_family_column.inc"
;
static_assert(epochs==142 && blocks==40 && fields==11 && length==(1<<21));
static_assert(sizeof(folded_transform::Bank)==sizeof(Bank));

struct Slots {
    fan::Slot slot[2];
};

std::vector<Slots> preload(const Packed& roots, const Banks& scalar) {
    int active = 0;
    std::vector<Slots> cache(blocks);
    for (int block=0; block<blocks; ++block) {
        const U tag = routes[block][epochs];
        for (int s=0; s<2; ++s) {
            const int f = (tag>>(4*s))&15;
            if (f==15) continue;
            assert(f<fields);
            const auto& bank = roots[f];
            auto& slot = cache[block].slot[s];
            for (int v=0; v<fan::slot_vectors; ++v) fan::copy_vector(slot,bank,v);
            assert(!std::memcmp(&slot,reinterpret_cast<const char*>(&bank)+fan::slot_bytes,sizeof(slot)));
            assert(!std::memcmp(slot.roots.first,scalar[f].first,sizeof(slot.roots.first)));
            assert(!std::memcmp(slot.roots.twins,scalar[f].twins,sizeof(slot.roots.twins)));
            assert(slot.roots.first[0].value==ref::prime[f]);
            ++active;
        }
    }
    assert(active==78);
    std::cout << "Packed slots and staged bytes " << active << " " << active*sizeof(fan::Slot) << std::endl;
    return cache;
}

// All four source lanes must be available before a simulated matrix issue.
template<bool Inverse>
void column_job(U* data, const fan::Slot& slot) {
    const auto& panel = slot.panel[Inverse];
    const S q = slot.roots.first[0].value;
    fan::Quad scratch[2048];
    fan::Coefficients matrix[32];
    for (int lane=0; lane<32; ++lane) matrix[lane] = {panel.head[lane],panel.tail[lane]};
    if constexpr (Inverse)
        for (int lane=0; lane<threads; ++lane) fan::inner<true>(data,scratch,&slot.roots,lane,q);
    for (int lane=0; lane<threads; lane+=4) {
        fan::Frame inputs[4];
        for (int t=0; t<4; ++t) inputs[t] = fan::read<Inverse>(data,scratch,&panel,lane+t,q);
        for (int t=0; t<4; ++t) {
            const auto y = fan::evaluate<Inverse>(inputs,t,matrix,panel.unit,q);
            fan::write<Inverse>(data,scratch,&panel,lane+t,q,y);
        }
    }
    if constexpr (!Inverse)
        for (int lane=0; lane<threads; ++lane) fan::inner<false>(data,scratch,&slot.roots,lane,q);
}

template<int A, bool SaveCarry=false>
void internal(Image& work, const Image& inverse, Image& carried, const std::vector<Slots>& cache,
              const Draws& draws, const Bits& bits, Bits& next) {
    std::vector<CarryGroup> carries(groups);
    std::array<int,2*blocks> roles;
    std::iota(roles.begin(),roles.end(),0);
    std::mt19937 rng(20261223+A);
    std::fill(next.begin(),next.end(),2);
    int calls[3]{}, advances = 0, inverse_changes = 0, carry_changes = 0;
    int progress[groups]{};
    bool visited[2][fields][256]{};
    for (int epoch=0; epoch<epochs; ++epoch) {
        std::shuffle(roles.begin(),roles.end(),rng);
        for (int role : roles) {
            const int b = role%blocks;
            const U word = routes[b][epoch];
            if (role>=blocks) {
                const int tile_index = carry_tile(word);
                if (tile_index==255) continue;
                const int group = first_row(b)/warps;
                assert(0<=group && group<groups && tile_index<tiles);
                assert(progress[group]==tile_index);
                ++progress[group];
                if (!tile_index) carries[group].seed_group<A>(work,draws,group,0,bits);
                carries[group].step<A>(work,draws,group,tile_index,bits,next);
                ++advances;
                continue;
            }
            const int action = word&3;
            assert(action<=2);
            ++calls[action];
            if (!action) continue;
            const int s = (word>>2)&1;
            const int f = (routes[b][epochs]>>(4*s))&15;
            const int offset = (word&0x00ffe008u)<<1;
            const int col = offset/(fields*plane)*width+offset%plane;
            assert(f<fields && offset/plane%fields==f && col<pitch && col%16==0);
            auto& seen = visited[action-1][f][col/16];
            assert(!seen);
            seen = true;
            const auto& slot = cache[b].slot[s];
            const I q = ref::prime[f];
            assert(q==slot.roots.first[0].value);
            U* data = work.data()+offset;
            if (action==2) column_job<true>(data,slot);
            for (int r=0; r<rows; ++r) {
                for (int j=0; j<16; ++j) {
                    const U raw = data[r*width+j];
                    if (action==2) {
                        const I value = S(raw);
                        const I expected = S(inverse[offset+r*width+j]);
                        assert(std::abs(value)<=ref::limit[f] && (value-expected)%q==0);
                        inverse_changes += value!=expected;
                    } else {
                        const I value = I(raw)-2*q;
                        U& word = carried[f*length+r*pitch+col+j];
                        const I expected = S(word);
                        assert(std::abs(value)<q && (value-expected)%q==0);
                        carry_changes += value!=expected;
                        if constexpr (SaveCarry) word = U(value);
                    }
                }
            }
            if (action==1) column_job<false>(data,slot);
        }
    }
    assert(calls[1]==2816 && calls[2]==2816 && calls[0]==48 && advances==4096);
    std::cout << "Internal multiplier " << A << ", inverse and carried changes among "
              << fields*length << " each " << inverse_changes << " " << carry_changes << std::endl;
}

int compare(const Image& a, const Image& b, bool tiled) {
    int changes = 0;
    for (int i=0; i<fields*length; ++i) {
        const int f = tiled ? i/plane%fields : i/length;
        const I q = ref::prime[f];
        const I x = S(a[i]), y = S(b[i]);
        assert(std::abs(x)<q && std::abs(y)<q && (x-y)%q==0);
        if (tiled) assert(std::abs(x)<=ref::limit[f] && std::abs(y)<=ref::limit[f]);
        changes += x!=y;
    }
    return changes;
}

// Reuse the two consumed tiled buffers for the 12-plane publication and
// the cold image. The GMP oracle reconstructs the signed digits separately.
void restart(Image& image, Bits& bits, Draws& draws, Image& wide, Image& cold) {
    namespace cp = boundary;
    constexpr auto& plan = cp::plans[0];
    static_assert(plan.d==484);
    wide.resize(12*length);
    std::vector<int> witness(length);
    Bits restored(length), next(length);
    for (int i=0; i<length; ++i)
        cp::publish(plan,image.data(),wide.data(),witness.data(),length,i);
    auto valid = [&](int i) {
        return cp::valid<false>(plan,image.data(),bits.data(),wide.data(),witness.data(),length,i);
    };
    for (int i=0; i<length; ++i) assert(valid(i));
    for (int i : {0, length/2, length-1}) {
        bits[i] ^= 1;
        assert(!valid(i));
        bits[i] ^= 1;
        wide[11*length+i] ^= 1;
        assert(!valid(i));
        wide[11*length+i] ^= 1;
        assert(valid(i));
    }
    for (int i=0; i<length; ++i)
        cp::restore(plan,wide.data(),cold.data(),restored.data(),witness.data(),length,i);
    for (int i=0; i<length; ++i)
        assert(cp::valid<true>(plan,cold.data(),restored.data(),wide.data(),witness.data(),length,i));
    auto redraw = [&](int i) {
        return cp::redraw(plan,cold.data(),restored.data(),draws.data(),
                          wide.data(),next.data(),length,i);
    };
    draws.back() ^= 1;
    assert(!redraw(length-1));
    draws.back() ^= 1;
    for (int i=0; i<length; ++i) assert(redraw(i));
    wide.resize(fields*length);
    parity_restart::check(image,bits,draws);
    assert(next==bits);
    const int changes = compare(wide,image,false);
    std::cout << "Publication, cold import and GMP redraw agree. Representative differences "
              << changes << ", faults rejected 7" << std::endl;
}

void sparse(const Banks& scalar, const Packed& packed, const std::vector<Slots>& cache,
            Image& image, Image& reference, Image& work, Bits& bits, Draws& draws) {
    static_assert(exponent_bits[1]=='0' && witness_parity==1);
    std::fill(image.begin(),image.end(),0);
    std::fill(bits.begin(),bits.end(),0);
    bits.back() = witness_parity;
    for (int f=0; f<fields; ++f) image[(f+1)*length-1] = witness[f];
    tile(image,reference);
    square(reference);
    edge_columns<false>(work,image,scalar);
    middle(work,packed);
    fill(draws,20261224);
    draws.back() = 1212;
    Bits expected(length), actual(length);
    standalone<1>(reference,draws,image,bits,expected);
    check_sparse(image,expected,1);
    internal<1,true>(work,reference,image,cache,draws,bits,actual);
    assert(actual==expected);
    check_sparse(image,actual,1);
    draws.back() = 1220;
    restart(image,actual,draws,reference,work);
    check_sparse(image,actual,0);
    std::cout << "Sparse carry crossed the negated seam" << std::endl;
}
} // namespace

int main() {
    const auto scalar = pair_transform::roots();
    const auto packed = fan::roots();
    const auto cache = preload(packed,scalar);
    Image ordinary(fields*length), work(fields*length), reference(12*length);
    reference.resize(fields*length);
    Bits current(length), next(length), comparison(length);
    Draws draws(length);
    fill(draws,uint32_t(20261221947ULL));
    populate(ordinary,current);
    tile(ordinary,reference);
    square(reference);
    verify<1,true>(reference,current);
    transfer_controls(reference,current,draws);
    edge_columns<false>(work,ordinary,scalar);
    middle(work,packed);
    standalone<1>(reference,draws,ordinary,current,comparison);
    verify<1,false>(ordinary,comparison);
    internal<1>(work,reference,ordinary,cache,draws,current,next);
    assert(next==comparison);
    current.swap(next);

    tile(ordinary,reference);
    square(reference);
    verify<2,true>(reference,current);
    middle(work,packed);
    fill(draws,uint32_t(20261221948ULL));
    {
        Image final_inverse(work);
        edge_columns<true>(final_inverse,final_inverse,scalar);
        verify<2,true>(final_inverse,current);
        const int inv_changed = compare(reference,final_inverse,true);
        standalone<3>(final_inverse,draws,ordinary,current,next);
        standalone<3>(reference,draws,final_inverse,current,comparison);
        assert(next==comparison);
        const int exit_changed = compare(ordinary,final_inverse,false);
        std::cout << "Signed final inverse and exit differences " << inv_changed
                  << " " << exit_changed << std::endl;
    }
    verify<2,false>(ordinary,next);
    internal<3>(work,reference,ordinary,cache,draws,current,comparison);
    assert(comparison==next);
    current.swap(next);
    fill(draws,uint32_t(20261221949ULL));
    // Consume the internal ×3 forward through a third square. Preserve the
    // signed second exit and its parity for the original checkpoint check.
    tile(ordinary,reference);
    square(reference);
    middle(work,packed);
    edge_columns<true>(work,work,scalar);
    {
        const int inv_changed = compare(reference,work,true);
        Image serial_exit(fields*length);
        standalone<1>(reference,draws,serial_exit,current,comparison);
        standalone<1>(work,draws,reference,current,next);
        assert(next==comparison);
        const int exit_changed = compare(serial_exit,reference,false);
        std::cout << "After internal multiplier 3, third inverse and exit differences "
                  << inv_changed << " " << exit_changed << std::endl;
    }
    restart(ordinary,current,draws,reference,work);
    verify<2,false>(ordinary,current);
    sparse(scalar,packed,cache,ordinary,reference,work,current,draws);
}
