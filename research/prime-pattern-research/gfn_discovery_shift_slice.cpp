// Replay a complete in-place tiled loop in shuffled block order. The
// independent reference materializes natural columns between every carry.
#include <numeric>
#include "dense_reference.hpp"
namespace ring {
using pair_transform::Bank;
}
#include <gfn_aligned_octet_dispatch.cuh>

namespace {
namespace tr = pair_transform::detail;
using Banks = std::vector<Bank>;

template<bool Before, bool Inverse, int InputPitch>
void column_half(U* dst, const U* src, const Bank* table, S* scratch) {
    tr::ColumnWords sent[threads];
    const S q = table->first[0].value;
    // The register exchange needs all 32 simultaneous sends available.
    if constexpr (Before != Inverse) {
        for (int lane=0; lane<threads; ++lane)
            tr::column_phase<Before,Inverse,false,InputPitch>(
                dst,src,table,q,scratch,lane,sent,true);
    }
    for (int lane=threads-1; lane>=0; --lane)
        tr::column_phase<Before,Inverse,false,InputPitch>(
            dst,src,table,q,scratch,lane,sent,false);
}

template<bool Inverse, int InputPitch=width>
void column_pair(U* dst, const U* src, const Bank* bank) {
    S shared[8192];
    column_half<true,Inverse,InputPitch>(dst,src,bank,shared);
    column_half<false,Inverse,InputPitch>(dst,src,bank,shared);
}

template<bool Inverse>
void edge_columns(Image& work, const Image& input, const Banks& table) {
    for (int f=0; f<fields; ++f) {
        for (int block=0; block<256; ++block) {
            U* dst = work.data()+(block/2*fields+f)*plane+(block%2)*16;
            if constexpr (Inverse) {
                column_pair<true>(dst,dst,&table[f]);
            } else {
                const U* src = input.data()+f*length+block*16;
                column_pair<false,pitch>(dst,src,&table[f]);
            }
        }
    }
}

void middle(Image& work, const Banks& table) {
    for (int f=0; f<fields; ++f) {
        const auto* bank = &table[f];
        const S q = bank->first[0].value;
        for (int block=0; block<rows; ++block) {
            const int physical = tr::physical_row(block);
            const int row = tr::row_start(physical);
            std::array<transform::Lane,256> x;
            U* line[256];
            for (int lane=0; lane<256; ++lane) {
                const int outer = tr::outer_lane(lane);
                line[lane] = work.data()+(outer/width*fields+f)*plane+physical*width+outer%width;
                for (int i=0; i<16; ++i)
                    x[lane][i] = S(line[lane][tr::tile_offset(i,tr::forward_mask(row))]);
                tr::run<false,4,512>(x[lane].data(),q,bank,row);
            }
            transform::vector_transpose<256,16,true>(x);
            for (int lane=0; lane<256; ++lane)
                tr::run<false,4,8192>(x[lane].data(),q,bank,row*16+lane/16);
            transform::vector_transpose<16,1,true>(x);
            for (int lane=0; lane<256; ++lane) {
                const int start = row*256+lane;
                tr::run<false,1,131072>(x[lane].data(),q,bank,start);
                tr::terminal(x[lane].data(),q,bank,start);
            }
            transform::vector_transpose<1,16,false>(x);
            for (int lane=0; lane<256; ++lane)
                tr::run<true,4,8192>(x[lane].data(),q,bank,row*16+lane/16);
            transform::vector_transpose<16,256,false>(x);
            for (int lane=0; lane<256; ++lane) {
                tr::run<true,4,512>(x[lane].data(),q,bank,row);
                for (int i=0; i<16; ++i)
                    line[lane][tr::tile_offset(i,tr::inverse_mask(row))] = U(x[lane][i]);
            }
        }
    }
}

void tile(const Image& plain, Image& tiled) {
    for (int f=0; f<fields; ++f)
        for (int i=0; i<length; i+=width)
            std::copy_n(plain.data()+f*length+i,width,tiled.data()+Grid::source(i)+f*plane);
}

template<int A>
void boundary(Image& work, const Image& inverse, const Image& carried,
              const Banks& table, const Draws& draws) {
    std::vector<CarryGroup> upper(groups);
    std::array<int,2*blocks> roles;
    std::iota(roles.begin(),roles.end(),0);
    std::mt19937 rng(seed+10*FIRST+A);
    int counts[3]{}, advances = 0;
    for (int e=0; e<epochs; ++e) {
        std::shuffle(roles.begin(),roles.end(),rng);
        for (int role : roles) {
            const int block = role%blocks;
            const U word = dispatch_words[block][e];
            if (role>=blocks) {
                const int t = carry_tile(word);
                if (t==255) continue;
                const int g = first_row(block)/warps;
                assert(t<tiles && 0<=g && g<groups && block==g+8);
                if (!t) upper[g].seed_group<A>(work,draws,g,0);
                upper[g].step<A>(work,draws,g,t);
                ++advances;
                continue;
            }
            const auto job = decode(word,work.data(),table.data());
            assert(job.action<=2);
            ++counts[job.action];
            if (!job.action) continue;
            U* data = job.address;
            const auto offset = data-work.data();
            const int f = int(job.bank-table.data());
            assert(f>=0 && f<fields && offset/plane%fields==f);
            if (job.action==2) {
                column_pair<true>(data,data,job.bank);
                for (int r=0; r<rows; ++r)
                    assert(std::equal(data+r*width,data+r*width+16,inverse.data()+offset+r*width));
            } else {
                const int col = int(offset/(fields*plane))*width+int(offset%plane);
                for (int r=0; r<rows; ++r)
                    assert(std::equal(data+r*width,data+r*width+16,carried.data()+f*length+r*pitch+col));
                column_pair<false>(data,data,job.bank);
            }
        }
    }
    assert(counts[1]==2816 && counts[2]==2816 && counts[0]==blocks*epochs-5632 && advances==4096);
    std::cout << "Internal multiplier, epochs, matched inverse and carried words "
              << A << " " << epochs << " " << 2*fields*length << std::endl;
}

template<int A>
void internal(Image& work, Image& reference, Image& ordinary, const Banks& table,
              const Draws& draws, int n) {
    middle(work,table);
    transform_check(reference,n-1);
    standalone<A>(reference,draws,ordinary);
    boundary<A>(work,reference,ordinary,table,draws);
    guard(verify(ordinary,false,n,target()));
    tile(ordinary,reference);
}
} // namespace

int main() {
    redraw_edges();
    const Banks table = pair_transform::roots();
    for (int f=0; f<fields; ++f) assert(table[f].first[0].value==direct::parameters<1>().q[f]);
    Draws draws(length);
    Image work(length*fields), reference(work.size()), ordinary(work.size());
    fill(draws,seed+1);
    populate(reference,draws);
    guard(verify(reference,true,0,target()));
    for (int f=0; f<fields; ++f)
        for (int i=0; i<length; i+=width)
            std::copy_n(reference.data()+Grid::source(i)+f*plane,width,ordinary.data()+f*length+i);
    fill(draws,seed+20+FIRST);
    edge_columns<false>(work,ordinary,table);
    internal<FIRST>(work,reference,ordinary,table,draws,1);
    internal<4-FIRST>(work,reference,ordinary,table,draws,2);
    middle(work,table);
    edge_columns<true>(work,work,table);
    transform_check(reference,2);
    assert(work==reference);
    standalone<FIRST>(work,draws,ordinary);
    execute<FIRST>(reference,draws,0,reference);
    tile(ordinary,work);
    assert(work==reference);
    verify(ordinary,false,3,target());
    assert((std::cin>>std::ws).eof());
    std::cout << "Exit multiplier, matched inverse and carried words "
              << FIRST << " " << 2*fields*length << std::endl;
}
