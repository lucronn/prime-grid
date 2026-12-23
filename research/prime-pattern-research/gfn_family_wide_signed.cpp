// Replay one full field at a time, comparing signed words before and after the middle.
#include "reference.hpp"
#include <algorithm>
#include <memory>
#include <numeric>
#include <set>

namespace {
namespace tr = pair_transform::detail;
namespace wide = tr::wide;
using namespace pair_transform;
using Block = std::array<reference::Lane,512>;
constexpr int plane = 16384;
static_assert(size == 128*plane && fields == 11);

struct Checks {
    int roots = 0;
    int ties4 = 0, ties8 = 0;
    int wrong_sign = 0;
};

template<int Base, int Depth, bool Inverse>
void check_roots(const Bank* original, const Bank* wider, Checks& checks) {
    constexpr int depth = (Base==2 ? 1 : 5)+Depth;
    const S q = original->first[0].value;
    for (int start=0; start<Base; ++start) {
        const auto roots = tr::layer_roots<Inverse,Base,Depth>(original,start+Base);
        for (int group=0; group<(1<<Depth); ++group) {
            const int t = (start<<Depth)+group;
            const auto want = roots.group[group];
            auto verify = [&](Root actual, bool negate) {
                const int sign = negate ? -1 : 1;
                assert(actual.value==sign*want.value);
                assert(actual.quotient==sign*want.quotient);
                ++checks.roots;
            };
            if constexpr (depth==8) {
                if constexpr (Inverse) {
                    for (int b=0; b<2; ++b)
                        verify(wider->first[wide::ninth+256+256*b+t],(t&1)==b);
                } else verify(wider->first[wide::ninth+t],false);
            } else if constexpr (depth==4) {
                verify(wider->first[2+16*int(Inverse)+t],Inverse && !(t&1));
            } else {
                constexpr int level = depth%4;
                const int row = depth<4 ? 0 : 1+(t>>level);
                const int plane_id = (1<<(level-1))-1 + (t%(1<<level))/2;
                const auto pair = wider->twins[(7*int(Inverse)+plane_id)*17+row];
                verify((t&1) ? pair.b : pair.a,false);
            }
            if constexpr (!Inverse && (depth==4 || depth==8)) {
                if (!(t&2)) continue;
                // Force a half tie in the exact encoded product, if it fits.
                const W tie = (W(1)<<31)/std::gcd(W(1)<<32,W(std::abs(want.quotient)));
                if (tie>=U(q)) continue;
                if (depth==4) ++checks.ties4;
                else ++checks.ties8;
                for (S input : {S(tie),-S(tie)}) {
                    S left = input, right = 0;
                    tr::split(left,right,want,q,-q,true,true);
                    const auto normal = wide::split_ninth<true>(0,input,want,q,1u);
                    assert(normal.keep==left && normal.send==right);
                    const Root opposite{-want.value,-want.quotient};
                    const S wrong = oriented::times(input,opposite,q);
                    assert(std::abs(oriented::I(wrong)-left)==q);
                    ++checks.wrong_sign;
                }
            }
        }
    }
    if constexpr (Depth<3) check_roots<Base,Depth+1,Inverse>(original,wider,checks);
}

template<int Stride, bool Store, bool Boundary>
std::array<int,8192> address_map(int& groups) {
    // Write a unique tag per register, then decode the actual shared words.
    tr::TileWord scratch[2048]{};
    std::array<int,8192> slots{};
    if constexpr (!Store) {
        for (int i=0; i<8192; ++i) scratch[i/4].v[i%4] = i+1;
    }
    for (int lane=0; lane<512; ++lane) {
        constexpr bool masked = Stride==1 || (Stride==16 && Boundary);
        const int mask = masked ? reference::mask<Stride,!Store>(lane) : 0;
        S x[16];
        for (int i=0; i<16; ++i) x[i] = 16*lane+i+1;
        wide::transfer<Stride,Store,Boundary>(x,scratch,lane,mask);
        if constexpr (!Store) {
            for (int i=0; i<16; ++i) slots[16*lane+i] = x[i]-1;
        }
    }
    if constexpr (Store) {
        for (int i=0; i<8192; ++i) {
            const S tag = scratch[i/4].v[i%4];
            assert(tag>0 && tag<=8192);
            slots[tag-1] = i;
        }
    }
    assert(std::set<int>(slots.begin(),slots.end()).size()==8192);
    constexpr int width = Stride==16 ? 4 : 1;
    for (int lane=0; lane<512; lane+=32/width) {
        for (int i=0; i<16; i+=width) {
            U banks = 0;
            for (int k=0; k<32; ++k) {
                const int l = lane+k/width;
                const int rotate = Stride==16 && Boundary && l>=256 ? 2 : 0;
                const int pos = slots[16*l+i+((k%width)^rotate)];
                assert(pos>=0 && pos<8192 && pos%width==k%width);
                if constexpr (!Boundary) assert(pos/512==l/32);
                banks |= 1u<<(pos%32);
            }
            assert(banks==~0u);
            ++groups;
        }
    }
    return slots;
}

void check_geometry() {
    int groups = 0;
    // At the hardware tile pitch the two half-warps occupy two disjoint lines.
    // Use both values of each of the two orientation bits.
    constexpr int pitch = fields*plane;
    for (int p=0; p<4; ++p) {
        for (bool inverse : {false,true}) {
            for (int warp=0; warp<16; ++warp) {
                for (int j=0; j<8; ++j) {
                    for (int h=0; h<2; ++h) {
                        std::set<int> lines, sectors, cells;
                        for (int l=32*warp; l<32*warp+32; ++l) {
                            const int b = (l/16)%2;
                            const int g = inverse ? j+8*b : (j+(j&4))^(8*(p&1)+4*b);
                            const int index = wide::position<pitch>(p,l)+8*pitch*g+32*h;
                            assert(index>=0 && index<128*pitch);
                            cells.insert(index);
                            lines.insert(index/32);
                            sectors.insert(index/8);
                        }
                        assert(cells.size()==32 && lines.size()==2 && sectors.size()==4);
                    }
                }
            }
        }
    }
    for (bool inverse : {false,true}) {
        const auto outer = inverse ? address_map<256,false,true>(groups)
                                   : address_map<256,true,true>(groups);
        const auto edge = inverse ? address_map<16,true,true>(groups)
                                  : address_map<16,false,true>(groups);
        const auto interior = inverse ? address_map<16,false,false>(groups)
                                      : address_map<16,true,false>(groups);
        const auto leaf = inverse ? address_map<1,true,false>(groups)
                                  : address_map<1,false,false>(groups);
        for (int lane=0; lane<512; ++lane) {
            const int b = (lane>>4)&1;
            const int r = 2*(lane>>6)+(lane/8)%2;
            const int c = 8*((lane/32)%2)+lane%8;
            for (int i=0; i<16; ++i) {
                const int mid_lane = 256*b+16*i+c;
                const int mid_mask = inverse ? 8*(i&1) : 4*(i&3);
                const int final_lane = 256*b+16*i+r;
                const int final_mask = inverse ? 0 : 4*(r&2);
                assert(outer[16*lane+i]==edge[16*mid_lane+(r^mid_mask)]);
                assert(interior[16*mid_lane+r]==leaf[16*final_lane+(c^final_mask)]);
                assert(outer[16*lane+i]!=edge[16*mid_lane+(r^mid_mask^2)]);
            }
            auto same_lane = [&](const auto& left, const auto& right) {
                const auto first = left.begin()+16*lane;
                return std::is_permutation(first,first+16,right.begin()+16*lane);
            };
            assert(same_lane(edge,interior));
        }
    }
    assert(groups==2048);
    std::cout << "Checked " << groups << " 128-byte groups and 16384 bad rotations\n";
}

template<bool Inverse, class Roots>
void columns(std::vector<U>& data, const Roots& compact, const U* natural=nullptr) {
    S scratch[8192];
    for (int tile=0; tile<128; ++tile) {
        for (int h=0; h<2; ++h) {
            U* start = data.data()+tile*plane+32*h;
            for (int l=511; l>=0; --l) {
                if (natural)
                    wide::column<true,false,4096>(start,natural+32*tile+h*4096,&compact,scratch,l);
                else wide::column<true,Inverse>(start,start,&compact,scratch,l);
            }
            for (int l=0; l<512; ++l)
                wide::column<false,Inverse>(start,start,&compact,scratch,l);
        }
    }
}

template<int From, int To, bool Forward>
void transpose(Block& block) {
    tr::TileWord scratch[2048];
    constexpr bool outer = From==256 || To==256;
    for (int lane=0; lane<512; ++lane) {
        const int mask = Forward ? 0 : reference::mask<From,false>(lane);
        wide::transfer<From,true,outer>(block[lane].data(),scratch,lane,mask);
    }
    for (int lane=511; lane>=0; --lane) {
        const int mask = Forward ? reference::mask<To,true>(lane) : 0;
        wide::transfer<To,false,outer>(block[lane].data(),scratch,lane,mask);
    }
}

void inside(Block& block, const Bank* bank, int p) {
    const S q = bank->first[0].value;
    const int start = 512+2*p;
    for (int l=0; l<512; ++l)
        tr::run<false,4,512>(block[l].data(),q,bank,start+(l>>4)%2);
    transpose<256,16,true>(block);
    for (int l=0; l<512; ++l)
        tr::run<false,4,8192>(block[l].data(),q,bank,16*start+l/16);
    transpose<16,1,true>(block);
    for (int l=0; l<512; ++l) {
        const int leaf = 256*start+l;
        tr::run<false,1,131072>(block[l].data(),q,bank,leaf);
        tr::terminal(block[l].data(),q,bank,leaf);
    }
    transpose<1,16,false>(block);
    for (int l=0; l<512; ++l)
        tr::run<true,4,8192>(block[l].data(),q,bank,16*start+l/16);
    transpose<16,256,false>(block);
    for (int l=0; l<512; ++l)
        tr::run<true,4,512>(block[l].data(),q,bank,start+(l>>4)%2);
}

template<bool Inverse>
void compare_middle(const Block& block, const std::vector<U>& control, int p) {
    // Reference uses the 5+4 physical prefix permutation and natural row storage.
    for (int l=0; l<512; ++l) {
        const int child = 2*p+(l>>4)%2;
        const int physical = 32*(child%16)+child/16;
        assert(tr::row_start(physical)==512+child);
        const int low = (l/64)*32+16*((l/8)%2)+8*((l/32)%2)+l%8;
        const int mask = Inverse ? 8*(child&1) : 4*(child&3);
        for (int i=0; i<16; ++i) {
            const U want = control[4096*physical+256*(i^mask)+low];
            assert(U(block[l][i])==want);
        }
    }
}

void middle(std::vector<U>& data, const Bank* bank, const std::vector<U>& forward,
            const std::vector<U>& backward) {
    for (int p=0; p<256; ++p) {
        Block block;
        wide::Pair sent[512][8];
        for (int l=0; l<512; ++l) {
            if (p&2) wide::front<true,plane>(sent[l],data.data(),bank,p,l);
            else wide::front<false,plane>(sent[l],data.data(),bank,p,l);
        }
        for (int l=0; l<512; ++l) {
            for (int j=0; j<8; ++j) {
                const int i = j+(j&4);
                block[l][i] = sent[l][j].keep;
                block[l][i+4] = sent[l^16][j].send;
            }
        }
        compare_middle<false>(block,forward,p);
        inside(block,bank,p);
        compare_middle<true>(block,backward,p);
        for (int l=0; l<512; ++l)
            wide::back<plane>(data.data(),bank,p,l,block[l].data(),block[l^16].data()+8);
    }
}

void check_field(U q, std::mt19937& gen, Checks& checks) {
    auto original = std::make_unique<Bank>();
    auto wider = std::make_unique<Bank>();
    tr::make_roots(original.get(),q);
    tr::make_roots(wider.get(),q,true);
    check_roots<2,0,false>(original.get(),wider.get(),checks);
    check_roots<2,0,true>(original.get(),wider.get(),checks);
    check_roots<32,0,false>(original.get(),wider.get(),checks);
    check_roots<32,0,true>(original.get(),wider.get(),checks);
    Compact compact{};
    for (int lane=0; lane<320; ++lane) copy_vector(compact,*wider,lane);

    std::vector<U> forward(size), tiled(size);
    for (int i=0; i<size; ++i) {
        // Include signs, the ends of the input range and whole zero runs.
        U value = U(gen()%(2*q-1))-q+1;
        if (i%19==0) value = (i&1) ? q-1 : 1-q;
        if (i%4096<33) value = 0;
        forward[i] = value;
        const int row = i/4096;
        tiled[(i%4096)/32*plane+32*row+i%32] = value;
    }
    std::vector<U> backward(size);
    columns<false>(backward,*wider,forward.data());
    columns<false>(tiled,compact);
    assert(tiled==backward);
    reference::columns<false>(forward.data(),original.get());
    backward = forward;
    reference::middle(backward.data(),original.get());
    middle(tiled,wider.get(),forward,backward);
    reference::columns<true>(backward.data(),original.get());
    columns<true>(tiled,compact);
    for (int i=0; i<size; ++i) {
        const int row = i/4096;
        assert(backward[i]==tiled[(i%4096)/32*plane+32*row+i%32]);
    }
    std::cout << "Matched field " << q << " at all three cuts" << std::endl;
}
} // namespace

int main() {
    check_geometry();
    std::mt19937 gen(202612229);
    Checks checks;
    for (U q : oriented::primes) check_field(q,gen,checks);
    std::cout << "Packed roots, ties at d4 and d8, wrong signs detected "
              << checks.roots << " " << checks.ties4 << " " << checks.ties8
              << " " << checks.wrong_sign << std::endl;
    assert(checks.roots==fields*(2*510+256) && checks.ties4==37 && checks.ties8==594);
    assert(checks.wrong_sign==1262);
    std::cout << "Matched per cut " << words << ", total " << 3*words << std::endl;
}
