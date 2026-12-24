// Run each actual butterfly with the original and permuted tables.
// A host loop over lanes separates the two sides of every shared exchange.
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>
#include <gfn_pair_transform.cuh>
#include <original.cuh>

using S = oriented::S;
using U = oriented::U;
using Tile = std::array<std::array<S, 16>, 256>;
namespace paired = pair_transform::detail;
namespace control = old_transform::detail;

#define METHODS(T, NS) \
struct T { \
    using Bank = NS::Bank; \
    using Word = NS::detail::TileWord; \
    static int column(int lane) { return NS::detail::outer_lane(lane); } \
    template<int A, int B> \
    static void move(Tile& x, Word* words) { \
        for (int j=0; j<256; ++j) { \
            int mask = B==256 ? NS::detail::inverse_mask(j/16) : 0; \
            NS::detail::store_middle<A>(x[j].data(),words,j,mask); \
        } \
        for (int j=0; j<256; ++j) { \
            int mask = A==256 ? NS::detail::forward_mask(j/16) : B==1 ? (j&2)*4 : 0; \
            NS::detail::load_middle<B>(x[j].data(),words,j,mask); \
        } \
    } \
    static void square(Tile& x, Word* words, const Bank* table, int row) { \
        using namespace NS::detail; \
        const S q = table->first[0].value; \
        for (int j=0; j<256; ++j) run<false,4,512>(x[j].data(),q,table,row); \
        move<256,16>(x,words); \
        for (int j=0; j<256; ++j) run<false,4,8192>(x[j].data(),q,table,16*row+j/16); \
        move<16,1>(x,words); \
        for (int j=0; j<256; ++j) { \
            run<false,1,131072>(x[j].data(),q,table,256*row+j); \
            terminal(x[j].data(),q,table,256*row+j); \
        } \
        move<1,16>(x,words); \
        for (int j=0; j<256; ++j) run<true,4,8192>(x[j].data(),q,table,16*row+j/16); \
        move<16,256>(x,words); \
        for (int j=0; j<256; ++j) run<true,4,512>(x[j].data(),q,table,row); \
    } \
};
METHODS(Baseline, old_transform)
METHODS(Pair, pair_transform)
#undef METHODS

int main() {
    const auto reference = old_transform::roots();
    auto revised = pair_transform::roots();
    std::mt19937 draw(20261224);
    Baseline::Word original[1088];
    Pair::Word arena[2180];
    int count = 0, damage = 0;
    for (int field=0; field<pair_transform::fields; ++field) {
        const auto* table = &revised[field];
        const U q = U(table->first[0].value);
        assert(q==U(reference[field].first[0].value));
        for (int first=0; first<512; first+=4) {
            for (int pass=0; pass<2; ++pass) {
                for (int b=0; b<2; ++b) {
                    const int p = first+2*b+pass;
                    const int row = paired::row_start(first+2*b)+16*pass;
                    assert(row==control::row_start(p));
                    Tile input, old, next;
                    for (auto& col : input)
                        for (S& v : col) v = S(U(draw()%(2*q))-q);
                    for (int j=0; j<256; ++j) {
                        old[j] = input[Baseline::column(j)];
                        next[j] = input[Pair::column(j)];
                    }
                    const auto before = next;
                    Baseline::square(old,original,&reference[field],row);
                    Pair::square(next,arena+1092*b,table,row);
                    for (int j=0; j<256; ++j) input[Baseline::column(j)] = old[j];
                    for (int j=0; j<256; ++j) {
                        assert(next[j]==input[Pair::column(j)]);
                        count += 16;
                    }
                    if (first==0 && pass==0 && b==0) {
                        auto bad = before;
                        Pair::square(bad,arena,table,row+16);
                        damage += bad!=next;
                    }
                }
            }
        }
    }
    assert(count==23068672 && damage==11);
    std::printf("Signed middle words matched %d, wrong rows detected %d\n",count,damage);
}
