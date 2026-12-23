// Compare the actual radix-eight butterflies with three constant-product schedules.
// The Python driver supplies the production field primitives and the four fixtures.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>
#include "row_primitives.hpp"

using Row = std::array<Pair,512>;
using Wide = __uint128_t;
enum Arm { ordinary, online, expanded, packed, centered_four, centered_three, contiguous, masked };

struct Triple {
    U c, difference, sum;
};

constexpr unsigned address(unsigned column, unsigned step) {
    unsigned e = column*step;
    if (e <= 252) return e;
    if (column == 5) return 202+step;
    if (column == 6) return 223+step;
    return 250+step;
}

template<U P> Triple prepare(Pair phase) {
    return {phase.x, sub<P>(phase.y,phase.x), add<P>(phase.y,phase.x)};
}

template<bool inverse, U P> Pair rotate_three(Pair z, Triple phase) {
    U common = mul<P>(inverse ? add<P>(z.x,z.y) : sub<P>(z.x,z.y),phase.c);
    U left = mul<P>(z.y,phase.difference);
    U right = mul<P>(z.x,phase.sum);
    if constexpr (inverse) return {add<P>(common,left),sub<P>(common,right)};
    return {sub<P>(common,left),sub<P>(right,common)};
}

struct QuarterTurn {
    std::array<U,442> cosine;
    std::array<U,570> difference;
};
static_assert(sizeof(QuarterTurn) == 8096);

struct Tables {
    QuarterTurn split;
    Row interleaved;
    Row roots;
    std::array<Triple,442> full;
    std::array<Triple,314> small;
};
static_assert(sizeof(Tables::small) <= sizeof(Row));

template<Arm arm, bool inverse, U P>
inline void rotate_row(Pair (&v)[8], unsigned step, const Tables& table) {
    if constexpr (arm == ordinary) {
        rotate<inverse,P>(v,step,table.roots.data());
    } else {
        #pragma unroll
        for (unsigned j = 1; j < 8; ++j) {
            unsigned e = step*j;
            Triple coeff;
            if constexpr (arm == contiguous) {
                const auto& t = table.split;
                coeff = {t.cosine[e],t.difference[e],t.difference[e+128]};
            }
            if constexpr (arm == masked) {
                const auto& t = table.interleaved;
                coeff = {t[e].x,t[e].y,t[(e+128)&511].y};
            }
            if constexpr (arm == online) coeff = prepare<P>(table.roots[step*j]);
            if constexpr (arm == expanded) coeff = table.full[step*j];
            if constexpr (arm == packed) coeff = table.small[address(j,step)];
            v[j] = rotate_three<inverse,P>(v[j],coeff);
        }
    }
}

// In slot j store digit j for j < 4, and j-8 for the remaining slots.
// One table address serves both signs of each nonzero digit pair.
template<Arm arm, bool inverse, U P>
inline void rotate_centered(Pair (&v)[8], unsigned step, const Tables& table) {
    #pragma unroll
    for (int j = 1; j <= 4; ++j) {
        unsigned e = step*j;
        if constexpr (arm == centered_three) {
            Triple phase = table.full[e];
            if (j != 4) v[j] = rotate_three<inverse,P>(v[j],phase);
            v[8-j] = rotate_three<!inverse,P>(v[8-j],phase);
        } else {
            Pair phase = table.roots[e];
            Pair reversed = conj<P>(phase);
            if (j != 4) v[j] = mul<P>(v[j],inverse ? reversed : phase);
            v[8-j] = mul<P>(v[8-j],inverse ? phase : reversed);
        }
    }
}

template<Arm arm, bool inverse, U P>
void centered(const Row& in, Row& out, const Tables& table) {
    const U cosine = arm == centered_three ? table.full[64].c : table.roots[64].x;
    Row work;
    Pair v[8];
    for (unsigned lane = 0; lane < 64; ++lane) {
        for (unsigned z = 0; z < 8; ++z) v[z] = in[(lane+64*z+512-36)%512];
        eight<inverse,P>(v,cosine);
        for (unsigned a = 0; a < 8; ++a) work[lane+64*a] = v[a];
    }
    for (unsigned a = 0; a < 8; ++a) {
        for (unsigned x = 0; x < 8; ++x) {
            for (unsigned y = 0; y < 8; ++y) v[y^4] = work[64*a+8*y+x];
            rotate_centered<arm,inverse,P>(v,8*a,table);
            eight<inverse,P>(v,cosine);
            for (unsigned b = 0; b < 8; ++b) work[64*a+8*b+x] = v[b];
        }
    }
    for (unsigned lane = 0; lane < 64; ++lane) {
        unsigned offset = 64*(lane%8)+8*(lane/8);
        for (unsigned x = 0; x < 8; ++x) v[x^4] = work[offset+x];
        rotate_centered<arm,inverse,P>(v,lane,table);
        eight<inverse,P>(v,cosine);
        for (unsigned c = 0; c < 8; ++c) out[lane+64*c] = v[c];
    }
}

// Time x+8y+64z. Keep the stage intermediates in place at x+8y+64a,
// then x+8b+64a, and write the natural frequency a+8b+64c at exit.
template<Arm arm, bool inverse, U P>
void transform(const Row& in, Row& out, const Tables& table) {
    U cosine;
    if constexpr (arm == packed) cosine = table.small[64].c;
    else if constexpr (arm == expanded) cosine = table.full[64].c;
    else if constexpr (arm == contiguous) cosine = table.split.cosine[64];
    else if constexpr (arm == masked) cosine = table.interleaved[64].x;
    else cosine = table.roots[64].x;
    Row work;
    Pair v[8];
    for (unsigned i = 0; i < 64; ++i) {
        for (unsigned j = 0; j < 8; ++j) v[j] = in[i+64*j];
        eight<inverse,P>(v,cosine);
        for (unsigned j = 0; j < 8; ++j) work[i+64*j] = v[j];
    }
    for (unsigned a = 0; a < 8; ++a) {
        for (unsigned x = 0; x < 8; ++x) {
            for (unsigned y = 0; y < 8; ++y) v[y] = work[64*a+8*y+x];
            rotate_row<arm,inverse,P>(v,8*a,table);
            eight<inverse,P>(v,cosine);
            for (unsigned b = 0; b < 8; ++b) work[64*a+8*b+x] = v[b];
        }
    }
    for (unsigned lane = 0; lane < 64; ++lane) {
        unsigned offset = 64*(lane%8)+8*(lane/8);
        for (unsigned x = 0; x < 8; ++x) v[x] = work[offset+x];
        rotate_row<arm,inverse,P>(v,lane,table);
        eight<inverse,P>(v,cosine);
        for (unsigned c = 0; c < 8; ++c) out[lane+64*c] = v[c];
    }
}

template<U P> Pair direct(Pair z, Pair w) {
    U a = Wide(z.x)*w.x%P, b = Wide(z.y)*w.y%P;
    U c = Wide(z.x)*w.y%P, d = Wide(z.y)*w.x%P;
    return {U((Wide(a)+P-b)%P),U((Wide(c)+d)%P)};
}

// Independent radix-two DFT with ordinary residues and widened remainders.
template<U P> Row reference(const Row& data, const Row& powers, bool inverse) {
    Row row;
    for (int j = 0; j < 512; ++j) {
        int reverse = 0;
        for (int k = 0; k < 9; ++k) reverse = 2*reverse+((j >> k)&1);
        row[reverse] = data[j];
    }
    for (int h = 1; h <= 256; h *= 2) {
        for (int j = 0; j < 512; j += 2*h) {
            for (int k = 0; k < h; ++k) {
                int e = k*(256/h);
                Pair z = row[j+k];
                Pair w = direct<P>(row[j+k+h],powers[inverse ? (512-e)%512 : e]);
                row[j+k] = {U((Wide(z.x)+w.x)%P),U((Wide(z.y)+w.y)%P)};
                row[j+k+h] = {U((Wide(z.x)+P-w.x)%P),U((Wide(z.y)+P-w.y)%P)};
            }
        }
    }
    return row;
}

bool operator==(Pair a, Pair b) { return a.x == b.x && a.y == b.y; }

template<Arm arm, U P>
void batch(const std::vector<Row>& in, std::vector<Row>& out, const Tables& table) {
    for (size_t j = 0; j < in.size(); ++j) {
        if constexpr (arm == centered_three || arm == centered_four) {
            centered<arm,false,P>(in[j],out[2*j],table);
            centered<arm,true,P>(out[2*j],out[2*j+1],table);
        } else {
            transform<arm,false,P>(in[j],out[2*j],table);
            transform<arm,true,P>(out[2*j],out[2*j+1],table);
        }
    }
}

template<U P> void check(int id, Pair root, bool timed, bool instrumented) {
    Row powers;
    powers[0] = {1,0};
    for (int j = 1; j < 512; ++j) powers[j] = direct<P>(powers[j-1],root);
    assert(powers[128].x == 0 && powers[128].y == 1);
    assert(direct<P>(powers[511],root) == powers[0]);
    Tables table{};
    for (unsigned j = 0; j < 512; ++j) {
        table.roots[j] = {U((Wide(powers[j].x)<<64)%P), U((Wide(powers[j].y)<<64)%P)};
        Triple triple = prepare<P>(table.roots[j]);
        if (j < table.full.size()) {
            table.full[j] = triple;
            table.split.cosine[j] = triple.c;
        }
        table.interleaved[j] = {triple.c,triple.difference};
    }
    for (unsigned j = 0; j < 570; ++j)
        table.split.difference[j] = table.interleaved[j%512].y;
    int wrong_turn = 0;
    for (unsigned j = 0; j < 512; ++j) {
        auto sum = prepare<P>(table.roots[j]).sum;
        if (j < 442) assert(table.split.difference[j+128] == sum);
        assert(table.interleaved[(j+128)%512].y == sum);
        wrong_turn += table.interleaved[(j+384)%512].y != sum;
    }
    assert(wrong_turn == 510);
    std::array<int,314> used;
    used.fill(-1);
    int faults = 0;
    for (int j = 1; j <= 7; ++j) {
        for (int step = 0; step < 64; ++step) {
            unsigned index = address(j,step);
            int e = j*step;
            assert(index < used.size() && (used[index] < 0 || used[index] == e));
            used[index] = e;
            auto triple = table.small[index] = table.full[e];
            for (U x : {0ULL,1ULL,0xffffffffULL,1ULL<<63,P-2,P-1}) {
                Pair z{x,P-1-x};
                Pair positive = direct<P>(z,powers[e]);
                Pair negative = direct<P>(z,powers[(512-e)%512]);
                assert((rotate_three<false,P>(z,triple) == positive));
                assert((rotate_three<true,P>(z,triple) == negative));
                faults += !(rotate_three<false,P>(z,triple) == negative);
            }
        }
    }
    assert(faults && used[64] == 64);
    std::printf("CHECK %d %zu %d\n",id,used.size()-std::count(used.begin(),used.end(),-1),faults);
    #if defined(QUARTER_TURN)
    if (id == 1 && !instrumented) {
        Row unit{}, result;
        for (unsigned j = 0; j < 512; ++j) {
            unit[j] = {1,0};
            transform<contiguous,false,P>(unit,result,table);
            for (unsigned k = 0; k < 512; ++k) assert(result[k] == powers[(j*k)%512]);
            transform<contiguous,true,P>(unit,result,table);
            for (unsigned k = 0; k < 512; ++k)
                assert(result[k] == powers[(512-j*k%512)%512]);
            unit[j] = {0,0};
        }
        std::printf("QUARTER %d %d\n",512*512*2,wrong_turn);
    }
    const int rows = timed && !instrumented ? 96 : 2;
    std::mt19937_64 rng(20261222408ULL+id);
    #elif defined(CENTERED)
    if (id == 1 && !instrumented) {
        Row unit{}, result, shifted;
        int corrupted = 0;
        for (unsigned j = 0; j < 512; ++j) {
            unit[j] = {1,0};
            centered<centered_three,false,P>(unit,result,table);
            for (unsigned k = 0; k < 512; ++k) assert(result[k] == powers[(j*k)%512]);
            centered<centered_three,true,P>(unit,result,table);
            for (unsigned k = 0; k < 512; ++k)
                assert(result[k] == powers[(512-j*k%512)%512]);
            // Feeding a left-rotated row cancels the mandatory entry shift.
            std::rotate_copy(unit.begin(),unit.begin()+36,unit.end(),shifted.begin());
            centered<centered_three,true,P>(shifted,result,table);
            corrupted += !(result[1] == powers[(512-j)%512]);
            unit[j] = {0,0};
        }
        assert(corrupted == 512);
        std::printf("COLUMNS %d %d\n",512*512*2,corrupted);
    }
    const int rows = timed && !instrumented ? 96 : 2;
    std::mt19937_64 rng(20261221408ULL+id);
    #else
    const int rows = timed && !instrumented ? 48 : 2;
    std::mt19937_64 rng(20261220408ULL+id);
    #endif
    std::vector<Row> input(rows), expected(2*rows), actual(2*rows);
    using Run = void (*)(const std::vector<Row>&,std::vector<Row>&,const Tables&);
    #if defined(QUARTER_TURN)
    Run runs[] = {batch<ordinary,P>,batch<expanded,P>,batch<contiguous,P>,batch<masked,P>};
    #elif defined(CENTERED)
    Run runs[] = {batch<ordinary,P>,batch<expanded,P>,batch<centered_four,P>,batch<centered_three,P>};
    #else
    Run runs[] = {batch<ordinary,P>,batch<online,P>,batch<expanded,P>,batch<packed,P>};
    #endif
    // The four rotations of 0,1,3,2 balance positions and predecessor pairs.
    const int order[] = {0,1,3,2};
    int visits = timed && !instrumented ? 12 : 0;
    for (int pass = -1; pass < visits; ++pass) {
        for (int i = 0; i < rows; ++i) {
            for (auto& z : input[i]) z = {rng()%P,rng()%P};
            input[i][0] = {P-1,0};
            input[i][64] = {P-2,P-1};
            expected[2*i] = reference<P>(input[i],powers,false);
            expected[2*i+1] = reference<P>(expected[2*i],powers,true);
            for (int j = 0; j < 512; ++j)
                assert(expected[2*i+1][j] == direct<P>(input[i][j],{512,0}));
        }
        for (int k = 0; k < 4; ++k) {
            int index = (pass >= 4 && pass < 8) != (id >= 2) ? 3-k : k;
            int arm = (order[index]+pass+4)%4;
            auto start = std::chrono::steady_clock::now();
            runs[arm](input,actual,table);
            auto end = std::chrono::steady_clock::now();
            assert(actual == expected);
            if (pass >= 0) {
                auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count();
                std::printf("TIME %d %d %d %lld\n",id,pass,arm,static_cast<long long>(ns));
            }
        }
    }
}

int main(int argc, char**) {
    bool instrumented = argc > 1;
    #include "row_fields.hpp"
}
