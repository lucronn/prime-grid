// Compare fused warp heads with serial balanced arithmetic and thresholding.
#include "prime_norm_window_wheel_quarticdevicecarry.cuh"
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>

#ifdef NDEBUG
#error This verifier requires assertions.
#endif

namespace {
using namespace qgpu::carry_detail;
using Warp = std::array<S, 32>;
using Wide = __int128_t;

// Derive the radix from the absolute exponent positions.
S radix(unsigned j) {
    auto offset = [](unsigned i) { return (S(i)*quartic_a+n-1)/n; };
    S base = 1LL << (offset(j+1)-offset(j));
    assert(base == (1LL << width(j)));
    return base;
}

// Rounding to nearest, with a tie crossing the chosen threshold.
int select_digit(S digit, unsigned threshold, S base) {
    S cut = (2*threshold+1)*(base/128);
    return int(digit >= cut)-int(digit <= -cut);
}

// Add a signed two-digit integer directly, including an unsplit wrap term.
// A carry past the third digit invalidates the speculative suffix.
bool spill(Warp& digits, const Warp& base, Boundary edge, int factor) {
    Wide carry = factor*(edge.low+Wide(base[0])*edge.high);
    for (int i = 0; i < 3; ++i) {
        Wide total = digits[i]+carry;
        S r = S(total%base[i]);
        if (r >= base[i]/2) r -= base[i];
        if (r < -base[i]/2) r += base[i];
        digits[i] = r;
        carry = (total-r)/base[i];
    }
    return carry != 0;
}

struct Verifier {
    // Use the real indexes, touching only the selected warp pages.
    std::unique_ptr<S[]> digits{new S[count]};
    std::unique_ptr<unsigned char[]> table{new unsigned char[count]};
    std::unique_ptr<Boundary[]> edges{new Boundary[groups]};
    std::mt19937_64 random{20261220697ULL+quartic_a};
    unsigned accepted = 0, join_spills = 0, fold_spills = 0, changes = 0;

    void check(unsigned g, Warp raw, const Warp& base, Boundary incoming, Boundary tail) {
        unsigned start = 32*g;
        auto thresholds = table.get()+start;
        if (g) edges[g-1] = incoming;
        else incoming = {};
        edges[groups-1] = tail;
        int previous = incoming.repair;
        int lane_two = 0;
        for (unsigned i = 0; i < 32; ++i) {
            int current = choice(raw[i], thresholds[i], width(start+i));
            assert(current == select_digit(raw[i], thresholds[i], base[i]));
            digits[start+i] = i < 3 ? raw[i] : raw[i]-current*base[i]+previous;
            if (i == 2) lane_two = current;
            previous = current;
        }
        if (g+1 == groups) edges[g].repair = previous;

        int factor = 0;
        if (start == 0) factor = -1;
        if (start == 2*n) factor = -quartic_v;
        if (start == 3*n) factor = -quartic_t;
        bool joined = spill(raw, base, incoming, 1);
        bool folded = spill(raw, base, tail, factor);
        bool changed = lane_two != select_digit(raw[2], thresholds[2], base[2]);
        bool ok = emit_head(digits.get(), table.get(), edges.get(), g);
        bool expected = !joined && !folded && !changed;
        if (ok != expected) {
            std::fprintf(stderr, "group %u accepted %d join %d fold %d choice %d\n",
                         g, ok, joined, folded, changed);
            std::abort();
        }
        if (joined) ++join_spills;
        else if (folded) ++fold_spills;
        else if (changed) ++changes;
        else {
            ++accepted;
            previous = incoming.repair;
            for (unsigned i = 0; i < 32; ++i) {
                int current = select_digit(raw[i], thresholds[i], base[i]);
                assert(digits[start+i] == raw[i]-current*base[i]+previous);
                previous = current;
            }
        }
    }

    Boundary edge(unsigned start, unsigned trial) {
        unsigned last = (start+count-1)%count;
        int high = 6*(1 << (128-width(last)-width(start)));
        int previous = int(trial%3)-1;
        if (trial%4 == 0) return {6*(radix(start)-1), high-6, previous};
        if (trial%4 == 1) return {-high, -high, previous};
        return {S(random()%(6*radix(start))), int(random()%(2*high))-high, previous};
    }

    void exercise(unsigned g) {
        unsigned start = 32*g;
        auto thresholds = table.get()+start;
        Warp raw, base;
        for (unsigned i = 0; i < 32; ++i) base[i] = radix(start+i);
        for (unsigned trial = 0; trial < 512; ++trial) {
            for (unsigned i = 0; i < 32; ++i) {
                raw[i] = S(random()&(base[i]-1))-base[i]/2;
                thresholds[i] = random()&63;
            }
            if (g+1 == groups) thresholds[31] = 0;
            Boundary incoming = edge(start, trial);
            Boundary tail = edge(0, trial/4);
            check(g, raw, base, incoming, tail);
        }

        // Force a unit into lane 2 through either carry source. Exercise
        // every reachable threshold in both directions and both ties.
        for (int sign : {-1, 1}) {
            raw[0] = 0;
            raw[1] = sign > 0 ? base[1]/2-1 : -base[1]/2;
            for (int t = 0; t < 32; ++t) {
                thresholds[2] = t;
                S cut = (2*t+1)*(base[2]/128);
                for (S value : {cut-2, cut-1, cut, -cut, -cut-1, base[2]/2-(sign > 0)}) {
                    raw[2] = sign*value;
                    Boundary input{0, sign, -sign};
                    if (g) check(g, raw, base, input, {});
                    if (start == 0 || start == 2*n || start == 3*n) {
                        int multiplier = start == 2*n ? quartic_v : start == 3*n ? quartic_t : 1;
                        int high = multiplier > 0 ? -sign : sign;
                        check(g, raw, base, {}, {0, high, sign});
                        if (g) check(g, raw, base, input, {0, -high, sign});
                    }
                }
            }
        }
    }
};
}

int main() {
    Verifier test;
    constexpr unsigned block = qgpu::carry_detail::n/32;
    for (unsigned g : {0u, 1u, 2u, 3u, 5u, 2293u, block-1, block,
                       2*block-1, 2*block, 3*block-1, 3*block, 4*block-1})
        test.exercise(g);
    assert(test.accepted && test.join_spills && test.fold_spills && test.changes);
    std::printf("a %d v %d accepted %u join spills %u fold spills %u choice changes %u\n",
                qgpu::carry_detail::quartic_a, qgpu::carry_detail::quartic_v,
                test.accepted, test.join_spills, test.fold_spills, test.changes);
}
