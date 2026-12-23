// Replay the offset with both real producers generated in a temporary directory.
#include <array>
#include <cassert>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <gfn_discovery_direct_carry.cuh>
#include <gfn_skipped_pair_transform.cuh>

#ifdef NDEBUG
#error Use the arithmetic checks.
#endif

constexpr uint32_t offset = 0x80808080u;

namespace direct {
constexpr Plan shifted(Plan plan) {
    for (auto& row : plan.output)
        row.cross = I(W(row.cross)-(W(offset)<<32));
    return plan;
}
template<> constexpr Plan parameters<11>() { return shifted(parameters<1>()); }
template<> constexpr Plan parameters<13>() { return shifted(parameters<3>()); }
}

namespace {
using namespace folded_transform::detail;
using folded_transform::S;
using folded_transform::U;
using folded_transform::Bank;
using Words = std::array<S,16>;
using Pair = std::array<U,2>;
std::mt19937 rng(20261223);
int carry_words = 0, inverse_words = 0, dots = 0;

// The same column bias has to work on every producer, independently of W.
void consume(const U* encoded, const S* actual) {
    int seed = 0, partial = 0, reference = 0;
    for (int i = 0; i < 8; ++i) {
        int64_t word = actual[i];
        assert(int64_t(encoded[i])-offset == word);
        for (int j = 0; j < 4; ++j) {
            const int coeff = int(rng()%256)-128;
            const int digit = int((encoded[i] >> (8*j))&255);
            seed -= 128*coeff;
            partial += digit*coeff;
            const int balanced = int(U(word+128)&255)-128;
            reference += balanced*coeff;
            word = (word-balanced)/256;
        }
        assert(!word);
    }
    assert(partial+seed == reference);
    ++dots;
}

template<int A>
void check_carry() {
    using namespace direct;
    constexpr auto plan = parameters<A>();
    for (int i = 0; i < 64; ++i) {
        auto sample = [i](int radius) {
            if (i < 2) return i ? radius : -radius;
            return int(rng()%U(2*radius+1))-radius;
        };
        Projection x{};
        for (int j = 0; j < 6; ++j) x.terms[j] = sample(plan.q[5+j]/2);
        x.terms[6] = sample(13);
        x.terms[7] = i&1;
        x.h = sample(10800829);
        for (int j = 0; j < 6; j += 2) x.common += W(I(x.terms[j])*x.terms[j+1]);
        const S previous = sample(10800829);
        auto y = x;
        U old[11], encoded[11];
        const auto a = emit<A>(x,previous,old,1);
        const auto b = emit<A+10>(y,previous,encoded,1);
        assert(a == b);
        S reference[11];
        for (int j = 0; j < 11; ++j) {
            reference[j] = S(old[j]);
            assert(int64_t(reference[j])+offset == encoded[j]);
            ++carry_words;
        }
        consume(encoded,reference);
        consume(encoded+3,reference+3);
    }
}

Pair biased(S a, S b, S q, bool swap, parity_oriented::Root root) {
    const S delta = swap ? a-b : b-a;
    const U plain = U(a)+U(b)+(offset-U(q));
    const U low = U(delta)*U(root.value)+offset;
    const U high = U(parity_oriented::rounded_high(delta,root.quotient));
    const U product = low-high*U(q);
    return swap ? Pair{product,plain} : Pair{plain,product};
}

Words unpack(ColumnWords x) {
    static_assert(sizeof(x) == sizeof(Words));
    Words words;
    std::memcpy(words.data(), &x, sizeof(x));
    return words;
}

void check_inverse(S q) {
    auto bank = std::make_unique<Bank>();
    make_roots(bank.get(),q);
    for (int u : {0,1}) {
        const int start = 2+column_lane(16*u)/256;
        const auto roots = layer_roots<true,2,2>(bank.get(),start);
        for (int trial = 0; trial < 64; ++trial) {
            Words data;
            for (int j = 0; j < 16; ++j) {
                constexpr int bound = (1 << 29)-1;
                data[j] = trial < 4 ? ((j+trial)&2 ? bound : -bound)
                                    : int(rng()%U(2*bound+1))-bound;
            }
            ColumnWords incoming;
            std::memcpy(&incoming,data.data(),sizeof(incoming));
            const auto x = layer3<true,2>(incoming,q,bank.get(),start);
            const auto words = unpack(x);
            const auto ordinary = unpack(layer2<true,2>(x,q,bank.get(),start));
            std::array<U,16> encoded{};
            for (int j = 0; j < 4; ++j) {
                for (int i : {4*j,4*j+1}) {
                    const auto pair = biased(words[i],words[i+2],q,j%2,roots.group[j]);
                    encoded[i] = pair[0];
                    encoded[i+2] = pair[1];
                }
            }
            Words restored;
            for (int i = 0; i < 16; ++i) {
                assert(int64_t(ordinary[i])+offset == encoded[i]);
                restored[i] = S(encoded[i]-offset);
                ++inverse_words;
            }
            consume(encoded.data(),ordinary.data());
            consume(encoded.data()+8,ordinary.data()+8);
            ColumnWords replay;
            std::memcpy(&replay,restored.data(),sizeof(replay));
            const auto split = layer1<true,2>(replay,q,bank.get(),start);
            const auto fused = layer21<2>(x,q,bank.get(),start);
            assert(unpack(split) == unpack(fused));
        }
    }
}
} // namespace

int main() {
    check_carry<1>();
    check_carry<3>();
    S q;
    while (std::cin >> q) check_inverse(q);
    assert(carry_words == 1408 && inverse_words == 131072 && dots == 16640);
    std::cout << "Generated carry outputs, inverse words, raw dots "
              << carry_words << ' ' << inverse_words << ' ' << dots << '\n';
}
