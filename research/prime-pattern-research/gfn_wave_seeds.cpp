// Host control for four- and six-coefficient rounding tables over 16-bit words.
#include "gfn_draw_expand.cuh"
#include "wave_expand.cuh"

#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <fcntl.h>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unistd.h>
#include <vector>

namespace {
using Words = std::vector<uint16_t>;
constexpr unsigned size = draw_expand::size;
constexpr unsigned polynomial = 0x1100b;

uint16_t multiply(uint16_t a, uint16_t b) {
    unsigned product = 0;
    for (int i = 0; i < 16; ++i)
        if ((b >> i) & 1) product ^= unsigned(a) << i;
    for (int i = 30; i >= 16; --i)
        if ((product >> i) & 1) product ^= polynomial << (i-16);
    return uint16_t(product);
}

void field_check() {
    // Represent every nonzero residue as a power of X, which is invertible.
    std::bitset<65536> seen;
    uint16_t value = 1;
    for (unsigned i = 1; i < seen.size(); ++i) {
        assert(value && !seen.test(value));
        seen.set(value);
        value = multiply(value, 2);
    }
    assert(value == 1 && seen.count() == 65535);
    // A byte-only abscissa would duplicate the first point halfway through.
    assert(multiply(1, 256) != multiply(1, uint8_t(256)));
}

template<unsigned G, unsigned Terms>
void verify() {
    constexpr unsigned stride = size/G;
    Words seed(stride*Terms), output(size);
    std::mt19937 rng(202612215u+G+Terms);
    for (auto& word : seed) word = uint16_t(rng());
    for (unsigned i = 0; i < 16*Terms+2; ++i) {
        for (unsigned j = 0; j < Terms; ++j) {
            if (i == 16*Terms+1) seed[j*stride+i] = 65535;
            else seed[j*stride+i] = i/16 == j ? 1u << (i%16) : 0;
        }
    }
    for (unsigned i = 0; i < stride; ++i)
        wave_expand::expand_group<G,Terms>(seed.data(), output.data(), i);
    for (unsigned x = 0; x < G; ++x) {
        for (unsigned i = 0; i < stride; ++i) {
            uint16_t expected = 0;
            for (int j = Terms-1; j >= 0; --j)
                expected = multiply(expected, x) ^ seed[j*stride+i];
            assert(expected == output[x*stride+i]);
        }
    }
    Words reference = output;
    std::fill(output.begin(), output.end(), 0);
    wave_expand::expand_host<G,Terms>(seed.data(), output.data());
    assert(reference == output);
    seed[stride+3] ^= 1;
    wave_expand::expand_host<G,Terms>(seed.data(), output.data());
    for (unsigned i = 0; i < size; ++i) {
        const unsigned difference = i%stride == 3 ? i/stride : 0;
        assert(unsigned(reference[i]^output[i]) == difference);
    }
    std::printf("Group %u terms %u verified %u words and linear perturbations\n", G, Terms, size);
}

struct Arm {
    unsigned count;
    void (*expand)(const uint16_t*, uint16_t*);
};

void fill(int fd, uint16_t* seed, unsigned words) {
    auto* dst = reinterpret_cast<unsigned char*>(seed);
    size_t pending = words*sizeof(uint16_t);
    while (pending) {
        const ssize_t n = read(fd, dst, pending);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) throw std::runtime_error("seed read failed");
        pending -= size_t(n);
        dst += n;
    }
}

double prepare(int fd, Arm arm, Words& seed, Words& output) {
    using Clock = std::chrono::steady_clock;
    const auto begin = Clock::now();
    fill(fd, seed.data(), arm.count);
    arm.expand(seed.data(), output.data());
    double ms = std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
    volatile uint64_t consume = std::accumulate(output.begin(), output.end(), uint64_t(0));
    (void)consume;
    return ms;
}

void paired(int fd, Words& seed, Words& output) {
    const std::array<Arm, 2> arms = {{
        {size/512*4, wave_expand::expand_host<512,4>},
        {size/1024*6, wave_expand::expand_host<1024,6>},
    }};
    for (const auto& arm : arms) prepare(fd, arm, seed, output);
    std::array<std::array<double,40>,2> times{};
    unsigned wins = 0;
    for (int round = 0; round < 40; ++round) {
        for (int id : {round%2, 1-round%2})
            times[id][round] = prepare(fd, arms[id], seed, output);
        wins += times[1][round] < times[0][round];
    }
    std::array<double,2> total{}, median{}, peak{};
    for (int id : {0, 1}) {
        auto& t = times[id];
        total[id] = std::accumulate(t.begin(), t.end(), 0.0);
        std::sort(t.begin(), t.end());
        median[id] = (t[19]+t[20])/2;
        peak[id] = t.back();
        std::printf("Paired KiB %u total/median/max ms %.6f %.6f %.6f\n",
                    arms[id].count/512, total[id], median[id], peak[id]);
    }
    bool passed = wins >= 30 && total[1] < total[0] && median[1] < median[0] && peak[1] < peak[0];
    std::printf("24 KiB wins %u saved %+.6f%% pass %d\n", wins, 100*(1-total[1]/total[0]), int(passed));
}

void measure() {
    const std::array<Arm, 5> arms = {{
        {size/128*4, draw_expand::expand_host<128>},
        {size/256*6, draw_expand::expand_host<256>},
        {size/256*4, wave_expand::expand_host<256,4>},
        {size/512*6, wave_expand::expand_host<512,6>},
        {size/512*4, wave_expand::expand_host<512,4>},
    }};
    Words seed(arms[0].count), output(size);
    const int fd = open("/dev/urandom", O_RDONLY);
    if (fd < 0) throw std::runtime_error("missing randomness");
    std::array<int,5> order = {0, 1, 2, 3, 4};
    std::array<std::array<double,120>,5> times{};
    std::array<double,5> total{};
    int round = -1;
    do {
        for (int id : order) {
            const double ms = prepare(fd, arms[id], seed, output);
            if (round >= 0) {
                times[id][round] = ms;
                total[id] += ms;
            }
        }
        ++round;
    } while (round == 0 || std::next_permutation(order.begin(), order.end()));
    assert(round == 120);
    const int base = total[0] < total[1] ? 0 : 1;
    const auto& ref = times[base];
    double peak = *std::max_element(ref.begin(), ref.end());
    for (unsigned id = 0; id < arms.size(); ++id) {
        auto sorted = times[id];
        int wins = 0;
        for (int j = 0; j < round; ++j) wins += sorted[j] < ref[j];
        std::sort(sorted.begin(), sorted.end());
        const bool passed = total[id] < total[base] && sorted.back() < peak && wins >= 90;
        std::printf("KiB %u total/median/max ms %.6f %.6f %.6f wins %d saved %+.6f%% pass %d\n",
                    arms[id].count/512, total[id], (sorted[59]+sorted[60])/2, sorted.back(),
                    wins, 100*(1-total[id]/total[base]), int(passed));
    }
    paired(fd, seed, output);
    if (close(fd)) throw std::runtime_error("random source close failed");
}
} // namespace

int main() {
    field_check();
    verify<256,4>();
    verify<512,6>();
    verify<512,4>();
    verify<1024,6>();
    measure();
}
