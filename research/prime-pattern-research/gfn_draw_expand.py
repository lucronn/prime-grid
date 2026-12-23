"""Check polynomial draw expansion against scalar field arithmetic and count PTX."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import ROOT, RUNTIME, kernels


DEVICE = """
#include "gfn_draw_expand.cuh"
template void draw_expand::launch<128>(const uint16_t*, uint16_t*);
template void draw_expand::launch<256>(const uint16_t*, uint16_t*);
"""


HOST = r"""
#include "gfn_draw_expand.cuh"
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <chrono>
#include <cerrno>
#include <cstdio>
#include <fcntl.h>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unistd.h>
#include <vector>

namespace {
using Words = std::vector<uint16_t>;
uint8_t times[256][256];

// Independent carryless product and long division for scalar Horner evaluation.
void make_table() {
    for (unsigned x=0; x<256; ++x) {
        std::bitset<256> seen;
        for (unsigned y=0; y<256; ++y) {
            unsigned p = 0;
            for (unsigned i=0; i<8; ++i)
                if (y & (1u<<i)) p ^= x<<i;
            for (int i=14; i>=8; --i)
                if (p & (1u<<i)) p ^= 0x11du<<(i-8);
            assert(p<256);
            times[x][y] = uint8_t(p);
            seen.set(p);
        }
        assert(seen.count()==(x ? 256u : 1u));
    }
}

template<unsigned G>
void check() {
    constexpr unsigned groups = (1u<<21)/G;
    constexpr unsigned terms = G==128 ? 4 : 6;
    static_assert(terms*groups == draw_expand::Layout<G>::seed_words);
    Words input(terms*groups), output(1u<<21);
    std::mt19937 rng(202612234u+G);
    for (auto& w : input) w = uint16_t(rng());
    // Include every isolated coefficient bit, a zero group and an all-ones group.
    for (unsigned i=0; i<16*terms+2; ++i)
        for (unsigned j=0; j<terms; ++j)
            input[j*groups+i] = i==16*terms+1 ? 65535u : (i/16==j ? 1u<<(i%16) : 0u);
    for (unsigned i=0; i<groups; ++i)
        draw_expand::expand_group<G>(input.data(),output.data(),i);
    for (unsigned x=0; x<G; ++x) {
        for (unsigned i=0; i<groups; ++i) {
            unsigned low = 0, high = 0;
            for (int j=terms-1; j>=0; --j) {
                const unsigned c = input[j*groups+i];
                low = times[x][low] ^ (c&255);
                high = times[x][high] ^ (c>>8);
            }
            assert(output[x*groups+i] == (low | (high<<8)));
        }
    }
    Words before = output;
    std::fill(output.begin(),output.end(),0);
    draw_expand::expand_host<G>(input.data(),output.data());
    assert(before == output);
    // Changing one byte of the linear coefficient perturbs just one column.
    input[groups+1] ^= 0x0100;
    draw_expand::expand_host<G>(input.data(),output.data());
    for (unsigned i=0; i<output.size(); ++i) {
        const unsigned difference = i%groups==1 ? (i/groups)<<8 : 0;
        assert(unsigned(output[i]^before[i]) == difference);
    }
    std::array<double,7> elapsed;
    using Clock = std::chrono::steady_clock;
    for (auto& t : elapsed) {
        input[0] ^= 1;
        const auto start = Clock::now();
        draw_expand::expand_host<G>(input.data(),output.data());
        t = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        assert(output[0] == input[0]);
    }
    std::sort(elapsed.begin(),elapsed.end());
    std::printf("G=%u input bytes=%zu checked words=%zu host expansion min/median ms=%.4f/%.4f\n",
                G,input.size()*sizeof(uint16_t),output.size(),elapsed[0],elapsed[3]);
}

// Include fresh OS reads in each arm and use the same preallocated output.
// Exercise all six orders twice, after a warmup of each path.
void prepare() {
    using Clock = std::chrono::steady_clock;
    Words input(draw_expand::Layout<128>::seed_words), output(draw_expand::size);
    const int fd = open("/dev/urandom",O_RDONLY);
    if (fd < 0) throw std::runtime_error("open random source");
    auto fill = [&](Words& buffer, size_t words) {
        auto* p = reinterpret_cast<uint8_t*>(buffer.data());
        size_t bytes = words*sizeof(uint16_t);
        while (bytes) {
            const auto count = read(fd,p,bytes);
            if (count<0 && errno==EINTR) continue;
            if (count<=0) throw std::runtime_error("incomplete random table");
            bytes -= size_t(count);
            p += count;
        }
    };
    std::array<double,12> elapsed[3] = {};
    std::array<unsigned,3> order = {0,1,2};
    volatile uint64_t checksum = 0;
    for (int pass=-1; pass<12; ++pass) {
        for (const unsigned arm : order) {
            const auto start = Clock::now();
            if (!arm) {
                fill(output,output.size());
            } else if (arm==1) {
                fill(input,draw_expand::Layout<128>::seed_words);
                draw_expand::expand_host<128>(input.data(),output.data());
            } else {
                fill(input,draw_expand::Layout<256>::seed_words);
                draw_expand::expand_host<256>(input.data(),output.data());
            }
            const double ms = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            if (pass>=0) elapsed[arm][pass] = ms;
            // Consume every generated word outside the timer.
            checksum = std::accumulate(output.begin(),output.end(),uint64_t(0));
        }
        if (pass>=0) std::next_permutation(order.begin(),order.end());
    }
    (void)checksum;
    close(fd);
    const double original = std::accumulate(elapsed[0].begin(),elapsed[0].end(),0.0);
    for (int i : {2,1,0}) {
        auto& a = elapsed[i];
        const double total = std::accumulate(a.begin(),a.end(),0.0);
        int wins = 0;
        for (int j=0; j<12; ++j) wins += a[j]<elapsed[0][j];
        std::sort(a.begin(),a.end());
        std::printf("Fresh G=%d, total/median/max ms %.6f %.6f %.6f, wins %d, saving %.4f%%\n",
                    128*i,total,(a[5]+a[6])/2,a[11],wins,100*(1-total/original));
    }
}
}

int main() {
    make_table();
    check<128>();
    check<256>();
    prepare();
}
"""


def check(folder):
    binary = folder/"expand"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-I", ROOT, "-x", "c++", "-", "-o", binary],
        input=HOST, text=True, check=True, timeout=30)
    run([binary], check=True, timeout=15)
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    seen = set()
    for name, ops in kernels(folder, DEVICE):
        group_size = next(g for g in (128, 256) if f"Lj{g}E" in name)
        seen.add(group_size)
        loads = sum(n for op, n in ops.items() if op.startswith("ld.global."))
        stores = sum(n for op, n in ops.items() if op.startswith("st.global."))
        assert loads == (4 if group_size == 128 else 6) and stores == group_size
        count = sum(ops.values())
        print("G, PTX per group, per table, loads, stores", group_size, count,
              count*((1 << 21)//group_size), loads, stores)
    assert seen == {128, 256}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable expansion checks")
    with TemporaryDirectory() as temp:
        check(Path(temp))
