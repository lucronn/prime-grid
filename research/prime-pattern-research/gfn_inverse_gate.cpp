// Host differential checks for the proposed high-band progression gate.
#include "gfn_inverse_gate.cuh"
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {
using namespace progression;
namespace fast = progression::inverse_gate;
#include "reference_euler.h"

template<class T>
void read(T* data, size_t count) {
    assert(std::fread(data,sizeof(T),count,stdin) == count);
}

template<class T>
void write(const T* data, size_t count) {
    assert(std::fwrite(data,sizeof(T),count,stdout) == count);
}

void masks() {
    U header[3];
    read(header,3);
    const U wheel = header[0], blocks = header[1];
    std::vector<fast::Row> rows(header[2]);
    read(rows.data(),rows.size());
    for (U block=0; block<blocks; ++block) {
        W first;
        U length;
        read(&first,1);
        read(&length,1);
        assert(length <= 8192);
        std::array<U,256> struck{};
        for (const auto& row : rows) {
            const U p = row.prime;
            const U j0 = fast::first_strike(row,first);
            assert(j0 < row.stride);
            const U split = (row.packed&8191)/p;
            assert(j0/p == split);
            assert((((first+W(j0)*wheel)%p << 24)+1)%p == 0);
            for (U j=j0; j<length; j+=row.stride)
                struck[j >> 5] |= 1u << (j&31);
        }
        for (U word=0; word<struck.size(); ++word)
            struck[word] = ~struck[word]&fast::available(length,word);
        write(struck.data(),struck.size());
    }
    for (U length=0; length<=8192; ++length) {
        for (U word=0; word<256; ++word) {
            const U visible = fast::available(length,word);
            const U count = length < 32*word ? 0 : std::min(32u,length-32*word);
            assert(visible == (W(1) << count)-1);
        }
    }
}

void verify(const std::vector<W>& inputs) {
    const W k0 = (W(1) << 48)+1;
    const Big false_one = (Big(1) << 72)-98303*Big((1 << 24)+1);
    assert(false_one+98303*((Big(k0) << 24)+1) == 3*(Big(1) << 87));
    assert(!fast::is_one(k0,Digits(false_one)));
    for (W k : inputs) {
        const Digits z = fast::inverse_power(k);
        const Big q = (Big(k) << 24)+1;
        assert(z.value() < 2*q);
        const U pass = fast::is_one(k,z);
        assert(pass == reference_euler(k));
        const U result[] = {z.a,z.b,z.c,pass};
        write(result,4);
    }
}

using Clock = std::chrono::steady_clock;

template<bool Inverse>
double sample(const std::vector<W>& inputs, std::vector<unsigned char>& passed) {
    const auto start = Clock::now();
    for (size_t i=0; i<inputs.size(); ++i)
        passed[i] = Inverse ? fast::passes(inputs[i]) : reference_euler(inputs[i]);
    return std::chrono::duration<double>(Clock::now()-start).count();
}

void benchmark(const std::vector<W>& inputs) {
    std::vector<unsigned char> original(inputs.size()), inverse(inputs.size());
    for (int round=-1; round<6; ++round) {
        double a,b;
        if (round%2 == 0) {
            a = sample<false>(inputs,original);
            b = sample<true>(inputs,inverse);
        } else {
            b = sample<true>(inputs,inverse);
            a = sample<false>(inputs,original);
        }
        assert(original == inverse);
        if (round>=0) std::printf("%.9f %.9f\n",a,b);
    }
}
} // namespace

int main(int argc, char** argv) {
    assert(argc == 2);
    if (std::strcmp(argv[1],"mask") == 0) {
        masks();
        return 0;
    }
    U count;
    read(&count,1);
    std::vector<W> inputs(count);
    read(inputs.data(),count);
    for (W k : inputs) assert(k >= (W(1) << 48) && k < (W(1) << 60));
    if (std::strcmp(argv[1],"verify") == 0) verify(inputs);
    else {
        assert(std::strcmp(argv[1],"time") == 0);
        benchmark(inputs);
    }
}
