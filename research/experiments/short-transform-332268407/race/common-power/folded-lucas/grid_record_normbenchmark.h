#pragma once

// Time only the generation of the same smaller square root at each lit pixel.
#include <cassert>
#include <cstdio>
#include <ctime>
#include "grid_record_horizon.cpp"
#include "grid_record_normtree.h"

struct Roots {
    unsigned primes = 0;
    uint64_t sum = 0;
    uint64_t weighted = 0;

    void add(unsigned p, unsigned root) {
        unsigned w = std::min(root, p-root);
        ++primes;
        sum += w;
        weighted += uint64_t(p)*w;
    }
};

template<class Visitor>
static void direct(const uint8_t *pixels, Visitor &visit) {
    for (unsigned i = (low+1)/32; i <= limit/32; ++i) {
        unsigned byte = pixels[i];
        while (byte) {
            unsigned b = __builtin_ctz(byte);
            unsigned p = 32*i + 4*b + (b%2 ? 3 : 1);
            visit(p, sqrt_two(p), 0);
            byte &= byte-1;
        }
    }
}

extern "C" void compare_roots(const uint8_t *pixels) {
    Roots reference, sums;
    auto collect = [&](unsigned p, unsigned root, unsigned) { sums.add(p, root); };
    auto start = std::clock();
    tree(pixels, collect, 2, 1, 2);
    auto middle = std::clock();
    auto modular_root = [&](unsigned p, unsigned root, unsigned) { reference.add(p, root); };
    direct(pixels, modular_root);
    auto end = std::clock();
    assert(sums.primes == 13556203 && sums.primes == reference.primes);
    assert(sums.sum == reference.sum && sums.weighted == reference.weighted);
    double additions = double(middle-start) / CLOCKS_PER_SEC;
    double modular = double(end-middle) / CLOCKS_PER_SEC;
    std::printf("Roots %u, sum %llu, weighted %llu, add %.4fs, modular %.4fs, %.3fx\n",
                sums.primes, (unsigned long long)sums.sum, (unsigned long long)sums.weighted,
                additions, modular, modular/additions);
}
