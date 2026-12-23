// Project q*k_i at all primes with one inversion per prime for the whole walk.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

using Small = std::uint32_t;
using Word = std::uint64_t;

static Small inverse(Small x, Small p) {
    Word y = 1;
    for (Small e = p - 2; e; e >>= 1) {
        if (e & 1) y = y*x % p;
        x = Word(x)*x % p;
    }
    return Small(y);
}

extern "C" void project(const Small* primes, const Small* q, const Small* qK,
                        const Word* moves, Small length, Small count, Small* table) {
    std::vector<Small> prefix(length+1), reciprocal(length);
    prefix[0] = 1;
    for (Small j = 0; j < count; ++j) {
        const Small p = primes[j];
        for (Small i = 0; i < length; ++i)
            prefix[i+1] = prefix[i]*(moves[4*i] % p) % p;
        Word product = inverse(prefix[length], p);
        for (Small i = length; i > 0; --i) {
            reciprocal[i-1] = prefix[i-1]*product % p;
            product = product*(moves[4*(i-1)] % p) % p;
        }
        assert(product == 1);
        Word value = table[j];
        for (Small i = 0; i < length; ++i) {
            const Word* move = moves + 4*i;
            const Word t = move[1] % p, w = move[2] % p, wrap = move[3];
            const Word delta = ((t*q[j]+w*qK[j]) % p)*reciprocal[i] % p;
            value = (value + p + delta - wrap*qK[j]) % p;
            table[(i+1)*count+j] = value;
        }
    }
}

// For p outside W strike b = -qkW mod p. For p dividing W just once,
// strike b = p*u where u = -qk(W/p) mod p and p does not divide u.
extern "C" void screen(const Small* primes, const Small* wheel, const Small* stride,
                       const Small* table, Small count, Small rows, Small width,
                       const Small* offsets, Small size, std::uint8_t* output) {
    std::vector<std::uint8_t> excluded(width+1);
    for (Small row = 0; row < rows; ++row) {
        std::fill(excluded.begin(), excluded.end(), 0);
        for (Small j = 0; j < count; ++j) {
            const Small p = primes[j];
            const Word residue = Word(table[row*count+j])*wheel[j] % p;
            if (!residue) continue;
            const Word jump = stride[j];
            for (Word b = (p-residue)*(jump/p); b <= width; b += jump)
                excluded[b] = 1;
        }
        for (Small i = 0; i < size; ++i) output[row*size+i] = 1-excluded[offsets[i]];
    }
}
