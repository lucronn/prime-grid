// Five-field companion to quarticweighted.cpp. Little-endian two's complement.
#pragma once

#include <array>

namespace five {
using Triple = std::array<U, 3>;
using Words = std::array<U, 5>;

struct Fields {
    Words p;
    Words cofactor[5], multiple[6];
};

struct Input {
    Words c;
    Triple top, incoming;
    unsigned bits, scale;
};

struct Output {
    Words coefficient;
    Triple digit, next;
    Words images;
};

inline void multiply(Words &a, U factor) {
    U carry = 0;
    for (U &word : a) {
        Wide value = Wide(word)*factor+carry;
        word = U(value);
        carry = U(value >> 64);
    }
}

inline Fields prepare(const Words &primes) {
    Fields f{};
    f.p = primes;
    for (unsigned i = 0; i < 5; ++i) {
        assert((~primes[i] & UINT32_MAX) == 0 && (~primes[i] >> 32) <= 746068);
        f.cofactor[i][0] = 1;
        for (unsigned j = 0; j < 5; ++j) {
            if (j != i) multiply(f.cofactor[i], primes[j]);
        }
        assert(f.cofactor[i][4] == 0);
        f.multiple[i+1] = f.cofactor[i];
        multiply(f.multiple[i+1], primes[i]);
        multiply(f.multiple[i+1], i+1);
    }
    return f;
}
}  // namespace five

#include "prime_norm_window_wheel_quarticgroup.hpp"

namespace five {
struct Sample {
    Fields fields;
    Input data[36];
    Groups groups;
};

inline Words lift(const Fields &f, const Words &c) {
    Words x{};
    Wide sum = Wide(1) << 63;
    for (unsigned i = 0; i < 5; ++i) {
        sum += c[i];
        U carry = 0;
        for (unsigned j = 0; j < 4; ++j) {
            Wide column = Wide(c[i])*f.cofactor[i][j]+x[j]+carry;
            x[j] = U(column);
            carry = U(column >> 64);
        }
        x[4] += carry;
    }
    const Words &correction = f.multiple[U(sum >> 64)];
    I borrow = 0;
    for (unsigned j = 0; j < 5; ++j) {
        I column = I(x[j])-correction[j]+borrow;
        x[j] = U(column);
        borrow = column >> 64;
    }
    return x;
}

// For D = U + R V + R^2 W return D/R mod p. The next input weight includes R.
inline U image(const Triple &digit, U p) {
    U k = ~p >> 32;
    U u0 = uint32_t(digit[0]);
    U u1 = digit[0] >> 32;
    U t = k*u0;
    U m1 = uint32_t(u1-t);
    U m = u0+(m1 << 32);
    U high = k*m1+((t+m1-u1) >> 32);
    I w = int64_t(digit[2]);
    I value = I(digit[1])+m-high+w+(I(k)*w)*(I(1) << 32);
    I folded = I(U(value))+(value >> 64)*(R-p);
    if (folded < 0) folded += p;
    if (folded >= p) folded -= p;
    return U(folded);
}

inline void add_signed(Words &a, const Triple &b) {
    U fill = U(int64_t(b[2]) >> 63);
    U carry = 0;
    for (unsigned j = 0; j < 5; ++j) {
        Wide column = Wide(a[j])+(j < 3 ? b[j] : fill)+carry;
        a[j] = U(column);
        carry = U(column >> 64);
    }
}

inline Output finish(const Fields &f, const Input &in, const Words &coefficient) {
    Output out{};
    out.coefficient = coefficient;
    Words x = out.coefficient;
    add_signed(x, in.top);
    multiply(x, in.scale);
    unsigned shift = in.bits-128;
    U half = U(1) << (shift-1);
    Triple adjusted = in.incoming;
    adjusted[2] += half;
    add_signed(x, adjusted);
    out.digit = {x[0], x[1], (x[2] & (2*half-1))-half};
    out.next = {(x[2] >> shift) | (x[3] << (64-shift)),
                (x[3] >> shift) | (x[4] << (64-shift)),
                U(int64_t(x[4]) >> shift)};
    for (unsigned i = 0; i < 5; ++i) out.images[i] = image(out.digit, f.p[i]);
    return out;
}

template<size_t N>
inline void read_words(std::array<U, N> &words) {
    for (U &word : words) assert(std::scanf("%" SCNu64, &word) == 1);
}

template<size_t N>
inline void write_words(const std::array<U, N> &words) {
    for (U word : words) std::printf("%" PRIu64 " ", word);
}

inline void check(Sample &sample, Words primes, int length, bool compare_groups) {
    assert(length >= 36);
    assert(std::scanf("%" SCNu64 " %" SCNu64, &primes[3], &primes[4]) == 2);
    sample.fields = prepare(primes);
    if (compare_groups) sample.groups = group_fields(sample.fields);
    for (int j = 0; j < length; ++j) {
        Input in{};
        read_words(in.c);
        read_words(in.top);
        read_words(in.incoming);
        assert(std::scanf("%u %u", &in.bits, &in.scale) == 2);
        assert(in.bits >= 140 && in.bits <= 143);
        assert(in.scale == 1 || in.scale == 3 || in.scale == 6);
        for (unsigned i = 0; i < 5; ++i) assert(in.c[i] < primes[i]);
        if (j < 36) sample.data[j] = in;
        Words coefficient = lift(sample.fields, in.c);
        if (compare_groups) {
            assert(grouped<true>(sample.groups, in.c) == coefficient);
            assert(grouped<false>(sample.groups, in.c) == coefficient);
        }
        Output out = finish(sample.fields, in, coefficient);
        write_words(out.coefficient);
        write_words(out.digit);
        write_words(out.next);
        write_words(out.images);
        std::putchar('\n');
    }
}

template<int Method = 0>
__attribute__((noinline)) inline U work(const Sample &sample, int passes) {
    U checksum = 0;
    for (int j = 0; j < passes; ++j) {
        for (const Input &in : sample.data) {
            Words coefficient;
            if constexpr (Method == 0) coefficient = lift(sample.fields, in.c);
            else coefficient = grouped<Method == 1>(sample.groups, in.c);
            Output out = finish(sample.fields, in, coefficient);
            checksum += out.next[0] ^ out.next[1] ^ out.next[2];
            for (U word : out.images) checksum ^= word;
        }
    }
    return checksum;
}
}  // namespace five
