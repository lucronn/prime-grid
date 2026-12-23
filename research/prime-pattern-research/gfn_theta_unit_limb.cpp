// CPU arithmetic check. Only the separate Python oracle uses big integers.
#include <cassert>
#include <cstdint>

using U = uint32_t;
using W = uint64_t;

struct Count {
    U full, low;
};

struct Column {
    W lo, hi;

    explicit Column(W carry) : lo(U(carry)), hi(carry >> 32) {}

    void add(U a, U b, Count& count) {
        const W product = W(a)*b;
        lo += U(product);
        hi += product >> 32;
        ++count.full;
    }

    W carry() const { return hi + (lo >> 32); }
};

// Solve q * p = s one radix-2^32 digit at a time.
template<int N, bool seeded = false>
void quotient(const U* q, const U* s, U* p, Count& count) {
    const U inverse = 2u - q[0];  // (q[0] - 1)^2 = 0 mod 2^32
    W carry = 0;
    for (int i = 0; i < N; ++i) {
        Column column(carry);
        for (int j = 1; j <= 2 && j <= i; ++j) {
            if (i == N-1) {
                column.lo += U(q[j]*p[i-j]);
                ++count.low;
            } else {
                column.add(q[j], p[i-j], count);
            }
        }
        const U target = i < 3 ? s[i] : 0;
        if (seeded && i < 3) {
            p[i] = s[i];
        } else {
            p[i] = (target - U(column.lo))*inverse;
            ++count.low;
        }
        if (i != N-1) {
            column.add(q[0], p[i], count);
            assert((seeded && i < 3) || U(column.lo) == target);
            carry = column.carry();
        }
    }
}

// Read a canonical radix-2^29 triple and compute only N output words.
template<int N>
void multiply(const U* digits, const U* p, U* out, Count& count) {
    const U x[] = {digits[0] | (digits[1] << 29),
                   (digits[1] >> 3) | (digits[2] << 26), digits[2] >> 6};
    W carry = 0;
    for (int i = 0; i < N-1; ++i) {
        Column column(carry);
        for (int j = 0; j <= 2 && j <= i; ++j)
            column.add(x[j], p[i-j], count);
        out[i] = U(column.lo);
        carry = column.carry();
    }
    U last = U(carry);
    for (int j = 0; j < 3; ++j) {
        last += x[j]*p[N-1-j];
        ++count.low;
    }
    out[N-1] = last;
}

extern "C" void screen(const U* q, const U* s, U mode,
                       U nx, const U* x, U ny, const U* y, const U* indices,
                       U* p, U* weights, U* tags, Count* counts) {
    const bool fixed = mode == 1;
    if (fixed) {
        const U one[3] = {1, 0, 0};
        quotient<4>(q, one, p, counts[0]);
    } else if (mode == 2) {
        quotient<7, true>(q, s, p, counts[0]);
    } else {
        quotient<7>(q, s, p, counts[0]);
    }
    for (U i = 0; i < nx; ++i) {
        U* v = weights + 4*i;
        if (fixed) {
            multiply<4>(x + 3*i, p, v, counts[1]);
        } else {
            U product[7];
            multiply<7>(x + 3*i, p, product, counts[1]);
            U carry = 1;
            for (int j = 0; j < 4; ++j) {
                v[j] = product[3+j] + carry;
                carry = v[j] < product[3+j];
            }
        }
    }
    for (U i = 0; i < ny; ++i) {
        U product[4];
        assert(indices[i] < nx);
        multiply<4>(y + 3*i, weights + 4*indices[i], product, counts[2]);
        tags[i] = product[3] & 0x7fffffffu;
    }
}

// Real-fraction control. Keep all radix-2^29 digits in the original format.
namespace fraction {
constexpr U radix = 1u << 29, mask = radix-1;

void expand(const U* q, const U* seed, U* p) {
    const U inverse = 2u-q[0];
    W carry = 0;
    for (int i = 0; i < 3; ++i) {
        p[i] = seed[i];
        carry += mask;  // contributes radix^3-1 across the first three columns
        for (int j = 0; j <= i; ++j)
            carry += W(q[j])*p[i-j];
        carry >>= 29;
    }
    for (int i = 3; i < 6; ++i) {
        carry += W(q[1])*p[i-1] + W(q[2])*p[i-2];
        p[i] = ((0u-U(carry))*inverse) & mask;
        carry += W(q[0])*p[i];
        assert((U(carry) & mask) == 0);
        carry >>= 29;
    }
    const U last = U(carry) + q[1]*p[5] + q[2]*p[4];
    p[6] = ((0u-last)*inverse) & mask;
}

void prepare(const U* x, const U* p, U* v) {
    W carry = 2*radix;
    for (int i = 2; i < 6; ++i) {
        carry += W(x[0])*p[i] + W(x[1])*p[i-1] + W(x[2])*p[i-2];
        if (i > 2) v[i-3] = U(carry) & mask;
        carry >>= 29;
    }
    v[3] = (U(carry) + x[0]*p[6] + x[1]*p[5] + x[2]*p[4]) & mask;
}

U high(U x, U y) { return U((W(x << 3)*(y << 3)) >> 32); }

U raw(const U* v, const U* y) {
    const U upper = high(v[0], y[2]) + high(v[1], y[1]) + high(v[2], y[0]);
    const U lower = (v[1] << 3)*y[2] + (v[2] << 3)*y[1] + (v[3] << 3)*y[0];
    const U bias = ((v[0] + v[1] + y[0] + y[1]) >> 27) + 6;
    return upper + lower + bias;
}
}  // namespace fraction

extern "C" void fractional(const U* q, const U* seed, U nx, const U* x,
                           U ny, const U* y, const U* indices, U* p, U* weights, U* raw) {
    fraction::expand(q, seed, p);
    for (U i = 0; i < nx; ++i)
        fraction::prepare(x + 3*i, p, weights + 4*i);
    for (U j = 0; j < ny; ++j) {
        assert(indices[j] < nx);
        raw[j] = fraction::raw(weights + 4*indices[j], y + 3*j);
    }
}

extern "C" void probe(const U* left, U nl, const U* right, U nr, U rotation,
                      U bits, U* pairs, U capacity, U* stats) {
    assert(nl <= 2400 && nr <= 2400 && (bits == 27 || bits == 31));
    const U end = 4095, mask = (1u << bits)-1, shift = bits-11, tail = (1u << shift)-1;
    U heads[2048], links[2400];
    for (U& head : heads) head = end;
    for (U i = 0; i < nl; ++i) {
        const U tag = (left[i]+rotation) & mask;
        U& head = heads[tag >> shift];
        links[i] = ((tag & tail) << 12) | head;
        head = i;
    }
    for (U j = 0; j < nr; ++j) {
        const U a = (rotation-right[j]) & mask, b = (a-1) & mask;
        const U first = a >> shift, second = b >> shift;
        stats[2] += first != second;
        for (U pass = 0; pass <= U(first != second); ++pass) {
            const U bucket = pass ? second : first;
            for (U i = heads[bucket]; i != end; i = links[i] & end) {
                assert(i < nl);
                ++stats[1];
                const U observed = (bucket << shift) | (links[i] >> 12);
                if (observed == a || observed == b) {
                    if (stats[0] < capacity) pairs[stats[0]] = (j << 12) | i;
                    ++stats[0];
                }
            }
        }
    }
}
