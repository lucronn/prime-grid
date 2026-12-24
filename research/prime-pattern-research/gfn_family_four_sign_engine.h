#pragma once

#include "gfn_family_four_sign_inverse.h"
#include "gfn_family_four_sign_packed.h"
#include <algorithm>
#include <chrono>
#include <random>

namespace sign_engine {
using namespace sign_radix;
using namespace sign_inverse;
using Column = std::array<Z, 4>;
using Clock = std::chrono::steady_clock;
constexpr Word denominator = 1000003;

// Evaluate at Y=J^8 in bit-reversed order. The eight coefficients at
// each terminal represent a polynomial modulo J^8 minus that root.
inline void forward(const Plan& plan, Words& data) {
    for (Word groups = 1; groups < plan.m; groups *= 2) {
        const Word half = data.size()/(2*groups);
        for (Word j = 0; j < groups; ++j) {
            const auto twiddle = plan.normal[groups+j];
            Word *p = data.data()+2*half*j;
            for (Word i = 0; i < half; ++i) {
                const Word a = p[i], b = twiddle.multiply(p[i+half], plan.q);
                p[i] = add(a, b, plan.q);
                p[i+half] = subtract(a, b, plan.q);
            }
        }
    }
}

inline void terminal(const Plan& plan, Words& data) {
    const Word q = plan.q;
    assert(q < 1104000000); // Eight unreduced products fit in 64 bits.
    for (Word t = 0; t < plan.m; ++t) {
        Word *p = data.data()+width*t;
        uint64_t sums[2*width] = {};
        for (Word i = 0; i < width; ++i) {
            sums[2*i] += uint64_t(p[i])*p[i];
            for (Word j = i+1; j < width; ++j)
                sums[i+j] += 2ULL*p[i]*p[j];
        }
        const auto root = plan.normal[plan.m/2+t/2];
        for (Word i = 0; i < width; ++i) {
            const Word lo = sums[i] % q;
            const Word hi = root.multiply(sums[i+width] % q, q);
            p[i] = (t&1) ? subtract(lo, hi, q) : add(lo, hi, q);
        }
    }
}

inline Column action(const Column& v) {
    return {v[1]-v[3], v[0]+v[2], v[1]+v[3], v[2]-v[0]};
}

inline void wrap(Column& v) {
    std::rotate(v.begin(), v.end()-1, v.end());
    v.front() = -v.front();
}

struct Fraction {
    Z p = 1, d = denominator;

    void advance(bool bit) {
        p *= p;
        if (bit) p *= 3;
        d *= d;
    }
};

inline Element reduce(const Element& value) {
    return {residue(value.real, denominator), residue(value.radical, denominator)};
}

// Solve (Delta-J)z = seed modulo d by a finite geometric series.
// Center the solution and emit (seed-(Delta-J)z)/d in the integer ring.
inline Vec start(const Label& label, int n, int sign, const Z& scale = 1) {
    const Element seed{scale*label.seed.real, scale*label.seed.radical};
    const int j = n/4;
    const Element radix = reduce(label.radix);
    Element den = radix;
    for (int step = 1; step < n; step *= 2)
        den = reduce(product(den, den));
    den.real += 1;
    const Word scalar = residue(norm(den), denominator);
    const Word inverse_norm = power(scalar, denominator-2, denominator);
    assert(uint64_t(scalar)*inverse_norm % denominator == 1);
    Element value = reduce(product(seed, {den.real*inverse_norm, -den.radical*inverse_norm}));
    std::vector<int> z(n);
    for (int i = n-1; i >= 0; --i) {
        z[i] += value.real.get_si();
        const int b = sign*value.radical.get_si();
        z[(i+j)%n] += i+j < n ? b : -b;
        z[(i+3*j)%n] += i+3*j < n ? -b : b;
        value = reduce(product(value, radix));
    }
    const int d = denominator;
    for (int& v : z) {
        v %= d;
        if (v > d/2) v -= d;
        if (v < -d/2) v += d;
    }
    Vec result(n);
    int dense = 0;
    for (int i = 0; i < n; ++i) {
        const int w = (i < j ? -z[i+3*j] : z[i-j])-(i < 3*j ? -z[i+j] : z[i-3*j]);
        const int prev = i ? z[i-1] : -z.back();
        Z v = prev-label.radix.real*z[i]-label.radix.radical*(sign*w);
        if (i == 0) v += seed.real;
        if (i == j) v += sign*seed.radical;
        if (i == 3*j) v -= sign*seed.radical;
        assert(v % d == 0);
        result[i] = v/d;
        dense += abs(result[i]) >= (Z(1) << 140);
    }
    assert(10*dense > 9*n);
    return result;
}

// Construct a witness to D*digits-p*seed = (Delta-J)w. Rounding only
// proposes w. The subsequent exact polynomial identity decides acceptance.
inline bool certificate(const Label& label, int sign, const Vec& digits, const Fraction& f) {
    const int n = digits.size(), j = n/4;
    const auto& delta = label.radix;
    const Z den = norm(delta);
    const Z half = den/2;
    const Z bound = delta.real+2*delta.radical+2;
    Vec w(n);
    Z s, numerator;
    const Z a = f.p*label.seed.real, b = f.p*label.seed.radical;
    for (int i = 0; i < n; ++i) {
        if (abs(digits[i]) > bound) return false;
        root(s, digits, i, j);
        numerator = f.d*(delta.real*digits[i]-sign*delta.radical*s);
        if (i == 0) numerator -= delta.real*a-2*delta.radical*b;
        if (i == j || i == 3*j)
            numerator -= (i == j ? sign : -sign)*(delta.real*b-delta.radical*a);
        numerator += half;
        mpz_fdiv_q(w[i].get_mpz_t(), numerator.get_mpz_t(), den.get_mpz_t());
    }
    for (int i = 0; i < n; ++i) {
        root(s, w, i, j);
        Z check = delta.real*w[i]+sign*delta.radical*s-f.d*digits[i];
        if (i) check -= w[i-1];
        else check += w.back();
        if (i == 0) check += a;
        if (i == j) check += sign*b;
        if (i == 3*j) check -= sign*b;
        if (check != 0) return false;
    }
    return true;
}

inline Vec direct_square(const Label& label, int sign, const Vec& digits) {
    const int n = digits.size();
    Vec square(n), weighted(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i+j < n) square[i+j] += digits[i]*digits[j];
            else square[i+j-n] -= digits[i]*digits[j];
        }
    }
    Z s;
    for (int i = 0; i < n; ++i) {
        root(s, square, i, n/4);
        weighted[i] = label.weight.real*square[i]+sign*label.weight.radical*s;
    }
    return weighted;
}

inline void fill_midpoints(std::vector<uint16_t>& draws, uint32_t seed) {
    std::mt19937 generator(seed);
    for (auto& value : draws) value = generator() & 65535;
}

class Kernel {
    const Lift& lift;
    const int n, j, sign;
    const Label& weighted;
    Reciprocal recip;
    std::vector<Plan> plans;
    Packed conversion;
    std::array<Twiddle, 11> regular_scale, packed_scale;
    bool packed = false;
    Images fields;
    std::vector<uint16_t> draws;
    std::vector<uint8_t> parity;

    void recover(Z& value, int i, int k) const {
        bool bit = parity[i];
        if (k == 1) bit ^= parity[(i+j)%n] ^ parity[(i+3*j)%n];
        if (packed) {
            conversion.recover(value, fields, i, bit);
        } else {
            value = 0;
            for (size_t h = 0; h < fields.size(); ++h)
                mpz_addmul_ui(value.get_mpz_t(), lift.idempotent[h].get_mpz_t(), fields[h][i]);
            mpz_mod(value.get_mpz_t(), value.get_mpz_t(), lift.modulus.get_mpz_t());
            if (odd(value) != bit) value -= lift.modulus;
        }
        assert(abs(value) <= lift.limit);
    }

public:
    Z peak = 0;

    Kernel(const Lift& lift, int n, int sign, const Label& label) :
        lift(lift), n(n), j(n/4), sign(sign), weighted(label), recip(label.radix, lift.bits),
        conversion(lift), draws(n), parity(n) {
        for (size_t h = 0; h < fields.size(); ++h) {
            Word q = lift.fields[h];
            // Plain transforms ignore the precomputed unit multipliers.
            plans.emplace_back(q, n, sign, std::max(1, label.k));
            regular_scale[h] = plans.back().normalization;
            packed_scale[h] = Twiddle::make(regular_scale[h].multiply(conversion.scales[h], q), q);
        }
        for (auto& f : fields) f.resize(n);
        refresh(202612240u+n);
    }

    void refresh(uint32_t seed) {
        fill_midpoints(draws, seed);
    }

    void use_packed(bool enabled) {
        packed = enabled;
        for (size_t h = 0; h < plans.size(); ++h)
            plans[h].normalization = packed ? packed_scale[h] : regular_scale[h];
    }

    void step(Vec& digits, Method arm, bool multiply, const Vec* direct = nullptr) {
        assert(arm == plain || weighted.k != 0);
        const int k = arm == plain ? 0 : weighted.k;
        for (int i = 0; i < n; i += 2)
            parity[i] = odd(digits[i/2]) ^ odd(digits[i/2+n/2]);
        if (packed) {
            for (int i = 0; i < n; ++i) conversion.project(digits[i], fields, i);
        }
        for (size_t h = 0; h < fields.size(); ++h) {
            const Plan& plan = plans[h];
            Words& data = fields[h];
            if (!packed) {
                for (int i = 0; i < n; ++i) data[i] = residue(digits[i], plan.q);
            }
            forward(plan, data);
            terminal(plan, data);
            const Word extra = apply(arm, plan, data);
            assert(extra == (arm == plain ? 0u : arm == immediate ? Word(n/2) : 32u));
        }

        // Each column contains all the positions mixed by W. Only a
        // delayed reciprocal and one preceding carry cross a column edge.
        Column x, z, previous, delayed;
        Z offset;
        const auto& radix = weighted.radix;
        for (int t = -2; t < j; ++t) {
            const int column = t < 0 ? j+t : t;
            if (t == 0) {
                wrap(previous);
                wrap(delayed);
            }
            for (int r = 0; r < 4; ++r) {
                const int i = column+r*j;
                recover(x[r], i, k);
                if (direct) assert(x[r] == (*direct)[i]);
                if (mpz_cmpabs(x[r].get_mpz_t(), peak.get_mpz_t()) > 0) peak = abs(x[r]);
                if (multiply) x[r] *= 3;
            }
            Column w = action(x);
            for (int r = 0; r < 4; ++r) {
                if (sign < 0) w[r] = -w[r];
                offset = 2u*draws[column+r*j]+1;
                offset <<= lift.bits-17;
                z[r] = recip.first*x[r]+recip.root_first*w[r]+offset+delayed[r];
                z[r] >>= lift.bits;
                delayed[r] = recip.second*x[r]+recip.root_second*w[r];
            }
            if (t >= 0) {
                const Column u = action(z);
                for (int r = 0; r < 4; ++r)
                    digits[column+r*j] = x[r]-radix.real*z[r]-sign*radix.radical*u[r]+previous[r];
            }
            previous.swap(z);
        }
    }
};

constexpr std::array<int, 2> bits = {1, 0};

} // namespace sign_engine
