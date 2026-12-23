// Five-field grouped reconstruction. Each product column is signed until normalized.
#pragma once

namespace five {
constexpr I r = I(1) << 32;

struct Factors {
    U first, second, jsecond;
};

struct Groups {
    Factors pair, triple, inner[3];
    U k3, k4, third;
    Words table[2][3][3];
};

inline Groups group_fields(const Fields &f) {
    Groups result{};
    U k[5], j[5];
    for (unsigned i = 0; i < 5; ++i) {
        k[i] = ~f.p[i] >> 32;
        assert(k[i] >= 4 && (k[i]-4)%18 == 0 && (!i || k[i] > k[i-1]));
        j[i] = (k[i]-4)/18;
    }
    auto pair = [&](unsigned a, unsigned b) {
        return Factors{k[a]+k[b], k[a]*k[b], j[a]*j[b]};
    };
    result.k3 = k[3];
    result.k4 = k[4];
    result.pair = pair(3, 4);
    for (unsigned i = 0; i < 3; ++i) result.inner[i] = pair((i+1)%3, (i+2)%3);
    result.triple = {k[0]+k[1]+k[2], k[0]*k[1]+k[0]*k[2]+k[1]*k[2],
                     j[0]*j[1]+j[0]*j[2]+j[1]*j[2]};
    result.third = k[0]*k[1]*k[2];
    // All measured sets satisfy this. Broader catalogs need the extra high bit.
    assert(result.triple.jsecond <= UINT32_MAX);
    Words qa{1}, qc{1};
    for (unsigned i = 0; i < 5; ++i) multiply(i < 3 ? qc : qa, f.p[i]);
    for (unsigned h = 0; h < 2; ++h) {
        for (unsigned g = 0; g < 3; ++g) {
            for (unsigned d = 0; d < 3; ++d) {
                I carry = 0;
                for (unsigned i = 0; i < 5; ++i) {
                    I z = carry-f.multiple[h+g+d][i];
                    if (i >= 2) z += I(h)*qc[i-2];
                    if (i >= 3) z += I(g)*qa[i-3];
                    result.table[h][g][d][i] = U(z);
                    carry = z >> 64;
                }
            }
        }
    }
    return result;
}

template<bool Short, bool TripleFactor>
inline I second_product(const Factors &f, U v, I first) {
    if constexpr (!Short) return I(v)*f.second;
    I z = I(v)*uint32_t(f.jsecond);
    z += z << 3;
    z += z << 3;
    if constexpr (TripleFactor) return (z << 2)+(first << 3)-(I(v) << 4)*3;
    return (z << 2)+(first << 2)-(I(v) << 4);
}

template<bool Short>
inline Words grouped(const Groups &f, const Words &c) {
    I sa = I(c[3])+c[4];
    I ta = I(c[3])*f.k4+I(c[4])*f.k3;
    I sc = 0, tc = 0, vc = 0;
    for (unsigned i = 0; i < 3; ++i) {
        I first = I(c[i])*f.inner[i].first;
        sc += c[i];
        tc += first;
        vc += second_product<Short, false>(f.inner[i], c[i], first);
    }

    // Low words of the two uncentered subset sums and their high ranks.
    I a0 = -sa-r*ta;
    I a1 = sa+(a0 >> 64);
    I b0 = sc+r*tc;
    I b1 = -2*sc-r*tc+vc+(b0 >> 64);
    I b2 = sc+(b1 >> 64);
    U a[] = {U(a0), U(a1)};
    U b[] = {U(b0), U(b1), U(b2)};
    unsigned h = unsigned(a1 >> 64);
    unsigned g = unsigned(b2 >> 64);
    unsigned rank = unsigned((sa+sc+(R >> 1)) >> 64);
    assert(h < 2 && g < 3 && rank >= h+g && rank-h-g < 3);
    const Words &correction = f.table[h][g][rank-h-g];

    I columns[5]{};
    for (unsigned i = 0; i < 2; ++i) {
        I v = a[i];
        I first = v*f.triple.first;
        I second = second_product<Short, true>(f.triple, a[i], first);
        I third;
        if constexpr (Short) {
            third = v*uint32_t(f.third)+((v*(f.third >> 32)) << 32);
        } else {
            third = v*f.third;
        }
        I middle = 3*v-second;
        I scaled = r*first;
        columns[i] -= v+scaled;
        columns[i+1] += middle+2*scaled-r*uint32_t(third);
        columns[i+2] -= middle+scaled+(third >> 32);
        columns[i+3] += v;
    }
    for (unsigned i = 0; i < 3; ++i) {
        I v = b[i];
        I first = v*f.pair.first;
        I second = second_product<Short, false>(f.pair, b[i], first);
        I low = v+r*first;
        columns[i] += low;
        columns[i+1] += second-v-low;
        columns[i+2] += v;
    }
    Words out{};
    I carry = 0;
    for (unsigned i = 0; i < 5; ++i) {
        I z = columns[i]+correction[i]+carry;
        out[i] = U(z);
        carry = z >> 64;
    }
    return out;
}
}  // namespace five
