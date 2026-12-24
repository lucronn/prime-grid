// Single-precision arithmetic replay. Keep the separate binary64 reference.
#include "gfn_discovery_real_lift.cpp"
#include <algorithm>
#include <bit>
#include <cstdint>

namespace radix {
using Word = Pair<float>;

Word add(Word a, Word b) {
    return {a.real+b.real, a.imag+b.imag};
}

Word sub(Word a, Word b) {
    return {a.real-b.real, a.imag-b.imag};
}

Word conj(Word a) {
    return {a.real, -a.imag};
}

Word by_i(Word a) {
    return {-a.imag, a.real};
}

Word scale(Word a, float s) {
    return {a.real*s, a.imag*s};
}

Word mac(Word z, Word a, Word b) {
    return {std::fma(-a.imag, b.imag, std::fma(a.real, b.real, z.real)),
            std::fma( a.imag, b.real, std::fma(a.real, b.imag, z.imag))};
}

Word power(Word a, Word twice) {
    return {std::fma(a.real, a.real, -(a.imag*a.imag)), twice.real*a.imag};
}

// A shear table holds (tan(angle/2), sin(angle)). The ordinary table
// holds (cos(angle), sin(angle)). Conjugation negates both shear entries.
template<bool shear>
Word rotate(Word a, Word w, bool backwards = false) {
    if constexpr (shear) {
        const float t = backwards ? -w.real : w.real;
        const float s = backwards ? -w.imag : w.imag;
        const float x = std::fma(-t, a.imag, a.real);
        const float y = std::fma(s, x, a.imag);
        return {std::fma(-t, y, x), y};
    }
    return times(a, backwards ? conj(w) : w);
}

template<bool inverse, bool shear, bool scaled = false>
void stage4(std::vector<Word>& x, int nodes, const float* table4, float factor,
            int first_node = 0) {
    const int stride = int(x.size())/(4*nodes);
    for (int block = first_node; block < nodes; ++block) {
        const float* root = table4 + 4*((nodes-1)/3+block);
        const Word w{root[0], root[1]}, w2{root[2], root[3]};
        const int start = 4*stride*block;
        for (int j = start; j < start+stride; ++j) {
            auto& x0 = x[j];
            auto& x1 = x[j+stride];
            auto& x2 = x[j+2*stride];
            auto& x3 = x[j+3*stride];
            if constexpr (inverse) {
                const Word e = add(x0, x2), f = sub(x0, x2);
                const Word o = add(x1, x3), g = by_i(sub(x3, x1));
                x0 = rotate<shear>(sub(e, o), w2);
                x1 = rotate<shear>(sub(f, g), w);
                x2 = add(e, o);
                if constexpr (scaled)
                    x2 = scale(x2, factor);  // Other three roots already include it.
                x3 = rotate<shear>(add(f, g), w, true);
            } else {
                const Word a = x1, b = rotate<shear>(x2, w);
                const Word c = rotate<shear>(x3, w2), d = rotate<shear>(x0, w, true);
                const Word e = add(a, c), f = sub(a, c);
                const Word o = add(b, d), g = by_i(sub(b, d));
                x0 = add(e, o);
                x1 = add(f, g);
                x2 = sub(e, o);
                x3 = sub(f, g);
            }
        }
    }
}

template<bool predecessor>
void terminal(std::vector<Word>& x, const float* roots, int first = 0) {
    for (int j = first; j < int(x.size()); j += 4) {
        const Word t{roots[j/2], roots[j/2+1]};
        const Word a = x[j], b = x[j+1], c = x[j+2], d = x[j+3];
        const Word aa = add(a, a), bb = add(b, b), cc = add(c, c);
        const Word h = times(t, d);
        const Word first = power(a, aa), second = power(b, bb);
        const Word c1 = mac(times(aa, b), cc, h);
        const Word c2 = mac(mac(second, aa, c), d, h);
        if constexpr (predecessor) {
            const Word k = times(t, c);
            x[j] = mac(times(aa, h), bb, k);
            x[j+1] = mac(mac(first, c, k), bb, h);
            x[j+2] = c1;
            x[j+3] = c2;
        } else {
            x[j] = mac(mac(first, t, power(c, cc)), bb, h);
            x[j+1] = c1;
            x[j+2] = c2;
            x[j+3] = mac(times(aa, d), bb, c);
        }
    }
}

template<bool shear>
bool run_square(int m, const int32_t* input, const float* roots, const float* last,
                const float* scaled, int32_t* output, int mode, bool fuse_scale) {
    const int stop = mode ? m/4 : m;
    const float factor = 0x1p-45f/float(stop);
    std::vector<Word> x(m);
    for (int j = 0; j < m; ++j)
        x[j] = {float(input[j]), float(input[j+m])};
    // The first child owns the first quarter of every deeper level.
    const bool partial = mode == 3;
    for (int count = 1; count < stop; count *= 4)
        stage4<false, shear>(x, count, roots, factor, partial ? count/4 : 0);
    if (mode >= 2)
        terminal<true>(x, last, partial ? m/4 : 0);
    else if (mode == 1)
        terminal<false>(x, last);
    else
        for (auto& y : x)
            y = power(y, {2*y.real, 0});
    if (partial)
        std::fill_n(x.begin(), m/4, Word{});
    for (int count = stop/4; count; count /= 4) {
        if (count == 1 && fuse_scale)
            stage4<true, false, true>(x, count, scaled, factor);
        else
            stage4<true, shear>(x, count, roots, factor, partial ? count/4 : 0);
    }
    for (int j = 0; j < m; ++j) {
        Word y = fuse_scale && stop > 1 ? x[j] : scale(x[j], factor);
        if (!(std::abs(y.real) < 0x1p30f && std::abs(y.imag) < 0x1p30f))
            return false;
        output[j] = int32_t(std::nearbyint(y.real));
        output[j+m] = int32_t(std::nearbyint(y.imag));
    }
    return true;
}
}  // namespace radix

extern "C" bool shifted(int m, const int32_t* input, const float* roots,
                        const float* last, const float* scaled, int32_t* output,
                        int mode, bool shear, bool fuse_scale) {
    assert(m >= 4 && m <= (1 << 20) && std::has_single_bit(unsigned(m)));
    assert(std::countr_zero(unsigned(m)) % 2 == 0 && mode >= 0 && mode <= 3);
    assert(mode != 3 || m >= 16);
    const auto fn = shear ? radix::run_square<true> : radix::run_square<false>;
    return fn(m, input, roots, last, scaled, output, mode, fuse_scale);
}
