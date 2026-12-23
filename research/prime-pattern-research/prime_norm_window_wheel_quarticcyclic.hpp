#pragma once

#include "prime_norm_window_wheel_quarticchannel.hpp"

namespace QUARTIC_FIELD {

// Opposite quartic sign, root p-root. The unscaled Plan already supplies
// g^(6n)=(p-root)*2^(-a) and the inverse weight contains the same root^2.
struct CyclicPlan : Plan {
    std::vector<Rotation> correction;

    explicit CyclicPlan(int log_size, Word x = p-root, Word base = multiplier) :
        Plan(log_size, false, p-x, base) {
        // The split uses the same signed offsets. Cyclic wrap has phase one.
        for (int d = 2; d <= depth; ++d) {
            Pair step = power(rho, (4*full) >> d);
            Pair w{one};
            for (auto& rotation : levels[d].rotations) {
                rotation = Rotation(w);
                w = mul(w, step);
            }
        }
        Pair cube = power(rho, 12*(full/n));
        Pair phase{one};
        correction.reserve(n/2);
        for (int k = 0; k < n/2; ++k) {
            // (1+omega^(3k))/4 with omega of order n.
            correction.emplace_back(Pair{halve(halve(add(one, phase.x))), halve(halve(phase.y))});
            phase = mul(phase, cube);
        }
        if (n >= 4) assert(correction[n/4].sum == 0);
    }
};

// Multiply by cosine*(1+i) or cosine*(1-i) using two field products.
inline Pair cyclicEighth(Pair a, Word cosine, bool inverse) {
    Pair t = inverse ? Pair{add(a.x, a.y), sub(a.y, a.x)}
                     : Pair{sub(a.x, a.y), add(a.y, a.x)};
    return t*cosine;
}

template<bool adjoint>
void cyclicTransform(Pair* data, int depth, const std::vector<Level>& levels) {
    if (depth == 0) return;
    if (depth == 1) {
        Pair a = data[0], b = data[1];
        data[0] = a+b;
        data[1] = a-b;
        return;
    }
    const int q = (1 << depth)/4;
    auto children = [&]() {
        cyclicTransform<adjoint>(data, depth-1, levels);
        cyclicTransform<adjoint>(data+2*q, depth-2, levels);
        cyclicTransform<adjoint>(data+3*q, depth-2, levels);
    };
    if (!adjoint) children();
    const auto& layer = levels[depth];
    for (int k = 0; k < q; ++k) {
        Pair a = data[k], b = data[q+k], c = data[2*q+k], d = data[3*q+k];
        if (adjoint) {
            data[k] = a+c;
            data[q+k] = b+d;
            Pair even = a-c, odd = times_i(b-d);
            c = even-odd;
            d = even+odd;
        }
        Pair plus = c, minus = d;
        if (k != 0) {
            const auto& rotation = layer.rotations[k];
            if (k == q/2) {
                plus = cyclicEighth(c, rotation.real, adjoint);
                minus = cyclicEighth(d, rotation.real, !adjoint);
            } else {
                plus = rotation.apply(c, adjoint);
                minus = rotation.apply(d, !adjoint);
            }
        }
        if (adjoint) {
            data[2*q+k] = plus;
            data[3*q+k] = minus;
        } else {
            Pair even = plus+minus, odd = times_i(plus-minus);
            data[k] = a+even;
            data[q+k] = b+odd;
            data[2*q+k] = a-even;
            data[3*q+k] = b-odd;
        }
    }
    if (adjoint) children();
}

inline void cyclicCenter(const CyclicPlan& plan, Pair* data) {
    const int n = plan.n;
    // At DC, U=E+iO with E and O real. Add 2*O^2 to U^2.
    Pair odd[3] = {{data[0].y}, {data[n].y}, {data[2*n].y}};
    center7(odd[0], odd[1], odd[2]);
    center7(data[0], data[n], data[2*n]);
    for (int j = 0; j < 3; ++j) {
        Word delta = add(odd[j].x, odd[j].x);
        data[j*n].x = add(data[j*n].x, delta);
    }
    if (n == 1) return;
    // At n/2 the odd product has phase -1 and the correction vanishes.
    center7(data[n/2], data[n+n/2], data[2*n+n/2]);
    for (int k = 1; k < n/2; ++k) {
        Pair* left = data+k;
        Pair* right = data+(n-k);
        Pair diff[3];
        for (int j = 0; j < 3; ++j) {
            Pair a = left[j*n], b = right[j*n];
            diff[j] = {sub(a.x, b.x), add(a.y, b.y)};
        }
        // Each square includes the same factor of three. Squaring the
        // right bin directly leaves only the correction to conjugate.
        center7(left[0], left[n], left[2*n]);
        center7(right[0], right[n], right[2*n]);
        center7(diff[0], diff[1], diff[2]);
        const auto& rotation = plan.correction[k];
        for (int j = 0; j < 3; ++j) {
            Pair delta = k == n/4 ? cyclicEighth(diff[j], rotation.real, true)
                                  : rotation.apply(diff[j], false);
            left[j*n] = left[j*n]-delta;
            Pair& other = right[j*n];
            other = {sub(other.x, delta.x), add(other.y, delta.y)};
        }
    }
}

inline void cyclicChannel(const CyclicPlan& plan, const std::vector<Word>& src,
                          std::vector<Word>& dst, std::vector<Pair>& buffer) {
    const int n = plan.n;
    // Z^(2j) and Z^(2j+3) give the two streams. The odd-odd product
    // advances three places, leaving its coordinate modulo three fixed.
    for (int k = 0; k < n; ++k) {
        int index = plan.layout[k].index;
        for (int block = 0; block < 3; ++block) {
            int j = index+block*n, col = j%3;
            int even = 2*j, odd = even+3;
            if (odd >= 6*n) odd -= 6*n;
            buffer[col*n+k] = {mul(src[even], plan.input[even]), mul(src[odd], plan.input[odd])};
        }
    }
    for (int col = 0; col < 3; ++col)
        cyclicTransform<false>(&buffer[col*n], plan.depth, plan.levels);
    cyclicCenter(plan, buffer.data());
    for (int col = 0; col < 3; ++col)
        cyclicTransform<true>(&buffer[col*n], plan.depth, plan.levels);
    for (int k = 0; k < n; ++k) {
        int index = plan.layout[k].index;
        for (int block = 0; block < 3; ++block) {
            int j = index+block*n, col = j%3;
            int even = 2*j, odd = even+3;
            if (odd >= 6*n) odd -= 6*n;
            Pair a = buffer[col*n+k];
            dst[even] = mul(a.x, plan.output[even]);
            dst[odd] = mul(a.y, plan.output[odd]);
        }
    }
}

} // namespace QUARTIC_FIELD
