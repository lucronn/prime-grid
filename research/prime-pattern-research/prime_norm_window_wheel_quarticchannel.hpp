#pragma once

#include <cassert>
#include <cstdint>
#include <vector>

#ifdef NDEBUG
#error "This replay requires assertions"
#endif

// A full square links one specialization per prime, with the modulus
// constant in every butterfly. A standalone channel needs only one.
#ifndef QUARTIC_FIELD
#define QUARTIC_FIELD quartic
#endif
namespace QUARTIC_FIELD {

using Word = uint64_t;
using Wide = __uint128_t;
struct Pair {
    Word x, y = 0;
};

// Signed rows from the joint-order field catalog. Both twists have character -1.
#if defined(QUARTIC_FIXTURE)
#include QUARTIC_FIXTURE
#elif defined(QUARTIC_HOLDOUT)
constexpr bool holdout = true;
constexpr Word p = 18446743888991354879ULL;
constexpr Word raw_root = 16595337064525950810ULL;
constexpr Word exponent = 83050942;
constexpr Word raw_multiplier = 3327204447125608277ULL;
constexpr Pair raw_rho{3338753610655910703ULL, 3566985830228355405ULL};
#else
constexpr bool holdout = false;
constexpr Word p = 18446744069335941119ULL;
constexpr Word raw_root = 17121160066440991505ULL; // X^4 - X^3 + X^2 + 1
constexpr Word exponent = 83048202;
constexpr Word raw_multiplier = 8527938068090219644ULL;
constexpr Pair raw_rho{14660075463628941689ULL, p-12768359400648170079ULL};
#endif
constexpr int full = 1 << 18;

inline Word add(Word a, Word b) {
    Wide c = Wide(a) + b;
    return Word(c >= p ? c - p : c);
}

inline Word sub(Word a, Word b) {
    return a >= b ? a - b : p - (b - a);
}

// Each hot product returns a canonical word. Only the Montgomery variant
// changes the field representation inside the weighted channel.
constexpr Word gap = Word(0)-p;

constexpr Word word_inverse(Word odd) {
    Word result = 1;
    for (int bits = 1; bits < 64; bits *= 2)
        result *= 2-odd*result;
    return result;
}

constexpr Word inverse_p = word_inverse(p);
static_assert(p*inverse_p == 1);

constexpr Word encode(Word a) {
#ifdef QUARTIC_MONTGOMERY
    return Word((Wide(a) << 64) % p);
#else
    return a;
#endif
}

constexpr Word one = encode(1);
constexpr Word root = encode(raw_root);
constexpr Word multiplier = encode(raw_multiplier);
constexpr Pair rho{encode(raw_rho.x), encode(raw_rho.y)};

inline Word mul(Word a, Word b) {
    Wide product = Wide(a)*b;
#ifdef QUARTIC_MONTGOMERY
    // Both products have identical low words. Their high-word difference
    // equals (a*b - m*p)/2^64 and lies strictly between -p and p.
    Word m = Word(product)*inverse_p;
    return sub(Word(product >> 64), Word((Wide(m)*p) >> 64));
#elif defined(QUARTIC_FOLD)
    static_assert(gap < (Word(1) << 40));
    for (int i = 0; i < 3; ++i)
        product = Word(product)+Wide(Word(product >> 64))*gap;
    return Word(product >= p ? product-p : product);
#else
    return Word(product % p);
#endif
}

inline Word decode(Word a) {
#ifdef QUARTIC_MONTGOMERY
    return mul(a, 1);
#else
    return a;
#endif
}

inline Word halve(Word a) {
    return (a >> 1) + (a & 1 ? (p >> 1)+1 : 0);
}

inline Pair operator+(Pair a, Pair b) { return {add(a.x, b.x), add(a.y, b.y)}; }
inline Pair operator-(Pair a, Pair b) { return {sub(a.x, b.x), sub(a.y, b.y)}; }
inline Pair operator*(Pair a, Word b) { return {mul(a.x, b), mul(a.y, b)}; }
inline Pair mul(Pair a, Pair b) {
    return {sub(mul(a.x, b.x), mul(a.y, b.y)), add(mul(a.x, b.y), mul(a.y, b.x))};
}

template<typename T> T power(T base, Word k) {
    T result{one};
    while (k) {
        if (k & 1) result = mul(result, base);
        base = mul(base, base);
        k >>= 1;
    }
    return result;
}

inline Pair times_i(Pair a) { return {sub(0, a.y), a.x}; }

inline Pair turn(Pair a, int quarter) {
    switch (quarter & 3) {
        case 0: return a;
        case 1: return times_i(a);
        case 2: return {sub(0, a.x), sub(0, a.y)};
        default: return {a.y, sub(0, a.x)};
    }
}

struct Rotation {
    Word real, sum, difference;
    explicit Rotation(Pair w) :
        real(w.x), sum(add(w.x, w.y)), difference(sub(w.y, w.x)) {}

    Pair apply(Pair z, bool conjugate) const {
        Word common = mul(real, add(z.x, z.y));
        if (conjugate)
            return {add(common, mul(difference, z.y)), sub(common, mul(sum, z.x))};
        return {sub(common, mul(sum, z.y)), add(common, mul(difference, z.x))};
    }
};

struct Level {
    Word cosine, tangent;
    std::vector<Rotation> rotations;
};

struct Leaf {
    int index, quarter;
    Word scale;
};

// Collect the reversed recursion order and the wrap phase at signed leaves.
// For r = -1 mod 4, the first coefficient is i times the last input.
inline void leaves(const std::vector<Level>& levels, std::vector<Leaf>& layout,
            int depth, int n, int offset, int step, Word scale) {
    if (depth == 0) {
        assert(-n < offset && offset < n);
        layout.push_back({offset < 0 ? offset+n : offset, offset < 0, scale});
        return;
    }
    leaves(levels, layout, depth-1, n, offset, step*2, scale);
    Word odd = mul(scale, levels[depth].cosine);
    if (depth == 1) {
        leaves(levels, layout, 0, n, offset+step, step*2, odd);
    } else {
        leaves(levels, layout, depth-2, n, offset+step, step*4, odd);
        leaves(levels, layout, depth-2, n, offset-step, step*4, odd);
    }
}

struct Plan {
    int depth, n;
    std::vector<Level> levels;
    std::vector<Leaf> layout;
    std::vector<Word> input, output;
    Plan(int log_size, bool scaled, Word x = root, Word base = multiplier) :
        depth(log_size), n(1 << depth), levels(depth+1), input(6*n), output(6*n) {
        Pair check = power(rho, full);
        assert(check.x == 0 && check.y == one);
        for (int d = 1; d <= depth; ++d) {
            Pair w = power(rho, full >> d);
            Pair step = power(w, 4);
            auto& level = levels[d];
            level.cosine = w.x;
            assert(w.x != 0);
            level.tangent = mul(w.y, power(w.x, p-2));
            if (d == 1) assert(level.tangent == one);
            if (scaled) w = w * power(level.cosine, p-2);
            for (int k = 0; k < (1 << d)/4; ++k) {
                level.rotations.emplace_back(w);
                w = mul(w, step);
            }
        }
        leaves(levels, layout, depth, n, 0, 1, one);
        std::vector<Word> scale(n);
        for (auto leaf : layout) {
            assert(scale[leaf.index] == 0 && leaf.scale);
            scale[leaf.index] = scaled ? leaf.scale : one;
        }
        Word g = power(base, full/n);
        assert(mul(power(g, 6*n), power(encode(2), exponent)) == p-x);
        Word ratio = mul(g, power(encode(2), exponent/(6*n)));
        Word inverse = power(ratio, p-2);
        Word weight = one;
        Word back = power(mul(encode(3*n), mul(x, x)), p-2);
        for (int j = 0; j < 6*n; ++j) {
            // Fuse entry and exit from the field representation into the
            // ordinary two weight passes. External vectors stay unscaled.
            input[j] = encode(mul(weight, scale[j%n]));
            output[j] = decode(mul(back, scale[j%n]));
            weight = mul(weight, ratio);
            back = mul(back, inverse);
            if (place(j+1)-place(j) > exponent/(6*n)) {
                weight = add(weight, weight);
                back = halve(back);
            }
        }
        assert(weight == p-x);
    }

    Word place(int j) const { return (exponent*j+6*n-1)/(6*n); }
};

template<bool scaled, bool adjoint>
inline void transform(Pair* data, int depth, const std::vector<Level>& levels) {
    if (depth == 0) return;
    const auto& layer = levels[depth];
    if (depth == 1) {
        Pair a = data[0], b = data[1];
        if (adjoint) {
            data[0] = a+b;
            b = a-b;
        }
        Pair rotated = adjoint ? b-times_i(b) : b+times_i(b);
        if (!scaled) rotated = rotated*layer.cosine;
        if (adjoint) data[1] = rotated;
        else {
            data[0] = a+rotated;
            data[1] = a-rotated;
        }
        return;
    }
    const int q = (1 << depth)/4;
    auto children = [&]() {
        transform<scaled,adjoint>(data, depth-1, levels);
        transform<scaled,adjoint>(data+2*q, depth-2, levels);
        transform<scaled,adjoint>(data+3*q, depth-2, levels);
    };
    if (!adjoint) children();
    for (int k = 0; k < q; ++k) {
        Pair a = data[k], b = data[q+k], c = data[2*q+k], d = data[3*q+k];
        if (adjoint) {
            data[k] = a+c;
            data[q+k] = b+d;
            Pair even = a-c, odd = times_i(b-d);
            c = even-odd;
            d = even+odd;
        }
        Pair plus, minus;
        if (scaled && k == 0) {
            Pair u = times_i(c*layer.tangent), v = times_i(d*layer.tangent);
            plus = adjoint ? c-u : c+u;
            minus = adjoint ? d+v : d-v;
        } else {
            plus = layer.rotations[k].apply(c, adjoint);
            minus = layer.rotations[k].apply(d, !adjoint);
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

inline Pair square(Pair z) {
    Word product = mul(z.x, z.y);
    return {mul(add(z.x, z.y), sub(z.x, z.y)), add(product, product)};
}

inline void three(Pair& a, Pair& b, Pair& c, Word sine) {
    Pair sum = b+c, diff = times_i((b-c)*sine);
    Pair mid = a-Pair{halve(sum.x), halve(sum.y)};
    a = a+sum;
    b = mid+diff;
    c = mid-diff;
}

inline void center7(Pair& x, Pair& y, Pair& z) {
    Pair sum = square(x+y+z), m = x-y, n = y-z;
    Word low = sub(m.x, m.y), high = add(m.x, m.y);
    Word a = mul(low, high);
    Word b = mul(sub(n.x, n.y), add(n.x, n.y));
    Word c = mul(sub(m.x, n.y), add(m.y, n.x));
    Word d = mul(add(m.x, n.y), sub(m.y, n.x));
    Word e = mul(add(low, n.x), add(high, n.y));
    Word w = sub(c, d), delta = sub(e, a);
    Pair r{sub(a, b), add(c, d)}, j{add(b, w), sub(add(delta, delta), w)};
    Pair h = r+j;
    x = sum+r+h;
    y = sum-r+j;
    z = sum-j-h;
}

template<bool scaled, bool seven>
inline void channel(const Plan& plan, const std::vector<Word>& src, std::vector<Word>& dst,
             std::vector<Pair>& buffer) {
    const int n = plan.n;
    const Word sine = halve(power(encode(3), (p+1)/4));
    for (int k = 0; k < n; ++k) {
        auto leaf = plan.layout[k];
        for (int block = 0; block < 3; ++block) {
            int j = leaf.index+block*n, col = j%3;
            Pair a{mul(src[j], plan.input[j]), sub(0, mul(src[j+3*n], plan.input[j+3*n]))};
            buffer[col*n+k] = turn(a, block+leaf.quarter);
        }
    }
    for (int col = 0; col < 3; ++col)
        transform<scaled,false>(&buffer[col*n], plan.depth, plan.levels);
    for (int k = 0; k < n; ++k) {
        Pair& a = buffer[k];
        Pair& b = buffer[k+n];
        Pair& c = buffer[k+2*n];
        if (seven) center7(a, b, c);
        else {
            three(a, b, c, sine);
            a = square(a);
            b = square(b);
            c = square(c);
            three(a, b, c, p-sine);
        }
    }
    for (int col = 0; col < 3; ++col)
        transform<scaled,true>(&buffer[col*n], plan.depth, plan.levels);
    for (int k = 0; k < n; ++k) {
        auto leaf = plan.layout[k];
        for (int block = 0; block < 3; ++block) {
            int j = leaf.index+block*n, col = j%3;
            Pair a = turn(buffer[col*n+k], 4-block-leaf.quarter);
            dst[j] = mul(a.x, plan.output[j]);
            dst[j+3*n] = sub(0, mul(a.y, plan.output[j+3*n]));
        }
    }
}

// Direct coefficient in the original real quotient, without any transform,
// packing, field generator, center formula or FFT permutation.
inline bool matches(const Plan& plan, const std::vector<Word>& src, int k, Word result,
                    Word x = raw_root) {
    auto exact = [](Word a, Word b) { return Word(Wide(a)*b % p); };
    int n = 6*plan.n;
    Word sum = 0;
    for (int i = 0; i < n; ++i) {
        int j = k-i+(i > k ? n : 0);
        Word bit = plan.place(i)+plan.place(j)-plan.place(k)-(i > k ? exponent : 0);
        assert(bit <= 1);
        Word term = exact(src[i], src[j]);
        if (bit) term = add(term, term);
        if (i > k) term = exact(term, x);
        sum = add(sum, term);
    }
    return sum == exact(exact(x, x), result);
}

} // namespace QUARTIC_FIELD
