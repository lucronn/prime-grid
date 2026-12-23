// Exact weighted square for the shift grid. At each split, every
// butterfly in one node reuses the same small set of coefficients.
#include "grid_affine_word_carry.hpp"
#include <algorithm>
#include <utility>

namespace {
constexpr std::size_t maximum_size = 1u << 24;
constexpr Word root_two = 4882691093261110209ULL;

struct Factors {
    Word forward[7]{};
    Word inverse[7]{};
};

struct Stage {
    std::size_t count;
    std::size_t length;
    std::vector<Factors> low;
    std::vector<Factors> high;
};

// Fourier transforms with positive powers of 2^48 and 2^24 respectively.
// The fourth root squares to -1, the eighth root squares to the fourth.
inline void four(Word& a, Word& b, Word& c, Word& d) {
    const Word u = add(a,c);
    const Word v = subtract(a,c);
    const Word w = add(b,d);
    const Word z = multiply(subtract(b,d), Word(1) << 48);
    a = add(u,w);
    b = add(v,z);
    c = subtract(u,w);
    d = subtract(v,z);
}

template<unsigned R>
inline void transform_short(Word* x) {
    if constexpr (R == 8) {
        Word even[4], odd[4];
        for (int t = 0; t < 4; ++t) {
            even[t] = add(x[t], x[t+4]);
            odd[t] = subtract(x[t], x[t+4]);
        }
        odd[1] = multiply(odd[1], Word(1) << 24);
        odd[2] = multiply(odd[2], Word(1) << 48);
        odd[3] = multiply(odd[3], (Word(1) << 40)-(Word(1) << 8));
        four(even[0], even[1], even[2], even[3]);
        four(odd[0], odd[1], odd[2], odd[3]);
        for (int j = 0; j < 4; ++j) {
            x[2*j] = even[j];
            x[2*j+1] = odd[j];
        }
    } else if constexpr (R == 4) {
        four(x[0], x[1], x[2], x[3]);
    } else {
        Word a = x[0];
        x[0] = add(a, x[1]);
        x[1] = subtract(a, x[1]);
    }
}

template<unsigned R, bool inverse>
inline void layer(Word* values, std::size_t width, const Factors& factors) {
    for (std::size_t i = 0; i < width; ++i) {
        Word x[R];
        x[0] = values[i];
        for (unsigned j = 1; j < R; ++j) {
            const Word value = values[j*width+i];
            x[j] = inverse ? value : multiply(value, factors.forward[j-1]);
        }
        transform_short<R>(x);
        values[i] = x[0];
        for (unsigned j = 1; j < R; ++j) {
            values[j*width+i] = inverse ? multiply(x[R-j], factors.inverse[j-1]) : x[j];
        }
    }
}

// Put all the incomplete powers of two from rounding local weights into
// the input digits. Remove them and the inverse length with one reduction.
inline Word normalize(Word y, unsigned bits) {
    const Word residual = y & ((Word(1) << bits)-1);
    return subtract(y >> bits, (residual*epsilon) << (32-bits));
}

struct SplitPlan {
    std::size_t n, shift, prefix = 1;
    unsigned bits = 0;
    std::vector<Stage> levels;
    std::vector<unsigned> top_error, bottom_error;

    SplitPlan(std::size_t size, std::size_t s) : n(size), shift(s) {
        for (auto d = size; d > 1; d >>= 1) ++bits;
        while (n/prefix > 4096) prefix *= 8;
        top_error.resize(prefix);
        bottom_error.resize(n/prefix);
        const Word lambda = power(root_two, 32*(maximum_size/n));
        for (std::size_t count = 1; count < n;) {
            const std::size_t length = n/count;
            const unsigned r = unsigned(std::min<std::size_t>(length, 8));
            const std::size_t width = length/r;
            Stage stage{count, length, {}, {}};
            stage.low.resize(std::min(prefix, count));
            if (count > prefix) stage.high.resize(count/prefix);
            // K = low + prefix*high. Only the low table contains the digit twist.
            for (unsigned j = 1; j < r; ++j) {
                const Word place = j*width;
                const Word gap = ((shift*place) & (n-1))/32;
                const Word base_exponent = 6*n+3*place-gap;
                const Word delta = 6*place;
                fill(stage.low, j-1, lambda, base_exponent, delta);
                fill(stage.high, j-1, lambda, 0, delta*prefix);
            }
            auto& errors = count < prefix ? top_error : bottom_error;
            const std::size_t unit = count < prefix ? n/prefix : 1;
            for (std::size_t i = 0; i < errors.size(); ++i) {
                const Word digit = i/(width/unit)%r;
                errors[i] += unsigned((digit*width*shift) & (n-1));
            }
            levels.push_back(std::move(stage));
            count *= r;
        }
    }

    void fill(std::vector<Factors>& table, unsigned index, Word lambda,
              Word first, Word delta) const {
        if (table.empty()) return;
        Word f = power(lambda, first);
        Word b = power(f, prime-2);
        const Word next = power(lambda, delta);
        const Word previous = power(next, prime-2);
        for (auto& entry : table) {
            entry.forward[index] = f;
            entry.inverse[index] = b;
            f = multiply(f, next);
            b = multiply(b, previous);
        }
    }

    template<unsigned R>
    static Factors factors(const Stage& stage, std::size_t k) {
        const auto low_count = stage.low.size();
        Factors result = stage.low[k & (low_count-1)];
        if (!stage.high.empty()) {
            const Factors& high = stage.high[k/low_count];
            for (unsigned j = 0; j < R-1; ++j) {
                result.forward[j] = multiply(result.forward[j], high.forward[j]);
                result.inverse[j] = multiply(result.inverse[j], high.inverse[j]);
            }
        }
        return result;
    }

    template<unsigned R>
    static void leaf(Word* values, const Factors& coeff) {
        layer<R,false>(values, 1, coeff);
        for (unsigned i = 0; i < R; ++i) values[i] = multiply(values[i], values[i]);
        layer<R,true>(values, 1, coeff);
    }

    void square(Word* values, unsigned level, std::size_t k) const {
        const Stage& stage = levels[level];
        if (stage.length == 2) return leaf<2>(values, factors<2>(stage,k));
        if (stage.length == 4) return leaf<4>(values, factors<4>(stage,k));
        const Factors coeff = factors<8>(stage,k);
        if (stage.length == 8) return leaf<8>(values, coeff);
        const std::size_t width = stage.length/8;
        layer<8,false>(values, width, coeff);
        for (unsigned j = 0; j < 8; ++j) {
            square(values+j*width, level+1, k+j*stage.count);
        }
        layer<8,true>(values, width, coeff);
    }

    unsigned rounding(std::size_t top, std::size_t bottom) const {
        return (top_error[top]+bottom_error[bottom]+unsigned(n-1)) >> bits;
    }

    int step(Digit base, Digit multiplier, Digit* state, Array& values,
             std::vector<Byte>& parity) const {
        const std::size_t width = bottom_error.size();
        for (std::size_t a = 0; a < prefix; ++a) {
            for (std::size_t b = 0; b < width; ++b) {
                const std::size_t i = a*width+b;
                const std::size_t gap = (0-i*shift) & (n-1);
                const Digit limit = (base << (gap < shift))/2+3;
                if (state[i] < -limit || state[i] > limit) return -2;
                const unsigned extra = rounding(a,b);
                const std::int64_t x = state[i]*(std::int64_t(1) << extra);
                values[i] = x < 0 ? Word(x)+prime : Word(x);
                // For even shift, i and i+n/2 always have equal gaps.
                if (i < n/2) {
                    parity[i] = gap < n/2 ? Byte((state[i]^state[i+n/2]) & 1) : 0;
                }
            }
        }
        square(values.data(), 0, 0);
        for (std::size_t a = 0; a < prefix; ++a) {
            for (std::size_t b = 0; b < width; ++b) {
                auto& x = values[a*width+b];
                x = normalize(x, bits+rounding(a,b));
            }
        }
        return carry_shifted(values.data(), parity.data(), n, base, shift, multiplier, state);
    }
};
}

// Validate the entire schedule before the first step. The buffers are
// allocated once, with no connections to plans from previous calls.
extern "C" int split_chain(std::size_t n, Digit base, std::size_t s,
                           const Byte* multipliers, std::size_t steps, Digit* state) {
    if (!state || !multipliers || !steps || n < 64 || n > maximum_size || (n & (n-1)) ||
        base < 8 || base > 1048568 || (base & 1) || s > n/2 || s%32) return -1;
    for (std::size_t i = 0; i < steps; ++i) {
        if (multipliers[i] != 1 && multipliers[i] != 3) return -1;
    }
    try {
        SplitPlan plan(n, s);
        Array values(n);
        std::vector<Byte> parity(n/2);
        int lifted = 0;
        for (std::size_t i = 0; i < steps; ++i) {
            lifted = plan.step(base, multipliers[i], state, values, parity);
            if (lifted < 0) return lifted;
        }
        return lifted;
    } catch (const std::bad_alloc&) {
        return -3;
    }
}

extern "C" int split_square(std::size_t n, Digit base, std::size_t s,
                            Digit multiplier, Digit* state) {
    if (multiplier != 1 && multiplier != 3) return -1;
    const Byte op = Byte(multiplier);
    return split_chain(n, base, s, &op, 1, state);
}
