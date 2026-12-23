// CPU reference for the three transform passes and a separate local carry pass.
#include "grid_gold_transform.hpp"
#include <algorithm>
#include <array>

namespace {
constexpr std::size_t maximum = 1u << 24;
constexpr std::size_t chunk = 64;
static_assert((-1 >> 1) == -1, "Arithmetic shift required");

Word signed_field(Digit x) {
    return x < 0 ? prime - Word(-std::int64_t(x)) : Word(x);
}

std::int64_t lift(Word x) {
    return x <= prime/2 ? std::int64_t(x) : -std::int64_t(prime-x);
}

struct Plan {
    const std::size_t size, n, q, rows, cols;
    const Word k, omega, back;
    Array work;
    std::array<Word, 192> powers{}, inverse{};
    std::vector<std::size_t> reverse;

    Plan(std::size_t width, std::size_t exponent, Word multiplier)
        : size(width), n(2*width), q(exponent),
          rows(std::size_t(1) << (__builtin_ctzll(n)/2)), cols(n/rows),
          k(multiplier), omega(power(7, (prime-1)/n)), back(power(omega, prime-2)),
          work(n), reverse(rows) {
        powers[0] = 1;
        for (std::size_t j = 1; j < powers.size(); ++j)
            powers[j] = add(powers[j-1], powers[j-1]);
        const Word scale = power(n, prime-2);
        for (unsigned j = 0; j < 192; ++j)
            inverse[j] = multiply(scale, powers[(192-j)%192]);
        for (std::size_t j = 1; j < rows; ++j)
            reverse[j] = reverse[j/2]/2 + (j%2)*(rows/2);
    }

    std::size_t offset(std::size_t i) const { return (q*i + size-1)/size; }
    unsigned width(std::size_t i) const { return unsigned(offset(i+1)-offset(i)); }

    bool valid(const Digit* digits) const {
        for (std::size_t i = 0; i < size; ++i) {
            const Digit limit = (1 << (width(i)-1))+1;
            if (digits[i] < -limit || digits[i] > limit) return false;
        }
        return digits[size] >= -std::int64_t(k/2) && digits[size] <= std::int64_t(k/2);
    }

    void forward(const Digit* digits) {
        const Word root = power(omega, cols);
        Array tile(rows);
        for (std::size_t x = 0; x < cols; ++x) {
            for (std::size_t r = 0; r < rows; ++r) {
                const auto i = x + r*cols;
                tile[r] = i > size ? 0 : multiply(signed_field(digits[i]), powers[offset(i)%192]);
            }
            transform(tile, root, false);
            const Word phase = power(omega, x);
            Word twist = 1;
            for (std::size_t u = 0; u < rows; ++u) {
                work[u*cols+x] = multiply(tile[reverse[u]], twist);
                twist = multiply(twist, phase);
            }
        }
    }

    void middle() {
        const Word root = power(omega, rows), inv = power(back, rows);
        Array tile(cols);
        for (std::size_t u = 0; u < rows; ++u) {
            auto start = work.begin() + u*cols;
            std::copy_n(start, cols, tile.begin());
            transform(tile, root, false);
            for (auto& v : tile) v = multiply(v, v);
            transform(tile, inv, true);
            std::copy(tile.begin(), tile.end(), start);
        }
    }

    void backward(Word top_square) {
        const Word inv = power(back, cols);
        const Word wrapped = multiply(top_square % prime, powers[(2*q)%192]);
        Array tile(rows);
        for (std::size_t x = 0; x < cols; ++x) {
            const Word phase = power(back, x);
            Word twist = 1;
            for (std::size_t u = 0; u < rows; ++u) {
                tile[reverse[u]] = multiply(work[u*cols+x], twist);
                twist = multiply(twist, phase);
            }
            transform(tile, inv, true);
            for (std::size_t r = 0; r < rows; ++r) {
                const auto i = x + r*cols;
                Word value = multiply(tile[r], inverse[offset(i)%192]);
                // The square of the extra top digit is the only wrapped term.
                work[i] = i == 0 ? subtract(value, wrapped) : value;
            }
        }
    }

    Wide coefficient(std::size_t i, Digit factor) const {
        return factor*(Wide(lift(work[i+size])) - Wide(k)*lift(work[i]));
    }

    // Recreate the same boundary from either adjacent chunk, regardless of ties.
    Wide edge(std::size_t end, Digit factor) const {
        Wide h = 0;
        for (std::size_t i = end-6; i < end; ++i) {
            const unsigned bits = width(i);
            const Wide adjust = i+1 == end ? Wide(1) << (bits-1) : 0;
            h = (h + coefficient(i, factor) + adjust) >> bits;
        }
        return h;
    }

    bool carry(Word top_square, Digit factor, Digit* digits) const {
        const Wide high = factor*Wide(top_square) + edge(size, factor);
        Wide quotient = (high + k/2)/k;
        if (high + k/2 < quotient*k) --quotient;
        digits[size] = Digit(high - quotient*k);
        for (std::size_t first = 0; first < size; first += chunk) {
            Wide h = first ? edge(first, factor) : -quotient;
            const std::size_t end = first + chunk;
            for (std::size_t i = first; i < end; ++i) {
                const Wide value = coefficient(i, factor) + h;
                const unsigned bits = width(i);
                const Wide base = Wide(1) << bits;
                h = i+1 == end ? edge(end, factor) : (value + base/2) >> bits;
                const Wide digit = value - base*h;
                if (digit < -base/2-1 || digit > base/2+1) return false;
                digits[i] = Digit(digit);
            }
        }
        return true;
    }
};
}

// Scaled state V = 2^q x mod (1+k 2^q). Each step sends x to factor*x^2.
extern "C" int dense_tiles(std::size_t size, std::size_t q, Word k,
                           const Byte* factors, std::size_t count, Digit* digits) {
    if (!digits || !factors || !count || size < chunk || size > maximum ||
        (size & (size-1)) || q < 19*size || q > 199*size/10 ||
        !(k & 1) || k >= (Word(1)<<32)) return -1;
    for (std::size_t i = 0; i < count; ++i)
        if (factors[i] != 1 && factors[i] != 3) return -1;
    try {
        Plan plan(size, q, k);
        if (!plan.valid(digits)) return -2;
        // Commit the output only once all steps and range checks succeed.
        std::vector<Digit> state(digits, digits + size + 1);
        for (std::size_t step = 0; step < count; ++step) {
            const auto t = std::int64_t(state[size]);
            const auto square = Word(t*t);
            plan.forward(state.data());
            plan.middle();
            plan.backward(square);
            if (!plan.carry(square, factors[step], state.data())) return -3;
        }
        std::copy(state.begin(), state.end(), digits);
        return 0;
    } catch (const std::bad_alloc&) {
        return -4;
    }
}
