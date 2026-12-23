// First strike of one arithmetic progression, from already reduced coefficients.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

using Word = std::uint64_t;
using Signed = std::int64_t;
using Wide = unsigned __int128;

struct Trial {
    Word prime, slope, origin;
};
static_assert(sizeof(Trial) == 3*sizeof(Word));

// Width-one specialization of rowjump.small_values. Only existence is needed.
static bool touches(Word count, Word p, Word a, Word b) {
    while (a) {
        if (2*a > p) {
            b = (b + Wide(count-1)*a) % p;
            a = p-a;
        }
        if (!b) return true;
        count = (b + Wide(count-1)*a) / p;
        if (!count) return false;
        const Word offset = (p-b) % a;
        const Word slope = p % a;
        b = offset ? a-offset : 0;
        p = a;
        a = slope ? a-slope : 0;
    }
    return b == 0;
}

struct Euclid {
    Word previous, current, limit;
    Signed first, second;

    void start(const Trial& trial, Word threshold) {
        previous = trial.prime;
        current = trial.slope;
        limit = threshold;
        first = 0;
        second = 1;
    }

    void advance() {
        const Word q = previous/current;
        const Word r = previous - q*current;
        const Signed coefficient = first - Signed(q)*second;
        previous = current;
        current = r;
        first = second;
        second = coefficient;
    }
};

// For coefficient <= 2^44, the floating quotient is at most one unit off.
// The low product differences recover the exact signed remainder since p < 2^62.
static Word reduced_product(Word coefficient, Word target, Word p) {
    const Word q = Word((double(coefficient)*double(target))/double(p));
    const Word r = coefficient*target - q*p;
    if (r >> 63) return r+p;
    return r >= p ? r-p : r;
}

template<bool partial>
static Word finish(Euclid state, const Trial& trial, Word length) {
    if (!trial.slope) return trial.origin ? length : 0;
    while (state.current > state.limit) state.advance();
    const Word p = trial.prime;
    const Word coefficient = state.second < 0 ? -state.second : state.second;
    const Word target = state.second < 0 ? trial.origin : p-trial.origin;
    if (!partial) {
        const Word index = Wide(coefficient)*target % p;
        return std::min(index, length);
    }
    const Word residue = reduced_product(coefficient, target, p);
    if (state.current == 1) return std::min(residue, length);
    const Word index = residue / state.current;
    return index < length && index*state.current == residue ? index : length;
}

template<bool search, bool partial>
static void scalar(const Trial* input, Word* output, std::size_t size, Word length) {
    for (std::size_t i = 0; i < size; ++i) {
        const Trial& trial = input[i];
        if (search && length < trial.prime && trial.slope &&
            !touches(length, trial.prime, trial.slope, trial.origin)) {
            output[i] = length;
            continue;
        }
        Euclid state;
        state.start(trial, partial ? std::max(Word(1), trial.prime/length) : 1);
        output[i] = finish<partial>(state, trial, length);
    }
}

template<std::size_t lanes, bool partial>
static void interleaved(const Trial* input, Word* output, std::size_t size, Word length) {
    std::size_t i = 0;
    for (; i+lanes <= size; i += lanes) {
        std::array<Euclid, lanes> states;
        for (std::size_t j = 0; j < lanes; ++j) {
            const Trial& trial = input[i+j];
            states[j].start(trial, partial ? std::max(Word(1), trial.prime/length) : 1);
        }
        for (;;) {
            bool active = true;
            for (const auto& state : states) active &= state.current > state.limit;
            if (!active) break;
            for (auto& state : states) state.advance();
        }
        for (std::size_t j = 0; j < lanes; ++j) {
            output[i+j] = finish<partial>(states[j], input[i+j], length);
        }
    }
    scalar<false, partial>(input+i, output+i, size-i, length);
}

// The sentinel length means no strike. A vanishing slope and origin strike
// every index, represented by first=0 and a stride of one instead of p.
extern "C" void axispass(unsigned method, const Trial* input, Word* output,
                         std::size_t size, Word length) {
    switch (method) {
        case 0: return scalar<true, false>(input, output, size, length);
        case 1: return scalar<false, false>(input, output, size, length);
        case 2: return scalar<false, true>(input, output, size, length);
        case 3: return interleaved<4, false>(input, output, size, length);
        case 4: return interleaved<8, false>(input, output, size, length);
        case 5: return interleaved<4, true>(input, output, size, length);
        case 6: return interleaved<8, true>(input, output, size, length);
    }
}
