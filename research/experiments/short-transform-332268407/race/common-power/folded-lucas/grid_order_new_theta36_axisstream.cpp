// Stream admissible indices of A+iB using polynomial-basis cubic weights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <new>
#include <numeric>
#include <vector>

namespace {
using Field = std::uint32_t;
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Field field_size = 1u << 25;
constexpr Field modulus = field_size | 9;
constexpr Word wheel = 7'420'738'134'810;
constexpr unsigned primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
constexpr unsigned boundaries[] = {0, 5, 8, 10, 12};

Field multiply(Field a, Field b) {
    Field z = 0;
    while (b) {
        if (b & 1) z ^= a;
        a <<= 1;
        if (a & field_size) a ^= modulus;
        b >>= 1;
    }
    return z;
}

Wide selected(const Wide *words, Field mask) {
    Wide sum = 0;
    while (mask) {
        sum ^= words[__builtin_ctz(mask)];
        mask &= mask-1;
    }
    return sum;
}

struct Weights {
    std::array<Wide, 51> words;
    std::array<Wide, 256> low;
    using Carries = std::array<Wide, 8>;
    std::array<Carries, 256> middle;
    std::array<Carries, 512> high;

    Wide evaluate(Field x) const {
        const Field cube = multiply(multiply(x, x), x);
        return selected(words.data()+1, x) ^ selected(words.data()+26, cube);
    }

    // For each low-byte carry delta, f(h+delta)+f(h)+f(delta) is linear in h.
    template<std::size_t length>
    void prepare(std::array<Carries, length>& table, unsigned shift) {
        table[0].fill(0);
        for (Field bit = 1; bit < length; bit <<= 1) {
            const Field h = bit << shift;
            const Wide f = evaluate(h);
            for (unsigned k = 0; k < 8; ++k) {
                const Field delta = (2u << k)-1;
                const Wide change = evaluate(h ^ delta) ^ f ^ low[delta];
                for (Field j = 0; j < bit; ++j)
                    table[bit+j][k] = table[j][k] ^ change;
            }
        }
    }

    explicit Weights(const Field *parts) {
        for (Wide& word : words) {
            word = Wide(parts[0]) | (Wide(parts[1]) << 32) | (Wide(parts[2]) << 64);
            parts += 3;
        }
        for (Field j = 0; j < low.size(); ++j) low[j] = evaluate(j);
        prepare(middle, 8);
        prepare(high, 16);
    }
};

struct Wheel {
    std::array<std::vector<Word>, 4> table;
    std::array<Word, 3> reciprocal;
    Word size = 1;
    Word rank_multiplier;

    Wheel(Word origin, Word step) {
        for (unsigned group = 0; group < 4; ++group) {
            auto& partial = table[group];
            partial.push_back(0);
            for (unsigned k = boundaries[group]; k < boundaries[group+1]; ++k) {
                const Word p = primes[k];
                Word basis = wheel/p;
                while (basis % p != 1) basis += wheel/p;
                std::vector<Word> next;
                next.reserve(partial.size()*p);
                for (Word digit = 0; digit < p; ++digit) {
                    if ((origin % p + digit*(step % p)) % p == 0) continue;
                    for (Word value : partial) next.push_back((value+digit*basis) % wheel);
                }
                partial.swap(next);
            }
            size *= partial.size();
            if (group < 3) {
                // Prefix 0 has at most 2,310 values. Prefixes 1 and 2 exceed 2^16.
                const unsigned shift = group == 0 ? 64 : 80;
                const Wide numerator = Wide(1) << shift;
                assert(size > (numerator >> 64) && Wide(wheel)*size < numerator);
                reciprocal[group] = (numerator+size-1)/size;
            }
        }
        assert((Word(1) << 40) < size && size <= wheel);
        rank_multiplier = (Wide(1) << 100)/size;
    }

    Word rank(Wide input) const {
        // Dropping the low 32 input bits and rounding the reciprocal down
        // underestimate the quotient by less than 2^-8 + 2^-4.
        const Word q = ((input >> 32)*rank_multiplier) >> 68;
        const Word r = Word(input)-q*size;
        return r >= size ? r-size : r;
    }

    Word address(Word r) const {
        const Word q1 = (Wide(r)*reciprocal[0]) >> 64;
        const Word q2 = (Wide(r)*reciprocal[1]) >> 80;
        const Word q3 = (Wide(r)*reciprocal[2]) >> 80;
        Word sum = table[0][r-q1*table[0].size()] + table[1][q1-q2*table[1].size()]
                 + table[2][q2-q3*table[2].size()] + table[3][q3];
        if (sum >= 2*wheel) sum -= 2*wheel;
        return sum >= wheel ? sum-wheel : sum;
    }

    Word direct(Wide input) const {
        Word r = input % size;
        Word sum = 0;
        for (const auto& partial : table) {
            sum += partial[r % partial.size()];
            r /= partial.size();
        }
        return sum % wheel;
    }
};

struct Stream {
    Weights weights;
    Wheel allowed;

    Stream(Word origin, Word step, const Field *parts)
        : weights(parts), allowed(origin, step) {}

    void emit(Field first, Field stop, Word *out) const {
        for (Field h = first & ~Field(255); h < stop; h += 256) {
            const Field from = std::max(h, first)-h;
            const Field to = std::min(stop-h, Field(256));
            Weights::Carries change;
            for (unsigned k = 0; k < 8; ++k)
                change[k] = weights.middle[(h >> 8) & 255][k] ^ weights.high[h >> 16][k];
            Wide state = weights.words[0] ^ weights.evaluate(h);
            for (Field j = 1; j <= from; ++j) state ^= change[__builtin_ctz(j)];
            *out++ = allowed.address(allowed.rank(state ^ weights.low[from]));
            for (Field j = from+1; j < to; ++j) {
                state ^= change[__builtin_ctz(j)];
                *out++ = allowed.address(allowed.rank(state ^ weights.low[j]));
            }
        }
    }
};
} // namespace

// Seed layout is 51 triples of 32-bit words, least significant limb first.
extern "C" Stream *open_stream(Word origin, Word step, const Field *parts) {
    if (!parts || std::gcd(std::gcd(origin, step), wheel) != 1) return nullptr;
    try {
        return new Stream(origin, step, parts);
    } catch (const std::bad_alloc&) {
        return nullptr;
    }
}

extern "C" void close_stream(Stream *stream) {
    delete stream;
}

extern "C" Word stream_size(const Stream *stream) {
    return stream->allowed.size;
}

extern "C" int stream_fill(const Stream *stream, Field first, Field count, Word *out, int direct) {
    if (!stream || !out || !first || first >= field_size || count > field_size-first) return 0;
    if (!count) return 1;
    if (direct) {
        for (Field j = first; j < first+count; ++j) {
            Wide input = stream->weights.words[0] ^ stream->weights.evaluate(j);
            *out++ = stream->allowed.direct(input);
        }
    } else {
        stream->emit(first, first+count, out);
    }
    return 1;
}
