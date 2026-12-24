// Direct integer carry loops. Input rows hold S, T and one odd midpoint draw.
#include <cstdint>
#include <limits>

using Word = std::int32_t;
using Wide = std::int64_t;
using Low = std::uint32_t;

struct Bank {
    Word q[17];
    Word first[6][12];
    Word radix[6];
    Word exit[12][6];
    Word projection[12];
    Word emission[6][3];
    Word scalar[4];
};
static_assert(sizeof(Bank) == 201 * sizeof(Word));
static_assert(std::numeric_limits<Word>::digits == 31);

static inline Word mont(Wide value, Word q) {
    const Word low = Word(Low(value) * Low(2 - q));
    return Word((value >> 32) - ((Wide(low) * q) >> 32));
}

static inline Word center(Word value, Word q) {
    if (value > q / 2) return value - q;
    if (value < -(q / 2)) return value + q;
    return value;
}

template<int N>
static inline Wide dot(const Word* x, const Word* coefficients) {
    Wide sum = 0;
    for (int i = 0; i < N; ++i) sum += Wide(x[i]) * coefficients[i];
    return sum;
}

extern "C" void narrow(const Bank& b, const Word* input, Word* output, int n) {
    Word last[6] = {};
    Word prior_h = 0;
    // Seed the previous carry from the last two rows before crossing the seam.
    for (int i = -2; i < n; ++i) {
        const Word* x = input + 18 * (i < 0 ? i + n : i);
        Word v[6];
        Low sum = 0;
        for (int j = 0; j < 6; ++j) {
            const Word q = b.q[11 + j];
            const Word p = mont(dot<11>(x, b.first[j]), q);
            const Word incoming = i == 0 ? -last[j] : last[j];
            v[j] = center(mont(Wide(b.radix[j]) * p - incoming + x[11 + j], q), q);
            sum += Low(v[j]);
            last[j] = p;
        }
        if (i == -2) continue;
        const Word alpha = Word((sum + 16384) & 32767) - 16384;
        const Wide low = dot<6>(v, b.projection) + (Wide(x[17]) << 34);
        const Word h = alpha * b.scalar[0] +
                       Word((Wide(alpha) * b.scalar[1] + (low >> 16)) >> 32);
        const Word previous = i == 0 ? -prior_h : prior_h;
        prior_h = h;
        if (i < 0) continue;

        Word words[6];
        Low total = 0;
        for (int j = 0; j < 6; ++j) {
            const Word terms[3] = {v[j], h, previous};
            const Word q = b.q[11 + j];
            words[j] = center(mont(dot<3>(terms, b.emission[j]), q), q);
            total += Low(words[j]);
            output[11 + j] = words[j];
        }
        words[0] -= (Word((total + 4) & 7) - 4) * b.q[11];
        for (int j = 0; j < 11; ++j)
            output[j] = mont(dot<6>(words, b.exit[j]), b.q[j]);
        output += 17;
    }
}

extern "C" void coset(const Bank& b, const Word* input, Word* output, int n) {
    Word last[5] = {};
    Word prior_h = 0;
    for (int i = -1; i < n; ++i) {
        const Word* x = input + 18 * (i < 0 ? i + n : i);
        const Wide projected = dot<12>(x, b.projection);
        const Word h = Word(((projected >> 32) + (x[17] << 9)) >> 23);
        const Word residual = Word(Low(projected >> 25) - (Low(h) << 30));
        const Word previous = i == 0 ? -prior_h : prior_h;
        prior_h = h;
        Word words[6];
        for (int j = 0; j < 5; ++j) {
            const Word q = b.q[12 + j];
            const Wide numerator = dot<12>(x, b.first[j]) + Wide(h) * b.emission[j][0];
            const Word p = mont(numerator, q);
            const Word incoming = i == 0 ? -last[j] : last[j];
            words[j] = mont(x[12 + j] - Wide(b.radix[j]) * p + incoming, q);
            last[j] = p;
        }
        if (i < 0) continue;
        const Word r = previous - b.scalar[0] * h;
        const Word groups = ((words[0] + words[1]) >> 7) +
                            37 * ((words[2] + words[3] + words[4]) >> 13);
        const Word offset = groups + b.scalar[1] * r;
        const Word high = Word((Wide(residual) * b.scalar[2]) >> 32);
        words[5] = r + b.scalar[3] * ((high - (offset >> 9) + 2048) >> 12);
        for (int j = 0; j < 5; ++j) output[12 + j] = words[j];
        for (int j = 0; j < 12; ++j)
            output[j] = mont(dot<6>(words, b.exit[j]), b.q[j]);
        output += 17;
    }
}
