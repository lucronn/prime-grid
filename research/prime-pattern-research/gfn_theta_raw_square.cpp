// Exact small-square census for the shift-48 generalized Fermat interval.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <initializer_list>

using Word = std::uint64_t;
using Wide = __uint128_t;

constexpr Word low = 2468413344;
constexpr Word high = 2911999968;
constexpr Word length = Word{1} << 22;

bool prime(Word q) {
    for (Word i = 3; i * i <= q; i += 2)
        if (q % i == 0)
            return false;
    return q >= 3 && q % 2;
}

Word mul(Word x, Word y, Word modulus) {
    return Wide(x) * y % modulus;
}

Word power(Word x, Word exponent, Word modulus) {
    Word value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            value = mul(value, x, modulus);
        x = mul(x, x, modulus);
    }
    return value;
}

struct Step {
    Word factor, modulus, scaled;

    Step(Word y, Word m)
        : factor(y), modulus(m), scaled((Wide(y) << 64) / m) {}

    Word operator()(Word x) const {
        Word quotient = (Wide(x) * scaled) >> 64;
        Wide reduction = Wide(x) * factor - Wide(quotient) * modulus;
        if (reduction >= modulus)
            reduction -= modulus;
        return Word(reduction);
    }
};

bool direct(Word d, Word q, int shift, int a) {
    Word modulus = q * q;
    Word residue = (Wide(d) << shift) % modulus;
    for (int i = 0; i < a; ++i)
        residue = mul(residue, residue, modulus);
    return residue == modulus - 1;
}

template<typename Visit>
void roots(Word q, int shift, int a, Visit visit) {
    Word L = Word{1} << a;
    Word modulus = q * q;
    assert((q - 1) % (2 * L) == 0);
    Word k = (q - 1) / (2 * L);
    Word base = 2;
    while (power(base, (q - 1) / 2, q) != q - 1)
        ++base;
    Word generator = power(base, k * q, modulus);
    assert(power(generator, L, modulus) == modulus - 1);
    Word scale = power(modulus / 2 + 1, shift, modulus);
    Word start = mul(generator, scale, modulus);
    Step step(mul(generator, generator, modulus), modulus);
    for (Word edge : {Word{0}, Word{1}, modulus / 2, modulus - 2, modulus - 1})
        assert(step(edge) == mul(edge, step.factor, modulus));

    Word x = start;
    for (Word j = 0; j < L / 2; ++j) {
        if ((j & 65535) == 0 || j == L / 2 - 1) {
            assert(direct(x, q, shift, a));
            assert(step(x) == mul(x, step.factor, modulus));
        }
        visit(x, false);
        visit(modulus - x, true);
        x = step(x);
    }
    assert(x == modulus - start);
}

bool eligible(Word d) {
    return d % 2 && d % 3;
}

void controls() {
    int fixtures = 0, tests = 0, positives = 0, missed = 0;
    constexpr int limit = 173;
    for (int a = 1; a <= 6; ++a) {
        for (Word q = 3; q <= limit; q += 2) {
            if (!prime(q) || (q - 1) % (2 << a))
                continue;
            for (int shift : {0, 5, 48}) {
                bool seen[limit * limit] = {};
                roots(q, shift, a, [&](Word d, bool negative) {
                    assert(d < q * q && !seen[d]);
                    seen[d] = true;
                    missed += negative && eligible(d);
                });
                ++fixtures;
                for (Word d = 0; d < q * q; ++d) {
                    assert(seen[d] == direct(d, q, shift, a));
                    ++tests;
                    positives += seen[d];
                }
            }
        }
    }
    assert(missed > 0);
    std::printf("fixtures=%d residues=%d roots=%d omitted_eligible=%d\n",
                fixtures, tests, positives, missed);
}

int main() {
    controls();
    static_assert(low % 6 == 0 && high % 6 == 0);
    int columns = 0, hits = 0, all_hits = 0;
    Word checked = 0;
    double forecast = 0;
    for (Word q = 2 * length + 1; q < (Word{1} << 32); q += 2 * length) {
        if (!prime(q))
            continue;
        assert(q * q > high);
        ++columns;
        forecast += double((high - low) / 3) * length / (q * q);
        roots(q, 48, 22, [&](Word d, bool) {
            ++checked;
            if (d < low || d > high)
                return;
            ++all_hits;
            assert(direct(d, q, 48, 22));
            if (eligible(d)) {
                ++hits;
                std::printf("D=%llu q=%llu\n", (unsigned long long)d,
                            (unsigned long long)q);
            }
        });
    }
    assert(columns == 44 && checked == columns * length);
    std::printf("columns=%d roots=%llu admissible=%llu all_hits=%d hits=%d "
                "uniform_offset_forecast=%.10g\n",
                columns, (unsigned long long)checked,
                (unsigned long long)((high - low) / 3), all_hits, hits, forecast);
}
