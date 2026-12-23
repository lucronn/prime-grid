// Direct row powers and column inverses. The input is the 32-bit live mask,
// transposed into columns by the companion Python verifier.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

#ifdef NDEBUG
#error Keep arithmetic checks enabled
#endif

using Word = std::uint64_t;
using Wide = __uint128_t;
constexpr unsigned rows = 2675, columns = 3000;
constexpr unsigned words = (rows+63)/64;
using Mask = std::array<Word, words>;
using Grid = std::array<Mask, columns>;

template<class T>
void read(T& object) {
    assert(std::fread(&object, sizeof object, 1, stdin) == 1);
}

struct Field {
    Word r, inverse, one, square;

    explicit Field(Word prime): r(prime) {
        assert(r > (Word(1)<<32) && r < (Word(1)<<40));
        assert((r-1) % (1<<23) == 0);
        Word inv = 1;
        for (int i = 0; i < 6; ++i) inv *= 2-r*inv;
        assert(inv*r == 1);
        inverse = -inv;
        one = (Wide(1)<<64) % r;
        square = Wide(one)*one % r;
    }

    // All operands below 2^40, so the unreduced sum fits in 105 bits.
    Word mul(Word a, Word b) const {
        Wide product = Wide(a)*b;
        Word scale = Word(product)*inverse;
        Word q = (product + Wide(scale)*r) >> 64;
        return q < r ? q : q-r;
    }

    Word power(Word a, Word exponent) const {
        Word result = one;
        while (exponent) {
            if (exponent & 1) result = mul(result, a);
            exponent >>= 1;
            a = mul(a, a);
        }
        return result;
    }

    Word direct(Word base) const {
        assert(base && base < r);
        Word value = mul(base, square);
        for (unsigned i = 0; i < 21; ++i) value = mul(value, value);
        return value;
    }

    bool positive(Word value) const {
        Word sign = power(value, (r-1)>>23);
        assert(sign == one || sign == r-one);
        return sign == one;
    }
};

struct Census {
    std::array<Wide, rows> x;
    std::array<Word, columns> y;
    Grid initial, live;
    Mask odd{};
    std::array<bool, columns> y_odd;
    std::vector<unsigned> strikes;

    Census() {
        read(x);
        read(y);
        read(initial);
        live = initial;
        for (unsigned i = 0; i < rows; ++i) {
            assert(Word(x[i]) != 0);
            if (__builtin_ctzll(Word(x[i])) % 2) odd[i/64] |= Word(1)<<(i%64);
        }
        for (unsigned j = 0; j < columns; ++j) {
            assert(y[j] != 0);
            y_odd[j] = __builtin_ctzll(y[j]) % 2;
        }
    }

    void scan(const Field& f) {
        std::array<Word, rows> powers;
        std::array<int, 8192> head;
        std::array<int, rows> next;
        head.fill(-1);
        Mask positive{};
        for (unsigned i = 0; i < rows; ++i) {
            Word value = f.direct(x[i] % f.r);
            powers[i] = value;
            unsigned bucket = value % head.size();
            next[i] = head[bucket];
            head[bucket] = i;
            if (f.positive(value)) positive[i/64] |= Word(1)<<(i%64);
        }

        // One batch inverse recovers every 1/y^N, without reusing any
        // intermediate powers between different row or column bases.
        std::array<Word, columns> y_power;
        std::array<Word, columns+1> prefix;
        prefix[0] = f.one;
        for (unsigned j = 0; j < columns; ++j) {
            y_power[j] = f.direct(y[j]);
            prefix[j+1] = f.mul(prefix[j], y_power[j]);
        }
        Word inverse = f.power(prefix.back(), f.r-2);
        bool require_positive = ((f.r-1)>>23) % 2 == 0;
        unsigned total = 0, twice = 0;
        strikes.clear();
        for (int j = columns-1; j >= 0; --j) {
            Word flip = f.positive(y_power[j]) == require_positive ? 0 : ~Word(0);
            Word parity = y_odd[j] ? ~Word(0) : 0;
            for (unsigned k = 0; k < words; ++k) {
                Word allowed = live[j][k] & (positive[k] ^ flip);
                total += __builtin_popcountll(allowed);
                twice += __builtin_popcountll(allowed & (odd[k] ^ parity));
            }
            Word wanted = f.r - f.mul(inverse, prefix[j]);
            inverse = f.mul(inverse, y_power[j]);
            for (int i = head[wanted % head.size()]; i >= 0; i = next[i]) {
                if (powers[i] != wanted) continue;
                Word bit = Word(1) << (i % 64);
                if (!(initial[j][i/64] & bit)) continue;
                assert((positive[i/64] ^ flip) & bit);
                live[j][i/64] &= ~bit;
                strikes.push_back(i*columns+j);
            }
        }
        assert(inverse == f.one && total >= twice);
        const unsigned record[] = {total-twice, twice, unsigned(strikes.size())};
        assert(std::fwrite(record, sizeof(unsigned), 3, stdout) == 3);
        if (!strikes.empty())
            assert(std::fwrite(strikes.data(), sizeof(unsigned), strikes.size(), stdout) == strikes.size());
    }
};

int main() {
    static_assert(sizeof(unsigned) == 4 && sizeof(Grid) == 336*columns);
    static Census census;
    unsigned count;
    read(count);
    std::clock_t start = std::clock();
    for (unsigned i = 0; i < count; ++i) {
        Word r;
        read(r);
        census.scan(Field(r));
    }
    assert(std::getchar() == EOF);
    std::fprintf(stderr, "Direct power census CPU %.6f s\n",
                 double(std::clock()-start)/CLOCKS_PER_SEC);
    assert(std::fwrite(&census.live, sizeof(Grid), 1, stdout) == 1);
}
