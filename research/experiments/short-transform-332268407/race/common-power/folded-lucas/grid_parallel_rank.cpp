// Compare full Proth chains with a simultaneous square pass on a 1024 x 1024 grid.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = __uint128_t;
using Flags = std::vector<std::uint8_t>;
constexpr unsigned exponent = 30;
constexpr unsigned side = 1024;
constexpr unsigned count = side * side;
constexpr Word first = (Word{1} << exponent) + 1;
constexpr Word stride = Word{6} << exponent;
constexpr Word label(unsigned i) { return first + stride * i; }
constexpr Word multiplier(unsigned i) { return 6 * i + 1; }
static_assert(multiplier(count - 1) < (Word{1} << exponent));
static_assert(first % 24 == 17 && stride % 24 == 0);

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

double seconds() {
    return static_cast<double>(std::clock()) / CLOCKS_PER_SEC;
}

Word multiply(Word x, Word y, Word modulus) {
    return static_cast<Word>((static_cast<Wide>(x) * y) % modulus);
}

Word power(Word base, Word positive_exponent, Word modulus) {
    Word residue = base;
    for (Word bit = std::bit_floor(positive_exponent) >> 1; bit; bit >>= 1) {
        residue = multiply(residue, residue, modulus);
        if (positive_exponent & bit) residue = multiply(residue, base, modulus);
    }
    return residue;
}

// Independent oracle. Sieve the progression positions, generating the sieving
// primes one small segment at a time. No modular powers enter this calculation.
Word inverse_stride(Word p) {
    std::int64_t a = p, b = stride % p;
    std::int64_t u = 0, v = 1;
    while (b) {
        auto q = a / b;
        auto r = a - q * b;
        auto next = u - q * v;
        a = b;
        b = r;
        u = v;
        v = next;
    }
    require(a == 1, "noninvertible stride");
    return u < 0 ? u + static_cast<std::int64_t>(p) : u;
}

std::vector<Word> odd_primes(Word limit) {
    std::vector<Word> base_primes;
    for (Word p = 3; p <= limit; p += 2) {
        if (std::none_of(base_primes.begin(), base_primes.end(),
                         [p](Word r) { return p % r == 0; })) {
            base_primes.push_back(p);
        }
    }
    return base_primes;
}

Flags sieve(std::vector<unsigned>& survivors) {
    Word limit = static_cast<Word>(std::sqrt(label(count - 1)));
    require(limit * limit <= label(count - 1) &&
            (limit + 1) * (limit + 1) > label(count - 1), "square-root bound");
    require(first > limit, "must not cross out the prime itself");
    auto base_primes = odd_primes(static_cast<Word>(std::sqrt(limit)));
    constexpr Word segment = 1 << 18;
    Flags alive(count, 1), is_prime(segment);
    unsigned used = 0;
    for (Word low = 5; low <= limit; low += 2 * segment) {
        Word high = std::min(limit + 1, low + 2 * segment);
        std::fill(is_prime.begin(), is_prime.end(), 1);
        for (Word p : base_primes) {
            if (p * p >= high) break;
            Word start = std::max(p * p, ((low + p - 1) / p) * p);
            if (start % 2 == 0) start += p;
            for (Word j = start; j < high; j += 2 * p) {
                is_prime[(j - low) / 2] = 0;
            }
        }
        for (Word p = low; p < high; p += 2) {
            if (!is_prime[(p - low) / 2]) continue;
            ++used;
            Word root = ((p - first % p) * inverse_stride(p)) % p;
            require((first + stride * root) % p == 0, "invalid sieve position");
            for (Word j = root; j < count; j += p) alive[j] = 0;
            if (p == 251) {
                for (unsigned i = 0; i < count; ++i) {
                    if (alive[i]) survivors.push_back(i);
                }
            }
        }
    }
    require(survivors.size() >= count / 4, "insufficient screened positions");
    std::cout << "Sieve limit, primes used from 5, survivors through 251: "
              << limit << ' ' << used << ' ' << survivors.size() << '\n';
    return alive;
}

// Map a visual row and column to the original label index.
unsigned straight(unsigned row, unsigned col) { return side * row + col; }
unsigned diagonal(unsigned row, unsigned col) {
    return straight(row, (row + col) % side);
}
constexpr auto spread = [] {
    std::array<unsigned, side> table{};
    for (unsigned i = 0; i < side; ++i) {
        for (unsigned b = 0; b < 10; ++b) {
            table[i] |= ((i >> b) & 1U) << (2 * b);
        }
    }
    return table;
}();
unsigned interleaved(unsigned row, unsigned col) {
    return 2 * spread[row] + spread[col];
}

template<unsigned width, class Values, class Index>
unsigned plane_rank(const Values& values, unsigned bit, Index index) {
    std::array<std::bitset<width>, width> rows{};
    for (unsigned r = 0; r < width; ++r) {
        for (unsigned c = 0; c < width; ++c) {
            rows[r][c] = (values[index(r, c)] >> bit) & 1U;
        }
    }
    unsigned rank = 0;
    for (unsigned c = 0; c < width; ++c) {
        unsigned pivot = rank;
        while (pivot < width && !rows[pivot][c]) ++pivot;
        if (pivot == width) continue;
        std::swap(rows[pivot], rows[rank]);
        for (unsigned r = rank + 1; r < width; ++r) {
            if (rows[r][c]) rows[r] ^= rows[rank];
        }
        ++rank;
    }
    return rank;
}

template<class Values>
std::array<unsigned, 4> ranks(const Values& values, unsigned bit,
                              const std::vector<unsigned>& survivors) {
    auto packed = [&survivors](unsigned r, unsigned c) {
        return survivors[(side / 2) * r + c];
    };
    return {plane_rank<side>(values, bit, straight),
            plane_rank<side>(values, bit, diagonal),
            plane_rank<side>(values, bit, interleaved),
            plane_rank<side / 2>(values, bit, packed)};
}

template<class Values>
void walsh(const Values& values) {
    // Unnormalized signed Walsh transform of the parity plane.
    std::vector<std::int32_t> spectrum(count);
    for (unsigned i = 0; i < count; ++i) spectrum[i] = (values[i] & 1U) ? -1 : 1;
    for (unsigned half = 1; half < count; half *= 2) {
        for (unsigned j = 0; j < count; j += 2 * half) {
            for (unsigned i = j; i < j + half; ++i) {
                auto a = spectrum[i], b = spectrum[i + half];
                spectrum[i] = a + b;
                spectrum[i + half] = a - b;
            }
        }
    }
    Word norm = 0;
    unsigned nonzero = 0;
    for (auto& x : spectrum) {
        x = std::abs(x);
        nonzero += x != 0;
        norm += Word(x) * x;
    }
    require(norm == Word(count) * count, "Walsh energy");
    std::nth_element(spectrum.begin(), spectrum.begin() + 64, spectrum.end(),
                     std::greater<>());
    Word top = 0;
    for (unsigned i = 0; i < 64; ++i) top += Word(spectrum[i]) * spectrum[i];
    std::cout << "  Walsh nonzero, top 64 energy numerator: " << nonzero << ' ' << top;
}

void print_ranks(const std::array<unsigned, 4>& row) {
    for (unsigned rank : row) std::cout << ' ' << rank;
}

// A sparse certifying base at prize width gives two exact low-word checkpoints.
// Here X = 2^m, n = 1 + hX and a^32 = AX. A fits into 73 bits.
constexpr unsigned prize_exponent = 332192810;
constexpr unsigned offset = ((prize_exponent + 31) / 32) * 32 - prize_exponent;
constexpr Wide scale = Wide{1853020188851841} << offset; // 3^32 times 2^offset
static_assert(offset == 22);

std::vector<unsigned> prize_survivors() {
    Flags alive(count, 1);
    for (Word p : odd_primes(251)) {
        if (p == 3) continue;
        Word x = power(2, prize_exponent, p);
        Word root = 0;
        while ((1 + x * (6 * root + 1)) % p) ++root;
        require(root < p, "prize screen root");
        for (Word j = root; j < count; j += p) alive[j] = 0;
    }
    std::vector<unsigned> survivors;
    for (unsigned i = 0; i < count; ++i) {
        if (alive[i]) survivors.push_back(i);
    }
    require(survivors.size() >= count / 4, "prize screen size");
    return survivors;
}

void prize_checks(std::vector<Word>& fifth, std::vector<Word>& sixth) {
    const double start = seconds();
    auto survivors = prize_survivors();
    const Word low_scale = static_cast<Word>(scale);
    std::cout << "Prize-size survivors through 251: " << survivors.size() << '\n';
    for (unsigned i = 0; i < count; ++i) {
        Word h = multiplier(i);
        Word square = h * h;
        // y_5 = (n*z5 - A) / h, 1 <= z5 <= h.
        Word z5 = h == 1 ? 1 : static_cast<Word>(scale % h);
        // y_6 = (n*z6 + A^2) / h^2, 0 <= z6 < h^2.
        // Here -1/n is X*h - 1 modulo h^2.
        Word x = h == 1 ? 0 : power(2, prize_exponent, h);
        Word negative_inverse = x == 0 ? square - 1 : x * h - 1;
        Word reduced = static_cast<Word>(scale % square);
        Word z6 = multiply(multiply(reduced, reduced, square), negative_inverse, square);
        // Unsigned overflow implements arithmetic modulo 2^64, where n = 1.
        Word inverse = 1;
        for (unsigned j = 0; j < 6; ++j) inverse *= 2 - h * inverse;
        require(h * inverse == 1 && z5 > 0, "low-word inverse or representative");
        fifth[i] = (z5 - low_scale) * inverse;
        sixth[i] = (z6 + low_scale * low_scale) * inverse * inverse;
    }
    std::cout << "Prize screen and low-word generation CPU seconds: "
              << seconds() - start << '\n';
    for (auto values : {&fifth, &sixth}) {
        std::cout << "Prize t=" << (values == &fifth ? 5 : 6);
        print_ranks(ranks(*values, 0, survivors));
        print_ranks(ranks(*values, 50, survivors));
        walsh(*values);
        Word check = 0;
        for (unsigned i = 0; i < count; ++i) check += (i + 1) * (*values)[i];
        std::cout << "  weighted checksum: " << check << '\n';
    }
}
}  // namespace

int main() {
    const double start = seconds();
    std::vector<unsigned> survivors;
    auto oracle = sieve(survivors);
    const double sieve_time = seconds() - start;
    unsigned prime_count = std::accumulate(oracle.begin(), oracle.end(), 0U);
    std::cout << "Range, primes: " << first << ' ' << label(count - 1)
              << ' ' << prime_count << '\n';

    std::vector<Word> ordinary(count);
    double mark = seconds();
    for (unsigned i = 0; i < count; ++i) {
        Word n = label(i);
        ordinary[i] = power(3, (n - 1) / 2, n);
    }
    const double ordinary_time = seconds() - mark;
    for (unsigned i = 0; i < count; ++i) {
        require((ordinary[i] == label(i) - 1) == bool(oracle[i]), "Proth vs sieve");
    }
    unsigned screened_count = 0;
    mark = seconds();
    for (unsigned i : survivors) {
        Word n = label(i);
        screened_count += power(3, (n - 1) / 2, n) == n - 1;
    }
    const double screened_time = seconds() - mark;
    require(screened_count == prime_count, "screened count");

    std::vector<Word> state(count, 3);
    std::array<unsigned, 4> minimum{side, side, side, side / 2};
    double sweep_time = 0;
    std::cout << "t, parity ranks (straight, diagonal, interleaved, packed)"
              << " then optional bit-50 ranks and Walsh counts\n";
    for (unsigned t = 0; t < exponent; ++t) {
        if (t) {
            mark = seconds();
            for (unsigned i = 0; i < count; ++i) {
                state[i] = multiply(state[i], state[i], label(i));
            }
            sweep_time += seconds() - mark;
        }
        auto low = ranks(state, 0, survivors);
        if (t >= 6) {
            for (unsigned j = 0; j < low.size(); ++j) minimum[j] = std::min(minimum[j], low[j]);
        }
        std::cout << t;
        print_ranks(low);
        if (t == 4 || t == 5 || t == 6 || t == 7 || t == 14 || t == 21 || t == 29) {
            print_ranks(ranks(state, 50, survivors));
            walsh(state);
        }
        std::cout << '\n';
    }
    mark = seconds();
    for (unsigned i = 0; i < count; ++i) {
        state[i] = power(state[i], multiplier(i), label(i));
    }
    const double finish_time = seconds() - mark;
    require(ordinary == state, "final residue mismatch");
    // Control for moving the same number of squarings to the front without
    // processing several labels together.
    mark = seconds();
    for (unsigned i = 0; i < count; ++i) {
        Word n = label(i);
        Word root = power(3, Word{1} << (exponent - 1), n);
        state[i] = power(root, multiplier(i), n);
    }
    const double local_time = seconds() - mark;
    require(ordinary == state, "reordered per-label mismatch");
    std::cout << "Minimum parity ranks, t=6..29:";
    print_ranks(minimum);
    std::cout << "\nPrime mask:";
    print_ranks(ranks(oracle, 0, survivors));
    walsh(oracle);
    std::cout << "\nCPU seconds sieve, direct, screened direct, local reordered, sweep, finish: "
              << std::fixed << std::setprecision(6) << sieve_time << ' ' << ordinary_time
              << ' ' << screened_time << ' ' << local_time << ' ' << sweep_time
              << ' ' << finish_time << '\n';
    prize_checks(ordinary, state);
    std::cout << "Total CPU seconds: " << seconds() - start << '\n';
}
