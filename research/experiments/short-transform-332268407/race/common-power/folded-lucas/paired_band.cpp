// One inverse power of two supplies both progressions for each trial prime.
// Input is two original survivor masks. Output is (tagged index, divisor).
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using Mask = std::vector<uint8_t>;
using Clock = std::chrono::steady_clock;

constexpr u32 length = 1u << 27;
constexpr u32 first = (1u << 30) + 1;
constexpr u32 exponent = 332192808;
constexpr u64 scale = 59604644775390625ULL;  // 5^24
constexpr u32 tag = 1u << 31;
constexpr unsigned lanes = 8;

struct Roots {
    u32 riesel;
    u32 proth;
};

struct Trial {
    u32 q;
    u32 negative_inverse;
    u32 power;
};

static_assert((exponent+32) >> 23 == 39);

static u32 negative_inverse(u32 q) {
    u32 x = q;  // q*q = 1 mod 8. Unsigned wrap is arithmetic mod 2^32.
    for (int i = 0; i < 4; ++i) x *= 2-q*x;
    return -x;
}

static u32 reduce(u64 x, const Trial& trial) {
    // For x < q*2^32, the exact division gives a result below 2q.
    u32 coefficient = u32(x) * trial.negative_inverse;
    return u32((x + u64(coefficient)*trial.q) >> 32);
}

static void powers(std::array<Trial, lanes>& batch) {
    for (auto& trial : batch) {
        trial.negative_inverse = negative_inverse(trial.q);
        trial.power = u32((1+u64(trial.negative_inverse & 127)*trial.q) >> 7);
    }
    // If power represents 2^-e, reduce(power²) represents 2^-(2e+32).
    // Adding 32 to e lets us read the binary expansion left to right.
    for (int bit = 22; bit >= 0; --bit) {
        bool halve = (exponent+32) >> bit & 1;
        for (auto& trial : batch) {
            u32 value = reduce(u64(trial.power)*trial.power, trial);
            if (halve) value = (value + (value & 1)*trial.q) >> 1;
            trial.power = value;
        }
    }
}

static std::array<u32, 125> corrections() {
    std::array<u32, 125> table{};
    for (u32 a = 1; a < table.size(); ++a) {
        if (a % 5 == 0) continue;
        u32 h = 0;
        while (((1ULL << 39)+h*a) % 125) ++h;
        table[a] = h;
    }
    return table;
}

static u32 divide_by_six(u32 r, u32 q) {
    // q is its own inverse modulo six.
    u32 h = (6-(r%6)*(q%6)%6)%6;
    return u32((r+u64(h)*q)/6);
}

static Roots paired(const Trial& trial, const std::array<u32, 125>& table) {
    const u32 q = trial.q;
    u32 x = trial.power;
    if (x >= q) x -= q;
    // (2^39/125)^8 with three Montgomery reductions and a final
    // multiplication by x has net exponent 312-224-32=56.
    u64 coefficient = ((1ULL << 39) + u64(table[q%125])*q) / 125 % q;
    for (int i = 0; i < 3; ++i) coefficient = reduce(coefficient*coefficient, trial);
    u32 y = reduce(coefficient*x, trial);
    if (y >= q) y -= q;
    u32 delta = u32((x+8ULL*q-first)%q);
    return {divide_by_six(delta, q), divide_by_six(q-1-y, q)};
}

static u32 forward(u32 e, u32 q) {
    u64 residue = 1;
    for (u32 bit = 1u << 28; bit; bit >>= 1) {
        residue = residue*residue % q;
        if (e & bit) residue = (2*residue) % q;
    }
    return u32(residue);
}

static void verify(u32 q, Roots points) {
    // Independent positive exponent tests every progression, even misses.
    const u64 x = forward(exponent, q);
    const u64 y = (scale%q)*forward(exponent-56, q)%q;
    if (points.riesel >= q || points.proth >= q ||
        x*(first+6ULL*points.riesel)%q != 1 ||
        y*(1+6ULL*points.proth)%q != q-1)
        throw std::runtime_error("noncanonical index or invalid divisor");
}

struct Record {
    u32 index;
    u32 divisor;
};
static_assert(sizeof(Record) == 8);

static Mask input_mask() {
    Mask result(length/8);
    if (!std::cin.read(reinterpret_cast<char*>(result.data()), result.size()))
        throw std::runtime_error("missing mask");
    return result;
}

static bool marked(const Mask& mask, u32 i) {
    return i < length && (mask[i/8] >> (i%8) & 1);
}

static std::vector<u32> bases(u32 limit) {
    std::vector<u32> primes;
    for (u32 p = 3; p*p < limit; p += 2) {
        bool prime = true;
        for (u32 j : primes) {
            if (j*j > p) break;
            if (p%j == 0) {
                prime = false;
                break;
            }
        }
        if (prime) primes.push_back(p);
    }
    return primes;
}

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("supply upper bit limit and fast or verify");
    const int bits = std::stoi(argv[1]);
    const std::string mode = argv[2];
    if (bits < 28 || bits > 30 || (mode != "fast" && mode != "verify"))
        throw std::invalid_argument("expected 28 to 30 and fast or verify");
    const u32 limit = 1u << bits;
    const bool check = mode == "verify";
    const Mask riesel = input_mask(), proth = input_mask();
    if (std::cin.peek() != EOF) throw std::runtime_error("excess input");
    const auto start = Clock::now();
    const auto table = corrections();
    const auto primes = bases(limit);
    std::vector<Record> records;
    records.reserve(2'500'000);
    std::array<Trial, lanes> batch{};
    u32 count = 0, used = 0, shared = 0;
    u64 sum = 0;

    auto flush = [&]() {
        if (used == 0) return;
        std::fill(batch.begin()+used, batch.end(), batch[0]);
        powers(batch);
        for (u32 i = 0; i < used; ++i) {
            const auto& trial = batch[i];
            const u32 q = trial.q;
            Roots points = paired(trial, table);
            if (check) verify(q, points);
            const bool r = marked(riesel, points.riesel);
            const bool p = marked(proth, points.proth);
            if (r) records.push_back({points.riesel, q});
            if (p) records.push_back({points.proth | tag, q});
            shared += r && p;
            sum += q;
        }
        count += used;
        used = 0;
    };

    constexpr u32 span = 1u << 17;
    std::vector<uint8_t> composite(span/2);
    for (u32 low = length; low < limit; low += span) {
        std::fill(composite.begin(), composite.end(), 0);
        for (u32 p : primes) {
            u32 entry = std::max(p*p, (low/p+1)*p);
            if (entry % 2 == 0) entry += p;
            for (u32 i = (entry-low)/2; i < span/2; i += p)
                composite[i] = 1;
        }
        for (u32 i = 0; i < span/2; ++i) {
            if (composite[i]) continue;
            batch[used++].q = low+2*i+1;
            if (used == lanes) flush();
        }
    }
    flush();
    const auto finish = Clock::now();
    std::cout.write(reinterpret_cast<const char*>(records.data()), records.size()*sizeof(Record));
    if (!std::cout) throw std::runtime_error("cannot emit records");
    std::cerr << count << " " << sum << " " << shared << " " << records.size() << " "
              << std::chrono::duration<double>(finish-start).count() << "\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << "\n";
    return 1;
}
