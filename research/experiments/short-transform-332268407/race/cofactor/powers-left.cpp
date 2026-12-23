// Exhaust the prime-power exceptions to an ordinary P-1 smoothness filter.
#define main interval_entry
#include "factor_interval_montgomery.cpp"
#undef main
#include <numeric>

// For each prime r <= bound, visit the multiples of the first r^a > bound.
// Distinct such powers are coprime, so below bound^2 the lists are disjoint.
template<class Visit>
static void enumerate(Word bound, Word first, Word last, Visit visit) {
    if (!first || first > last || last >= bound * bound)
        throw std::invalid_argument("invalid multiplier interval");
    std::vector<bool> composite(bound + 1);
    for (Word r = 2; r <= bound && r*r <= last; ++r) {
        if (composite[r]) continue;
        for (Word i = r*r; i <= bound; i += r) composite[i] = true;
        Word power = r;
        unsigned exponent = 1;
        while (power <= bound) {
            power *= r;
            ++exponent;
        }
        const Word start = ((first - 1) / power + 1) * power;
        for (Word k = start; k <= last; k += power)
            visit(k, exponent);
    }
}

static unsigned check_small() {
    unsigned checked = 0;
    for (Word bound = 2; bound <= 42; ++bound) {
        Word smooth = 1;
        for (Word r = 2; r <= bound; ++r) smooth = std::lcm(smooth, r);
        std::vector<unsigned> seen(bound * bound);
        enumerate(bound, 1, seen.size() - 1, [&](Word k, unsigned) { ++seen[k]; });
        for (Word k = 1; k < seen.size(); ++k) {
            // A small prime surviving division by gcd(k, lcm(1..bound))
            // is precisely a prime present with excessive multiplicity.
            const Word residual = k / std::gcd(k, smooth);
            if (seen[k] != unsigned(std::gcd(residual, smooth) > 1))
                throw std::runtime_error("small power coverage mismatch");
            ++checked;
        }
    }
    // A known divisor of M335099477 in the same 68-bit band.
    constexpr uint32_t p = 335099477;
    const Wide divisor = Wide(2) * p * 270163996152ULL + 1;
    std::array<Wide, lanes> q{}, x{};
    q.fill(divisor);
    Powers(p).compute(q, x);
    for (Wide residue : x)
        if (residue != 1 && residue != divisor + 1)
            throw std::runtime_error("failed known 68-bit control");
    return checked;
}

int main() {
    constexpr uint32_t p = 1000000007;
    constexpr Word bound = 11000000;
    constexpr Word stride = 2 * p;
    constexpr Word first = ((Wide(1) << 67) - 2) / stride + 1;
    constexpr Word last = ((Wide(1) << 68) - 2) / stride;
    const unsigned controls = check_small();
    const auto start = std::chrono::steady_clock::now();
    const Powers powers(p);
    std::array<Wide, lanes> q{}, x{};
    std::array<Word, 64> counts{};
    std::vector<Wide> factors;
    unsigned used = 0;
    Word tested = 0;
    Wide sum = 0;
    auto check_batch = [&] {
        for (unsigned i = used; i < lanes; ++i) q[i] = q[0];
        powers.compute(q, x);
        for (unsigned i = 0; i < used; ++i)
            if (x[i] == 1 || x[i] == q[i] + 1) factors.push_back(q[i]);
        tested += used;
        used = 0;
    };
    // Test every exceptional multiplier, even when q is obviously composite.
    enumerate(bound, first, last, [&](Word k, unsigned exponent) {
        ++counts[exponent];
        sum += k;
        q[used++] = Wide(stride) * k + 1;
        if (used == lanes) check_batch();
    });
    if (used) check_batch();
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    std::printf("{\"p\":%u,\"b1\":%" PRIu64 ",\"first_k\":%" PRIu64 ",\"last_k\":%" PRIu64,
                p, bound, first, last);
    std::printf(",\"small_controls\":%u,\"powmod_count\":%" PRIu64
                ",\"sum_k\":%s,\"wall_seconds\":%.6f,\"by_exponent\":{",
                controls, tested, decimal(sum).c_str(), seconds);
    bool comma = false;
    for (unsigned i = 2; i < counts.size(); ++i) {
        if (!counts[i]) continue;
        std::printf("%s\"%u\":%" PRIu64, comma ? "," : "", i, counts[i]);
        comma = true;
    }
    std::printf("},\"factors\":[");
    for (size_t i = 0; i < factors.size(); ++i)
        std::printf("%s%s", i ? "," : "", decimal(factors[i]).c_str());
    std::printf("]}\n");
}
