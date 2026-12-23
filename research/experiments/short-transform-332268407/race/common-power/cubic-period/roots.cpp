#include <cstdint>
#include <iostream>

// Return all (t, possible divisor) pairs before the primality check.
int main() {
    constexpr std::uint64_t bound = 1ULL << 36;
    constexpr std::uint64_t period = 12ULL << 19;
    constexpr std::uint64_t last = 325058563;
    static_assert((last * last + 3) / 4 / bound < period);
    for (std::uint64_t t = 1; t <= last; t += 2) {
        const std::uint64_t norm = (t * t + 3) / 4;
        const std::uint64_t h = norm % period;
        if (h > norm / bound || h == 0 || norm % h != 0)
            continue;
        const std::uint64_t q = norm / h;
        if (q > bound && q % period == 1)
            std::cout << t << ' ' << q << '\n';
    }
}
