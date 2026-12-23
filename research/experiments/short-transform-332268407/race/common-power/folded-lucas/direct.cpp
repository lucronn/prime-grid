// Independent reference at two factors of actual block members.
// Compute initial values in the quadratic ring, then multiply traces
// sequentially. The direct scan visits all 134,217,728 multipliers.
#include <chrono>
#include <cstdint>
#include <iostream>

using Word = std::uint64_t;
constexpr Word m = 332192808;
constexpr Word first = (Word{1} << 30) + 1;
constexpr Word length = Word{1} << 27;

template<Word q>
struct Unit {
    Word a, b; // a+b*sqrt(3)
    Unit operator*(Unit other) const {
        return {(a*other.a + 3*b*other.b) % q, (a*other.b + b*other.a) % q};
    }

    Unit power(Word exponent) const {
        Unit result{1, 0};
        Unit base = *this;
        while (exponent) {
            if (exponent & 1) result = result * base;
            base = base * base;
            exponent >>= 1;
        }
        return result;
    }
};

template<Word q, Word period>
void run() {
    static_assert(q < (Word{1} << 31)); // The sum of four products fits in 64 bits.
    const Unit<q> alpha{2, 1};
    Word exponent = 1;
    Word base = 2;
    for (Word n = m-2; n; n >>= 1) {
        if (n & 1) exponent = exponent*base % period;
        base = base*base % period;
    }
    const auto u = alpha.power(exponent);
    const auto start = std::chrono::steady_clock::now();
    const Word stride = 2*u.power(6).a % q;
    Word previous = 2*u.power(first-6).a % q;
    Word current = 2*u.power(first).a % q;
    Word product = 1;
    for (Word j = 0; j < length; ++j) {
        product = product*current % q;
        const Word next = (stride*current + q-previous) % q;
        previous = current;
        current = next;
    }
    const auto duration = std::chrono::steady_clock::now() - start;
    std::cout << q << " " << 2*u.a % q << " " << product << " "
              << std::chrono::duration<double>(duration).count() << "\n";
}

int main() {
    run<2147481143, 2147481142>();
    run<2147481199, 2147481200>();
}
