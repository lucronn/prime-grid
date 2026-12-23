// Run the production row scheduler on formal monomials in J, X0 and w.
// The three exponents are exact integers, with no reduction modulo an order.
#include "gfn_long_rows.h"
#include <array>
#include <iostream>
#include <string>

namespace long_rows {
struct Symbolic {
    using Powers = std::array<mpz_class, 3>;
    std::array<Powers, result+1> powers{};
    int squares = 0, products = 0, scaled = 0;

    Symbolic() {
        powers[accumulator][0] = 1;
        powers[seed][1] = 1;
        powers[witness][2] = 1;
    }
    void copy(Buffer dst, Buffer src) { powers[dst] = powers[src]; }
    void square(Buffer dst, bool scale) {
        for (auto& value : powers[dst]) value <<= 1;
        if (scale) {
            ++powers[dst][2];
            ++scaled;
        }
        ++squares;
    }
    void multiply(Buffer dst, Buffer src) {
        for (size_t i = 0; i < powers[dst].size(); ++i)
            powers[dst][i] += powers[src][i];
        ++products;
    }
};
} // namespace long_rows

int main() {
    using namespace long_rows;
    int first, block, count, run[2];
    std::string hex;
    while (std::cin >> first) {
        if (!(std::cin >> block >> count >> run[0] >> run[1]) || count < 2) return 1;
        std::vector<mpz_class> chunks(count);
        for (auto& chunk : chunks)
            if (!(std::cin >> hex) || chunk.set_str(hex, 16) != 0) return 1;
        for (int k : {0, 1}) {
            Symbolic ops;
            try {
                Row{first, block, k, run[k]}.evaluate(chunks, ops);
            } catch (const std::invalid_argument&) {
                return 1;
            }
            std::cout << ops.squares << ' ' << ops.products << ' ' << ops.scaled;
            for (const auto& exponent : ops.powers[result])
                std::cout << ' ' << exponent.get_str(16);
            std::cout << '\n';
        }
    }
    return std::cin.eof() ? 0 : 1;
}
