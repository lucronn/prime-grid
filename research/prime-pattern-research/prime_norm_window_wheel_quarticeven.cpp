// Compare native carries to unbounded-integer references supplied by the replay.
#include "prime_norm_window_wheel_quarticcarry.hpp"
#include <cassert>
#include <iostream>

int main() {
    std::size_t n;
    int a, t, v, scale, top;
    while (std::cin >> n >> a >> t >> v >> scale >> top) {
        std::vector<std::int64_t> data(4*n), output;
        std::vector<std::uint64_t> first(4*n), second(4*n);
        for (auto& digit : data) std::cin >> digit;
        for (auto& value : first) std::cin >> value;
        for (auto& value : second) std::cin >> value;
        assert(std::cin);
        int trit = finish_square(data, top, first, second, 65537, 65539,
                                 a, t, v, scale, output);
        std::cout << trit;
        for (auto digit : output) std::cout << ' ' << digit;
        std::cout << '\n';
    }
}
