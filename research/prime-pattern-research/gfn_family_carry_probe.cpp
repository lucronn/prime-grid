// Replay signed edge witnesses through the generated d=484 carry.
#include <array>
#include <cassert>
#include <iostream>
#include <gfn_discovery_direct_carry.cuh>

using Plane = std::array<direct::U, 11>;

template<int A>
void check() {
    direct::First prior{};
    int incoming = 0;
    for (int i = 0; i < 5; ++i) {
        Plane data{}, output{};
        for (auto& word : data) std::cin >> word;
        const auto x = direct::resident_recover<A>(data.data(), 1, 0);
        auto y = direct::project<A>(x, prior.sent, 32772);
        const auto bit = direct::emit<A>(y, incoming, output.data(), 1);
        int expected, tag;
        std::cin >> expected >> tag;
        assert(y.h == expected && bit == tag);
        for (auto word : output) {
            int residue;
            std::cin >> residue;
            assert(std::cin && direct::S(word) == residue);
        }
        prior = x;
        incoming = y.h;
    }
}

int main() {
    int count;
    std::cin >> count;
    assert(std::cin && count > 0);
    for (int i = 0; i < count; ++i) {
        int multiplier;
        std::cin >> multiplier;
        assert(multiplier == 1 || multiplier == 3);
        if (multiplier == 1) check<1>();
        else check<3>();
    }
    std::cout << "Compiled carry records " << count << '\n';
}
