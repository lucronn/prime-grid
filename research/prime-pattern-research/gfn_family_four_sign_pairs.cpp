// Alternate two resident square paths on exactly the same incoming words.
#include "gfn_family_four_sign_fused.h"
#include <string>

#ifdef NDEBUG
#error Keep the endpoint comparisons enabled
#endif

namespace {
using namespace sign_fused;

template<bool scalar>
void pairs(const Lift& lift, const Label& label, int sign, int k, int n) {
    Machine<scalar> machine(lift, n, sign, label);
    std::vector<Fold> tables;
    tables.reserve(5);
    for (int slot = 0; slot < 5; ++slot)
        tables.emplace_back(machine.plan[slot], machine.filters[slot], !scalar && k != 0);
    fill_midpoints(machine.draws, 202612239+6*k);
    machine.enter(rotated_start(label, n, sign, machine.u));
    for (int index = 0; index < 10; ++index) {
        const bool triple = index%3 != 1;
        const bool all_first = (index+scalar)%2;
        const State incoming = machine.save_state();
        State expected;
        Time base, all;
        for (int pos = 0; pos < 2; ++pos) {
            machine.load_state(incoming);
            if (all_first != bool(pos)) {
                all.measure([&] { square<true, true, true>(machine, tables, triple, nullptr); });
            } else {
                base.measure([&] { machine.square(triple); });
            }
            if (pos == 0) expected = machine.save_state();
            else assert(machine.images == expected.data && machine.parity == expected.parity);
        }
        std::cout << "pair " << k << " " << scalar << " " << index << " " << all_first
                  << " " << base.cpu << " " << all.cpu
                  << " " << base.wall << " " << all.wall << '\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    const int n = check ? 256 : target;
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    const Lift lift(fields, false);
    std::cout << "clock " << CLOCKS_PER_SEC << " " << n << '\n';
    int order, x, y, k, sign;
    Z z;
    std::cin >> order;
    assert(order == 0);
    while (std::cin >> x >> y >> k >> sign >> z) {
        Label label(x, y, k), control(1, 0, 0);
        control.radix.real = 4*z*z*z*z;
        pairs<false>(lift, label, sign, k, n);
        pairs<true>(lift, control, 1, k, n);
    }
}
