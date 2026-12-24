// A five-by-six carry on signed quadratic prime candidates.
#include "gfn_family_four_sign_stream.h"
#include <ctime>
#include <iostream>
#include <memory>
#include <string>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
using namespace sign_stream;

void compare(const Lift& lift, const Label& label, int n, int sign) {
    Kernel packed(lift, n, sign, label);
    packed.use_packed(true);
    Rotated rotated(lift, n, sign, label);
    Vec original = start(label, n, sign);
    Vec encoded = rotated_start(label, n, sign, rotated.u);
    Vec first = original, second = encoded;
    packed_walk(packed, first, label, sign, true);
    rotated_walk(rotated, second, true);
    Vec state(n);
    for (int trial = 0; trial < 6; ++trial) {
        for (int position = 0; position < 2; ++position) {
            const int arm = (position+trial+(sign < 0)) % 2;
            state = arm ? encoded : original;
            const auto visit = arm ? rotated_walk(rotated, state, false)
                                   : packed_walk(packed, state, label, sign, false);
            assert(state == (arm ? second : first));
            visit.print(n, label, sign, trial, arm);
        }
    }
}

void physical(const Lift& lift, const Label& label, int sign, int arm) {
    Time setup;
    Visit visit;
    if (arm == 0) {
        Vec state = start(label, target, sign);
        std::unique_ptr<Kernel> engine;
        setup.measure([&] {
            engine = std::make_unique<Kernel>(lift, target, sign, label);
            engine->use_packed(true);
        });
        visit = packed_walk(*engine, state, label, sign, true);
    } else {
        Vec state = rotated_start(label, target, sign, first_product(lift));
        std::unique_ptr<Rotated> engine;
        setup.measure([&] { engine = std::make_unique<Rotated>(lift, target, sign, label); });
        visit = rotated_walk(*engine, state, true);
    }
    visit.setup = setup;
    visit.print(target, label, sign, 0, arm);
    std::cout.flush();
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& prime : fields) std::cin >> prime;
    Lift lift(fields, false);
    int reverse;
    std::cin >> reverse;
    assert(reverse == 0 || reverse == 1);
    std::vector<Label> cases;
    int x, y, k, both, tests = 0;
    while (std::cin >> x >> y >> k >> both) {
        Label label(x, y, k);
        for (int sign : {1, -1}) {
            for (int n : {64, 128, 256}) {
                small(lift, label, n, sign);
                ++tests;
            }
        }
        if (k && both) cases.push_back(label);
    }
    assert(tests == 48 && cases.size() == 4);
    std::cout << "short " << 2*tests << " " << CLOCKS_PER_SEC << std::endl;
    if (check) return 0;
    for (int n : {4096, 32768})
        for (const auto& label : cases)
            for (int sign : {1, -1}) compare(lift, label, n, sign);

    assert(cases[2].x == 922270 && cases[0].x == 916592);
    for (int position = 0; position < 2; ++position)
        physical(lift, cases[2], 1, position ^ reverse);
    for (int position = 0; position < 2; ++position)
        physical(lift, cases[0], -1, position ^ reverse ^ 1);
}
