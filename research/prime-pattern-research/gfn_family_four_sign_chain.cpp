// A single sign, all eleven fields, and a coefficient-wise certificate for dense walks.
#include "gfn_family_four_sign_engine.h"
#include <algorithm>
#include <chrono>
#include <ctime>
#include <iostream>
#include <random>
#include <string>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
using namespace sign_engine;

void boundaries(const Lift& lift) {
    Packed conversion(lift);
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(202612241u);
    Images images;
    for (auto& f : images) f.resize(1);
    const Z cap = (Z(1) << 162)-1;
    Vec examples{0, 1, -1, cap, -cap};
    for (int j = 27; j < 162; j += 27) {
        for (int offset : {-1, 0, 1}) {
            const Z value = (Z(1) << j)+offset;
            examples.push_back(value);
            examples.push_back(-value);
        }
    }
    for (int j = 0; j < 4096; ++j) examples.push_back(rng.get_z_range(2*cap+1)-cap);
    for (const auto& value : examples) {
        conversion.project(value, images, 0);
        for (size_t h = 0; h < images.size(); ++h)
            assert(images[h][0] == residue(value, lift.fields[h]));
    }

    const Z& limit = lift.limit;
    examples = {0, 1, -1, limit, -limit, limit-1, 1-limit};
    for (int j = 0; j < 4096; ++j) examples.push_back(rng.get_z_range(2*limit+1)-limit);
    size_t aliases = 0;
    for (const auto& value : examples) {
        for (size_t h = 0; h < images.size(); ++h)
            images[h][0] = residue(value*conversion.scales[h], lift.fields[h]);
        Z decoded;
        conversion.recover(decoded, images, 0, odd(value));
        assert(decoded == value);
        conversion.recover(decoded, images, 0, !odd(value));
        // The wrong parity gives an adjacent lift. Its magnitude alone
        // can pass the guard, so compare it to the exact coefficient.
        assert(abs(decoded-value) == lift.modulus);
        aliases += abs(decoded) <= limit;
    }
    assert(aliases > 0 && aliases < examples.size());
    std::cout << "aliases " << aliases << " " << examples.size() << std::endl;
}

struct Timing {
    std::clock_t cpu = 0;
    int64_t wall = 0;
};

void verify_walk(Kernel& kernel, const Label& label, int sign, Method arm,
                 Vec& digits, Timing* timing = nullptr) {
    Fraction f;
    assert(certificate(label, sign, digits, f));
    for (int bit : bits) {
        Vec direct;
        if (digits.size() <= 256) direct = direct_square(label, sign, digits);
        const auto cpu = std::clock();
        const auto begin = Clock::now();
        kernel.step(digits, arm, bit, direct.empty() ? nullptr : &direct);
        const auto end = Clock::now();
        if (timing) {
            timing->cpu += std::clock()-cpu;
            timing->wall += std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count();
        }
        f.advance(bit);
        assert(certificate(label, sign, digits, f));
        // A corrupt word must fail the full identity.
        const size_t position = bit ? digits.size()/3 : digits.size()-1;
        ++digits[position];
        assert(!certificate(label, sign, digits, f));
        --digits[position];
        if (timing)
            std::cout << "verified " << digits.size() << " " << label.x << " " << sign << " "
                      << label.k << " " << bit << " " << f.p << " " << f.d << std::endl;
    }
}

void compare(const Lift& lift, const Label& label, int n, int sign, bool time) {
    const Label control(label.x, label.y, 0);
    Kernel kernel(lift, n, sign, label);
    const Vec origin = start(control, n, sign);
    const Vec scaled = start(label, n, sign);
    Vec reference = origin, expected = scaled, test = scaled;
    verify_walk(kernel, control, sign, plain, reference);
    verify_walk(kernel, label, sign, immediate, expected);
    verify_walk(kernel, label, sign, deferred, test);
    assert(test == expected);
    kernel.use_packed(true);
    for (auto arm : {plain, immediate, deferred}) {
        test = arm == plain ? origin : scaled;
        verify_walk(kernel, arm == plain ? control : label, sign, arm, test);
        assert(test == (arm == plain ? reference : expected));
    }
    if (!time) return;
    std::array<Method, 3> order = {plain, immediate, deferred};
    int trial = 0;
    do {
        for (auto arm : order) {
            for (int i = 0; i < 2; ++i) {
                bool packed = (trial+i+(sign < 0)) % 2;
                kernel.use_packed(packed);
                test = arm == plain ? origin : scaled;
                auto cpu = std::clock();
                auto begin = Clock::now();
                for (int bit : bits) kernel.step(test, arm, bit);
                auto end = Clock::now();
                auto elapsed = std::clock()-cpu;
                assert(test == (arm == plain ? reference : expected));
                auto wall = std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count();
                std::cout << "sample " << n << " " << label.x << " " << sign << " " << trial
                          << " " << arm << " " << packed << " " << elapsed << " " << wall << '\n';
            }
        }
        ++trial;
    } while (std::next_permutation(order.begin(), order.end()));
    assert(trial == 6);
}

void physical(const Lift& lift, const Label& label, int sign, bool reversed) {
    const auto cpu = std::clock();
    const auto begin = Clock::now();
    Kernel kernel(lift, target, sign, label);
    const auto end = Clock::now();
    const auto setup = std::clock()-cpu;
    std::cout << "setup " << setup << " "
              << std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count() << std::endl;
    std::vector<Stored> expected;
    for (int trial = 0; trial < 4; ++trial) {
        const bool packed = (trial == 1 || trial == 2) != reversed;
        kernel.use_packed(packed);
        Vec digits = start(label, target, sign);
        Timing elapsed;
        verify_walk(kernel, label, sign, deferred, digits, &elapsed);
        if (trial == 0) {
            expected.reserve(target);
            for (const auto& digit : digits) expected.push_back(save(digit));
        } else {
            for (Word i = 0; i < target; ++i) assert(expected[i] == save(digits[i]));
        }
        std::cout << "target " << trial << " " << packed << " " << elapsed.cpu
                  << " " << elapsed.wall << std::endl;
    }
    std::cout << "peak " << kernel.peak << " " << lift.modulus << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    Lift lift(fields, false);
    boundaries(lift);
    int tx, ts, reverse, secondary;
    std::cin >> tx >> ts >> reverse >> secondary;
    assert(std::cin && (ts == -1 || ts == 1));
    assert((reverse == 0 || reverse == 1) && (secondary == 0 || secondary == 1));
    std::vector<Label> cases;
    int x, y, k, both;
    int tests = 0;
    while (std::cin >> x >> y >> k >> both) {
        // k=0 labels also supply a synthetic weighted short control.
        Label label(x, y, std::max(k, 1));
        for (int sign : {1, -1}) {
            for (int n : {64, 128, 256}) {
                compare(lift, label, n, sign, false);
                ++tests;
            }
        }
        if (k > 0 && both) cases.push_back(label);
    }
    assert(tests == 48 && cases.size() == 4);
    std::cout << "short " << tests << " " << CLOCKS_PER_SEC << std::endl;
    if (check) return 0;
    if (!secondary) {
        for (int n : {4096, 32768})
            for (const auto& label : cases)
                for (int sign : {1, -1})
                    compare(lift, label, n, sign, true);
    }
    auto selected = std::find_if(cases.begin(), cases.end(), [tx](const Label& a){ return a.x == tx; });
    assert(selected != cases.end() && selected->k == (secondary ? 1 : 2));
    physical(lift, *selected, ts, reverse);
}
