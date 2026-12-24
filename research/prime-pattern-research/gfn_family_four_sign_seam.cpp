// Paired tests of the linear boundary between consecutive Euler updates.
#include "gfn_family_four_sign_seam.h"
#include "gfn_family_four_sign_linear.h"
#include <type_traits>
#include <string>

#ifdef NDEBUG
#error Arithmetic checks are required
#endif

namespace {
using namespace sign_seam;

template<bool scalar>
void restart(Machine<scalar>& machine, bool damage) {
    Protected copy(machine);
    copy.capture(machine.images);
    machine.images = {};
    machine.parity.clear();
    if (damage) {
        ++copy.planes[0].front();
        assert(!copy.restore(machine));
        --copy.planes[0].front();
    }
    assert(copy.restore(machine));
}

template<bool scalar, bool linear = false>
void audit(const Lift& lift, const Label& label, int sign, int n, int mode = 0) {
    Machine<scalar> control(lift, n, sign, label), test(lift, n, sign, label);
    const auto folds = tables(control);
    const std::conditional_t<linear, sign_linear::Chain, Chain<scalar>> chain(test, folds);
    Vec state = rotated_start(label, n, sign, control.u);
    control.enter(state);
    test.enter(state);
    const std::string bits = "10010110";
    bool entered = false;
    for (int i = 0; i < int(bits.size()); ++i) {
        const bool triple = bits[i] == '1';
        const bool next = i != 0 && i != 2 && i != 7;
        const U tile = i%3 == 0 ? 0 : (i%3 == 1 ? 32 : 8192);
        for (int j = 0; j < n; ++j) {
            if ((i+j)%4 < 2) control.draws[j] = (i+j)%4 ? 65535 : 0;
        }
        test.draws = control.draws;
        const Vec raw = direct_square(label, sign, state);
        Trace trace(n), active(n);
        paired_square<scalar, true, true>(control, folds, triple, &trace);
        if constexpr (linear) chain.step(triple, !next, mode, &active);
        else if (entered) chain.template step<true>(triple, next, tile, &active);
        else chain.template step<false>(triple, next, tile, &active);
        entered = next;
        assert(active.k == trace.k && active.d == trace.d);
        assert(active.h == trace.h && active.projected == trace.projected);
        control.leave(state);
        check_step(control, raw, active, triple ? 3 : 1, state);
        if (i == 2) restart(test, true);
        assert(test.parity == control.parity);
        for (int s = 0; s < 11; ++s) {
            Words reference = control.images[s];
            if (!next) {
                assert(reference == test.images[s]);
                continue;
            }
            const auto& p = control.plan[s];
            if constexpr (!linear) split_pair<false>(p, reference, 1, nullptr);
            for (int j = 0; j < n; ++j) {
                const int64_t x = int32_t(test.images[s][j]);
                assert(100*std::abs(x) < (linear ? 129LL : 155LL)*p.q);
                assert((x-int32_t(reference[j]))%p.q == 0);
            }
        }
    }
    assert(!entered && control.squares == test.squares);
}

void print_time(const Time& t) {
    std::cout << ' ' << t.cpu << ' ' << t.wall;
}

template<bool scalar, bool linear = false>
void trial(const Lift& lift, const Label& label, int sign, int n, int chosen,
           bool reverse, std::string_view bits) {
    const bool full = n == 1 << 21;
    const int warm = int(bits.size()) > 102 ? 60 : 30;
    const int block = full ? 6 : 4, rounds = full ? 12 : (linear ? 6 : 8);
    const int arms = full ? 2 : (linear ? 3 : 4);
    assert(bits.size() == size_t(warm+block*rounds));
    assert(!full || (1 <= chosen && chosen <= (linear ? 2 : 3)));
    const auto cpu = std::clock();
    const auto wall = Clock::now();
    Machine<scalar> machine(lift, n, sign, label);
    const auto folds = tables(machine);
    fill_midpoints(machine.draws, 202612241u);
    {
        Vec digits(n);
        digits[n-1] = -3*machine.u*label.seed.real;
        digits[n/4-1] = 3*sign*machine.u*label.seed.radical;
        digits[3*n/4-1] = -digits[n/4-1];
        machine.enter(digits);
    }
    Time setup, initial, checkpoints;
    setup.cpu = std::clock()-cpu;
    setup.wall = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-wall).count();
    const std::conditional_t<linear, sign_linear::Chain, Chain<scalar>> chain(machine, folds);
    auto run = [&](std::string_view series, int mode) {
        if constexpr (linear) chain.run(series, mode);
        else chain.run(series, mode & 2, mode & 1 ? 8192 : 0);
    };
    Time extra;
    extra.cpu = std::clock()-cpu-setup.cpu;
    extra.wall = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-wall).count()-setup.wall;
    initial.measure([&] { run(bits.substr(0, warm), 0); });
    const auto& first = machine.images[0];
    const int active = std::count_if(first.begin(), first.end(), [](U v) { return v != 0; });
    assert(active > 99*n/100);
    std::vector<State> states(arms);
    for (int arm = 1; arm < arms; ++arm) states[arm] = machine.save_state();
    auto swap_state = [&](State& state) {
        machine.images.swap(state.data);
        machine.parity.swap(state.parity);
    };
    swap_state(states[0]);
    for (int i = 0; i < rounds; ++i) {
        const auto chunk = bits.substr(warm+i*block, block);
        std::cout << "block " << i;
        for (int turn = 0; turn < arms; ++turn) {
            const int j = reverse != (i >= rounds/2) ? arms-1-turn : turn;
            const int arm = (i+j)%arms;
            const int mode = full && arm == 1 ? chosen : arm;
            swap_state(states[arm]);
            Time t;
            t.measure([&] { run(chunk, mode); });
            if (i+1 == rounds/2)
                checkpoints.measure([&] { restart(machine, false); });
            swap_state(states[arm]);
            std::cout << ' ' << mode;
            print_time(t);
        }
        std::cout << std::endl;
        for (int arm = 1; arm < arms; ++arm) {
            assert(states[arm].data == states[0].data);
            assert(states[arm].parity == states[0].parity);
        }
    }
    assert(machine.squares == unsigned(warm+arms*rounds*block));
    std::cout << "done " << n << ' ' << active;
    for (const Time& t : {setup, extra, initial, checkpoints}) print_time(t);
    std::cout << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc > 1 && std::string(argv[1]) == "--check";
    const bool linear = argc > 1 && std::string(argv[argc-1]) == "--linear";
    assert(argc == 1+int(check)+int(linear));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    Lift lift(fields, false);
    int jobs;
    std::cin >> jobs;
    assert(std::cin && jobs > 0);
    std::cout << "clock " << CLOCKS_PER_SEC << '\n';
    for (int i = 0; i < jobs; ++i) {
        Z z;
        int x, y, k, sign, n, chosen, reverse;
        std::string bits;
        std::cin >> x >> y >> k >> sign >> z >> n >> chosen >> reverse >> bits;
        assert(std::cin && (n == 0 || (!check && (n == 131072 || n == 2097152))));
        assert(0 <= k && k <= 2 && (sign == 1 || sign == -1) && (reverse == 0 || reverse == 1));
        Label label(x, y, k), control(1, 0, 0);
        if (z > 0) control.radix.real = 4*z*z*z*z;
        if (!n) {
            for (int length : {64, 128, 256, 512}) {
                if (linear) {
                    assert(z > 0);
                    for (int mode = 0; mode < 3; ++mode)
                        audit<true, true>(lift, control, 1, length, mode);
                } else if (z > 0) audit<true>(lift, control, 1, length);
                else audit<false>(lift, label, sign, length);
            }
            std::cout << "audit " << k << ' ' << (z > 0) << ' ' << sign << ' ' << (linear ? 96 : 32) << '\n';
        } else {
            assert(bits.find_first_not_of("01") == std::string::npos);
            if (linear) {
                assert(z > 0);
                trial<true, true>(lift, control, 1, n, chosen, reverse, bits);
            } else if (z > 0) trial<true>(lift, control, 1, n, chosen, reverse, bits);
            else trial<false>(lift, label, sign, n, chosen, reverse, bits);
        }
    }
}
