// Host comparison and exact short controls for the signed-residue operations.
#include "gfn_family_four_sign_vector.h"
#include <memory>
#include <string>

#ifdef NDEBUG
#error Keep the arithmetic checks enabled
#endif

namespace {
using namespace sign_vector;

void check_transforms(const Lift& lift) {
    std::mt19937 rng(202612238);
    int tests = 0;
    for (int n : {64, 128, 256, 4096}) {
        for (U q : lift.fields) {
            Plan plan(q, n, -1, 2);
            for (int pattern = 0; pattern < 5; ++pattern) {
                Words state(n);
                for (int i = 0; i < n; ++i) {
                    const U constant[] = {0, q-1, q/2, (i&1) ? q-1 : 1u, U(rng()%q)};
                    state[i] = constant[pattern];
                }
                Words old = state, next = state;
                forward(plan, old);
                evaluate(plan, next);
                assert(next == old);
                terminal(plan, old);
                octets<true>(plan, Field(q), next, nullptr);
                assert(next == old);
                for (bool weighted : {false, true}) {
                    Words x = old, y = next;
                    apply(weighted ? deferred : plain, plan, x);
                    interpolate(plan, y, weighted, plan.normalization);
                    assert(x == y);
                    ++tests;
                }
            }
        }
    }
    std::cout << "transforms " << tests << '\n';
}

template<bool scalar>
void damage(Machine<scalar>& machine, Protected& snapshot) {
    const State original = machine.save_state();
    int faults = 0;
    for (int i = 0; i < 9; ++i) {
        auto word = [&](int h) -> U& {
            return h < 7 ? snapshot.planes[h][h] : snapshot.sums[h-7];
        };
        for (int j = i; j < 9; ++j) {
            const U a = word(i), b = word(j);
            word(i) = a+1;
            if (j != i) word(j) = b-1;
            assert(!snapshot.restore(machine));
            assert(machine.images == original.data && machine.parity == original.parity);
            word(i) = a;
            word(j) = b;
            ++faults;
        }
    }
    assert(faults == 45 && snapshot.restore(machine));
}

template<bool scalar>
void direct(const Lift& lift, const Label& label, int sign, int n) {
    Machine<scalar> engine(lift, n, sign, label);
    Vec x = rotated_start(label, n, sign, engine.u);
    engine.enter(x);
    const auto original = engine.save_state();
    const Vec y = x;
    const Vec yy = direct_square(label, sign, y);
    for (int step = 0; step < 4; ++step) {
        Trace trace(n);
        Vec raw = direct_square(label, sign, x);
        const bool multiply = step == 1 || step == 3;
        if (multiply) {
            // Recover the mixed term independently by polarization over Z.
            Vec both = x;
            for (int i = 0; i < n; ++i) both[i] += y[i];
            const Vec sum = direct_square(label, sign, both);
            for (int i = 0; i < n; ++i) {
                raw[i] = sum[i]-raw[i]-yy[i];
                assert(!odd(raw[i]));
                raw[i] /= 2;
            }
            engine.multiply(original, &trace);
        } else {
            engine.square(step == 0, &trace);
        }
        engine.leave(x);
        check_step(engine, raw, trace, step == 0 ? 3 : 1, x);
    }
    Protected snapshot(engine);
    snapshot.capture(engine.images);
    damage(engine, snapshot);
}

template<bool scalar, bool fast>
State visit(const Lift& lift, const Label& label, int sign, const Vec& input,
            int k, int trial, int seed) {
    const int n = input.size();
    Time setup, entry, squares, products, checkpoint, exit;
    std::unique_ptr<Machine<scalar>> instance;
    std::unique_ptr<Protected> snapshot;
    setup.measure([&] {
        instance = std::make_unique<Machine<scalar>>(lift, n, sign, label);
        snapshot = std::make_unique<Protected>(*instance);
    });
    auto& machine = *instance;
    entry.measure([&] {
        fill_midpoints(machine.draws, seed);
        machine.enter(input);
    });
    squares.measure([&] { machine.template square<fast>(true); });
    State other;
    products.measure([&] { other = machine.save_state(); });
    squares.measure([&] { machine.template square<fast>(false); });
    products.measure([&] { machine.template multiply<fast>(other); });
    checkpoint.measure([&] {
        snapshot->capture(machine.images);
        machine.images = {};
        machine.parity.clear();
        assert(snapshot->restore(machine));
    });
    squares.measure([&] {
        machine.template square<fast>(false);
        machine.template square<fast>(true);
    });
    Vec decoded(n);
    exit.measure([&] { machine.leave(decoded); });
    std::cout << "sample " << n << " " << k << " " << scalar << " " << trial << " " << fast;
    for (const Time& clock : {setup, entry, squares, products, checkpoint, exit})
        std::cout << " " << clock.cpu << " " << clock.wall;
    std::cout << std::endl;
    return {std::move(machine.images), std::move(machine.parity)};
}

template<bool scalar>
void compare(const Lift& lift, const Label& label, int sign, int k, int n, int trial, bool reverse) {
    const int seed = 202612237+trial+6*k;
    Vec input = rotated_start(label, n, sign, first_product(lift));
    State result[2];
    for (int t = 0; t < 2; ++t) {
        const bool fast = (t+trial+k+scalar+reverse)&1;
        if (fast) result[1] = visit<scalar, true>(lift, label, sign, input, k, trial, seed);
        else result[0] = visit<scalar, false>(lift, label, sign, input, k, trial, seed);
    }
    assert(result[0].data == result[1].data && result[0].parity == result[1].parity);
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    const Lift lift(fields, false);
    check_transforms(lift);
    std::cout << "clock " << CLOCKS_PER_SEC << '\n';
    int reverse, x, y, k, sign;
    Z z;
    std::cin >> reverse;
    while (std::cin >> x >> y >> k >> sign >> z) {
        Label label(x, y, k), control(1, 0, 0);
        control.radix.real = 4*z*z*z*z;
        for (int n : {64, 128, 256}) {
            direct<false>(lift, label, sign, n);
            direct<true>(lift, control, 1, n);
        }
        if (check) continue;
        for (int n : {32768, int(target)}) {
            for (int trial = 0; trial < (n == 32768 ? 6 : 1); ++trial) {
                for (int pos = 0; pos < 2; ++pos) {
                    if ((pos+k+trial+reverse)&1)
                        compare<true>(lift, control, 1, k, n, trial, reverse);
                    else
                        compare<false>(lift, label, sign, k, n, trial, reverse);
                }
            }
        }
    }
}
