// Restart mixed powers on matched signed and scalar candidates.
#include "gfn_family_four_sign_restart.h"
#include <memory>
#include <optional>
#include <string>

#ifdef NDEBUG
#error This replay requires all checks.
#endif

namespace {
using namespace sign_restart;

constexpr uint64_t sequence = 0xb163e498f02d57acULL;

struct Trial {
    int length, steps, weight, number;
    bool scalar;
    int sign;
    Label label;

    uint32_t seed(int step) const {
        return 202612230u+128*number+step;
    }
};

struct Times {
    Time plan, entry, draws, squares, capture, restore, exit;

    void print(const Trial& job, bool resident) const {
        if (job.length == 64) return;
        std::cout << "sample " << job.length << " " << job.steps << " "
                  << job.weight << " " << job.number << " " << job.scalar << " " << resident;
        for (const Time& t : {plan, entry, draws, squares, capture, restore, exit})
            std::cout << " " << t.cpu << " " << t.wall;
        std::cout << std::endl;
    }
};

void restart_integer(Vec& state, Times& times) {
    IntegerCopy snapshot;
    times.capture.measure([&] { snapshot.capture(state); });
    Vec loaded;
    times.restore.measure([&] { assert(snapshot.restore(loaded)); });
    assert(loaded == state);
    if (state.size() == 64) {
        for (int lane = 0; lane < 6; ++lane) {
            auto& limb = snapshot.digits[lane][lane/2];
            const uint64_t mask = uint64_t(1) << (32*(lane%2)+lane);
            limb ^= mask;
            assert(!snapshot.restore(loaded) && loaded == state);
            limb ^= mask;
        }
        snapshot.checks[63] ^= 1;
        assert(!snapshot.restore(loaded) && loaded == state);
    }
    state.swap(loaded);
}

template<bool scalar>
void restart_fields(Stream<scalar>& engine, FieldCopy& snapshot, Times& times) {
    times.capture.measure([&] { snapshot.capture(engine.images); });
    Images expected;
    std::vector<uint8_t> parity;
    expected.swap(engine.images);
    parity.swap(engine.parity);
    times.restore.measure([&] { assert(snapshot.restore(engine)); });
    assert(engine.images == expected && engine.parity == parity);
    if (engine.n == 64) {
        for (auto& row : snapshot.planes) {
            for (size_t i = 0; i < row.size(); ++i) {
                row[i] ^= U(1) << (i%32);
                assert(!snapshot.restore(engine));
                assert(engine.images == expected && engine.parity == parity);
                row[i] ^= U(1) << (i%32);
            }
        }
    }
}

Vec run_packed(const Lift& lift, const Trial& job) {
    Times times;
    std::unique_ptr<Kernel> engine;
    times.plan.measure([&] {
        engine = std::make_unique<Kernel>(lift, job.length, job.sign, job.label);
        engine->use_packed(true);
    });
    Vec state = start(job.label, job.length, job.sign);
    assert(certificate(job.label, job.sign, state, Fraction{}));
    const Method method = job.label.k ? deferred : plain;
    for (int step = 0; step < job.steps; ++step) {
        const bool bit = (sequence >> (63-step)) & 1;
        times.draws.measure([&] { engine->refresh(job.seed(step)); });
        if (job.length == 64) {
            const Vec exact = direct_square(job.label, job.sign, state);
            engine->step(state, method, bit, &exact);
        } else {
            times.squares.measure([&] { engine->step(state, method, bit); });
        }
        if (step+1 == job.steps/2) restart_integer(state, times);
    }
    assert(engine->peak <= lift.limit);
    times.print(job, false);
    return state;
}

template<bool scalar>
Vec run_field(const Lift& lift, const Trial& job) {
    Times times;
    std::unique_ptr<Stream<scalar>> ptr;
    std::optional<FieldCopy> snapshot;
    times.plan.measure([&] {
        ptr = std::make_unique<Stream<scalar>>(lift, job.length, job.sign, job.label);
        snapshot.emplace(*ptr);
    });
    auto& engine = *ptr;
    Vec state = rotated_start(job.label, job.length, job.sign, engine.u);
    assert(rotated_certificate(engine, state, Fraction{}));
    times.entry.measure([&] { engine.enter(state); });
    for (int step = 0; step < job.steps; ++step) {
        const bool bit = (sequence >> (63-step)) & 1;
        times.draws.measure([&] { fill_midpoints(engine.draws, job.seed(step)); });
        if (job.length == 64) {
            const Vec exact = direct_square(job.label, job.sign, state);
            Trace trace(job.length);
            engine.step(bit, &trace);
            engine.leave(state);
            check_step(engine, exact, trace, bit ? 3 : 1, state);
        } else {
            times.squares.measure([&] { engine.step(bit); });
        }
        if (step+1 == job.steps/2) {
            restart_fields(engine, *snapshot, times);
            snapshot.reset();
        }
    }
    times.exit.measure([&] { engine.leave(state); });
    times.print(job, true);
    return state;
}

void compare(const Lift& lift, const Trial& job, bool reverse) {
    Vec packed, rotated;
    for (int slot = 0; slot < 2; ++slot) {
        if (slot ^ reverse) {
            rotated = job.scalar ? run_field<true>(lift, job) : run_field<false>(lift, job);
        } else {
            packed = run_packed(lift, job);
        }
    }
    const Z u = first_product(lift);
    assert(equivalent(job.label, job.sign, u, packed, rotated));
    ++rotated[job.length/4];
    assert(!equivalent(job.label, job.sign, u, packed, rotated));
    --rotated[job.length/4];
    if (job.length == 64) {
        for (const Vec* state : {&packed, &rotated}) {
            std::cout << "short " << job.weight << " " << job.scalar << " " << (state == &rotated);
            for (const auto& digit : *state) std::cout << " " << digit;
            std::cout << '\n';
        }
    }
}

struct Pair {
    Label sign_label, control;
    int sign;
};

void walk(const Lift& lift, const std::vector<Pair>& pairs, int n, int steps,
          int trial, bool reverse) {
    for (int index = 0; index < 3; ++index) {
        const int k = reverse ? 2-index : index;
        const Pair& pair = pairs[k];
        for (int position = 0; position < 2; ++position) {
            const bool scalar = (position+k+trial+reverse) & 1;
            const Trial job{n, steps, k, trial, scalar, scalar ? 1 : pair.sign,
                            scalar ? pair.control : pair.sign_label};
            compare(lift, job, (k+scalar+trial+reverse) & 1);
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    Lift lift(fields, false);
    int reverse, x, y, k, sign;
    Z z;
    std::cin >> reverse;
    assert(reverse == 0 || reverse == 1);
    std::vector<Pair> pairs;
    while (std::cin >> x >> y >> k >> sign >> z) {
        assert(k == int(pairs.size()) && (sign == -1 || sign == 1));
        Label control(1, 0, 0);
        control.radix.real = 4*z*z*z*z;
        pairs.push_back({Label(x, y, k), control, sign});
    }
    assert(pairs.size() == 3);
    std::cout << "clock " << CLOCKS_PER_SEC << std::endl;
    walk(lift, pairs, 64, 64, 0, reverse);
    if (check) return 0;
    for (int t = 0; t < 2; ++t) walk(lift, pairs, 32768, 32, t, reverse);
    walk(lift, pairs, int(target), 12, 0, reverse);
}
