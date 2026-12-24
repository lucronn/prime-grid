// Compare primary square implementations against a shared pair of check rows.
#include "gfn_family_four_sign_interval.h"
#include "gfn_family_four_sign_linear.h"
#include <numeric>
#include <optional>
#include <string>

#ifdef NDEBUG
#error Enable arithmetic checks
#endif

namespace {
using namespace sign_interval;
using namespace sign_radix4;

enum Path { Base, Folded, Paired, Lanes, Carry, CachedScalar, LinearScalar };
constexpr int warm = 30;
constexpr int visits = 12;

struct Counts {
    int fields = 0, zeros = 0, squares = 0;
};

template<bool lanes>
void field_checks(const Lift& lift, const Label& label, int sign, Counts& counts) {
    std::mt19937 rng(2026122300u+label.k);
    for (int n = 64; n <= 32768; n *= 2) {
        for (int h = 0; h < 11; ++h) {
            const U q = lift.fields[h];
            const Field field(q);
            const Plan plan(q, n, sign, std::max(1, label.k));
            const U z = power(plan.root, plan.m/4, q);
            const U root2 = subtract(z, power(z, 3, q), q);
            const Element synthetic{(q+1)/2, power(add(root2, root2, q), q-2, q)};
            for (int kind = 0; kind < (h < 5 ? 2 : 1); ++kind) {
                const Filter filter(plan, kind ? synthetic : label.radix, sign);
                const Fold fold(plan, filter, label.k != 0);
                Words expected(n);
                for (int i = 0; i < n; ++i) {
                    const U values[] = {0, 1, q-1, q/2, U(rng()%q)};
                    expected[i] = values[i%5];
                }
                Words actual = expected;
                forward(plan, expected);
                terminal(plan, expected);
                if (h < 5) filter.apply(expected, field);
                apply(label.k ? deferred : plain, plan, expected);
                paired_field<lanes>(plan, field, actual, label.k != 0, h < 5 ? &fold : nullptr);
                assert(actual == expected);
                if (kind) {
                    assert(filter.delta[0].value + filter.delta[1].value == 1);
                    ++counts.zeros;
                }
                ++counts.fields;
            }
        }
    }
}

template<bool scalar, bool lanes, bool fast_carry>
void schoolbook(const Lift& lift, const Label& label, int sign, Counts& counts) {
    for (int n : {64, 128, 256}) {
        Machine<scalar> machine(lift, n, sign, label);
        Vec state = rotated_start(label, n, sign, machine.u);
        machine.enter(state);
        const auto folds = tables(machine);
        for (bool triple : {false, true, true, false}) {
            Trace trace(n);
            const Vec expected = direct_square(label, sign, state);
            if constexpr (fast_carry) {
                for (int i = 0; i < n; i += 4) {
                    machine.draws[i] = 0;
                    machine.draws[i+1] = 65535;
                }
                const State input = machine.save_state();
                Trace control(n);
                paired_square<scalar, lanes>(machine, folds, triple, &control);
                const State output = machine.save_state();
                machine.load_state(input);
                paired_square<scalar, lanes, true>(machine, folds, triple, &trace);
                assert(control.k == trace.k && control.d == trace.d);
                assert(control.h == trace.h && control.projected == trace.projected);
                assert(output.data == machine.images && output.parity == machine.parity);
            } else {
                paired_square<scalar, lanes>(machine, folds, triple, &trace);
            }
            machine.leave(state);
            check_step(machine, expected, trace, triple ? 3 : 1, state);
            ++counts.squares;
        }
    }
}

template<bool scalar>
void exchange(Machine<scalar>& primary, State& state) {
    primary.images.swap(state.data);
    primary.parity.swap(state.parity);
}

template<size_t paths>
void same(const std::array<State, paths>& states) {
    for (size_t i = 1; i < paths; ++i) {
        assert(states[i].data == states[0].data);
        assert(states[i].parity == states[0].parity);
    }
}

template<bool scalar>
void recover(Machine<scalar>& primary, State& state, Time& timing, bool damage) {
    Protected checkpoint(primary);
    timing.measure([&] { checkpoint.capture(state.data); });
    if (damage) {
        // Reject a changed payload and a second change cancelling the first sum.
        auto& row = checkpoint.planes.back();
        row.front()++;
        assert(!checkpoint.restore(primary));
        row.back()--;
        assert(!checkpoint.restore(primary));
        row.front()--;
        row.back()++;
    }
    timing.measure([&] {
        state.data = {};
        state.parity.clear();
        assert(checkpoint.restore(primary));
        exchange(primary, state);
    });
}

void advance(Engine& machine, const std::vector<Fold>& folds, int path,
             const std::string& bits, int start, int length) {
    for (int pos = start; pos < start+length; ++pos) {
        const bool triple = bits[pos] == '1';
        switch (path) {
            case Base: machine.square(triple); break;
            case Folded: square<true, true, true>(machine, folds, triple, nullptr); break;
            case Paired: paired_square(machine, folds, triple); break;
            case Lanes: paired_square<false, true>(machine, folds, triple); break;
            case Carry: paired_square<false, true, true>(machine, folds, triple); break;
            default: std::abort();
        }
    }
}

void report(const Time& timing) {
    std::cout << ' ' << timing.cpu << ' ' << timing.wall;
}

// Alternate the lead field by field. Only the first five require a fold.
void dense(const Lift& lift, const Label& label, int sign, int n) {
    Time setup, pair, lanes;
    std::mt19937 rng(2026122400u+label.k);
    for (int h = 0; h < 11; ++h) {
        const U q = lift.fields[h];
        const Field field(q);
        std::optional<Plan> plan;
        std::optional<Fold> fold;
        setup.measure([&] {
            plan.emplace(q, n, sign, label.k);
            if (h < 5) fold.emplace(*plan, Filter(*plan, label.radix, sign), true);
        });
        const auto* table = fold ? &*fold : nullptr;
        Words a(n);
        for (auto& x : a) x = rng()%q;
        Words b = a;
        auto old_path = [&] { paired_field(*plan, field, a, true, table); };
        auto new_path = [&] { paired_field<true>(*plan, field, b, true, table); };
        if ((h + label.k) % 2) {
            pair.measure(old_path);
            lanes.measure(new_path);
        } else {
            lanes.measure(new_path);
            pair.measure(old_path);
        }
        assert(a == b);
    }
    std::cout << "dense " << n << ' ' << label.k;
    for (const auto& cost : {setup, pair, lanes}) report(cost);
    std::cout << std::endl;
}

void carry_pairs(const Lift& lift, const Label& label, int sign) {
    const int n = 32768;
    Engine primary(lift, n, sign, label);
    primary.enter(rotated_start(label, n, sign, primary.u));
    const auto folds = tables(primary);
    std::array<State, 2> states;
    states[1] = primary.save_state();
    exchange(primary, states[0]);
    std::array<Time, 2> cost;
    const std::string bits = "10100110";
    for (int pos = 0; pos < int(bits.size()); ++pos) {
        for (int turn = 0; turn < 2; ++turn) {
            const int index = (turn+pos+label.k)%2;
            exchange(primary, states[index]);
            auto step = [&] { advance(primary, folds, index ? Carry : Lanes, bits, pos, 1); };
            if (pos < 2) step();
            else cost[index].measure(step);
            exchange(primary, states[index]);
        }
        same(states);
    }
    std::cout << "carry " << label.k;
    for (auto& time : cost) report(time);
    std::cout << std::endl;
}

template<bool scalar = false, size_t paths>
void visit(const Lift& lift, const Label& label, int sign, int n, bool reverse,
           const std::array<Path, paths>& arms, bool span = false) {
    int first, width, interiors;
    std::string bits;
    std::cin >> first >> width >> interiors >> bits;
    const bool fast_carry = arms.back() == Carry || scalar;
    const int block = fast_carry ? 12 : 6;
    const int chunks = span ? interiors+1 : visits;
    if (span) {
        assert(fast_carry && paths == 2 && width == 1584 && first > 0 && first < width);
        assert(interiors >= 2 && interiors < width-1 && bits.size() <= (1u<<20));
    } else {
        assert(first == (fast_carry ? 30 : 12) && width == (fast_carry ? 48 : 30));
        assert(interiors == 3 && int(bits.size()) == warm+block*visits);
    }
    assert(first+interiors*width == int(bits.size()));
    std::array<Row, 2> rows;
    for (auto& row : rows) row.read();
    assert(std::cin);
    Time init, plan, prefix, draws, checks, decode, verdict;
    std::array<Time, paths> restarts;
    const auto before = std::clock();
    const auto started = Clock::now();
    using Arithmetic = Machine<scalar>;
    Arithmetic primary(lift, n, sign, label);
    std::array<Arithmetic, 2> verifiers{Arithmetic(lift, n, sign, label), Arithmetic(lift, n, sign, label)};
    for (int i = 0; i < 2; ++i) fill_midpoints(verifiers[i].draws, 2026122301u+i);
    // D*3 with D = U J^(-1) (1+S)^k. The leading exponent bit is one.
    {
        Vec digits(n);
        digits[n-1] = -3*primary.u*label.seed.real;
        digits[n/4-1] = 3*sign*primary.u*label.seed.radical;
        digits[3*n/4-1] = -digits[n/4-1];
        primary.enter(digits);
    }
    const State three = primary.save_state();
    RowVerification<Arithmetic> verify(verifiers, rows, three, three, interiors+2);
    init.cpu = std::clock()-before;
    init.wall = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-started).count();
    std::vector<Fold> folds;
    std::optional<sign_linear::Chain> chain;
    plan.measure([&] {
        folds = tables(primary);
        if constexpr (scalar) chain.emplace(primary, folds);
    });
    auto run = [&](Path path, int pos, int length) {
        if constexpr (scalar) {
            assert(path == Base || path == CachedScalar || path == LinearScalar);
            chain->run(std::string_view(bits).substr(pos, length), path == LinearScalar ? 2 : 0);
        } else {
            advance(primary, folds, path, bits, pos, length);
        }
    };
    auto refresh = [&](int index) {
        draws.measure([&] { fill_midpoints(primary.draws, 2026122310u+index); });
    };
    refresh(0);
    if (!span) {
        prefix.measure([&] { run(Base, 0, first); });
        checks.measure([&] { verify.push(primary.save_state()); });
        refresh(1);
        prefix.measure([&] { run(Base, first, warm-first); });
    }
    const auto& plane = primary.images[0];
    const auto active = std::count_if(plane.begin(), plane.end(), [](U x) { return x != 0; });
    std::cout << "start " << n << ' ' << label.k << ' ' << active << std::endl;
    std::array<State, paths> states;
    for (size_t i = 1; i < paths; ++i) states[i] = primary.save_state();
    exchange(primary, states[0]);
    // Keep each arm's own state through the whole interval.
    int pos = span ? 0 : warm;
    const int restore_at = first+width*(span ? interiors/2 : 1);
    for (int trial = 0; trial < chunks; ++trial) {
        std::array<int, paths> order;
        std::iota(order.begin(), order.end(), 0);
        const int index = paths == 2 ? trial%2 : std::min(trial, visits-1-trial);
        for (int j = 0; j < index; ++j) std::next_permutation(order.begin(), order.end());
        if (reverse) std::reverse(order.begin(), order.end());
        const int length = span ? (trial == 0 ? first : width) : block;
        std::array<Time, paths> cost;
        for (int path : order) {
            exchange(primary, states[path]);
            cost[path].measure([&] { run(arms[path], pos, length); });
            exchange(primary, states[path]);
        }
        same(states);
        pos += length;
        if (pos == restore_at) {
            for (int path : order)
                recover(primary, states[path], restarts[path], fast_carry || path == int(paths)-1);
            same(states);
        }
        if (pos < int(bits.size()) && (pos-first)%width == 0) {
            checks.measure([&] { verify.push(states[0]); });
            refresh((pos-first)/width+1);
            if (span) {
                // Export agreed samples for the separate integer check.
                Vec sample(n);
                exchange(primary, states[0]);
                primary.leave(sample);
                exchange(primary, states[0]);
                std::cout << "sample " << pos;
                for (const auto& digit : sample) std::cout << ' ' << digit;
                std::cout << '\n';
            }
        }
        std::cout << "block " << trial;
        for (int path : order) std::cout << ' ' << path;
        for (const auto& time : cost) report(time);
        std::cout << std::endl;
    }
    assert(pos == int(bits.size()));
    const size_t initial = span ? 0 : warm;
    assert(primary.squares == initial+paths*(bits.size()-initial));
    exchange(primary, states.back());
    states = {};
    Vec endpoint(n);
    decode.measure([&] { primary.leave(endpoint); });
    bool matches = false;
    verdict.measure([&] {
        assert(verify.verdict(endpoint) == 3);
        if (span && bits.size() < (1u<<20)) {
            // All complete reduced controls have P = 5 mod 12, so expect -1.
            Vec minus_one(n);
            minus_one[n-1] = primary.u*label.seed.real;
            minus_one[n/4-1] = -sign*primary.u*label.seed.radical;
            minus_one[3*n/4-1] = -minus_one[n/4-1];
            matches = equal(primary, endpoint, minus_one);
        }
    });
    if (span && bits.size() < (1u<<20)) std::cout << "euler " << matches << '\n';
    if (n == 64 || span) {
        assert(verify.verdict(Vec(n)) == 0);
        ++endpoint[n/2];
        assert(verify.verdict(endpoint) == 0);
        --endpoint[n/2];
        std::cout << "endpoint";
        for (const auto& digit : endpoint) std::cout << ' ' << digit;
        std::cout << '\n';
    }
    std::cout << "checked " << verifiers[0].squares+verifiers[1].squares << ' '
              << verifiers[0].products+verifiers[1].products;
    for (auto& time : {init, plan, prefix, draws, checks, decode, verdict}) report(time);
    for (const auto& time : restarts) report(time);
    std::cout << std::endl;
}

template<bool lanes, bool fast_carry = false>
void controls(const Lift& lift, const Label& label, Counts& counts) {
    for (int orientation : {1, -1}) {
        field_checks<lanes>(lift, label, orientation, counts);
        schoolbook<false, lanes, fast_carry>(lift, label, orientation, counts);
    }
    Label scalar(1, 0, 0);
    scalar.radix.real = label.radix.real;
    schoolbook<true, lanes, fast_carry>(lift, scalar, 1, counts);
}
} // namespace

int main(int argc, char** argv) {
    bool short_only = false, lanes = false, triage = false, fast_carry = false, span = false;
    bool scalar = false;
    for (int i = 1; i < argc; ++i) {
        const std::string option(argv[i]);
        if (option == "--check") short_only = true;
        else if (option == "--lanes") lanes = true;
        else if (option == "--triage") triage = true;
        else if (option == "--carry") fast_carry = true;
        else if (option == "--span") span = true;
        else if (option == "--linear") scalar = true;
        else std::abort();
    }
    assert(!scalar || !(span || triage || lanes || fast_carry));
    assert(!triage || (lanes && !short_only && !fast_carry));
    assert(!span || (fast_carry && !lanes && !triage));
    Fields fields;
    for (U& q : fields) std::cin >> q;
    Lift lift(fields, false);
    int reverse, count;
    std::cin >> reverse >> count;
    std::cout << "clock " << CLOCKS_PER_SEC << std::endl;
    Counts counts;
    for (int i = 0; i < count; ++i) {
        int x, y, k, sign, n;
        std::cin >> x >> y >> k >> sign >> n;
        assert(std::cin);
        if (scalar) {
            Z z;
            std::cin >> z;
            assert(std::cin && z > 0 && (n == 64 || (n == int(target) && !short_only)));
            Label control(1, 0, 0);
            control.radix.real = 4*z*z*z*z;
            visit<true>(lift, control, 1, n, reverse, std::array{CachedScalar, LinearScalar});
            continue;
        }
        Label label(x, y, k);
        if (span) {
            assert(n >= 64 && n <= 1024 && !(n & (n-1)) && (k == 1 || k == 2));
            visit(lift, label, sign, n, k == 2, std::array{Lanes, Carry}, true);
            continue;
        }
        assert(n == 64 || (n == int(target) && !short_only));
        if (n == 64) {
            if (fast_carry) controls<true, true>(lift, label, counts);
            else if (lanes) controls<true>(lift, label, counts);
            else controls<false>(lift, label, counts);
        }
        if (fast_carry) visit(lift, label, sign, n, reverse, std::array{Lanes, Carry});
        else if (lanes) visit(lift, label, sign, n, reverse, std::array{Paired, Lanes});
        else visit(lift, label, sign, n, reverse, std::array{Base, Folded, Paired});
        if (fast_carry && n == 64 && !short_only) carry_pairs(lift, label, sign);
        if (triage && k) {
            dense(lift, label, sign, 32768);
            dense(lift, label, sign, target);
        }
    }
    std::cout << "controls " << counts.fields << ' ' << counts.zeros << ' ' << counts.squares << '\n';
}
