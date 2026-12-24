// Compare primary square implementations against a shared pair of check rows.
#include "gfn_family_four_sign_interval.h"
#include "gfn_family_four_sign_radix4.h"
#include <numeric>
#include <optional>
#include <string>

#ifdef NDEBUG
#error Enable arithmetic checks
#endif

namespace {
using namespace sign_interval;
using namespace sign_radix4;

enum Path { Base, Folded, Paired, Lanes };
constexpr int block = 6;
constexpr int warm = 30;
constexpr int visits = 12;
constexpr int total = warm+visits*block;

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

template<bool scalar, bool lanes>
void schoolbook(const Lift& lift, const Label& label, int sign, Counts& counts) {
    for (int n : {64, 128, 256}) {
        Machine<scalar> machine(lift, n, sign, label);
        Vec state = rotated_start(label, n, sign, machine.u);
        machine.enter(state);
        const auto folds = tables(machine);
        for (bool triple : {false, true, true, false}) {
            Trace trace(n);
            const Vec expected = direct_square(label, sign, state);
            paired_square<scalar, lanes>(machine, folds, triple, &trace);
            machine.leave(state);
            check_step(machine, expected, trace, triple ? 3 : 1, state);
            ++counts.squares;
        }
    }
}

void exchange(Engine& primary, State& state) {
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

void recover(Engine& primary, State& state, Time& timing, bool damage) {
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

template<size_t paths>
void visit(const Lift& lift, const Label& label, int sign, int n, bool reverse,
           const std::array<Path, paths>& arms) {
    int first, width, interiors;
    std::string bits;
    std::cin >> first >> width >> interiors >> bits;
    assert(first == 12 && width == 30 && interiors == 3 && bits.size() == total);
    std::array<Row, 2> rows;
    for (auto& row : rows) row.read();
    assert(std::cin);
    Time init, plan, prefix, draws, checks, decode, verdict;
    std::array<Time, paths> restarts;
    const auto before = std::clock();
    const auto started = Clock::now();
    Engine primary(lift, n, sign, label);
    Checkers verifiers{Engine(lift, n, sign, label), Engine(lift, n, sign, label)};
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
    Verification verify(verifiers, rows, three, three, interiors+2);
    init.cpu = std::clock()-before;
    init.wall = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-started).count();
    std::vector<Fold> folds;
    plan.measure([&] { folds = tables(primary); });
    auto refresh = [&](int index) {
        draws.measure([&] { fill_midpoints(primary.draws, 2026122310u+index); });
    };
    refresh(0);
    prefix.measure([&] { advance(primary, folds, Base, bits, 0, first); });
    checks.measure([&] { verify.push(primary.save_state()); });
    refresh(1);
    prefix.measure([&] { advance(primary, folds, Base, bits, first, warm-first); });
    const auto& plane = primary.images[0];
    const auto active = std::count_if(plane.begin(), plane.end(), [](U x) { return x != 0; });
    std::cout << "start " << n << ' ' << label.k << ' ' << active << std::endl;
    std::array<State, paths> states;
    for (size_t i = 1; i < paths; ++i) states[i] = primary.save_state();
    exchange(primary, states[0]);
    // Keep each arm's own state through the whole interval.
    for (int trial = 0; trial < visits; ++trial) {
        std::array<int, paths> order;
        std::iota(order.begin(), order.end(), 0);
        const int index = paths == 2 ? trial%2 : std::min(trial, visits-1-trial);
        for (int j = 0; j < index; ++j) std::next_permutation(order.begin(), order.end());
        if (reverse) std::reverse(order.begin(), order.end());
        const int pos = warm+block*trial;
        std::array<Time, paths> cost;
        for (int path : order) {
            exchange(primary, states[path]);
            cost[path].measure([&] { advance(primary, folds, arms[path], bits, pos, block); });
            exchange(primary, states[path]);
        }
        same(states);
        const int done = pos+block;
        if (done == first+width) {
            for (int path : order)
                recover(primary, states[path], restarts[path], path == int(paths)-1);
            same(states);
        }
        if (done == first+width || done == first+2*width) {
            checks.measure([&] { verify.push(states[0]); });
            refresh((done-first)/width+1);
        }
        std::cout << "block " << trial;
        for (int path : order) std::cout << ' ' << path;
        for (const auto& time : cost) report(time);
        std::cout << std::endl;
    }
    assert(primary.squares == warm + paths*visits*block);
    exchange(primary, states.back());
    states = {};
    Vec endpoint(n);
    decode.measure([&] { primary.leave(endpoint); });
    verdict.measure([&] { assert(verify.verdict(endpoint) == 3); });
    if (n == 64) {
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
template<bool lanes>
void controls(const Lift& lift, const Label& label, Counts& counts) {
    for (int orientation : {1, -1}) {
        field_checks<lanes>(lift, label, orientation, counts);
        schoolbook<false, lanes>(lift, label, orientation, counts);
    }
    Label scalar(1, 0, 0);
    scalar.radix.real = label.radix.real;
    schoolbook<true, lanes>(lift, scalar, 1, counts);
}
} // namespace

int main(int argc, char** argv) {
    bool short_only = false, lanes = false, triage = false;
    for (int i = 1; i < argc; ++i) {
        const std::string option(argv[i]);
        if (option == "--check") short_only = true;
        else if (option == "--lanes") lanes = true;
        else if (option == "--triage") triage = true;
        else std::abort();
    }
    assert(!triage || (lanes && !short_only));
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
        assert(std::cin && (n == 64 || (n == int(target) && !short_only)));
        Label label(x, y, k);
        if (n == 64) {
            if (lanes) controls<true>(lift, label, counts);
            else controls<false>(lift, label, counts);
        }
        if (lanes) visit(lift, label, sign, n, reverse, std::array{Paired, Lanes});
        else visit(lift, label, sign, n, reverse, std::array{Base, Folded, Paired});
        if (triage && k) {
            dense(lift, label, sign, 32768);
            dense(lift, label, sign, target);
        }
    }
    std::cout << "controls " << counts.fields << ' ' << counts.zeros << ' ' << counts.squares << '\n';
}
