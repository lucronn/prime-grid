// Six matched square paths, with independent short integer and field controls.
#include "gfn_family_four_sign_fused.h"
#include <memory>
#include <string>

#ifdef NDEBUG
#error Keep the arithmetic checks enabled
#endif

namespace {
using namespace sign_fused;

enum Arm { base, fold, wrap, both, single, all, arms };

bool needs_fold(Arm arm) {
    return arm == fold || arm == both || arm == all;
}

template<bool scalar>
void step(Machine<scalar>& machine, const std::vector<Fold>& plans, Arm arm,
          bool triple, Trace* trace = nullptr) {
    switch (arm) {
        case base:   return machine.square(triple, trace);
        case fold:   return square<true, false, false>(machine, plans, triple, trace);
        case wrap:   return square<false, true, false>(machine, plans, triple, trace);
        case both:   return square<true, true, false>(machine, plans, triple, trace);
        case single: return square<false, false, true>(machine, plans, triple, trace);
        case all:    return square<true, true, true>(machine, plans, triple, trace);
        default:     std::abort();
    }
}

template<bool scalar>
std::vector<Fold> prepare(const Machine<scalar>& machine, Arm arm) {
    std::vector<Fold> tables;
    if (needs_fold(arm)) {
        tables.reserve(5);
        for (int i = 0; i < 5; ++i) {
            tables.emplace_back(machine.plan[i], machine.filters[i], !scalar && machine.label.k != 0);
        }
    }
    return tables;
}

struct Checks {
    int short_steps = 0, fields = 0, zeros = 0, faults = 0;
};

void check_field(const Plan& plan, const Filter& filter, bool weighted,
                 const Words& input, bool zero, Checks& checks) {
    const Field field(plan.q);
    Words expected = input;
    forward(plan, expected);
    terminal(plan, expected);
    filter.apply(expected, field);
    apply(weighted ? deferred : plain, plan, expected);
    const Fold tables(plan, filter, weighted);
    Words result = input;
    square_field<true, false, false>(plan, field, result, weighted, nullptr, &tables);
    assert(expected == result);
    result = input;
    square_field<true, true, true>(plan, field, result, weighted, nullptr, &tables);
    assert(expected == result);
    ++checks.fields;
    if (zero) {
        assert(filter.delta[0].value + filter.delta[1].value == 1);
        assert(filter.delta[0].value == filter.delta[3].value);
        assert(filter.delta[1].value == filter.delta[2].value);
        ++checks.zeros;
        return;
    }
    // Damage a single constant. Recompute its quotient so that the
    // rotation still satisfies the range certificate.
    for (int fault = 0; fault < 6; ++fault) {
        Fold bad = tables;
        const U q = plan.q;
        if (fault < 4) {
            ScaleRow* rows[] = {&bad.start[0], &bad.split[0], &bad.join[0], &bad.finish[0]};
            auto& row = *rows[fault];
            row.set(3, add(row.value[3], 1, q), q);
        } else {
            auto& t = fault == 4 ? bad.wrap[0] : bad.correction[0];
            t = Twiddle::make(add(t.value, 1, q), q);
        }
        result = input;
        square_field<true, true, true>(plan, field, result, weighted, nullptr, &bad);
        assert(result != expected);
        ++checks.faults;
    }
}

// D may exceed the radix after three squares. Include the next shifted
// term in the quotient estimate and verify the entire polynomial over Z.
template<bool scalar>
void check_fraction(const Machine<scalar>& machine, const Vec& state, const Fraction& f) {
    const int n = machine.n, j = machine.j;
    const auto& label = machine.label;
    const Z a = label.radix.real, b = machine.sign*label.radix.radical;
    const Z den = norm(label.radix);
    Vec rhs(n), quotient(n), shifted(n);
    for (int i = 0; i < n; ++i) rhs[i] = f.d*(i ? state[i-1] : -state[n-1]);
    const Z scale = f.p*machine.u;
    rhs[0] -= scale*label.seed.real;
    rhs[j] -= machine.sign*scale*label.seed.radical;
    rhs[3*j] += machine.sign*scale*label.seed.radical;
    Z w;
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < n; ++i)
            shifted[i] = rhs[i]+(i ? quotient[i-1] : -quotient[n-1]);
        for (int i = 0; i < n; ++i) {
            root(w, shifted, i, j);
            const Z numerator = a*shifted[i]-b*w+den/2;
            mpz_fdiv_q(quotient[i].get_mpz_t(), numerator.get_mpz_t(), den.get_mpz_t());
        }
    }
    for (int i = 0; i < n; ++i) {
        root(w, quotient, i, j);
        const Z prev = i ? quotient[i-1] : -quotient[n-1];
        assert(a*quotient[i]+b*w-prev == rhs[i]);
    }
}

template<bool scalar>
void direct(const Lift& lift, const Label& label, int sign, int n, Checks& checks) {
    Machine<scalar> machine(lift, n, sign, label);
    fill_midpoints(machine.draws, 202612239+n);
    std::mt19937 rng(202612239+n);
    for (int slot = 0; slot < 5; ++slot) {
        const auto& p = machine.plan[slot];
        const U q = p.q;
        Words input(n);
        for (auto& x : input) x = rng()%q;
        check_field(p, machine.filters[slot], label.k != 0, input, false, checks);
        if constexpr (!scalar) {
            const U z = power(p.root, p.m/4, q);
            const U w = subtract(z, power(z, 3, q), q);
            const Element synthetic{(q+1)/2, power(add(w, w, q), q-2, q)};
            check_field(p, Filter(p, synthetic, sign), label.k != 0, input, true, checks);
        }
    }
    const Vec initial = rotated_start(label, n, sign, machine.u);
    State expected;
    for (int index = 0; index < arms; ++index) {
        const Arm arm = Arm(index);
        const auto tables = prepare(machine, arm);
        Vec state = initial;
        machine.enter(state);
        Fraction value;
        assert(rotated_certificate(machine, state, value));
        for (bool triple : {true, false, true}) {
            Trace trace(n);
            const Vec raw = direct_square(label, sign, state);
            step(machine, tables, arm, triple, &trace);
            machine.leave(state);
            check_step(machine, raw, trace, triple ? 3 : 1, state);
            value.advance(triple);
            check_fraction(machine, state, value);
            ++checks.short_steps;
        }
        if (arm == base) expected = machine.save_state();
        else assert(machine.images == expected.data && machine.parity == expected.parity);
    }
}

template<bool scalar>
State visit(const Lift& lift, const Label& label, int sign, const Vec& input,
            int k, int trial, Arm arm) {
    const int n = input.size();
    Time setup, extra, draws, entry, squares, exit;
    std::unique_ptr<Machine<scalar>> instance;
    setup.measure([&] { instance = std::make_unique<Machine<scalar>>(lift, n, sign, label); });
    auto& machine = *instance;
    std::vector<Fold> tables;
    if (needs_fold(arm)) extra.measure([&] { tables = prepare(machine, arm); });
    size_t payload = 0;
    for (const auto& table : tables) payload += table.bytes();
    draws.measure([&] { fill_midpoints(machine.draws, 202612239+6*k+trial); });
    entry.measure([&] { machine.enter(input); });
    squares.measure([&] {
        for (bool triple : {true, false, true}) step(machine, tables, arm, triple);
    });
    Vec decoded(n);
    exit.measure([&] { machine.leave(decoded); });
    std::cout << "sample " << n << " " << k << " " << scalar << " " << trial
              << " " << arm << " " << payload;
    for (const auto& clock : {setup, extra, draws, entry, squares, exit})
        std::cout << " " << clock.cpu << " " << clock.wall;
    std::cout << '\n';
    return {std::move(machine.images), std::move(machine.parity)};
}

template<bool scalar>
void compare(const Lift& lift, const Label& label, int sign, int k, int n, int trial, bool reverse) {
    const Vec input = rotated_start(label, n, sign, first_product(lift));
    State expected;
    for (int t = 0; t < arms; ++t) {
        const int pos = reverse ? arms-1-t : t;
        const Arm arm = Arm((2*k+scalar+trial+pos)%arms);
        State result = visit<scalar>(lift, label, sign, input, k, trial, arm);
        if (!t) expected = std::move(result);
        else assert(expected.data == result.data && expected.parity == result.parity);
    }
}

} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    const Lift lift(fields, false);
    const Fields proved{1053818881, 1056440321, 1074266113, 1083703297, 1085276161,
                        1091043329, 1092616193, 1095761921, 1099431937, 1102053377, 1103626241};
    std::sort(fields.begin(), fields.end());
    assert(fields == proved);
    std::cout << "clock " << CLOCKS_PER_SEC << '\n';
    Checks checks;
    int reverse, x, y, k, sign;
    Z z;
    std::cin >> reverse;
    while (std::cin >> x >> y >> k >> sign >> z) {
        Label label(x, y, k), control(1, 0, 0);
        control.radix.real = 4*z*z*z*z;
        for (int n : {64, 128, 256}) {
            for (int orientation : {-1, 1}) direct<false>(lift, label, orientation, n, checks);
            direct<true>(lift, control, 1, n, checks);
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
    std::cout << "checks " << checks.short_steps << " " << checks.fields
              << " " << checks.zeros << " " << checks.faults << '\n';
}
