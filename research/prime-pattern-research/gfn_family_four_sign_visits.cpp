// Independent primary, restart, and verifier runs for each arithmetic variant.
#include "gfn_family_four_sign_interval.h"
#include "gfn_family_four_sign_linear.h"
#include <optional>
#include <string>

#ifdef NDEBUG
#error This comparison requires arithmetic assertions.
#endif

namespace {
using namespace sign_interval;
using namespace sign_radix4;

enum Mode { Prior, Primary, SecondRow, CachedScalar, LinearScalar };

struct Program {
    int first, width, count;
    std::string bits;
    std::array<Row, 2> rows;

    void read() {
        std::cin >> first >> width >> count >> bits;
        for (auto& row : rows) row.read();
        assert(std::cin && first == 1552 && width == 1584 && count == 7);
        assert(int(bits.size()) == first+width*count);
        assert(bits.find_first_not_of("01") == std::string::npos);
    }
};

// One checker can use the primary fast square. Its tables belong to this
// checker only. Products and the other row use the original implementation.
template<bool scalar>
struct Checker : Machine<scalar> {
    using Machine<scalar>::Machine;
    std::vector<Fold> folds;

    void square(bool triple) {
        if (folds.empty()) Machine<scalar>::square(triple);
        else paired_square<scalar, true, true>(*this, folds, triple);
    }
};

struct Result {
    std::vector<State> boundaries;
    std::array<State, 2> checks;
    Vec endpoint;
    unsigned squares = 0, products = 0;
    Time setup, primary, rows, refresh, restart, finish, total;
};

void same(const State& a, const State& b) {
    assert(a.data == b.data && a.parity == b.parity);
}

template<bool scalar>
void visit(const Lift& lift, const Label& label, int n, int sign, const Program& p,
           Mode mode, Result& result) {
    const auto cpu = std::clock();
    const auto wall = Clock::now();
    Machine<scalar> primary(lift, n, sign, label);
    const auto folds = tables(primary);
    std::array<Checker<scalar>, 2> engines{
        Checker<scalar>(lift, n, sign, label), Checker<scalar>(lift, n, sign, label)};
    if (mode >= SecondRow) engines[1].folds = tables(engines[1]);
    std::optional<sign_linear::Chain> chain;
    if constexpr (scalar) {
        if (mode >= CachedScalar) chain.emplace(primary, folds);
    } else {
        assert(mode <= SecondRow);
    }
    for (int i = 0; i < 2; ++i) fill_midpoints(engines[i].draws, 2026122301u+i);
    Vec digits(n);
    digits[n-1] = -3*primary.u*label.seed.real;
    digits[n/4-1] = 3*sign*primary.u*label.seed.radical;
    digits[3*n/4-1] = -digits[n/4-1];
    primary.enter(digits);
    const State three = primary.save_state();
    RowVerification<Checker<scalar>> verify(engines, p.rows, three, three, p.count+2);
    result.boundaries.reserve(p.count+1);
    result.setup.cpu = std::clock()-cpu;
    result.setup.wall = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-wall).count();
    int pos = 0;
    for (int i = 0; i <= p.count; ++i) {
        result.refresh.measure([&] { fill_midpoints(primary.draws, 2026122310u+i); });
        const int stop = pos+(i ? p.width : p.first);
        result.primary.measure([&] {
            if (chain) {
                const auto bits = std::string_view(p.bits).substr(pos, stop-pos);
                chain->run(bits, mode == CachedScalar ? 0 : 2);
                pos = stop;
                return;
            }
            for (; pos < stop; ++pos) {
                const bool triple = p.bits[pos] == '1';
                if (mode == Prior) paired_square<scalar, true>(primary, folds, triple);
                else paired_square<scalar, true, true>(primary, folds, triple);
            }
        });
        if (i == p.count/2) {
            result.restart.measure([&] {
                Protected copy(primary);
                copy.capture(primary.images);
                primary.images = {};
                primary.parity.clear();
                assert(copy.restore(primary));
            });
        }
        result.rows.measure([&] {
            result.boundaries.push_back(primary.save_state());
            if (i < p.count) verify.push(result.boundaries.back());
        });
    }
    assert(pos == int(p.bits.size()) && primary.squares == p.bits.size());
    result.finish.measure([&] {
        result.endpoint.resize(n);
        primary.leave(result.endpoint);
        assert(verify.verdict(result.endpoint) == 3);
    });
    for (int i = 0; i < 2; ++i) {
        result.checks[i] = engines[i].save_state();
        result.squares += engines[i].squares;
        result.products += engines[i].products;
    }
    if (n == 64) {
        assert(verify.verdict(Vec(n)) == 0);
        Vec bad = result.endpoint;
        ++bad[n/2];
        assert(verify.verdict(bad) == 0);
        Protected copy(primary);
        copy.capture(primary.images);
        ++copy.planes[1].front();
        assert(!copy.restore(primary));
        --copy.planes[1].back();
        assert(!copy.restore(primary));
    }
}

void print(const Vec& digits) {
    for (const auto& d : digits) std::cout << ' ' << d;
    std::cout << '\n';
}

template<bool scalar>
void compare(const Lift& lift, const Label& label, int n, int sign, int k, int pass,
             const Program& program, bool next, bool linear = false) {
    Result reference;
    for (int j = 0; j < 3; ++j) {
        const int offset = (k+int(scalar)+(pass ? 2-j : j))%3;
        const Mode mode = Mode((linear ? SecondRow : Prior)+offset);
        Result item;
        item.total.measure([&] { visit<scalar>(lift, label, n, sign, program, mode, item); });
        std::cout << "visit " << n << ' ' << k << ' ' << int(scalar) << ' ' << pass << ' '
                  << mode << ' ' << item.squares << ' ' << item.products;
        for (const Time& t : {item.setup, item.primary, item.rows, item.refresh,
                              item.restart, item.finish, item.total})
            std::cout << ' ' << t.cpu << ' ' << t.wall;
        std::cout << std::endl;
        if (!j) {
            reference = std::move(item);
            continue;
        }
        assert(reference.endpoint == item.endpoint);
        assert(reference.boundaries.size() == item.boundaries.size());
        for (size_t i = 0; i < item.boundaries.size(); ++i)
            same(reference.boundaries[i], item.boundaries[i]);
        for (int i = 0; i < 2; ++i) same(reference.checks[i], item.checks[i]);
    }
    // Export only after timing. Re-run one actual step from each saved
    // boundary for the separate integer check, including the next bit.
    Machine<scalar> audit(lift, n, sign, label);
    const auto folds = tables(audit);
    for (int i = 0; i <= program.count; ++i) {
        Vec sample(n);
        audit.load_state(reference.boundaries.at(i));
        audit.leave(sample);
        if (i == program.count) assert(sample == reference.endpoint);
        std::cout << "sample " << i;
        print(sample);
        fill_midpoints(audit.draws, 2026122311u+i);
        const bool triple = i == program.count ? next : program.bits[program.first+i*program.width] == '1';
        paired_square<scalar, true, true>(audit, folds, triple);
        audit.leave(sample);
        std::cout << "after " << i;
        print(sample);
    }
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc > 1 && std::string(argv[1]) == "--check";
    const bool linear = argc > 1 && std::string(argv[argc-1]) == "--linear";
    assert(argc == 1+int(check)+int(linear));
    Fields fields;
    for (U& q : fields) std::cin >> q;
    Lift lift(fields, false);
    int jobs;
    std::cin >> jobs;
    assert(std::cin && jobs > 0);
    std::cout << "clock " << CLOCKS_PER_SEC << '\n';
    for (int job = 0; job < jobs; ++job) {
        int n, pass, next, x, y, k, sign;
        Z z;
        std::cin >> n >> pass >> next >> z >> x >> y >> k >> sign;
        assert((n == 64 || (n == 4096 && !check)) && (pass == 0 || pass == 1));
        assert(k >= 0 && k <= 2 && (next == 0 || next == 1));
        Program p;
        p.read();
        if (z > 0) {
            Label control(1, 0, 0);
            control.radix.real = 4*z*z*z*z;
            compare<true>(lift, control, n, 1, k, pass, p, next, linear);
        } else {
            assert(z == 0 && !linear);
            compare<false>(lift, Label(x, y, k), n, sign, k, pass, p, next);
        }
    }
}
