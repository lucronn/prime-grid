// Compare matched scalar and signed prime candidates on a common field engine.
#include "gfn_family_four_sign_stream.h"
#include <string>

#ifdef NDEBUG
#error Checks are mandatory.
#endif

namespace {
using namespace sign_stream;

Label fourth_power(const Z& z) {
    Label label(1, 0, 0);
    label.radix.real = 4*z*z*z*z;
    return label;
}

void compare_specialization(const Lift& lift, const Label& control, int n) {
    Stream<true> scalar(lift, n, 1, control);
    Rotated general(lift, n, 1, control);
    Vec state = rotated_start(control, n, 1, scalar.u);
    scalar.enter(state);
    general.enter(state);
    for (int bit : bits) {
        scalar.step(bit);
        general.step(bit);
        assert(scalar.images == general.images && scalar.parity == general.parity);
    }
}

struct Expected {
    Images words;
    std::vector<uint8_t> parity;
};

// Build only one plan at a time. Warm up and verify each endpoint before
// its timed visits. Exclude all setup, initial encoding and output checks.
template<bool scalar>
void visit(const Lift& lift, int n, const Label& label, int sign, Expected& expected,
           int k, int trial) {
    Stream<scalar> engine(lift, n, sign, label);
    Vec state = rotated_start(label, n, sign, engine.u);
    if (trial < 0) {
        rotated_walk(engine, state, true);
        expected.words.swap(engine.images);
        expected.parity.swap(engine.parity);
        return;
    }
    engine.enter(state);
    Time measured;
    measured.measure([&] {
        for (int bit : bits) engine.step(bit);
    });
    assert(expected.words == engine.images && expected.parity == engine.parity);
    std::cout << "time " << n << " " << k << " " << trial << " " << int(!scalar)
              << " " << measured.cpu << " " << measured.wall << '\n';
}

struct Match {
    Label candidate, control;
    int sign;
};

void measure(const Lift& lift, const Match& match, int n, bool reverse) {
    const int k = match.candidate.k;
    Expected plain, signed_data;
    const int trials = n == int(target) ? 2 : 6;
    for (int t = -1; t < trials; ++t) {
        for (int pos = 0; pos < 2; ++pos) {
            if ((t+2+pos+k+reverse) % 2)
                visit<false>(lift, n, match.candidate, match.sign, signed_data, k, t);
            else
                visit<true>(lift, n, match.control, 1, plain, k, t);
        }
    }
    std::cout.flush();
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (U& q : fields) std::cin >> q;
    Lift lift(fields, false);
    int reverse;
    std::cin >> reverse;
    std::vector<Match> labels;
    int x, y, k, sign, checks = 0;
    Z z;
    while (std::cin >> x >> y >> k >> sign >> z) {
        assert(k == int(labels.size()) && (sign == -1 || sign == 1));
        Match pair{Label(x, y, k), fourth_power(z), sign};
        for (int n : {64, 128, 256}) {
            small<true>(lift, pair.control, n, 1);
            small(lift, pair.candidate, n, sign);
            compare_specialization(lift, pair.control, n);
            ++checks;
        }
        labels.push_back(pair);
    }
    assert(labels.size() == 3 && checks == 9);
    std::cout << "checks " << checks << " " << CLOCKS_PER_SEC << std::endl;
    if (check) return 0;
    for (int n : {32768, int(target)}) {
        for (const auto& pair : labels) measure(lift, pair, n, reverse);
    }
}
