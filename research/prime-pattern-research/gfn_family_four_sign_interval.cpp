// Run one interval of resident prime-test arithmetic and both independent checks.
#include "gfn_family_four_sign_vector.h"
#include <string>

#ifdef NDEBUG
#error Interval replay requires assertions
#endif

namespace {
using namespace sign_vector;
using Engine = Machine<false>;

struct Op {
    int left, right, code, dest;
};

struct Row {
    int slots;
    std::vector<Op> steps;

    void read() {
        int count;
        std::cin >> slots >> count;
        assert(slots >= 0 && slots < 16 && count > 0);
        steps.resize(count);
        for (auto& op : steps)
            std::cin >> op.left >> op.right >> op.code >> op.dest;
    }

};

using Checkers = std::array<Engine, 2>;

// Interior references in the programs are monotone. Keep only the
// constant, seed, current sample, and a few live arithmetic temporaries.
struct Cursor {
    const Row& row;
    Engine& engine;
    std::vector<State> temp;
    size_t index = 0;
    bool left_loaded = false;

    Cursor(const Row& row, Engine& engine) : row(row), engine(engine), temp(row.slots) {}

    void consume(int position, int fixed, const State& three,
                 const State& seed, const State& sample) {
        auto ready = [&](int id) { return id <= position || id >= fixed; };
        auto state = [&](int id) -> const State& {
            if (id >= fixed) return temp.at(id-fixed);
            if (id == 0) return three;
            if (id == 1) return seed;
            assert(id == position);
            return sample;
        };
        while (index < row.steps.size()) {
            const auto op = row.steps[index];
            if (!ready(op.left)) break;
            // The first unweighted product can span two sample arrivals.
            if (!left_loaded && op.left >= 0) engine.load_state(state(op.left));
            left_loaded = !ready(op.right);
            if (left_loaded) break;
            if (op.code == 2) engine.multiply(state(op.right));
            else engine.square(op.code == 1);
            if (op.dest >= 0) {
                State& output = temp.at(op.dest-fixed);
                engine.images.swap(output.data);
                engine.parity.swap(output.parity);
            }
            ++index;
        }
    }
};

// Compare two states at the same scale. Move the right argument by
// J^-1 so that the old endpoint witness tests right-left directly.
bool equal(const Engine& machine, const Vec& left, Vec right) {
    right.front() = -right.front();
    std::rotate(right.begin(), right.begin()+1, right.end());
    return equivalent(machine.label, machine.sign, 1, left, right);
}

struct Verification {
    std::array<Cursor, 2> cursors;
    const State& three;
    const State& seed;
    const int fixed;
    int position = 2;

    Verification(Checkers& engines, const std::array<Row, 2>& rows,
                 const State& three, const State& seed, int fixed) :
        cursors{Cursor(rows[0], engines[0]), Cursor(rows[1], engines[1])},
        three(three), seed(seed), fixed(fixed) {}

    void push(const State& sample) {
        for (auto& cursor : cursors)
            cursor.consume(position, fixed, three, seed, sample);
        ++position;
    }

    unsigned verdict(const Vec& endpoint) const {
        assert(position == fixed);
        if (equal(cursors[0].engine, endpoint, Vec(endpoint.size()))) return 0;
        unsigned mask = 0;
        for (int i = 0; i < 2; ++i) {
            const auto& cursor = cursors[i];
            assert(cursor.index == cursor.row.steps.size());
            Vec observed(endpoint.size());
            cursor.engine.leave(observed);
            if (equal(cursor.engine, endpoint, observed)) mask |= 1u << i;
        }
        return mask;
    }
};

unsigned replay(Checkers& engines, const std::array<Row, 2>& rows,
                const std::vector<State>& archive, const Vec& endpoint) {
    Verification check(engines, rows, archive[0], archive[1], archive.size());
    for (size_t i = 2; i < archive.size(); ++i) check.push(archive[i]);
    return check.verdict(endpoint);
}

void run(int index, const Lift& lift) {
    int x, y, weight, sign, first, width, count;
    std::string bits;
    std::cin >> x >> y >> weight >> sign >> first >> width >> count >> bits;
    assert(std::cin && int(bits.size()) == first+count*width);
    const bool full = bits.size() == 1u << 20;
    std::array<std::array<Row, 2>, 2> scans;
    for (auto& rows : scans)
        for (Row& row : rows) row.read();
    assert(std::cin);
    const int n = 64;
    Label label(x, y, weight);
    Engine primary(lift, n, sign, label);
    Checkers checking{Engine(lift, n, sign, label), Engine(lift, n, sign, label)};
    fill_midpoints(primary.draws, 202612230u+index);
    for (auto& engine : checking) engine.draws = primary.draws;
    auto constant = [&](int value) {
        Vec digits(n);
        digits[n-1] = -value*primary.u*label.seed.real;
        digits[n/4-1] = value*sign*primary.u*label.seed.radical;
        digits[3*n/4-1] = -digits[n/4-1];
        primary.enter(digits);
        return primary.save_state();
    };
    const State three = constant(3);
    const State seed = constant(full ? 3 : 5);
    Verification live(checking, scans[1], three, seed, count+2);
    // Only the subsequent timing comparisons read the short-ring archive.
    std::vector<State> samples{three, seed};
    samples.reserve(count+2);
    Time main_time, save_time, live_time;
    Protected saved(primary);
    Vec endpoint(n);
    main_time.measure([&] {
        int position = 0;
        for (int chunk = 0; chunk <= count; ++chunk) {
            const int length = chunk ? width : first;
            for (int i = 0; i < length; ++i)
                primary.square(bits[position++] == '1');
            if (chunk == count/2) {
                save_time.measure([&] {
                    saved.capture(primary.images);
                    primary.images = {};
                    primary.parity.clear();
                    assert(saved.restore(primary));
                });
            }
            if (chunk < count) {
                State current = primary.save_state();
                live_time.measure([&] { live.push(current); });
                samples.push_back(std::move(current));
            }
        }
        primary.leave(endpoint);
        live_time.measure([&] { assert(live.verdict(endpoint) == 3); });
    });
    assert(primary.squares == bits.size() && samples.size() == size_t(count+2));
    std::cout << "endpoint " << index;
    for (const auto& x : endpoint) std::cout << " " << x;
    std::cout << "\nprimary " << index << " " << main_time.cpu << " " << main_time.wall
              << " " << save_time.cpu << " " << save_time.wall
              << " " << live_time.cpu << " " << live_time.wall << std::endl;

    for (int trial = 0; trial <= (full ? 6 : 0); ++trial) {
        for (int visit = 0; visit < 2; ++visit) {
            const int mode = (visit+trial)&1;
            Time timing;
            for (auto& engine : checking) engine.squares = engine.products = 0;
            timing.measure([&] { assert(replay(checking, scans[mode], samples, endpoint) == 3); });
            std::cout << "verified " << index << " " << trial << " " << mode
                      << " " << checking[0].squares+checking[1].squares
                      << " " << checking[0].products+checking[1].products
                      << " " << timing.cpu << " " << timing.wall << '\n';
        }
    }
    if (!full) {
        for (const auto& rows : scans) {
            assert(replay(checking, rows, samples, Vec(n)) == 0);
            ++endpoint[n/2];
            assert(replay(checking, rows, samples, endpoint) == 0);
            --endpoint[n/2];
            // Replace an interior by a coherent zero in all fields.
            auto& interior = samples.at(2+count/2);
            State prior = interior;
            primary.enter(Vec(n));
            interior = primary.save_state();
            assert(replay(checking, rows, samples, endpoint) == 0);
            interior = std::move(prior);
        }
    }
}
} // namespace

int main() {
    Fields fields;
    for (U& field : fields) std::cin >> field;
    Lift lift(fields, false);
    int cases;
    std::cin >> cases;
    std::cout << "clock " << CLOCKS_PER_SEC << std::endl;
    for (int i = 0; i < cases; ++i) run(i, lift);
}
