#pragma once

#include "gfn_family_four_sign_vector.h"

namespace sign_interval {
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
template<class Arithmetic>
struct RowCursor {
    const Row& row;
    Arithmetic& engine;
    std::vector<State> temp;
    size_t index = 0;
    bool left_loaded = false;

    RowCursor(const Row& row, Arithmetic& engine) : row(row), engine(engine), temp(row.slots) {}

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
template<class Arithmetic>
inline bool equal(const Arithmetic& machine, const Vec& left, Vec right) {
    right.front() = -right.front();
    std::rotate(right.begin(), right.begin()+1, right.end());
    return equivalent(machine.label, machine.sign, 1, left, right);
}

template<class Arithmetic>
struct RowVerification {
    std::array<RowCursor<Arithmetic>, 2> cursors;
    const State& three;
    const State& seed;
    const int fixed;
    int position = 2;

    RowVerification(std::array<Arithmetic, 2>& engines, const std::array<Row, 2>& rows,
                    const State& three, const State& seed, int fixed) :
        cursors{RowCursor<Arithmetic>(rows[0], engines[0]), RowCursor<Arithmetic>(rows[1], engines[1])},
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

using Cursor = RowCursor<Engine>;
using Verification = RowVerification<Engine>;

} // namespace sign_interval
