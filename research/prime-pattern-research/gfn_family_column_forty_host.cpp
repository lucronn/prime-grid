// Replay the generated block decisions, then materialize only one tile at a time.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <type_traits>
#include <gfn_discovery_direct_carry.cuh>
#include <original.cuh>
#include <resident.cuh>
#include <S.hpp>

namespace {
using namespace dispatch_S;
using Banks = std::vector<original::Bank>;
constexpr int tile_words = fields*plane;

struct Route {
    Staged* block = nullptr;
    int lanes = 0;
};
using Routes = std::array<std::array<Route, 4*fields*tiles>, 2>;

void decode(const Banks& roots, Staged* staged, Routes& routes) {
    struct Owner { int field, wide; bool inverse; int narrow; };
    constexpr Owner owners[blocks] = {
#include "owners.inc"
    };
    std::unique_ptr<U[]> image(new U[original::words]);
    U* work = image.get();
    auto full = std::make_unique<resident::Bank>();
    int current = -1;
    int copies = 0;
    auto copy = [&](int field, Staged& a, int lane) {
        assert(field >= 0 && field < fields);
        if (current != field) {
            resident::detail::make_roots(full.get(), oriented::primes[field]);
            current = field;
        }
        resident::copy_vector(a.bank, *full, lane);
        if (lane == 319) {
            assert(!std::memcmp(a.bank.first, roots[field].first, sizeof(a.bank.first)));
            assert(!std::memcmp(a.bank.twins, roots[field].twins, sizeof(a.bank.twins)));
            ++copies;
        }
    };
    auto record = [&](bool inverse, U* addr, Staged& a, int e, int lane, int span) {
        const auto offset = addr - work;
        assert(offset >= 0 && offset < original::words);
        const int tile = offset / tile_words;
        const int field = offset / plane % fields;
        const int col = offset % plane;
        assert(col % span == 0 && col + span <= width);
        const int inverse_epoch = tile == tiles-1 ? 0 : tile;
        assert(e == (inverse ? inverse_epoch : tile+2));
        const auto& owner = owners[&a - staged];
        assert(field == owner.field);
        assert(col == (span == 8 ? owner.narrow : owner.wide));
        if (span == 16) assert(inverse == (owner.inverse || e == 0));
        assert(a.bank.first[0].value == S(oriented::primes[field]));
        const bool split = inverse && tile < 127 && field < 4 && col >= 16;
        assert(span == (split ? 8 : 16));
        for (int k = 0; k < span/8; ++k) {
            auto& r = routes[inverse][4*(tile*fields+field)+col/8+k];
            if (!r.block) r.block = &a;
            assert(r.block == &a && lane == r.lanes);
            ++r.lanes;
        }
    };
    for (int id = 0; id < blocks; ++id)
        for (int lane = 0; lane < block_threads; ++lane) {
#include "schedule.inc"
        }
    int wide = 0, narrow = 0;
    for (const auto& direction : routes)
        for (const auto& r : direction) {
            assert(r.block && (r.lanes == 512 || r.lanes == 256));
            if (r.lanes == 512) ++wide;
            else ++narrow;
        }
    assert(copies == 40 && wide == 2*5124 && narrow == 1016);
    std::cout << "Banks, wide jobs, narrow jobs " << copies << " " << wide/2 << " " << narrow << "\n";
}

#include "phases.inc"

void narrow(U* data, Staged& a) {
    resident::detail::ColumnWords sent[512];
    const S q = a.bank.first[0].value;
    const auto bank = a.bank;
    const auto guard = a.column[4095];
    a.narrow[0] = 0;
    // Finish the complete pre-barrier pass, then snapshot the XOR-16 inputs
    // before letting any lane update the result.
    for (int pass = 0; pass < 3; ++pass)
        for (int physical = 255; physical >= 0; --physical) {
#include "lane.inc"
            assert(lane >= 0 && lane < 512 && (lane & 8) == 0);
            if (pass == 0)
                resident::detail::narrow_phase<true,true,false>(
                    data, data, &a.bank, q, a.narrow, lane, sent, false);
            else
                resident::detail::narrow_phase<false,true,false>(
                    data, data, &a.bank, q, a.narrow, lane, sent, pass == 1);
        }
    assert(!std::memcmp(&guard, &a.column[4095], sizeof(guard)));
    assert(!std::memcmp(&bank, &a.bank, sizeof(bank)));
}

template<bool Inverse>
void compare(int tile, U* raw, U* staged, const Banks& roots, const Routes& routes) {
    S scratch[8192];
    for (int f = 0; f < fields; ++f) {
        for (int col = 0; col < width; col += 16)
            column<Inverse>(raw + f*plane+col, roots[f], scratch);
        for (int col = 0; col < width;) {
            const auto& job = routes[Inverse][4*(fields*tile+f)+col/8];
            U* addr = staged + f*plane+col;
            if (job.lanes == 256) {
                narrow(addr, *job.block);
                col += 8;
            } else {
                column<Inverse>(addr, job.block->bank, job.block->column);
                col += 16;
            }
        }
    }
    assert(std::equal(raw, raw+tile_words, staged));
}

#include "samples.inc"

template<bool Inverse>
int controls(const Routes& routes) {
    std::vector<U> input(plane);
    std::mt19937 rng(20261223 + Inverse);
    for (auto& word : input) word = rng() % 1234567;
    int faults = 0;
    for (int f = 0; f < fields; ++f) {
        for (int k = 0; k < 4; ++k) {
            const auto& job = routes[Inverse][4*f+k];
            if (job.lanes == 512 && k%2) continue;
            auto run = [&](Staged& block) {
                auto data = input;
                if (job.lanes == 256) narrow(data.data()+8*k, block);
                else column<Inverse>(data.data()+8*k, block.bank, block.column);
                return data;
            };
            const auto expected = run(*job.block);
            for (int fault = 0; fault < 2; ++fault) {
                auto damaged = *job.block;
                auto& root = fault ? damaged.bank.twins[14+32*Inverse].a : damaged.bank.first[1];
                root = {-root.value, -root.quotient};
                assert(run(damaged) != expected);
                ++faults;
            }
        }
    }
    return faults;
}
} // namespace

int main() {
    const auto roots = original::roots();
    auto staged = std::make_unique<Staged[]>(blocks);
    Routes routes{};
    decode(roots, staged.get(), routes);
    replay<1>(roots, routes);
    replay<3>(roots, routes);
    const int faults = controls<false>(routes) + controls<true>(routes);
    assert(faults == 96);
    std::cout << "Detected signed root faults " << faults << "\n";
}
