// A packet contains the same 16 columns of all 512 rows in one field.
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
#include <K.hpp>
#include <D.hpp>
#include <S.hpp>

namespace {
using oriented::S;
using oriented::U;
using dispatch_K::blocks;
using dispatch_K::epochs;
using dispatch_K::fields;
using dispatch_K::plane;
using dispatch_K::tiles;
using dispatch_K::width;
using dispatch_S::Staged;
using Banks = std::vector<original::Bank>;
constexpr int packets = tiles * fields * 2;
constexpr int tile_words = plane * fields;
static_assert(packets == 2816 && plane == 16384 && epochs == 142);

void stage(const Banks& roots, Staged* blocks_out) {
    auto full = std::make_unique<resident::Bank>();
    int copies = 0;
    for (int f = 0; f < fields; ++f) {
        resident::detail::make_roots(full.get(), oriented::primes[f]);
        for (int block = 0; block < blocks; ++block) {
            const U tag = dispatch_S::dispatch_words[block][epochs];
            for (int slot = 0; slot < 2; ++slot) {
                if (int((tag >> (4 * slot)) & 15) != f) continue;
                auto& bank = blocks_out[block].banks[slot];
                std::memset(&bank, 0xa5, sizeof(bank));
                resident::Compact expected = bank;
                // Check every intermediate image, including each masked lane.
                for (int lane = 319; lane >= 0; --lane) {
                    resident::copy_vector(bank, *full, lane);
                    if (lane < 35)
                        std::memcpy(expected.first + 2*lane, roots[f].first + 2*lane, 16);
                    if (lane >= 64 && lane < 302)
                        std::memcpy(expected.twins + (lane-64), roots[f].twins + (lane-64), 16);
                    assert(std::memcmp(&expected, &bank, sizeof(bank)) == 0);
                }
                ++copies;
            }
        }
    }
    assert(copies == 78);
    std::cout << "Staged banks and checked lane images " << copies << " " << copies*320 << "\n";
}

struct Route {
    Staged* block = nullptr;
    const resident::Compact* bank = nullptr;
};
using Routes = std::array<std::array<Route, packets>, 2>;

void decode(const Banks& roots, Staged* staged, Routes& routes) {
    // The original decoders do pointer arithmetic over the full image. Reserve
    // its address range without writing the pages. Replay only one tile below.
    std::unique_ptr<U[]> work(new U[original::words]);
    int at_epoch[2][packets]{};
    for (int e = 0; e < epochs; ++e) {
        for (int b = 0; b < blocks; ++b) {
            const auto k = dispatch_K::decode(dispatch_K::dispatch_words[b][e], work.get(), roots.data());
            if (!k.action) continue;
            const auto offset = k.address - work.get();
            const int packet = 2*(offset / plane) + (offset % plane)/16;
            assert(k.bank == &roots[packet/2 % fields]);
            assert(!at_epoch[k.action-1][packet]);
            at_epoch[k.action-1][packet] = e + 1;
        }
        for (int b = 0; b < blocks; ++b) {
            const U word = dispatch_S::dispatch_words[b][e];
            assert(((word ^ dispatch_K::dispatch_words[b][e]) & 0xff000003u) == 0);
            const auto d = dispatch_D::decode(dispatch_D::dispatch_words[b][e], work.get(), roots.data());
            const auto s = dispatch_S::decode(word, work.get(), staged[b].banks);
            assert(d.action == s.action && d.address == s.address);
            if (!s.action) continue;
            const auto offset = s.address - work.get();
            assert(offset % plane == 0 || offset % plane == 16);
            const int packet = 2*(offset / plane) + (offset % plane)/16;
            const int field = packet/2 % fields;
            assert(at_epoch[s.action-1][packet] == e + 1);
            assert(d.bank == &roots[field] && s.bank->first[0].value == S(oriented::primes[field]));
            Route& route = routes[s.action-1][packet];
            assert(!route.bank);
            route = {&staged[b], s.bank};
        }
    }
    for (const auto& direction : routes)
        for (const auto& route : direction) assert(route.bank);
}

template<bool Before, bool Inverse, class Bank>
void phase(U* data, const Bank& bank, S* scratch) {
    constexpr bool direct = std::is_same_v<Bank, original::Bank>;
    using Words = std::conditional_t<direct, original::detail::ColumnWords, resident::detail::ColumnWords>;
    Words sent[512];
    auto invoke = [&](int lane, bool capture) {
        const S q = bank.first[0].value;
        if constexpr (direct)
            original::detail::column_phase<Before,Inverse,false>(
                data, data, &bank, q, scratch, lane, sent, capture);
        else
            resident::detail::column_phase<Before,Inverse,false>(
                data, data, &bank, q, scratch, lane, sent, capture);
    };
    if constexpr (Before != Inverse) {
        for (int lane = 0; lane < 512; ++lane) invoke(lane, true);
    }
    for (int i = 0; i < 512; ++i) invoke(direct ? i : 511-i, false);
}

template<bool Inverse, class Bank>
void column(U* data, const Bank& bank, S* scratch) {
    phase<true,Inverse>(data, bank, scratch);
    phase<false,Inverse>(data, bank, scratch);
}

template<bool Inverse>
void compare(int tile, U* raw, U* staged, const Banks& roots, const Routes& routes) {
    S scratch[8192];
    for (int half = 0; half < 2*fields; ++half) {
        const int offset = (half/2)*plane + (half%2)*16;
        const auto& job = routes[Inverse][2*fields*tile + half];
        column<Inverse>(raw + offset, roots[half/2], scratch);
        column<Inverse>(staged + offset, *job.bank, job.block->column);
    }
    assert(std::equal(raw, raw + tile_words, staged));
}

template<int A>
void replay(const Banks& roots, const Routes& routes) {
    std::mt19937 rng(20261222 + A);
    std::vector<U> raw(tile_words), staged(tile_words);
    std::vector<uint8_t> bits(oriented::n);
    for (auto& bit : bits) bit = rng() & 1;
    for (int tile = 0; tile < tiles; ++tile) {
        // A small signed input to the inverse join, with a distinct sample
        // for every field, row, column, direction pair and multiplier.
        for (auto& word : raw) word = U(rng() % 2000001) - 1000000u;
        staged = raw;
        compare<true>(tile, raw.data(), staged.data(), roots, routes);
        // Exercise the real carry formulas on synthetic data. This local
        // test starts each row segment with zero predecessor words and h.
        direct::First previous{};
        S edge = 0;
        for (int i = 0; i < plane; ++i) {
            if (i % width == 0) {
                previous = {};
                edge = 0;
            }
            const U index = (i / width)*4096 + tile*width + i%width;
            const auto current = direct::recover<A>(raw.data() + i, plane, bits.data(), index);
            auto projection = direct::project<A>(current, previous.sent, rng() & 65535);
            direct::emit<A>(projection, edge, raw.data() + i, plane);
            previous = current;
            edge = projection.h;
        }
        staged = raw;
        compare<false>(tile, raw.data(), staged.data(), roots, routes);
    }
    std::cout << "Multiplier and matched column words " << A << " " << 2*tiles*tile_words << "\n";
}

template<bool Inverse>
void controls(const Banks& roots, const Routes& routes) {
    std::vector<U> input(plane);
    std::mt19937 rng(20261223 + Inverse);
    for (auto& word : input) word = rng() % 1234567;
    S scratch[8192];
    for (int field = 0; field < fields; ++field) {
        auto expected = input;
        column<Inverse>(expected.data(), roots[field], scratch);
        for (int fault = 0; fault < 2; ++fault) {
            auto bank = *routes[Inverse][2*field].bank;
            // Negate a whole weight and its matching quotient in one span.
            auto& root = fault ? bank.twins[14 + 32*Inverse].a : bank.first[1];
            root = {-root.value, -root.quotient};
            auto damaged = input;
            column<Inverse>(damaged.data(), bank, scratch);
            assert(damaged != expected);
        }
    }
}
} // namespace

int main() {
    const auto roots = original::roots();
    auto staged = std::make_unique<Staged[]>(blocks);
    stage(roots, staged.get());
    Routes routes{};
    decode(roots, staged.get(), routes);
    replay<1>(roots, routes);
    replay<3>(roots, routes);
    controls<false>(roots, routes);
    controls<true>(roots, routes);
    std::cout << "Checked K/D/S addresses 5632, rejected signed root errors 44\n";
}
