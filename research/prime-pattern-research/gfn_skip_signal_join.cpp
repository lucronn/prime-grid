// Host-only replacements for grid-wide atomics, block collectives and scheduling.
namespace pair_transform::detail {
struct Trace {
    U* start;
    bool hold;
    int stores = 0;
    int waits = 0;
    int ahead = 0;
    int retries = 0;
} trace{};

U observe(const U* word) {
    assert(trace.start <= word && word < trace.start+96);
    return *word;
}

void publish(U* flag, U generation) {
    assert(observe(flag)+1 == generation);
    // Block the first high-half bootstrap until the scheduler confirms a stall.
    if (trace.hold && flag == trace.start+33 && generation == 1) return;
    *flag = generation;
    ++trace.stores;
}

template<int Count, int Stride>
bool ready(const U* flags, U generation) {
    int ahead = 0;
    for (int i=0; i<Count; ++i) {
        const U value = observe(flags+i*Stride);
        if (value < generation) {
            ++trace.retries;
            return false;
        }
        ahead += value > generation;
    }
    trace.waits += Count;
    trace.ahead += ahead;
    return true;
}

template<bool Inverse, bool Held>
Lane column_task(U* dst, const U* src, const Bank* table, S* scratch, U* flag, int tile) {
    std::array<ColumnWords,ring::threads> send;
    std::array<Lane,ring::threads> lanes;
    for (int i=0; i<ring::threads; ++i) {
        threadIdx.x = i;
        lanes[i] = column_lane_body<Inverse,Held>(dst,src,table,scratch,send.data());
    }
    const int lane = 0;
    if constexpr (Inverse) {
        // Inverse lanes have filled shared memory and reached the transpose.
        HOST_ACQUIRE
        for (auto item : lanes) item.frame.resume();
    } else {
        // Forward lanes reach the exchange first, then the transpose.
        for (auto item : lanes) item.frame.resume();
        HOST_RELEASE
        co_await std::suspend_always{};
    }
    for (auto item : lanes) item.finish();
}
} // namespace pair_transform::detail

#include <algorithm>
#include <iostream>
#include <numeric>

namespace ring {
template<int A, bool Relay>
void drive(std::array<Lane,blocks>& grid, U* flags) {
    using namespace pair_transform::detail;
    assert(std::all_of(flags,flags+96,[](U x){return x == 0;}));
    trace = {flags, A==1};
    std::array<int,blocks> order;
    std::iota(order.begin(),order.end(),0);
    std::mt19937 random(20261221+A+GFN_BASE_SHIFT);
    int rounds = 0, quiet = 0, active = blocks;
    while (active) {
        assert(++rounds < 5000);
        const int before = trace.stores;
        std::shuffle(order.begin(),order.end(),random);
        for (int id : order) {
            auto frame = grid[id].frame;
            if (frame.done()) continue;
            const int turns = A==1 ? 1 : 1+int(random()%5);
            for (int k=0; k<turns && !frame.done(); ++k) frame.resume();
            if (frame.done()) --active;
        }
        quiet = trace.stores==before ? quiet+1 : 0;
        if (quiet == 8) {
            assert(trace.hold && active == blocks && flags[33] == 0);
            constexpr int stalled = Relay ? (combine_wait ? 43 : 86) : 87;
            assert(trace.stores == stalled);
            trace.hold = false;
            if constexpr (!Relay) publish(flags+33,1);
        }
    }
    for (auto block : grid) block.frame.destroy();
    assert(!trace.hold && trace.stores == (Relay ? 6912 : 9640));
    assert(trace.waits == (Relay ? 179872 : 182600));
    assert(trace.ahead > 0 && trace.retries > 0);
    for (int j=0; j<32; ++j) {
        assert(flags[j] == (j<22 ? (Relay ? 64u : 127u) : 0u));
        assert(flags[32+j] == (j<22 ? (Relay ? 64u : 125u) : 0u));
        assert(flags[64+j] == 128u);
    }
    std::cout << "Releases " << trace.stores << ", waited words " << trace.waits
              << ", later generations " << trace.ahead << ", unready polls " << trace.retries
              << ", recovered missed release " << (A==1) << std::endl;
}
} // namespace ring
