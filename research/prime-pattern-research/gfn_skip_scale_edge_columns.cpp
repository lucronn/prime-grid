// CPU lane replay. The generated headers contain the ordinary reference and
// the packed device code with warp and block synchronization as suspensions.
#include <algorithm>
#include <array>
#include <cassert>
#include <coroutine>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include <vector>
#include "reference.h"

enum class Stage { wide, narrow, exchange };

struct Thread {
    struct promise_type {
        Stage stage{};
        Thread get_return_object() {
            return {std::coroutine_handle<promise_type>::from_promise(*this)};
        }
        std::suspend_never initial_suspend() noexcept { return {}; }
        std::suspend_always final_suspend() noexcept { return {}; }
        std::suspend_always yield_value(Stage s) { stage = s; return {}; }
        void return_void() {}
        void unhandled_exception() { std::terminate(); }
    };
    std::coroutine_handle<promise_type> frame;
};

struct Shared {
    std::array<int32_t,8192> words{};
    std::array<unsigned char,8192> count{};
    bool reading = false;
    int writes = 0, reads = 0;

    int32_t& operator[](int index) {
        assert(0 <= index && index < 8192);
        assert(count[index] == int(reading));
        ++count[index];
        if (reading) ++reads;
        else ++writes;
        return words[index];
    }
};

#include "packed.h"

namespace {
using namespace pair_transform;

// The actual partial and full tiles rendezvous at different named barriers.
// Snapshot each partner before any lane consumes the exchange.
template<bool Inverse, bool Held>
void piece(U* dst, const U* src, const Bank* table, bool narrow, bool damage) {
    const int count = narrow ? 256 : 512;
    const Stage sync = narrow ? Stage::narrow : Stage::wide;
    std::array<detail::ColumnWords,512> peer;
    std::array<Thread,512> threads;
    std::array<bool,512> covered{};
    Shared shared;
    for (int u=0; u<count; ++u) {
        const int lane = mapping::virtual_lane(u,narrow);
        assert(lane>=0 && lane<512 && !covered[lane]);
        assert(mapping::virtual_lane(u^16,narrow) == (lane^16));
        assert(!narrow || !(lane&8));
        covered[lane] = true;
        threads[u] = detail::ring_columns<Inverse,Held>(dst,src,table,shared,lane,narrow,
                                                       peer.data(),u,damage);
    }
    for (Stage expected : {Inverse ? sync : Stage::exchange, Inverse ? Stage::exchange : sync}) {
        for (int u=0; u<count; ++u) {
            const auto frame = threads[u].frame;
            assert(!frame.done() && frame.promise().stage==expected);
        }
        if (expected == sync) {
            assert(shared.writes == 16*count && shared.reads == 0);
            shared.reading = true;
        }
        for (int u=0; u<count; ++u) threads[u].frame.resume();
    }
    for (int u=0; u<count; ++u) {
        assert(threads[u].frame.done());
        threads[u].frame.destroy();
    }
    assert(shared.reads==16*count);
}

// Check all 32 column offsets and all 512 rows bit for bit. The wide CPU
// oracle reads the full-pitch layout and computes its own shared transpose.
template<bool Inverse, bool Held>
int panel(const Bank* table, bool narrow, bool damage, std::mt19937& rng) {
    constexpr U poison = 0x80000000u;
    std::vector<U> original(size,poison), actual(size,poison);
    std::vector<U> packed(512*32,poison);
    const S q = table->first[0].value;
    std::uniform_int_distribution<S> random(Inverse ? -q/4 : -q,Inverse ? q/4 : q);
    for (int r=0; r<512; ++r) {
        for (int j=0; j<32; ++j) {
            const U word = U(random(rng));
            original[4096*r+j] = word;
            if (Inverse) actual[4096*r+j] = word;
            else packed[32*r+j] = word;
        }
    }
    columns<Inverse>(original.data(),table);
    U* dst = Inverse && !Held ? packed.data() : actual.data();
    U* src = Inverse ? actual.data() : packed.data();
    for (int offset=0; offset<32; offset+=(narrow ? 8 : 16))
        piece<Inverse,Held>(dst+offset,src+offset,table,narrow,damage);
    int mismatch = 0;
    for (int r=0; r<512; ++r) {
        for (int j=0; j<32; ++j) {
            const U expected = original[4096*r+j];
            const U observed = dst[r*(Inverse && !Held ? 32 : 4096)+j];
            assert(observed!=poison && expected!=poison);
            mismatch += observed!=expected;
        }
    }
    if (damage) assert(mismatch>0);
    else assert(mismatch==0);
    return mismatch;
}

void schedule() {
    namespace m = mapping;
    static_assert(sizeof(m::Storage)==32768 && m::shared_bytes==65536);
    static_assert(m::blocks==40 && m::block_threads==1024 && m::tiles==128);
    static_assert(m::threads==512 && m::carry_blocks==32 && m::slots==3);
    // Only pointer differences are used here. Leave the arrays untouched.
    std::unique_ptr<U[]> work(new U[fields*size]), scratch(new U[m::scratch_words]);
    int inverse[fields][128][32]{}, forward[fields][128][32]{};
    int wide = 0, narrow = 0;
    for (int epoch=0; epoch<130; ++epoch) {
        bool live[3][fields][32]{};
        for (int id=0; id<40; ++id) {
            for (int upper=0; upper<=int(id>=32); ++upper) {
                const auto p = m::ports(work.get(),scratch.get(),id,upper,epoch);
                const bool invert = id<22;
                if (invert ? epoch>=127 : epoch==1) {
                    assert(!p.src && !p.dst);
                    continue;
                }
                const bool held = !invert && epoch==0;
                const int tile = invert ? epoch : (held ? 127 : epoch-2);
                const int field = upper ? 4+(id-32)/4 : (invert ? id/2 : (id/2+6)%11);
                const int offset = upper ? 8*(id%4) : 16*(id%2);
                const U* full = work.get()+field*size+tile*32+offset;
                const U* slot = scratch.get()+((tile%3)*fields+field)*512*32+offset;
                assert(p.field==field && p.inverse==(invert||held) && p.held==held);
                assert(p.src==(p.inverse ? full : slot) && p.dst==(invert ? slot : full));
                if (upper) ++narrow;
                else ++wide;
                for (int j=offset; j<offset+(upper ? 8 : 16); ++j) {
                    auto& count = p.inverse ? inverse[field][tile][j] : forward[field][tile][j];
                    assert(++count==1);
                    if (held) continue;
                    assert(!live[tile%3][field][j]);
                    live[tile%3][field][j] = true;
                    if (epoch>=1 && epoch<=128) assert(tile%3 != (epoch-1)%3);
                }
            }
        }
    }
    for (int field=0; field<fields; ++field)
        for (int tile=0; tile<128; ++tile)
            for (int j=0; j<32; ++j) assert(inverse[field][tile][j]==1 && forward[field][tile][j]==1);
    assert(wide==22*127+18*129 && narrow==8*129);
    std::cout << "Full and narrow pieces, bootstrap groups " << wide << " " << narrow << " 32\n";
}
}

int main() {
    using namespace pair_transform;
    schedule();
    std::mt19937 rng(2026122135u);
    auto table = std::make_unique<Bank>();
    int words = 0, damage = 0;
    for (int field=0; field<fields; ++field) {
        detail::make_roots(table.get(),primes[field]);
        for (bool narrow : {false,true}) {
            panel<false,false>(table.get(),narrow,false,rng);
            panel<true,true>(table.get(),narrow,false,rng);
            panel<true,false>(table.get(),narrow,false,rng);
            words += 3*512*32;
            if (field==4) {
                damage += panel<false,false>(table.get(),narrow,true,rng);
                damage += panel<true,true>(table.get(),narrow,true,rng);
            }
        }
    }
    std::cout << "Clean packed words and damaged mismatches " << words << " " << damage << std::endl;
}
