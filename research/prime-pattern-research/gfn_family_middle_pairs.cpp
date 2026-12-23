// Compare the actual generated B and combined accessors on every field.
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>

#include "prior.cuh"
#include "trial.cuh"
#include "fields.hpp"

#ifdef NDEBUG
#error This check requires assertions.
#endif

namespace old = prior::detail;
namespace packed = trial::detail;
using oriented::Root;
using oriented::S;
using oriented::U;
using Words = std::array<S,16>;

static_assert(sizeof(trial::Bank) == sizeof(prior::Bank));
static_assert(offsetof(trial::Bank,twins) == offsetof(prior::Bank,twins));
static_assert(offsetof(trial::Bank,tail) == offsetof(prior::Bank,tail));
static_assert(offsetof(trial::Bank,starts) % 32 == 0);
static_assert(offsetof(trial::Bank,twins) % 32 == 0);

bool equal(Root a, Root b) {
    return a.value == b.value && a.quotient == b.quotient;
}

template<bool Inv, int Base, int Depth>
int check_layer(const prior::Bank& a, const trial::Bank& b) {
    for (int i = Base; i < 2 * Base; ++i) {
        const auto left = old::layer_roots<Inv,Base,Depth>(&a,i);
        const auto right = packed::layer_roots<Inv,Base,Depth>(&b,i);
        for (int k = 0; k < (1 << Depth); ++k)
            assert(equal(left.group[k],right.group[k]));
    }
    if constexpr (Depth == 3) return Base * 15;
    else return check_layer<Inv,Base,Depth+1>(a,b);
}

template<int Base>
int check_shallow(const prior::Bank& a, trial::Bank& b, S q, std::mt19937& rng) {
    int checks = check_layer<false,Base,0>(a,b) + check_layer<true,Base,0>(a,b);
    for (int start = Base; start < 2 * Base; ++start) {
        Words x;
        for (S& item : x) item = S(std::int64_t(rng() % (2u*q+1)) - q);
        Words y = x;
        old::run<false,4,Base>(x.data(),q,&a,start);
        packed::run<false,4,Base>(y.data(),q,&b,start);
        assert(x == y);
        // Start the inverse from small values within its input bounds.
        for (S& item : x) item = S(rng() % q);
        y = x;
        old::run<true,4,Base>(x.data(),q,&a,start);
        packed::run<true,4,Base>(y.data(),q,&b,start);
        assert(x == y);
    }
    // A stale inverse record would read the old duplicated group.
    const int index = 7*((Base-2)/15) + 3*Base;
    auto& endpoint = b.twins[index].b;
    const auto saved = endpoint;
    endpoint = a.twins[index].b;
    const auto ref = old::layer_roots<true,Base,2>(&a,Base);
    const auto bad = packed::layer_roots<true,Base,2>(&b,Base);
    assert(!equal(ref.group[0],bad.group[0]));
    endpoint = saved;
    auto& start = b.starts[Base == 512 ? 0 : 512];
    std::swap(start.a,start.b);
    const auto initial = old::layer_roots<false,Base,0>(&a,Base);
    const auto swapped = packed::layer_roots<false,Base,0>(&b,Base);
    assert(!equal(initial.group[0],swapped.group[0]));
    std::swap(start.a,start.b);
    return checks;
}

int check_deep(const prior::Bank& a, trial::Bank& b, S q) {
    constexpr int deep = prior::deep;
    assert(equal(a.first[0],b.metadata.a));
    assert(equal(a.first[old::unit_slot],b.metadata.b));
    assert(std::memcmp(a.tail,b.tail,sizeof(a.tail)) == 0);
    assert(std::memcmp(a.back,b.back,sizeof(a.back)) == 0);
    const Words edge = {INT32_MIN, INT32_MAX, -q, q, -1, 0, 1, q/2,
                        INT32_MAX, INT32_MIN, q, -q, 0, 1, -1, -q/2};
    int changed = 0;
    for (int j = 0; j < deep; ++j) {
        const int start = j + deep;
        const S high = (j & 2) ? b.back[j] : b.tail[start];
        const int peer = deep-1-j;
        const S reverse = (peer & 2) ? b.back[peer] : b.tail[deep+peer];
        assert(std::int64_t(high) + reverse == 0);
        assert(std::int64_t(a.tail[j]) + a.tail[peer] == 0);
        // In each mirror pair, flooring the two opposite products loses
        // one low unit in total unless the product is exactly integral.
        const U residual = U(high)*U(-q);
        assert(residual*U(b.metadata.b.quotient) != 0);
        const Root result = packed::expand_weight(high,-q,b.metadata.b);
        const auto delta = std::int64_t(result.quotient) - a.tail[j];
        assert(result.value == high && std::abs(delta) <= 1);
        changed += delta != 0;
        // Destroy the unused low table. The new split must ignore it.
        b.tail[j] = S(U(b.tail[j]) ^ 0x80000000u);
        Words x = edge, y = edge;
        old::run<false,1,deep>(x.data(),q,&a,start);
        packed::run<false,1,deep>(y.data(),q,&b,start);
        assert(x == y);
        if (j % 1024 == ((j >> 10) & 2)) {
            old::terminal(x.data(),q,&a,start);
            packed::terminal(y.data(),q,&b,start);
            assert(x == y);
        }
    }
    const auto fault = [&](int start, S& slot, S value) {
        auto corrupted = edge, expected = edge;
        old::run<false,1,deep>(expected.data(),q,&a,start);
        const S saved = slot;
        slot = value;
        packed::run<false,1,deep>(corrupted.data(),q,&b,start);
        slot = saved;
        assert(corrupted != expected);
    };
    fault(deep,b.tail[deep],b.tail[deep+1]);
    fault(deep+2,b.back[2],b.back[3]);
    fault(deep,b.metadata.b.value,0);
    return changed;
}

int main() {
    static_assert(std::size(fields) == 64);
    std::mt19937 rng(20261223);
    auto a = std::make_unique<prior::Bank>();
    auto b = std::make_unique<trial::Bank>();
    int shallow = 0, changed = 0;
    for (S q : fields) {
        old::make_roots(a.get(),q);
        packed::make_roots(b.get(),q);
        shallow += check_shallow<512>(*a,*b,q,rng);
        shallow += check_shallow<8192>(*a,*b,q,rng);
        changed += check_deep(*a,*b,q);
    }
    assert(shallow == 64*30*(512+8192));
    assert(changed == (use_floor ? 64*prior::deep/2 : 121464));
    std::printf("Shallow roots %d, deep selectors %d, changed low words %d\n",
                shallow, 64*prior::deep, changed);
    std::printf("Signed split words %d, terminal words %d, rejected faults %d\n",
                64*16*prior::deep, 64*16*prior::deep/1024, 64*7);
}
