// Single-thread replay of the production paired kernels, one coroutine per lane.
#include <array>
#include <cassert>
#include <coroutine>
#include <memory>
#define main quartic_device_main
#include "prime_norm_window_wheel_quarticdevice.cu"
#undef main

#ifdef NDEBUG
#error This verifier requires assertions.
#endif

namespace qgpu {
struct Index { unsigned x, y; };
static Index blockIdx, threadIdx;

struct Lane {
    struct promise_type {
        Lane get_return_object() { return {std::coroutine_handle<promise_type>::from_promise(*this)}; }
        std::suspend_always initial_suspend() noexcept { return {}; }
        std::suspend_always final_suspend() noexcept { return {}; }
        void return_void() {}
        void unhandled_exception() { std::abort(); }
    };
    std::coroutine_handle<> handle;
};

// Double buffering prevents a resumed lane overwriting a value its partner
// has yet to consume. All threads must reach the same synchronization site.
static std::array<Pair,128> sent, received;
static int site;
static unsigned lane_id() { return threadIdx.x+64*threadIdx.y; }
struct Rendezvous {
    int line;
    Pair value;
    bool await_ready() const { return false; }
    void await_suspend(std::coroutine_handle<>) const {
        site = line;
        if (line > 0) sent[lane_id()] = value;
    }
    Pair await_resume() const { return received[lane_id()^1]; }
};

#define __shared__ static
#define __syncthreads() (co_await Rendezvous{-__LINE__, {}})
#ifdef QUARTIC_SIXTEEN
// Model warp rendezvous as full block barriers. This checks arithmetic
// and address ownership under lockstep execution, not warp scheduling.
#define __syncwarp(...) __syncthreads()
#define QUARTIC_SIXTEEN_EMULATE Lane
#include "prime_norm_window_wheel_quarticsixteen.cuh"
#undef QUARTIC_SIXTEEN_EMULATE
#undef __syncwarp
using PhaseEntry = U;
#else
#define neighbor_pair(value) (co_await Rendezvous{__LINE__, value})
#define QUARTIC_SHUFFLE_EMULATE Lane
#include "prime_norm_window_wheel_quarticshuffle.cuh"
#undef QUARTIC_SHUFFLE_EMULATE
#undef neighbor_pair
using PhaseEntry = Pair;
#endif
#undef __syncthreads
#undef __shared__

template<U P>
void simulate(Pair* rows, const Turn& roots, const Pair* small, const PhaseEntry* phase) {
    std::array<Lane,128> lanes;
#ifdef QUARTIC_SIXTEEN
    for (auto& lane : lanes) lane = sixteen_two_kernel<P>(rows,&roots,small,phase);
#else
    for (auto& lane : lanes) lane = shuffle_two_kernel<P>(rows,&roots,small,phase);
#endif
    int barriers = 0, exchanges = 0;
    for (;;) {
        int expected = 0;
        for (unsigned i = 0; i < lanes.size(); ++i) {
            unsigned t = i ^ ((barriers+exchanges)%2 ? 127u : 0u);
            threadIdx = {t%64,t/64};
            site = 0;
            lanes[t].handle.resume();
            assert(lanes[t].handle.done() == (site == 0));
            if (i == 0) expected = site;
            assert(expected == site);
        }
        if (!expected) break;
        if (expected < 0) {
            ++barriers;
        } else {
            received = sent;
            ++exchanges;
        }
    }
#ifdef QUARTIC_SIXTEEN
    assert(barriers == 8 && exchanges == 0);
#else
    assert(barriers == 7 && exchanges == 8);
#endif
    for (auto& lane : lanes) lane.handle.destroy();
}
} // namespace qgpu

namespace {
using qgpu::Pair;
using qgpu::U;
using Wide = __uint128_t;
using Row = std::array<Pair,512>;

bool equal(Pair a, Pair b) { return a.x == b.x && a.y == b.y; }

// Ordinary residues throughout the reference path.
template<U P>
struct Field {
    static Pair plus(Pair a, Pair b) {
        return {U((Wide(a.x)+b.x)%P),U((Wide(a.y)+b.y)%P)};
    }
    static Pair minus(Pair a, Pair b) {
        return {U((Wide(a.x)+P-b.x)%P),U((Wide(a.y)+P-b.y)%P)};
    }
    static Pair product(Pair a, Pair b) {
        U xx = Wide(a.x)*b.x%P, xy = Wide(a.x)*b.y%P;
        U yx = Wide(a.y)*b.x%P, yy = Wide(a.y)*b.y%P;
        return {U((Wide(xx)+P-yy)%P),U((Wide(xy)+yx)%P)};
    }
    static Pair power(Pair a, U k) {
        Pair result{1,0};
        for (; k; k >>= 1) {
            if (k&1) result = product(result,a);
            a = product(a,a);
        }
        return result;
    }
    static Pair bar(Pair a) { return {a.x, a.y ? P-a.y : 0}; }
    static Pair mont(Pair a) { return {U((Wide(a.x)<<64)%P),U((Wide(a.y)<<64)%P)}; }

    static void transform(Row& row, const Row& roots, bool inverse) {
        for (unsigned i = 0; i < 512; ++i) {
            unsigned j = 0;
            for (unsigned bit = 0; bit < 9; ++bit) j = 2*j+((i>>bit)&1);
            if (j > i) std::swap(row[i],row[j]);
        }
        for (unsigned half = 1; half < 512; half *= 2) {
            for (unsigned j = 0; j < half; ++j) {
                Pair phase = roots[j*256/half];
                if (inverse) phase = bar(phase);
                for (unsigned i = j; i < 512; i += 2*half) {
                    Pair a = row[i], b = product(row[i+half],phase);
                    row[i] = plus(a,b);
                    row[i+half] = minus(a,b);
                }
            }
        }
    }

    static void reference(Row& left, Row& right, const Row& roots, Pair phase, unsigned u) {
        transform(left,roots,false);
        transform(right,roots,false);
        const Pair half{(P+1)/2,0}, ihalf{0,(P+1)/2};
        for (unsigned x = 0; x < 512; ++x) {
            unsigned mate = (512-x-(u != 0))%512;
            Pair a = left[x], b = bar(right[mate]);
            Pair even = product(plus(a,b),half);
            Pair odd = product(minus(b,a),ihalf);
            Pair shift = product(phase,roots[x]);
            Pair sum = plus(product(even,even),product(shift,product(odd,odd)));
            Pair cross = product({0,2},product(even,odd));
            left[x] = plus(sum,cross);
            right[mate] = bar(minus(sum,cross));
        }
        transform(left,roots,true);
        transform(right,roots,true);
    }
};

template<U P>
void verify(Pair rho) {
    using F = Field<P>;
    const Pair omega = F::power(rho,4);
    const Pair w = F::power(omega,512);
    Row roots;
    roots[0] = {1,0};
    for (unsigned j = 1; j < roots.size(); ++j) roots[j] = F::product(roots[j-1],w);
    assert(equal(roots[128],{0,1}));
    assert(equal(F::product(roots.back(),w),{1,0}));
    const U sqrt3 = F::power({3,0},(P+1)/4).x;
    const Pair zeta = F::product({P-1,sqrt3},{(P+1)/2,0});
    assert(zeta.y && equal(F::power(zeta,3),{1,0}));

    std::vector<Pair> small, powers(qgpu::length);
    for (Pair root : roots) small.push_back(F::mont(root));
    auto turn = qgpu::make_turn<P>(small);
    Pair current{1,0};
    for (Pair& entry : powers) {
        entry = current;
        current = F::product(current,omega);
    }
#ifdef QUARTIC_SIXTEEN
    const auto ordinary = powers;
#endif
    for (Pair& entry : powers) entry = F::mont(entry);
    qgpu::View view{};
    qgpu::prepare_cubic<P>(view,powers,F::mont({(P+1)/4,0}).x);
    std::unique_ptr<const Pair[]> cubic(view.cubic_phase);
#ifdef QUARTIC_SIXTEEN
    qgpu::prepare_sixteen<P>(view,powers,F::mont(rho));
    std::unique_ptr<const U[]> packed(view.sixteen_phase);
    std::unique_ptr<const Pair[]> bridge(view.signed_middle), scaled(view.scaled_middle);
    constexpr unsigned groups[] = {0,1,7,19,127,255,256,257,258,512,513,514,700,768};
    for (unsigned n = 0; n < 512; ++n) {
        for (unsigned u = 0; u < 512; ++u) {
            Pair expected = u <= 256 ? powers[n*u] : F::bar(powers[n*(512-u)]);
            assert(equal(bridge[512*n+u],expected));
            assert(equal(F::product(scaled[512*n+u],{8,0}),expected));
        }
    }
#else
    std::unique_ptr<const Pair[]> packed(view.shuffled_phase);
    constexpr unsigned groups[] = {0,1,7,19,127,255,256,257,258,513,700,768};
#endif

    // Touch only the tested rows in the full address space.
    std::unique_ptr<Pair[]> rows(new Pair[qgpu::planes*qgpu::length]);
    std::mt19937_64 random(20261220721ULL ^ P);
    auto input = [&]() {
        Row row;
        for (auto& value : row) value = {random()%P,random()%P};
        row[0] = {0,0};
        row[1] = {1,P-1};
        row[511] = {P-1,P-2};
        return row;
    };
    int blocks = 0, pairs = 0, faults = 0;
    for (unsigned group : groups) {
        const unsigned h = group > 256, u = h ? group-257 : group;
        const unsigned first = 512*h+u;
        const unsigned opposite = 512*((3-h)%3)+(512-u)%512;
        const unsigned other_u = opposite%512;
        Pair phase = F::power(omega,u);
        if (h) phase = F::product(phase,zeta);
        for (unsigned y = 0; y < 4; ++y) {
            qgpu::blockIdx = {group,y};
            Pair* base = rows.get()+3*qgpu::length*y;
            Pair* left = base+512*first;
            Pair* right = base+512*opposite;
            Row a = input(), b = first == opposite ? a : input();
            auto initialize = [&] {
                for (unsigned n = 0; n < 512; ++n) {
                    Pair l = F::mont(a[n]), r = F::mont(b[n]);
#ifdef QUARTIC_SIXTEEN
                    l = qgpu::mul<P>(l,bridge[512*n+u]);
                    r = qgpu::mul<P>(r,bridge[512*n+other_u]);
#endif
                    left[n] = l;
                    right[n] = r;
                }
            };
            initialize();
            Row expected_left = a, expected_right = b;
#ifdef QUARTIC_SIXTEEN
            for (unsigned n = 0; n < 512; ++n) {
                expected_left[n] = F::product(a[n],ordinary[n*u]);
                expected_right[n] = F::product(b[n],ordinary[n*other_u]);
            }
#endif
            F::reference(expected_left,expected_right,roots,phase,u);
            auto mismatches = [&](const Pair* data, const Row& expected, [[maybe_unused]] unsigned v) {
                int errors = 0;
                for (unsigned n = 0; n < 512; ++n) {
#ifdef QUARTIC_SIXTEEN
                    // Relative to the unsigned bridge, negative rows have
                    // one fewer w^n. The kernel handles v=256 internally.
                    Pair raw = F::product(expected[n],{8,0});
                    if (v > 256) raw = F::product(raw,F::bar(roots[n]));
                    Pair actual = qgpu::mul<P>(data[n],F::bar(scaled[512*n+v]));
                    Pair result = F::product(expected[n],F::bar(ordinary[n*v]));
                    errors += !equal(data[n],F::mont(raw)) || !equal(actual,F::mont(result));
#else
                    errors += !equal(data[n],F::mont(expected[n]));
#endif
                }
                return errors;
            };
            auto replay = [&](const qgpu::PhaseEntry* phase_table) {
                qgpu::simulate<P>(rows.get(),turn,small.data(),phase_table);
                return mismatches(left,expected_left,u)+mismatches(right,expected_right,other_u);
            };
            assert(replay(packed.get()) == 0);
            ++blocks;
            pairs += first == opposite ? 512 : 1024;

            if (group == 1 && y == 0) {
#ifdef QUARTIC_SIXTEEN
                // Negate the first real coefficient in group 1.
                std::vector<U> broken(packed.get(),packed.get()+2*1536);
                assert(broken[1536] != 0);
                broken[1536] = P-broken[1536];
#else
                // Undo a single odd lane's conjugation.
                std::vector<Pair> broken(packed.get(),packed.get()+1024);
                broken[513] = F::bar(broken[513]);
#endif
                initialize();
                faults = replay(broken.data());
            }
        }
    }
#ifdef QUARTIC_SIXTEEN
    assert(faults > 0);
#else
    assert(faults == 1024);
#endif
    std::printf("P %llu blocks %d committed pairs %d fault mismatches %d/1024\n",
                P,blocks,pairs,faults);
}
} // namespace

int main() {
    verify<qgpu::modulus2>(qgpu::params2.rho);
    verify<qgpu::modulus3>(qgpu::params3.rho);
}
