// Host-side oracle for quarter turns, bridge rotations and paired diagonals.
#include <array>
#include <cassert>
#include <cstring>
#define main quartic_device_main
#include "prime_norm_window_wheel_quarticdevice.cu"
#undef main

#ifdef NDEBUG
#error This verifier requires assertions.
#endif

namespace {
using qgpu::Pair;
using qgpu::U;
using Wide = __uint128_t;

bool equal(Pair a, Pair b) {
    return a.x == b.x && a.y == b.y;
}

// Independent ordinary residues, with each product reduced before addition.
template<U P>
Pair direct(Pair z, Pair w) {
    U xx = Wide(z.x)*w.x%P, yy = Wide(z.y)*w.y%P;
    U xy = Wide(z.x)*w.y%P, yx = Wide(z.y)*w.x%P;
    return {U((Wide(xx)+P-yy)%P), U((Wide(xy)+yx)%P)};
}

#ifdef QUARTIC_TRIPLE
template<U P>
Pair montgomery(Pair a) {
    return {U((Wide(a.x)<<64)%P),U((Wide(a.y)<<64)%P)};
}

template<U P>
Pair sum(Pair a, Pair b) {
    return {U((Wide(a.x)+b.x)%P),U((Wide(a.y)+b.y)%P)};
}

// Pack E+iO and conjugate(E-iO) from independent ordinary components.
template<U P>
void encode_pair(Pair even, Pair odd, Pair& left, Pair& right) {
    left = montgomery<P>({U((Wide(even.x)+P-odd.y)%P),U((Wide(even.y)+odd.x)%P)});
    right = montgomery<P>({U((Wide(even.x)+odd.y)%P),U((Wide(odd.x)+P-even.y)%P)});
}

template<U P>
void verify_triple(Pair rho) {
    const Pair square = direct<P>(rho,rho);
    const Pair omega = direct<P>(square,square);
    std::vector<Pair> ordinary(qgpu::length), powers(qgpu::length), middle(qgpu::length);
    Pair w{1,0};
    for (unsigned k = 0; k < ordinary.size(); ++k) {
        ordinary[k] = w;
        powers[k] = montgomery<P>(w);
        w = direct<P>(w,omega);
    }
    assert(equal(w,{1,0}) && equal(ordinary[qgpu::length/4],{0,1}));

    std::mt19937_64 random(20261220837ULL ^ P);
    auto sample = [&] { return Pair{random()%P,random()%P}; };
    for (unsigned n = 0; n < 512; ++n)
        for (unsigned u = 0; u < 512; ++u)
            middle[512*n+u] = powers[n*u];
    auto bridge = qgpu::make_bridge<P>(middle);
    assert(bridge.size() == middle.size());
    for (unsigned i = 0; i < bridge.size(); ++i) {
        const Pair z = sample(), root = ordinary[(i/512)*(i%512)];
        const Pair inverse{root.x,root.y ? P-root.y : 0};
        // Coefficients carry the Montgomery factor. Ordinary inputs give
        // ordinary outputs through every shear.
        assert(equal(qgpu::bridge_product<false,P>(z,i,bridge.data()),direct<P>(z,root)));
        assert(equal(qgpu::bridge_product<true,P>(z,i,bridge.data()),direct<P>(z,inverse)));
    }
    const Pair probe{3,5};
    assert(bridge[0].tangent == 0);
    bridge[0].tangent = montgomery<P>({1,0}).x;
    assert(!equal(qgpu::bridge_product<false,P>(probe,0,bridge.data()),probe));
    assert(!equal(qgpu::bridge_product<true,P>(probe,0,bridge.data()),probe));

    qgpu::View view{};
    qgpu::prepare_cubic<P>(view,powers,montgomery<P>({(P+1)/4,0}).x);
    std::vector<Pair> phase(view.cubic_phase,view.cubic_phase+3*qgpu::length);
    delete[] view.cubic_phase;
    auto diagonal = qgpu::make_diagonal<P>(phase);
    assert(diagonal.size() == 769);
    assert(std::memcmp(view.diagonal,diagonal.data(),diagonal.size()*sizeof(qgpu::PhaseGroup)) == 0);
    delete[] view.diagonal;

    // Derive the twist independently of prepare_cubic and the packed table.
    U sqrt3 = 1, base = 3;
    for (U k = (P+1)/4; k; k >>= 1) {
        if (k&1) sqrt3 = Wide(sqrt3)*base%P;
        base = Wide(base)*base%P;
    }
    const Pair zeta = direct<P>({P-1,sqrt3},{(P+1)/2,0});
    assert(zeta.y && equal(direct<P>(zeta,direct<P>(zeta,zeta)),{1,0}));
    for (unsigned group = 0; group < diagonal.size(); ++group) {
        unsigned u = group < 257 ? group : group-257;
        for (unsigned t = 0; t < 128; ++t) {
            Pair left[4], right[4], expected_left[4], expected_right[4];
            for (unsigned j = 0; j < 4; ++j) {
                const unsigned x = t+128*j;
                Pair shift = ordinary[u+512*x];
                if (group >= 257) shift = direct<P>(shift,zeta);
                Pair even = sample(), odd = sample();
                encode_pair<P>(even,odd,left[j],right[j]);
                Pair even_square = direct<P>(even,even);
                Pair odd_square = direct<P>(odd,odd);
                Pair common = sum<P>(even_square,direct<P>(shift,odd_square));
                Pair mixed = direct<P>(even,odd);
                encode_pair<P>(common,sum<P>(mixed,mixed),expected_left[j],expected_right[j]);
            }
            qgpu::diagonal_four<P>(left,right,diagonal[group],t);
            for (unsigned j = 0; j < 4; ++j) {
                assert(equal(left[j],expected_left[j]));
                assert(equal(right[j],expected_right[j]));
            }
        }
    }
    // The packed d1 is shared by slots 1 and 3 with opposite signs.
    // A change must propagate to both outputs there and nowhere else.
    Pair left[4], right[4], bad_left[4], bad_right[4];
    for (unsigned j = 0; j < 4; ++j) {
        encode_pair<P>({1,2},probe,left[j],right[j]);
        bad_left[j] = left[j];
        bad_right[j] = right[j];
    }
    constexpr unsigned lane = 91;
    qgpu::diagonal_four<P>(left,right,diagonal[1],lane);
    U& d1 = diagonal[1].coeff[0][lane].y;
    d1 = d1 ? 0 : 1;
    qgpu::diagonal_four<P>(bad_left,bad_right,diagonal[1],lane);
    for (unsigned j = 0; j < 4; ++j) {
        assert(equal(left[j],bad_left[j]) == (j%2 == 0));
        assert(equal(right[j],bad_right[j]) == (j%2 == 0));
    }
    std::printf("P %llu bridge products %zu tangent faults 2/2 center entries %zu "
                "d1 changes 4/8\n",P,2*bridge.size(),512*diagonal.size());
}
#endif

template<U P>
void verify(Pair rho) {
    // The 512-point row uses every 512th power of rho^4.
    Pair root = rho;
    for (int i = 0; i < 11; ++i) root = direct<P>(root, root);
    std::array<Pair, 512> powers;
    powers[0] = {1, 0};
    for (unsigned e = 1; e < powers.size(); ++e) powers[e] = direct<P>(powers[e-1], root);
    assert(equal(powers[128], {0, 1}));
    assert(equal(direct<P>(powers.back(), root), powers[0]));

    auto mont = [](U x) { return U((Wide(x)<<64)%P); };
    std::vector<Pair> small;
    for (Pair w : powers) small.push_back({mont(w.x), mont(w.y)});
    auto table = qgpu::make_turn<P>(small);
    std::mt19937_64 random(20261220713ULL ^ P);
    const U edges[] = {0, 1, 0xffffffffULL, 1ULL<<32, P/2, 1ULL<<63, P-2, P-1};
    int products = 0, faults = 0;
    for (unsigned e = 0; e < 442; ++e) {
        Pair w = powers[e], inverse = powers[(512-e)%512];
        assert(table.real[e] == mont(w.x));
        assert(table.diff[e] == mont(U((Wide(w.y)+P-w.x)%P)));
        assert(table.diff[e+128] == mont(U((Wide(w.x)+w.y)%P)));
        // The table contributes one Montgomery factor, so ordinary inputs
        // should directly yield ordinary outputs in both directions.
        auto check = [&](Pair z) {
            assert(equal(qgpu::turn_product<false,P>(z,e,&table), direct<P>(z,w)));
            assert(equal(qgpu::turn_product<true,P>(z,e,&table), direct<P>(z,inverse)));
            products += 2;
        };
        for (U x : edges)
            for (U y : edges) check({x,y});
        for (int i = 0; i < 32; ++i) check({random()%P, random()%P});

        // A negative quarter turn negates x+y. Its only zero in this
        // range occurs at e=192, since w^2=-i iff 2e=384 mod 512.
        U saved = table.diff[e+128];
        table.diff[e+128] = table.diff[(e+384)%512];
        bool forward_fault = !equal(qgpu::turn_product<false,P>({1,0},e,&table), w);
        bool inverse_fault = !equal(qgpu::turn_product<true,P>({1,0},e,&table), inverse);
        assert(forward_fault == (e != 192) && inverse_fault == forward_fault);
        faults += forward_fault+inverse_fault;
        table.diff[e+128] = saved;
    }
    std::printf("P %llu products %d sign faults detected %d of 884\n", P, products, faults);
#ifdef QUARTIC_TRIPLE
    verify_triple<P>(rho);
#endif
}
}

int main() {
    verify<qgpu::modulus2>(qgpu::params2.rho);
    verify<qgpu::modulus3>(qgpu::params3.rho);
}
