// Exercise the same per-position functions as the T4 trial under UBSan.
#include "gfn_discovery_boundary.cuh"
#include "gfn_discovery_boundary_reference.h"
#include <cassert>
#include <climits>
#include <cstdio>
#include <random>
#include <vector>

namespace {
using namespace boundary;

void fixture(const Plan& p, const reference::Oracle& oracle, int n) {
    std::vector<U> image(11*n), cold(11*n), wide(12*n), fresh(11*n);
    std::vector<uint8_t> bits(n), coldBits(n), freshBits(n);
    std::vector<int> carry(n), low(n);
    std::vector<uint16_t> draws(n);
    std::mt19937 random(20261221541u+n);
    for (auto& draw : draws) draw = (random()&65528u)|4u;
    for (int i=10; i<22; ++i) {
        const int choices[] = {4,32764,32772,65532};
        draws[i] = choices[(i-10)/3];
    }
    draws.back() = 65532;
    oracle.seed(image.data(),bits.data(),n);
    for (int i=0; i<n; ++i)
        publish(p,image.data(),wide.data(),carry.data(),n,i);
    for (int i=0; i<n; ++i)
        restore(p,wide.data(),cold.data(),coldBits.data(),low.data(),n,i);
    const auto accepted = [&](int i) {
        return valid<false>(p,image.data(),bits.data(),wide.data(),carry.data(),n,i);
    };
    const auto restored = [&](int i) {
        return valid<true>(p,cold.data(),coldBits.data(),wide.data(),low.data(),n,i);
    };
    const auto refresh = [&](int i) {
        return redraw(p,image.data(),bits.data(),draws.data(),fresh.data(),freshBits.data(),n,i);
    };
    for (int i=0; i<n; ++i) assert(accepted(i) && restored(i) && refresh(i));
    oracle.check(image.data(),bits.data(),wide.data(),carry.data(),cold.data(),coldBits.data(),
                 fresh.data(),freshBits.data(),draws.data(),n);
    assert(carry.back()==p.d/2 && low[0]==-p.d/2 && freshBits[0]==1);
    for (int i : {0, n/2, n-1}) {
        for (int j=0; j<11; ++j) {
            image[j*n+i] ^= 1;
            cold[j*n+i] ^= 1;
            assert(!accepted(i) && !restored(i));
            image[j*n+i] ^= 1;
            cold[j*n+i] ^= 1;
        }
        for (int j=0; j<12; ++j) {
            const U old = wide[j*n+i];
            for (U bad : {old^1u, U(p.ordinary[j]), UINT_MAX}) {
                wide[j*n+i] = bad;
                assert(!accepted(i) && !restored(i));
            }
            wide[j*n+i] = old;
        }
        bits[i] ^= 1;
        coldBits[i] ^= 1;
        assert(!accepted(i) && !restored(i));
        bits[i] ^= 1;
        coldBits[i] ^= 1;
        const int c = carry[i], v = low[i];
        for (int bad : {INT_MIN, INT_MAX}) {
            carry[i] = low[i] = bad;
            assert(!accepted(i) && !restored(i));
            assert(!accepted((i+1)%n) && !restored((i+n-1)%n));
        }
        carry[i] = c;
        low[i] = v;
        draws[i] ^= 1;
        assert(accepted(i) && restored(i) && !refresh(i));
        draws[i] ^= 1;
    }
}

// Corrupt all fields coherently, so agreement modulo each field alone
// cannot catch a fractional compact digit or a digit just beyond ±C.
void edges(const Plan& p) {
    constexpr int n = 3;
    std::vector<U> image(11*n), wide(12*n);
    int witness[n]{};
    uint8_t bits[n]{};
    mpz_class base = p.d;
    for (int j=0; j<5; ++j) base *= p.fields[j];
    const auto set = [&](const mpz_class& x) {
        for (int j=0; j<12; ++j) wide[j*n+1] = mpz_fdiv_ui(x.get_mpz_t(),p.ordinary[j]);
    };
    const auto check = [&] {
        return valid<false>(p,image.data(),bits,wide.data(),witness,n,1);
    };
    for (int sign : {-1,1}) {
        witness[1] = sign*p.d;
        for (int delta : {-1,0,1}) {
            const mpz_class digit = sign*(base+delta);
            set(sign*delta*p.d);
            bits[1] = delta!=0;
            for (int j=0; j<11; ++j) {
                const mpz_class scaled = digit*p.scales[j];
                image[j*n+1] = mpz_fdiv_ui(scaled.get_mpz_t(),p.fields[j]);
            }
            assert(check()==(delta<=0));
        }
        witness[1] = 0;
        bits[1] = 0;
        set(sign);
        for (int j=0; j<11; ++j)
            image[j*n+1] = mod(I(sign)*p.divide[j]*p.scales[j],p.fields[j]);
        assert(!check());
        for (int delta : {-1,0,1}) {
            set(sign*(base+(1<<24)+delta));
            for (int i=0; i<n; ++i) restore(p,wide.data(),image.data(),bits,witness,n,i);
            assert(valid<true>(p,image.data(),bits,wide.data(),witness,n,1)==(delta<=0));
        }
        witness[0] = witness[1] = witness[2] = 0;
    }
}
} // namespace

int main() {
    for (const auto& p : boundary::plans) {
        const boundary::reference::Oracle oracle(p);
        for (int n : {32,4095,4096,4097,65536}) fixture(p,oracle,n);
        edges(p);
        std::printf("Verified d=%d short rings, damage and coherent edges\n",p.d);
    }
}
