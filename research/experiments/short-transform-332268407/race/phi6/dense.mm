// Reuse the exact pipelines from the verified base-11 prefix.
#define main prefix_main
#include "measure.mm"
#undef main

namespace {
constexpr int64_t bound = (int64_t(1)<<35)+(1<<24);
constexpr u32 exponent = 36*L;

// Setting all 2L digits to t gives t*(Q^2-1)/(B-1), congruent to
// t*(Q-2)/(B-1). For j squarings keep a rational pair (u+vQ)/d,
// using the identity Q^2=Q-1. Even at j=9 the numerator components
// and denominator need only about 19,000 bits.
mpz_class exact(int64_t t,u32 steps) {
    mpz_class u=-2*long(t),v=long(t),d=(1ul<<36)-1;
    for (u32 i=0;i<steps;++i) {
        mpz_class a=u*u-v*v;
        mpz_class b=2*u*v+v*v;
        u=std::move(a);
        v=std::move(b);
        d*=d;
    }
    // N=1 mod (B-1), so d is invertible modulo N. Find the small k
    // for which u+vQ+kN is divisible by d before exact division.
    mpz_class qmod,inv,two=2;
    mpz_powm_ui(qmod.get_mpz_t(),two.get_mpz_t(),exponent,d.get_mpz_t());
    mpz_class nmod=(qmod*qmod-qmod+1)%d;
    check(mpz_invert(inv.get_mpz_t(),nmod.get_mpz_t(),d.get_mpz_t()),"denominator");
    mpz_class k=(-(u+v*qmod)*inv)%d;
    mpz_class numerator=(k<<(2*exponent))+((v-k)<<exponent)+(u+k);
    mpz_class result;
    mpz_divexact(result.get_mpz_t(),numerator.get_mpz_t(),d.get_mpz_t());
    const auto n=values::modulus();
    if (result<0) result+=n;
    if (result>=n) result-=n;
    check(result>=0 && result<n,"noncanonical rational reference");
    return result;
}

void putLimit(Square& square,Wide coefficient) {
    auto data=static_cast<u32*>(square.residues.contents);
    for (u32 j=0;j<3;++j) {
        Wide q=fields[j].q;
        data[2*(L*(j+1))-1]=u32((coefficient%q+q)%q);
    }
}

void stress() {
    Host host;
    Square square(host);
    auto digits=static_cast<int64_t*>(square.digits.contents);
    std::fill_n(digits,2*L,bound);
    square.run(0,1);
    // At index L-1 all L pairs are unwrapped. The second coordinate
    // equals exactly 3*L*bound^2, the proven maximum. Index zero also
    // exercises the negative edge with L-1 wrapped terms.
    Wide maximum=Wide(3)*L*bound*bound;
    auto data=static_cast<u32*>(square.residues.contents);
    for (u32 j=0;j<3;++j) {
        Wide q=fields[j].q;
        check(data[2*(L*(j+1))-1]==maximum%q,"positive coefficient limit");
        Wide neg=-Wide(3)*(L-1)*bound*bound;
        check(data[2*L*j]==(neg%q+q)%q,"negative coefficient edge");
    }
    std::puts("PASS extremal coefficients");
    verify(1,square.get(),exact(bound,1));
    // Recheck after a batch of 8 squares. Initial value and reference
    // generation and readback all lie outside the timed interval.
    square.run(1,8);
    verify(9,square.get(),exact(bound,9));
    // Rebuild the boundary from all three planes just outside either
    // endpoint. Each synthetic corruption must trip the guard.
    for (int sign:{1,-1}) {
        putLimit(square,sign*(maximum+1));
        std::memset(square.flags.contents,0,square.flags.length);
        host.run([&](Encoder enc){
            [enc setBuffer:square.residues offset:0 atIndex:0];
            [enc setBuffer:square.digits offset:0 atIndex:1];
            [enc setBuffer:square.carry offset:0 atIndex:2];
            [enc setBuffer:square.flags offset:0 atIndex:3];
            dispatch(enc,square.split,L,256);
        });
        check(*static_cast<u32*>(square.flags.contents)==1,"range fault undetected");
        std::printf("PASS range fault %d\n",sign);
    }
}
} // namespace

int main() {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    @autoreleasepool {
        try {
            stress();
            return 0;
        } catch (const std::exception& e) {
            std::fprintf(stderr,"%s\n",e.what());
            return 1;
        }
    }
}
