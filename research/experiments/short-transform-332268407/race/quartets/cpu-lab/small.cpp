#include "mini.cpp"
#include <cassert>
#include <random>

using State=std::array<uint32_t,6*length>;
mpz_class base = mpz_class(odd) << shift;
mpz_class modulus;
void set(State& out, Word idx, const mpz_class& value) {
    for (int j=0;j<6;++j)
        out[j*length+idx]=mpz_fdiv_ui(value.get_mpz_t(),primes[j]);
}
void encode(State& out, mpz_class x) {
    x %= modulus;
    for (Word i=0;i<length;++i) {
        mpz_class d=x%base;
        set(out,i,d);
        x/=base;
    }
    if(x!=0) {
        assert(x==1 || x==-1);
        set(out,0,-x);
    }
}
int main() {
    mpz_pow_ui(modulus.get_mpz_t(),base.get_mpz_t(),length);
    modulus+=1;
    State a,b;
    gmp_randclass rnd(gmp_randinit_mt);
    rnd.seed(321UL);
    for(int i=0;i<40;++i){
        unsigned m=i%2 ? 1 : 3;
        mpz_class x=rnd.get_z_range(modulus);
        if(i < 6) x=modulus-i;
        if(i%3==1) x = -x;
        mpz_class y=(m*x*x) % modulus;
        encode(a,x); encode(b,y);
        assert(verify_result(a.data(),b.data(),m));
        encode(b,y+1);
        assert(!verify_result(a.data(),b.data(),m));
        encode(b,y);
        for(int j=0;j<6;++j) {
          b[j*length+34] ^= 1;
          assert(!verify_result(a.data(),b.data(),m));
          b[j*length+34] ^= 1;
        }
    }
    mpz_class seed;
    mpz_ui_pow_ui(seed.get_mpz_t(),3,6553);
    encode(a,seed); encode(b,3*seed*seed);
    assert(verify_prefix(a.data(),b.data()));
    encode(a,seed+1); encode(b,3*(seed+1)*(seed+1));
    assert(verify_result(a.data(),b.data(),3));
    assert(!verify_prefix(a.data(),b.data()));
    mpz_class z;
    for(int sign:{1,-1}) {
        set(a,0,sign*(base+(1UL<<24)));
        assert(digit(a.data(),z));
        assert(z==sign*(base+(1UL<<24)));
        set(a,0,sign*(base+(1UL<<24)+1));
        assert(!digit(a.data(),z));
    }
    std::puts("PASS positives, negatives, 40 random/control triples, 240 corruptions, prefix, bound");
}
