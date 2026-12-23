// First ten unshifted Lucas-Lehmer symbols for odd prime exponents.
// Negative signs occupy bits 0..9, and non-units a separate mask.
#include <gmpxx.h>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

int main() {
    std::array<mpz_class,10> odd_parts;
    mpz_class trace=4;
    for (auto& odd:odd_parts) {
        trace=trace*trace-2;
        if (trace%4!=2) throw std::logic_error("unexpected power of two");
        odd=trace>>1;
    }
    uint32_t p;
    mpz_class m,divisor;
    while (std::cin>>p) {
        if (!(p&1) || p<13) throw std::invalid_argument("exponent range");
        unsigned negative=0,zero=0;
        for (unsigned i=0;i<odd_parts.size();++i) {
            const auto& odd=odd_parts[i];
            // 2^p-1 is 7 mod 8. Its symbol with 2 is 1, and
            // reciprocity reverses the sign exactly for odd == 3 mod 4.
            mpz_set_ui(m.get_mpz_t(),2);
            mpz_powm_ui(m.get_mpz_t(),m.get_mpz_t(),p,odd.get_mpz_t());
            m-=1;
            int sign=mpz_jacobi(m.get_mpz_t(),odd.get_mpz_t());
            if (mpz_tstbit(odd.get_mpz_t(),1)) sign=-sign;
            if (!sign) {
                mpz_gcd(divisor.get_mpz_t(),m.get_mpz_t(),odd.get_mpz_t());
                std::cout<<"gcd "<<p<<" "<<i+1<<" "<<divisor<<"\n";
                zero|=1u<<i;
            }
            if (sign<0) negative|=1u<<i;
        }
        std::cout<<"row "<<p<<" "<<negative<<" "<<zero<<"\n";
    }
    if (!std::cin.eof()) return 1;
}
