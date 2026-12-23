// Exact signed-digit controls plus a dense physical chain with known residues.
#ifdef NDEBUG
#error "Enable the signed boundary and reference checks"
#endif
#include "gfn_discovery_rotated_checkpoint.cuh"
#include "gfn_discovery_rotated_compare.h"
#include "gfn_discovery_rotated_square.h"
#include <functional>
#include <memory>
#include <numeric>
#include <random>

namespace {
namespace cp = rotated_checkpoint;
namespace ref = ordinary_constants;
using Big = mpz_class;
using U = unsigned;
using Image = std::vector<U>;
using Bits = std::vector<uint8_t>;
using Draws = std::vector<uint16_t>;
using rotated_square::State;
constexpr auto& p = boundary::scaled;
constexpr int n = ref::length;
static_assert(n==pair_transform::size && p.d==1 && ref::multiplier==0);
const Big radix(ref::radix);

U residue(const Big& x, U q) {
    return U(mpz_fdiv_ui(x.get_mpz_t(),q));
}

void encode(const Big& digit, U* output, int count, bool alternate) {
    for (int j=0; j<11; ++j) {
        const auto q = ref::fields[j];
        U r = U(residue(digit,q)*static_cast<unsigned long>(ref::scales[j])%q);
        if (alternate && r) r -= q;
        output[j*count] = r;
    }
}

void ordinary(const Big& digit, U* output, int count) {
    for (int j=0; j<12; ++j) output[j*count] = residue(digit,ref::primes[j]);
}

void controls() {
    constexpr int ties = 8192*6;
    constexpr int count = ties+6;
    Image input(11*count), wide(12*count), cold(11*count), fresh(11*count);
    Bits bits(count), restored(count), next(count);
    Draws draws(count);
    std::vector<Big> digits(count);
    std::vector<int> carry(count);
    for (int i=0; i<count; ++i) {
        draws[i] = 8*((i/6)%8192)+4;
        if (i<ties) {
            // Since draws are 4 mod 8, a tie occurs exactly when 2^14 divides C.
            const int edge = i%6<3 ? 0 : 65536;
            const Big threshold = radix*(edge-draws[i]);
            Big floor;
            mpz_fdiv_q_2exp(floor.get_mpz_t(),threshold.get_mpz_t(),16);
            assert((floor*65536==threshold)==bool(mpz_divisible_2exp_p(radix.get_mpz_t(),14)));
            digits[i] = floor+(i%3-1);
        } else {
            const long tail[] = {0,1,-1,0,1,-1};
            digits[i] = tail[i-ties];
            if (i==count-3) digits[i] = -radix;
            if (i==count-1) digits[i] = radix;
        }
        const Big numerator = 65536*digits[i]+draws[i]*radix;
        const Big unit = 65536*radix;
        Big h;
        mpz_fdiv_q(h.get_mpz_t(),numerator.get_mpz_t(),unit.get_mpz_t());
        carry[i] = int(h.get_si());
        if (i<ties && i%3==2) assert(carry[i-2]+1==carry[i]);
        assert(abs(digits[i])<=radix);
        bits[i] = mpz_odd_p(digits[i].get_mpz_t());
        encode(digits[i],input.data()+i,count,i%2);
        cp::publish(p,input.data(),wide.data(),count,i);
        for (int j=0; j<12; ++j)
            assert(wide[j*count+i]==residue(digits[i],ref::primes[j]));
    }
    assert(carry.back()==1);
    const auto accepted = [&](int i) {
        return cp::valid(p,input.data(),bits.data(),wide.data(),count,i);
    };
    const auto recovered = [&](int i) {
        return cp::valid(p,cold.data(),restored.data(),wide.data(),count,i);
    };
    for (int i=0; i<count; ++i) {
        assert(accepted(i));
        cp::restore(p,wide.data(),cold.data(),restored.data(),count,i);
        assert(recovered(i) && bits[i]==restored[i]);
        assert(cp::level(p,input.data(),draws.data(),count,i)==carry[i]);
        assert(cp::redraw(p,input.data(),bits.data(),draws.data(),fresh.data(),next.data(),count,i));
        const int incoming = i ? carry[i-1] : -carry.back();
        const Big target = digits[i]+incoming-radix*carry[i];
        assert(abs(target)<=radix && next[i]==mpz_odd_p(target.get_mpz_t()));
        U expected[11];
        encode(target,expected,1,false);
        for (int j=0; j<11; ++j) {
            const auto q = ref::fields[j];
            assert(U(cp::mod(cp::word(fresh[j*count+i]),q))==expected[j]);
            assert(std::abs(cp::word(fresh[j*count+i]))<q);
        }
    }
    int rejected = 0;
    for (int i : {0,count/2,count-1}) {
        for (int j=0; j<11; ++j) {
            input[j*count+i] ^= 1;
            cold[j*count+i] ^= 1;
            assert(!accepted(i) && !recovered(i));
            input[j*count+i] ^= 1;
            cold[j*count+i] ^= 1;
            rejected += 2;
        }
        for (int j=0; j<12; ++j) {
            auto& slot = wide[j*count+i];
            const U saved = slot;
            for (U changed : {saved^1u, ref::primes[j], ~0u}) {
                slot = changed;
                assert(!accepted(i) && !recovered(i));
                rejected += 2;
            }
            slot = saved;
        }
        bits[i] ^= 1;
        restored[i] ^= 1;
        assert(!accepted(i) && !recovered(i));
        bits[i] ^= 1;
        restored[i] ^= 1;
        draws[i] ^= 1;
        assert(!cp::redraw(p,input.data(),bits.data(),draws.data(),fresh.data(),next.data(),count,i));
        draws[i] ^= 1;
        assert(accepted(i) && recovered(i));
        rejected += 3;
    }
    for (int sign : {-1,1}) {
        const Big invalid = sign*(radix+1);
        ordinary(invalid,wide.data(),count);
        encode(invalid,input.data(),count,false);
        bits[0] = 1;
        cp::restore(p,wide.data(),cold.data(),restored.data(),count,0);
        assert(!accepted(0) && !recovered(0));
        rejected += 2;
    }
    std::cout << "Threshold cases, all digits, rejected faults " << ties << ' '
              << count << ' ' << rejected << std::endl;
}

// Generate a/b in Z/(C^n+1) by long division of a+w(C^n+1) by b.
// Only a small remainder and one radix digit are live. Every digit is
// generated independently of the checkpoint tables and transform code.
template<class Emit>
void rational(const Big& a, unsigned long b, Emit emit) {
    const Big divisor = b;
    Big power, inverse;
    mpz_powm_ui(power.get_mpz_t(),radix.get_mpz_t(),n,divisor.get_mpz_t());
    ++power;
    assert(mpz_invert(inverse.get_mpz_t(),power.get_mpz_t(),divisor.get_mpz_t()));
    const Big w = (divisor-a*inverse%divisor)%divisor;
    assert(w>0 && a+w<radix);
    unsigned long remainder = w.get_ui();
    Big numerator, digit;
    for (int i=n; i-- > 0;) {
        numerator = radix*remainder;
        if (!i) numerator += a+w;
        remainder = mpz_tdiv_q_ui(digit.get_mpz_t(),numerator.get_mpz_t(),b);
        assert(digit>0 && digit<radix);
        emit(i,digit);
    }
    assert(!remainder);
}

void restart(State& live, Image& wide, State& cold) {
    for (int i=0; i<n; ++i) cp::publish(p,live.digits.data(),wide.data(),n,i);
    for (int i=0; i<n; ++i)
        assert(cp::valid(p,live.digits.data(),live.bits.data(),wide.data(),n,i));
    // Wipe the destination, including the parity scratch from the preceding square.
    std::fill(cold.digits.begin(),cold.digits.end(),~0u);
    std::fill(cold.bits.begin(),cold.bits.end(),255);
    for (int i=0; i<n; ++i)
        cp::restore(p,wide.data(),cold.digits.data(),cold.bits.data(),n,i);
    for (int i=0; i<n; ++i)
        assert(cp::valid(p,cold.digits.data(),cold.bits.data(),wide.data(),n,i));
    assert(cold.bits==live.bits);
    cold.bits.back() ^= 1;
    assert(!cp::valid(p,cold.digits.data(),cold.bits.data(),wide.data(),n,n-1));
    cold.bits.back() ^= 1;
    // The source is still frozen. Compare its actual residues to the
    // restored ones even if all twelve intervening words changed together.
    for (int j=0; j<11; ++j) {
        for (int i=j*n; i<(j+1)*n; ++i) {
            const auto delta = cp::word(live.digits[i])-cp::word(cold.digits[i]);
            assert(delta%p.fields[j]==0);
        }
    }
    std::swap(live,cold);
}

template<int A>
void advance(State& live, State& scratch, Image& wide, std::mt19937& random,
             const Big& numerator, unsigned long denominator) {
    Draws draws(n);
    for (auto& d : draws) d = uint16_t((random()&65528u)|4u);
    for (int i=0; i<n; ++i)
        assert(cp::redraw(p,live.digits.data(),live.bits.data(),draws.data(),
                          scratch.digits.data(),scratch.bits.data(),n,i));
    const auto changed = std::inner_product(live.bits.begin(),live.bits.end(),
                                            scratch.bits.begin(),0,std::plus<int>(),
                                            std::not_equal_to<uint8_t>());
    assert(changed>0);
    std::swap(live,scratch);
    auto bank = std::make_unique<pair_transform::Bank>();
    rotated_square::square<A>(live,scratch.digits,bank.get(),draws,false);
    restart(live,wide,scratch);
    rational(numerator,denominator,[&](int i, const Big& digit) {
        ordinary(digit,wide.data()+i,n);
    });
    rotated_compare::check(live.digits.data(),live.bits.data(),wide.data());
    // A coherent change to the independent integer defeats mere CRT checks.
    for (int j=0; j<12; ++j) {
        auto& second = wide[j*n+1];
        second = (second+1)%ref::primes[j];
    }
    bool rejected = false;
    try {
        rotated_compare::check(live.digits.data(),live.bits.data(),wide.data());
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    assert(rejected);
    std::cout << "Multiplier, parity changes, restored digits, denominator " << A << ' '
              << changed << ' ' << n << ' ' << denominator << std::endl;
}

void dense(unsigned long t) {
    assert(t==65521 && sizeof(t)==8);
    State live, scratch;
    Image wide(12*n);
    Big scale = 1;
    for (int j=0; j<5; ++j) scale *= ref::fields[j];
    // Ordinary start X=1/t, compact Y=J^(-1)(S/t).
    rational(scale,t,[&](int i, const Big& digit) {
        const int j = i ? i-1 : n-1;
        const Big y = i ? digit : -digit;
        encode(y,live.digits.data()+j,n,i%2);
        live.bits[j] = mpz_odd_p(y.get_mpz_t());
    });
    restart(live,wide,scratch);
    std::mt19937 random(20261222);
    const unsigned long squared = t*t;
    advance<3>(live,scratch,wide,random,3,squared);
    advance<1>(live,scratch,wide,random,9,squared*squared);
}
} // namespace

int main(int argc, char** argv) {
    controls();
    if (argc==2) dense(std::stoul(argv[1]));
}
