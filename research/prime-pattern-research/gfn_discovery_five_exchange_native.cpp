// Full physical host replay. GMP is only the integer oracle, outside the word kernel.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <gmpxx.h>
#include "exchange_host.h"
#ifdef EXCHANGE_UNIFORM
#include <gfn_discovery_direct_carry.cuh>
#endif

namespace {
using namespace pair_transform;
using oriented::I;
#include "exchange_plan.h"
using Planes = std::array<std::vector<U>, fields>;
using Check = std::array<std::vector<U>, 12>;
using Bits = std::vector<uint8_t>;
constexpr I unit = I(1) << 48;
constexpr int n = pair_transform::size;
static_assert(n == 2097152 && sizeof(long) == 8);
const bool sparse = d == 638;
const mpz_class product = bank_s*bank_t;

U residue(const mpz_class& x, U q) {
    return U(mpz_fdiv_ui(x.get_mpz_t(), q));
}

U power_mod(U x, U k, U p) {
    W value = 1;
    for (; k; k >>= 1) {
        if (k & 1) value = value*x%p;
        x = U(W(x)*x%p);
    }
    return U(value);
}

// Ordinary, untiled radix two transform. No octet roots, Montgomery reductions,
// shared scales, or representative choices from the tested transform.
void transform(std::vector<U>& data, U root, U q) {
    for (int i=1, j=0; i<n; ++i) {
        int bit = n/2;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if (i<j) std::swap(data[i],data[j]);
    }
    for (int width=2; width<=n; width*=2) {
        const U step = power_mod(root,n/width,q);
        for (int block=0; block<n; block+=width) {
            W factor = 1;
            for (int i=block; i<block+width/2; ++i) {
                U a = data[i], b = U(data[i+width/2]*factor%q);
                data[i] = a+b>=q ? a+b-q : a+b;
                data[i+width/2] = a>=b ? a-b : a+q-b;
                factor = factor*step%q;
            }
        }
    }
}

void ordinary_square(std::vector<U>& data, U q) {
    U twist = 1;
    for (U i=2; twist==1; ++i) {
        U candidate = power_mod(i,(q-1)/(2*n),q);
        if (power_mod(candidate,n,q)==q-1) twist = candidate;
    }
    W factor = 1;
    for (auto& x : data) {
        x = U(x*factor%q);
        factor = factor*twist%q;
    }
    U root = U(W(twist)*twist%q);
    transform(data,root,q);
    for (auto& x : data) x = U(W(x)*x%q);
    transform(data,power_mod(root,q-2,q),q);
    factor = power_mod(n,q-2,q);
    U back = power_mod(twist,q-2,q);
    for (auto& x : data) {
        x = U(x*factor%q);
        factor = factor*back%q;
    }
}

// Emulate the unsigned wrapping of the shared two-word products.
I paired(const S* x, const S* row, int count) {
    W result = 0;
    I exact = 0;
    for (int i=0; i<count; i+=2) {
        S a = x[i], b = x[i+1], c = row[i], e = row[i+1];
        result += W(I(a+e)*(b+c))-W(I(a)*b)-W(I(c)*e);
        exact += I(a)*c+I(b)*e;
    }
    assert(I(result)==exact);
    return I(result);
}

struct Lift {
    S v[6], alpha, h, delta;
    uint16_t draw;
    I fractional;
};

S combine(const S* u) {
    S x = u[0]+u[1], y = u[2]+u[3], slope = (x>>30)-(y>>30);
    S result = S(U(x)-U(y)+U(u[4])-U(slope)*primes[10]);
    assert(I(x)-y+u[4]-I(slope)*primes[10]==result);
    return result;
}

void lift(const Planes& data, const Bits& tag, std::vector<Lift>& out, int turn) {
    const S a = turn ? 1 : 3;
    std::mt19937 rng(20261223+turn);
    const S* params = project[turn];
    S previous[5];
    for (int j=0; j<5; ++j) previous[j] = S(data[j].back());
    S previous_fold = -combine(previous);
    for (S& x : previous) x = -x;
    int wrap_fault = 0, outside = 0, bad_low = 0;
    for (int i=0; i<n; ++i) {
        auto& r = out[i];
        for (int j=0; j<5; ++j) {
            I value = S(data[j+5][i])+paired(previous,matrix[j],4)+I(previous[4])*matrix[j][4];
            r.v[j] = oriented::finish(value,primes[j+5]);
        }
        for (int j=0; j<5; ++j) previous[j] = S(data[j][i]);
        S folded = combine(previous);
        I t = S(data[10][i])+I(folded)*pivot[0]+I(previous_fold)*pivot[1];
        r.v[5] = oriented::finish(t,primes[10]);
        if (i==0 && previous_fold%S(primes[10])) {
            I damaged = t-2*I(previous_fold)*pivot[1];
            assert((oriented::finish(damaged,primes[10])-I(r.v[5]))%primes[10]);
            ++wrap_fault;
        }
        previous_fold = folded;
        I y = 0;
        for (int j=0; j<6; ++j) {
            assert(std::abs(I(r.v[j]))<primes[j+5]);
            y += I(r.v[j])*kappa[j];
        }
        outside += I(S(y))!=y;
        r.alpha = S((U(y)+M*tag[i]+M)%(2*M))-M;
        assert(std::abs(r.alpha)<M);
        r.fractional = paired(r.v,params+2,6);
        r.draw = uint16_t(4*(sparse ? 8193 : 1+2*(rng()%8192)));
#ifdef EXCHANGE_UNIFORM
        if (!sparse && i<2) r.draw = i ? 65532 : 4;
#endif
        I draw = I(r.draw)<<32;
        I low = I(r.alpha)*params[1]+((r.fractional+draw)>>16);
        r.h = r.alpha*params[0]+S(low>>32);
        I z = I(a)*(I(primes[10])*r.alpha-y)-I(M)*d*r.h;
        assert(z%M==0 && std::abs(z/M)<=1672983);
        S short_result = S(U(a)*(primes[10]*U(r.alpha)-U(y))-U(M*d)*U(r.h))>>15;
        S gamma = S((r.alpha-y)>>15);
        S wide_result = S(U(a)*(U((primes[10]-1)/M)*U(r.alpha)+U(gamma))-U(d)*U(r.h));
        r.delta = narrow ? short_result : wide_result;
        assert(r.delta==z/M && wide_result==r.delta);
        bad_low += short_result!=wide_result;
        if (sparse && !turn && !i) assert(wide_result==-97731 && short_result==33341);
    }
    if (!sparse) assert(wrap_fault);
    std::cout << "a, wide sums, incorrect low exits, caught wrap " << a << " " << outside
              << " " << bad_low << " " << wrap_fault << std::endl;
}

mpz_class recover_k(const Planes& data, int i, const mpz_class* cofactor) {
    mpz_class k = 0;
    for (int j=0; j<5; ++j) k += cofactor[j]*S(data[j][i]);
    return k;
}

#ifdef EXCHANGE_UNIFORM
template<int A>
direct::First load_first(const Planes& data, const Bits& original, int i) {
    U input[fields];
    for (int j=0; j<fields; ++j) input[j] = data[j][i];
    return direct::recover<A>(input,1,original.data(),i);
}
#endif

template<int a>
void audit(Planes& data, Bits& tag, const std::vector<Lift>& values, Check& check,
           const mpz_class& amplitude, [[maybe_unused]] const Bits& original) {
    constexpr int turn = a==1;
#ifdef EXCHANGE_UNIFORM
    static_assert(direct::narrow==narrow);
    auto predecessor = load_first<a>(data,original,n-1);
    for (S& word : predecessor.sent) word = -word;
    // Seed the independent carry stream from the final two input coordinates.
    const auto seed = load_first<a>(data,original,n-2);
    auto tail = load_first<a>(data,original,n-1);
    S edge = -direct::project<a>(tail,seed.sent,values.back().draw).h;
#endif
    mpz_class cofactors[5], parts[6];
    for (int j=0; j<5; ++j) cofactors[j] = factors[j]*(bank_s/primes[j]);
    for (int j=0; j<6; ++j) parts[j] = kappa[j]*(bank_t/primes[j+5]);
    const mpz_class weight = mpz_class(project[turn][0])*(1UL<<32)+project[turn][1];
    const mpz_class squared = amplitude*amplitude;
    mpz_class previous_k = -recover_k(data,n-1,cofactors);
    mpz_class peak = 0;
    W corrupted = 0;
    for (int i=0; i<n; ++i) {
        const auto& r = values[i];
        const S before = i ? values[i-1].h : -values.back().h;
#ifdef EXCHANGE_UNIFORM
        // Load before overwriting the field words. The original parity vector
        // must remain readable across the entire negacyclic square.
        const auto current = load_first<a>(data,original,i);
        auto y = direct::project<a>(current,predecessor.sent,r.draw);
        assert(current.beta==tag[i] && y.terms[7]==tag[i]);
        for (int j=0; j<6; ++j) assert(y.terms[j]==r.v[j]);
        assert(y.terms[6]==r.delta && y.h==r.h && edge==before);
        U emitted[fields];
        const uint8_t next = direct::emit<a>(y,edge,emitted,1);
        edge = y.h;
        predecessor = current;
#endif
        mpz_class k = recover_k(data,i,cofactors);
        mpz_class D = bank_t*r.alpha;
        for (int j=0; j<6; ++j) D -= parts[j]*r.v[j];
        assert(mpz_divisible_2exp_p(D.get_mpz_t(),15));
        D >>= 15;
        assert(mpz_odd_p(D.get_mpz_t())==tag[i]);
        mpz_class raw = bank_s*D+base*k-previous_k;
        previous_k = k;
        if (abs(raw)>peak) peak = abs(raw);
        if (!turn) {
            if (sparse) {
                if (!i) assert(raw==-bank_s*bank_s);
                else assert(!raw);
            } else {
                const int sign = i<n/2 ? -1 : 1;
                assert(raw==(2*i+2-n)*squared+sign*2*amplitude-int(i==0));
            }
        } else {
            for (int j=0; j<12; ++j) assert(residue(raw,oracle_primes[j])==check[j][i]);
        }
        // Flipping the parity input shifts the reconstruction by exactly ±Q.
        mpz_class alternate = raw + (r.alpha<0 ? product : -product);
        assert(abs(alternate-raw)==product);
        const mpz_class projected = weight*r.alpha*65536+long(r.fractional);
        assert(abs(projected*base-a*D*long(unit))*16384<base*long(unit));
        const mpz_class digit = a*D-base*r.h+before;
        assert(abs(digit)<base);
        tag[i] ^= U(before)&1;
        assert(mpz_odd_p(digit.get_mpz_t())==tag[i]);
#ifdef EXCHANGE_UNIFORM
        assert(next==tag[i]);
        tag[i] = next;
#endif
        if (!turn) {
            for (int j=0; j<12; ++j) check[j][i] = residue(digit,oracle_primes[j]);
        }
        S out[7] = {r.v[0],r.v[1],r.v[2],r.v[3],r.v[4],before,r.delta};
        for (int j=0; j<fields; ++j) {
            I sum;
            if (j<5) {
                const S* weights = left[turn][j][i%8];
                sum = paired(out,weights,6)+I(r.delta)*weights[6];
            } else {
                const S* weights = right[turn][j-5];
                const S inputs[] = {r.v[j-5],before};
                sum = paired(inputs,weights,2)+I(r.h)*weights[2];
            }
            const U q = primes[j];
            const S x = oriented::finish(sum,S(q));
            assert(std::abs(I(x))<q);
            assert(U((I(x)+q)%q)==W(residue(digit,q))*scale[j][i%8]%q);
            if (j==0 && U((I(x)+q)%q)!=W(residue(digit,q))*alternate_scale[i%8]%q) ++corrupted;
#ifdef EXCHANGE_UNIFORM
            assert(emitted[j]==U(x));
            data[j][i] = emitted[j];
#else
            data[j][i] = U(x);
#endif
        }
    }
    assert(1000*peak<995*product);
    if (!turn && !sparse) assert(1000*peak>993*product);
    if (!sparse) assert(corrupted>0);
    std::cout << "a, raw/Q peak, wrong lane scale detected " << a << " "
              << peak.get_d()/product.get_d() << " " << corrupted << std::endl;
}
} // namespace

int main() {
    using namespace pair_transform;
    verify_vector<256,16>();
    verify_vector<16,1>();
    verify_vector<1,16>();
    verify_vector<16,256>();
    Planes data;
    Check check;
    Bits tag(n);
    mpz_class amplitude = sqrt(994*product/(1000L*n));
    if (mpz_even_p(amplitude.get_mpz_t())) --amplitude;
    assert(amplitude+1<base && bank_s<base);
    std::vector<Lift> values(n);
    std::vector<Bank> roots(1);
    for (auto& row : check) row.resize(n);
    for (int j=0; j<fields; ++j) {
        const U q = primes[j];
        data[j].resize(n);
        U v = residue(sparse ? bank_s : amplitude,q);
        for (int i=0; i<n; ++i) {
            U digit = sparse ? (i==n/2 ? v : 0) : v+U(i==n/2);
            U x = U(W(digit)*scale[j][i%8]%q);
            data[j][i] = (i&1) && x ? x-q : x;
        }
    }
    for (int i=0; i<n; ++i) tag[i] = sparse ? i==n/2 : i!=n/2;
    for (int turn=0; turn<2; ++turn) {
        Bits diagonal(n);
        for (int i=0; i<n/2; ++i) diagonal[2*i] = tag[i]^tag[i+n/2];
        tag.swap(diagonal);
        for (int j=0; j<fields; ++j) {
            auto* bank = roots.data();
            detail::make_roots(bank,primes[j]);
            replay(data[j].data(),bank);
            for (U x : data[j]) assert(std::abs(I(S(x)))<=limits[j]);
        }
        lift(data,tag,values,turn);
        if (turn) {
            for (int j=0; j<12; ++j) ordinary_square(check[j],oracle_primes[j]);
        }
        if (turn) audit<1>(data,tag,values,check,amplitude,diagonal);
        else audit<3>(data,tag,values,check,amplitude,diagonal);
    }
    std::cout << "Checked raw coefficients " << 2*n << ", emitted words "
              << 2*n*fields << std::endl;
}
