"""Verify every coefficient of a second physical octet square and carry."""

from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_aligned_octet_carry import FIXED, FiveField, N, R, T, choose
from gfn_aligned_octet_connected import HOST as FIRST
from gfn_aligned_octet_kernel import KERNEL, PLAN, generate, plan_text, vector_transfer
from gfn_aligned_octet_shift import octet, reduced_axes, source, vector
from gfn_aligned_octet_transform import arithmetic, initializer, rounded
from gfn_five_sources import _replace


AUX = 29 * 2**57 + 1


ORACLE = r"""
using Big = mpz_class;
using Wide = __int128;
using Unsigned = uint64_t;
using Huge = unsigned __int128;
constexpr Unsigned prime = AUXILIARY;
constexpr I scales[] = PHYSICAL_SCALE;
const Big base("PHYSICAL_BASE"), product("PRODUCT_MODULUS");
const Big base2 = base*base;

Big big(Wide value) {
    const Huge magnitude = value<0 ? Huge(-value) : Huge(value);
    Big result;
    mpz_import(result.get_mpz_t(),1,1,sizeof(magnitude),0,0,&magnitude);
    return value<0 ? -result : result;
}

I residue(const Big& x, I q) {
    return I(mpz_fdiv_ui(x.get_mpz_t(),q));
}

// Separate 64-bit Montgomery arithmetic. (prime-1)^2 vanishes mod 2^64.
Unsigned multiply(Unsigned x, Unsigned y) {
    const Huge xy = Huge(x)*y;
    const Unsigned correction = Unsigned(xy)*(prime-2);
    const Unsigned z = Unsigned((xy+Huge(correction)*prime)>>64);
    return z>=prime ? z-prime : z;
}

Unsigned add(Unsigned x, Unsigned y) {
    return x+y>=prime ? x+y-prime : x+y;
}

using Digits = std::vector<S>;
using Plane = std::vector<Unsigned>;

// Twist, radix-two decimation in frequency, square, inverse, untwist.
// Both directions use the same bit-reversed frequency order.
Plane square_high(const Digits& high) {
    Plane roots(size), data(size);
    roots[0] = MONT_ONE;
    for (int i=1; i<size; ++i) roots[i] = multiply(roots[i-1],MONT_ROOT);
    assert(multiply(roots.back(),MONT_ROOT)==prime-roots[0]);
    auto inverse_root = [&](int i) { return i ? prime-roots[size-i] : roots[0]; };
    for (int i=0; i<size; ++i)
        data[i] = multiply(multiply(mod(high[i],prime),MONT_SQUARE),roots[i]);
    for (int half=size/2; half>=1; half/=2) {
        for (int block=0; block<size; block+=2*half) {
            for (int j=0; j<half; ++j) {
                const auto x = data[block+j], y = data[block+j+half];
                data[block+j] = add(x,y);
                data[block+j+half] = multiply(add(x,prime-y),roots[j*(size/half)]);
            }
        }
    }
    for (auto& x : data) x = multiply(x,x);
    for (int half=1; half<size; half*=2) {
        for (int block=0; block<size; block+=2*half) {
            for (int j=0; j<half; ++j) {
                const auto x = data[block+j];
                const auto y = multiply(data[block+j+half],inverse_root(j*(size/half)));
                data[block+j] = add(x,y);
                data[block+j+half] = add(x,prime-y);
            }
        }
    }
    for (int i=0; i<size; ++i)
        data[i] = multiply(multiply(data[i],inverse_root(i)),LENGTH_INVERSE);
    return data;
}

I centered(const Plane& plane, int i) {
    const I word = I(plane[i<0 ? i+size : i]);
    const I x = word>I(prime/2) ? word-I(prime) : word;
    assert(std::abs(x)<=I(size)*unit*unit);
    return i<0 ? -x : x;
}

I ramp(int i) {
    const I v = 3*(2*I(i<0 ? i+size : i)+2-size);
    return i<0 ? -v : v;
}

I trend(int i) {
    return unit*ramp(i)+25600*ramp(i-1)+625*ramp(i-2);
}

struct Pair {
    Wide mixed, square;
    Pair negative() const { return {-mixed,-square}; }
};

// Initialize H*trend and trend*trend by their defining signed sums.
Pair seed(int i, const Digits& high, const Plane& hh) {
    Wide mixed = 0, square = 0;
    I diagonal = 0;
    for (int j=0; j<size; ++j) {
        const int k = i-j;
        const I v = trend(k);
        mixed += Wide(high[j])*v;
        square += Wide(trend(j))*v;
        diagonal += I(high[j])*(k<0 ? -high[k+size] : high[k]);
    }
    assert(diagonal==centered(hh,i));
    return {mixed,square};
}

// Independent O(n) dots use the original split digits and D, not the trend.
Big direct(int i, const Digits& high, const Digits& low) {
    Wide hh = 0, hl = 0, ll = 0;
    for (int j=0; j<size; ++j) {
        const int k = (i-j+size)%size;
        const I sign = i<j ? -1 : 1;
        hh += sign*high[j]*high[k];
        hl += sign*high[j]*low[k];
        ll += sign*low[j]*low[k];
    }
    const Big d = ((base>>9)-1)>>9;
    return (big(hh)*d+2*big(hl))*d+big(ll);
}

struct Oracle {
    const Digits& high;
    const Plane& hh;
    Pair older, previous;

    Oracle(const Digits& h, const Plane& p)
        : high(h), hh(p), older(seed(size-3,h,p)), previous(seed(size-2,h,p)) {}

    Big current(int i) const {
        const I leading = centered(hh,i);
        const Wide middle = 2*(previous.mixed-centered(hh,i-1));
        const Wide last = previous.square-2*older.mixed+centered(hh,i-2);
        const Big scaled = (long(leading)*base+big(middle))*base+big(last);
        assert(mpz_divisible_2exp_p(scaled.get_mpz_t(),36));
        return scaled>>36;
    }

    Big advance(int i) {
        if (i==0) {
            older = older.negative();
            previous = previous.negative();
        }
        auto h = [&](int j) { return I(j<0 ? -high[j+size] : high[j]); };
        const Wide fh = unit*h(i)+25600*h(i-1)+625*h(i-2);
        const Wide ft = unit*trend(i)+25600*trend(i-1)+625*trend(i-2);
        const Pair next{2*previous.mixed-older.mixed+12*fh,
                        2*previous.square-older.square+12*ft};
        older = previous;
        previous = next;
        return current(i);
    }
};

template<int A>
struct Stream {
    const std::vector<U>& data;
    const std::vector<uint16_t>& draws;
    carry::Lift lift;
    carry::Slope before;

    Stream(const std::vector<U>& words, const std::vector<uint16_t>& random)
        : data(words), draws(random) {
        before = carry::lift<true,A>(data.data(),nullptr,size,size-2,lift);
    }

    carry::Quotient step(int i) {
        const auto slope = carry::lift<true,A>(data.data(),nullptr,size,i,lift);
        const auto z = carry::quotient<true,A>(lift,before,i,draws[i]);
        before = slope;
        return z;
    }
};

void first_carry(std::vector<U>& data, const std::vector<uint16_t>& draws,
                 Digits& high, Digits& low) {
    Stream<3> stream(data,draws);
    auto correction = [](const carry::Quotient& z, int i) {
        const I q = primes[0];
        const I w = mod(I(z.z[0])*radix%q-625*ramp(i)*D[0],q);
        return 2*w>q ? w-q : w;
    };
    auto previous = stream.step(size-1);
    I before = -correction(previous,size-1);
    for (int i=0; i<size; ++i) {
        const auto z = stream.step(i);
        const I w = correction(z,i);
        const I v = 675*ramp(i)-512*w;
        const I h = 512*v+625*ramp(i-1);
        const I l = v+ramp(i)+before;
        assert(std::abs(h)<=unit && std::abs(l)<(1<<24));
        assert((h!=unit || l<=512) && (h!=-unit || l>=-512));
        high[i] = S(h);
        low[i] = S(l);
        carry::emit<3>(stream.lift,z,previous,data.data(),nullptr,size,i);
        for (int j=0; j<fields; ++j) {
            const I out = S(data[j*size+i]), q = primes[j];
            assert(-q<out && out<q && (out*out_scale[j]-h*D[j]-l)%q==0);
        }
        previous = z;
        before = w;
    }
    for (int i=0; i<size; ++i) {
        const I shifted = i ? high[i-1] : -high.back();
        assert(unit*low[i]==512*I(high[i])-shifted+trend(i));
    }
}

Big exact_quotient(const Big& c, const Big& prev, const carry::Quotient& z, I draw) {
    constexpr auto p = carry::parameters<1>();
    const Big numerator = ((c*base+prev)<<16)+long(draw)*base2;
    const Big denominator = base2<<16;
    Big exact;
    mpz_fdiv_q(exact.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
    const I q0 = primes[0];
    const I delta = mod(I(z.z[0])*radix-residue(exact,q0),q0);
    assert(delta==0 || delta==1 || delta==q0-1);
    exact += long(delta==q0-1 ? -1 : delta);
    const Big error = numerator-exact*denominator;
    assert(-4*base2<error && error<(65536+4)*base2);
    for (int j=0; j<fields; ++j) {
        const I q = primes[j];
        I seen = I(z.z[j])*radix%q;
        if (j>=5) seen += I(z.source[j-5])*p.diagonal[j-5];
        assert((seen-residue(exact,q))%q==0);
    }
    return exact;
}

void second(std::vector<U>& data, const std::vector<uint16_t>& first,
            std::mt19937& rng, Bank* bank) {
    Digits high(size), low(size);
    first_carry(data,first,high,low);
    for (int j=0; j<fields; ++j) {
        detail::make_roots(bank,primes[j]);
        replay(data.data()+j*size,bank);
    }
    std::vector<uint16_t> draws(size);
    for (auto& d : draws) d = uint16_t((rng()&65528)+4);
    const auto hh = square_high(high);
    Oracle oracle(high,hh);
    Stream<1> stream(data,draws);
    auto previous = stream.step(size-1);
    const auto tail = oracle.current(size-2);
    Big prior = oracle.advance(size-1);
    Big previous_z = exact_quotient(prior,tail,previous,draws.back());
    const Big last_z = previous_z;
    Big maximum = 0;
    int stale = 0, wrap = 0, samples = 0;
    std::array<int,fields> scaled{};
    for (int i=0; i<size; ++i) {
        const Big c = oracle.advance(i);
        if (i==0 || i==1 || i==253 || i==size/2-1 || i==3*size/4+17 || i==size-1) {
            assert(c==direct(i,high,low));
            ++samples;
        }
        if (abs(c)>maximum) maximum = abs(c);
        assert(abs(c)*1000<=495*product);
        const auto slope = stream.before;
        const auto z = stream.step(i);
        const auto old = carry::quotient<true,1>(stream.lift,slope,i,first[i]);
        stale += (I(old.z[0])-z.z[0])%primes[0]!=0;
        if (i==0) {
            prior = -prior;
            previous_z = -previous_z;
        }
        const Big exact = exact_quotient(c,prior,z,draws[i]);
        const Big digit = c-base*exact+previous_z;
        assert(abs(digit)<=base);
        std::array<U,2*fields> slots;
        const int flag = i!=0;
        carry::emit<1>(stream.lift,z,previous,slots.data(),nullptr,2,flag);
        for (int j=0; j<fields; ++j) {
            const I q = primes[j], word = S(data[j*size+i]);
            const I expected = residue(c,q)*scales[j]%q;
            assert(-q<=word && word<=q && (word-expected)%q==0);
            scaled[j] += (word-4*expected)%q!=0;
            const I out = S(slots[2*j+flag]);
            assert(-q<out && out<q && (out*out_scale[j]-residue(digit,q))%q==0);
            if (!i) wrap += (2*residue(previous_z,q))%q!=0;
        }
        prior = c;
        previous = z;
        previous_z = exact;
    }
    assert(last_z==previous_z && stale && samples==6 && wrap==fields);
    int wrong = 0;
    for (auto n : scaled) {
        assert(n);
        wrong += n;
    }
    std::cout << "Second inverse, quotient, output words each " << words << std::endl
              << "Sample dots, stale draws, wrong scale, wrong wrap "
              << samples << " " << stale << " " << wrong << " " << wrap << std::endl
              << "Peak absolute coefficient " << maximum << std::endl;
}
"""


def fixture(group):
    prefix = FIRST.split("template<int A>")[0]
    main = FIRST[FIRST.index("int connected() {"):]
    main = _replace(main, "    check<1>(data,draws);\n    check<3>(data,draws);",
                    "    second(data,draws,rng,bank.data());")
    host = vector.host_source(octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    code = "#include <gmpxx.h>\n" + host + prefix + ORACLE + main
    s = prod(group)
    for token, value, exponent in (("D_MOD", (s-1)//512, 0), ("INPUT_MOD", 25*s+1, -2),
                                   ("INVERSE_MOD", (25*s+1)**2*(N//8), -5),
                                   ("OUT_MOD", 1, 2), ("PHYSICAL_SCALE", N//8, -5)):
        values = (value*pow(R, exponent, q) % q for q in group+FIXED)
        code = _replace(code, token, initializer(values))
    assert fmpz(AUX).is_prime() and 2*N*(1 << 36) < AUX < 1 << 62
    psi = pow(3, (AUX-1)//(2*N), AUX)
    assert pow(psi, N, AUX) == AUX-1
    code = _replace(code, "PHYSICAL_BASE", str(512*s))
    code = _replace(code, "PRODUCT_MODULUS", str(s*T))
    for token, value in (("AUXILIARY", AUX), ("MONT_ONE", 2**64 % AUX),
                         ("MONT_SQUARE", 2**128 % AUX), ("MONT_ROOT", psi*2**64 % AUX),
                         ("LENGTH_INVERSE", pow(N, -1, AUX))):
        code = code.replace(token, f"{value}ULL")
    return code


def study(folder):
    left, right = reduced_axes()
    chosen, _ = choose(lambda: (left, right))
    group = left[2660][1] + right[1809][1]
    s = prod(group)
    assert s == 1136119556520794264209259743558914178603810817
    plans = [FiveField(group, chosen[2660], a) for a in (1, 3)]
    (folder / rounded.LAYOUT).write_text(source(False))
    (folder / rounded.ARITHMETIC).write_text(arithmetic(group+FIXED))
    (folder / KERNEL).write_text(vector_transfer(generate("forward"), True, source_count=6))
    (folder / PLAN).write_text("".join(plan_text(p, "forward") for p in plans))
    body = folder / "second.cpp"
    body.write_text(fixture(group))
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", rounded.ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         body, "-lgmpxx", "-lgmp", "-o", folder / "second"], check=True, timeout=30)
    result = run([folder / "second"], check=True, timeout=45, stdout=-1, text=True)
    print(result.stdout, end="")
    peak = int(result.stdout.strip().split()[-1])
    print("Second guard ratio", peak/(s*T))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
