"""Connect two physical weighted octet squares with dense, nonzero exact carries."""

from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_floor_weight as weighted
from gfn_dither_device import initializer
from gfn_grid_t4 import CASES
from gfn_pair_envelope import COFACTORS, FIELDS, GUARD, N, Q, R, SCALE, center


K = 45**2


def diagonal(count, start, slope):
    """Ordinary square coefficient at count-1 of the affine sequence start+i*slope."""
    return count*start*(start+slope*(count-1)) + slope**2*count*(count-1)*(count-2)//6


def differences(start, slope):
    # The unwrapped and wrapped diagonals each have degree at most three.
    values = [diagonal(m, start, slope)-diagonal(N-m, start+m*slope, slope)
              for m in range(1, 5)]
    result = []
    while values:
        result.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return initializer(initializer(v % q for v in result) for q in FIELDS)


def oracle(radix):
    # Write C=K*L+90*t+1, D=45*L+t, so D^2=C*L+t^2-L.
    assert (radix-1) % 45 == 0
    t = center((radix-1)//45*pow(2, -1, 45), 45)
    d = 90*t+1
    length, remainder = divmod(radix-d, K)
    assert remainder == 0
    seed = 45*length+t
    assert 0 < seed < radix and seed**2 == radix*length+t*t-length
    assert N*seed**2 < GUARD*Q

    # w_i=2*i+2-N has signed predecessor w_i-2 even at zero. The first
    # coefficient is w_i*D^2. With draw 1/2 its quotient is exactly 3*w_i*L.
    mass = max(sum(q+e for q, e in zip(FIELDS, errors, strict=True))+13
               for errors in zip(*weighted.intervals(), strict=True))
    rounding = Fraction(mass, SCALE)
    first = 3*(Fraction(2, K)+N*(abs(Fraction(t*t-length, radix)+Fraction(1, K))
                                +abs(Fraction(seed**2, radix**2)-Fraction(1, K))))
    assert first+max(rounding, Fraction(4, 65536)) < Fraction(1, 2)
    # The first carry emits 3*(w_i*t^2-2*L), an affine sequence.
    start, slope = 3*((2-N)*t*t-2*length), 6*t*t
    assert N*(3*(N*t*t+2*length))**2 < GUARD*Q

    # Second coefficient c=P*L^2+B*L+H with P=36*w_i, B=-36*t^2
    # times the signed sum of w. Bound c/C+prev(c)/C^2 minus
    # (K*(P*L+B)-P*d+prev(P))/K^2. All three numerator terms are
    # multiples of 9, so a half draw stays at least 9/(2*K^2) from a tie.
    p, b, h = 36*N, 36*t*t*N*N, 9*t**4*N**3
    error = (Fraction(h*K*K+b*abs(d)*K+p*d*d, radix*K*K)
             + Fraction((b*K*K+2*p*abs(d)*K)*length+h*K*K+p*d*d, radix**2*K*K))
    assert K*K % 9 == 0 and error+rounding < Fraction(9, 2*K*K)
    assert K*(p*K+b)+p*(abs(d)+1)+K*K < 1 << 63
    print("t, first error, second error with projection, half margin",
          t, float(first+rounding), float(error+rounding), 9/(2*K*K))

    # Only the quotient under test uses the P,B expansion. Construct
    # independent cubic oracles directly from the two digit sequences.
    coeffs = initializer([differences(seed, 0), differences(start, slope)])
    constants = []
    for q, m in zip(FIELDS, COFACTORS, strict=True):
        factors = initializer([3*length % q, 36*(length//K) % q])
        constants.append(initializer([q, m % q, radix % q, R % q, R**2 % q,
                                      seed*pow(R, -2, q) % q, factors]))
    return f"""
constexpr int64_t K = {K}, t = {t}, d = {d}, residual = {length % K};
struct Reference {{
    int64_t q, cofactor, radix, r, r2, seed, factors[2];
}};
constexpr Reference field[] = {initializer(constants)};
int64_t differences[2][11][4] = {coeffs};
"""+weighted.allowances()


HOST = r"""
#include <gfn_dither_carry.cuh>

namespace chain {
using namespace pair_transform;
using I = int64_t;
namespace carry = dither_carry;
static_assert(size==carry::size && fields==carry::fields);

// Second quotient after stripping 36*w_i*floor(L/K). The predecessor
// contributes 36*(w_i-2), including the negative wrap at zero.
I offset(I i) {
    const I w = 2*i+2-size;
    const I signed_sum = 2*(i+1)*(i+2-size)-size;
    const I numerator = K*(36*w*residual-36*t*t*signed_sum)-36*w*d+36*(w-2);
    const I absolute = (std::abs(numerator)+K*K/2)/(K*K);
    return numerator<0 ? -absolute : absolute;
}

template<int A>
void step(std::vector<U>& data, Bank* bank) {
    static_assert(A==1 || A==3);
    constexpr int stage = A==3 ? 0 : 1;
    for (int j=0; j<fields; ++j) {
        detail::make_roots(bank,primes[j]);
        replay(data.data()+j*size,bank);
    }

    // Save the two halo words once. Each emission overwrites only the
    // current input after its last read, and feeds the next full square.
    const auto recover = [&](int i, carry::Lift& lift) {
        return carry::lift<true,A>(data.data(),nullptr,size,i,lift);
    };
    constexpr uint16_t half = 32768;
    carry::Lift x;
    const auto penultimate = recover(size-2,x);
    auto prior = recover(size-1,x);
    auto prev = carry::quotient<true,A>(x,penultimate,size-1,half);
    I previous[fields];
    for (int j=0; j<fields; ++j)
        previous[j] = -(size*field[j].factors[stage]+(stage ? offset(size-1) : 0))%primes[j];

    int nonzero = 0, wrong_wrap = 0, wrong_scale = 0, missing_carry = 0;
    for (I i=0; i<size; ++i) {
        const auto current = recover(i,x);
        const auto z = carry::quotient<true,A>(x,prior,i,half);
        carry::emit_at<A>(x,z,prev,data.data(),size,i,i);
        const I w = 2*i+2-size;
        const I small = stage ? offset(i) : 0;
        for (int j=0; j<fields; ++j) {
            const auto& [q,m,c,r,r2,seed,factors] = field[j];
            const I expected = (w*factors[stage]+small)%q;
            I* diff = differences[stage][j];
            const I coefficient = diff[0];
            const I raw = x.t[j];
            const I bound = extra[j][i>=size/2];
            assert(-bound<=raw && raw<=q+bound);
            assert((raw*m-coefficient)%q==0);
            wrong_scale += (raw*m-4*coefficient)%q!=0;
            assert((z.z[j]*r-expected)%q==0);
            nonzero += expected!=0;
            const I word = S(data[j*size+i]);
            assert(-q<word && word<q);
            const I direct = word*r2-A*coefficient;
            assert((direct+c*expected-previous[j])%q==0);
            missing_carry += direct%q!=0;
            if (!i) wrong_wrap += (direct+c*expected+previous[j])%q!=0;
            previous[j] = expected;
            for (int k=0; k<3; ++k) {
                diff[k] += diff[k+1];
                if (diff[k]>=q) diff[k] -= q;
            }
        }
        prior = current;
        prev = z;
    }
    assert(nonzero>words*99LL/100 && wrong_wrap==fields);
    assert(wrong_scale>words*99LL/100 && missing_carry>words*99LL/100);
    std::cout << "Multiplier, words, nonzero quotients, wrong wrap/scale, missing carry "
              << A << " " << words << " " << nonzero << " " << wrong_wrap << " "
              << wrong_scale << " " << missing_carry << std::endl;
}
}

int main() {
    using namespace pair_transform;
    std::vector<U> data(words);
    std::vector<Bank> bank(1);
    for (int j=0; j<fields; ++j) {
        const auto q = primes[j];
        assert(q==field[j].q);
        const U seed = U(field[j].seed);
        for (int i=0; i<size; ++i) data[j*size+i] = i&1 ? seed-q : seed;
    }
    chain::step<3>(data,bank.data());
    chain::step<1>(data,bank.data());
}
"""


def check(folder, point, *, inner=None):
    shift, d, _ = CASES[point]
    print("Base shift, base", shift, d << shift)
    files = weighted.split.Trial.payload()
    floor = weighted.floor
    plan = floor.quartet.plan(d, shift, omitted_scale=4)
    (folder/weighted.PLAN).write_text(weighted.parameters(plan, (d << shift)**4))
    (folder/weighted.KERNEL).write_text(weighted.carry(files[weighted.KERNEL]))
    (folder/floor.rounded.LAYOUT).write_text(weighted.transform(files[floor.rounded.LAYOUT]))
    (folder/floor.rounded.ARITHMETIC).write_text(floor.rounded.arithmetic())
    host = floor.vector.host_source(floor.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    fixture = HOST
    if inner is not None:
        # The first square uses a private carry. The second always goes
        # through the strict plan accepted by checkpoint export and redraw.
        kernel, parameters = inner
        (folder/"inner_plan.h").write_text(parameters)
        separate = kernel.replace("dither_carry", "inner_carry").replace(weighted.PLAN, "inner_plan.h")
        (folder/"inner_carry.cuh").write_text(separate)
        start = HOST.index("template<int A>\nvoid step(")
        end = HOST.index("\n}\n\nint main()", start)
        internal = HOST[start:end].replace("void step(", "void internal(").replace("carry::", "inner_carry::")
        fixture = '#include <inner_carry.cuh>\n'+HOST[:start]+internal+"\n"+HOST[start:]
        fixture = fixture.replace("chain::step<3>", "chain::internal<3>")
    binary = folder/"chain"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", floor.rounded.ROOT,
         "-x", "c++", "-", "-o", binary], input=host+oracle((d << shift)**4)+fixture,
        cwd=folder, text=True, check=True, timeout=40)
    run([binary], check=True, timeout=25)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable integer checks")
    weighted.bounds()
    with TemporaryDirectory() as temp:
        for point in ("one", "four"):
            check(Path(temp), point)
