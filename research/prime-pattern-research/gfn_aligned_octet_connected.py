"""Check one physical octet square followed by both five-factor carries."""

from fractions import Fraction
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_carry import FIXED, FiveField, N, R, T, choose
from gfn_aligned_octet_kernel import KERNEL, PLAN, generate, plan_text, vector_transfer
from gfn_aligned_octet_quota import population
from gfn_aligned_octet_transform import arithmetic, initializer, rounded
from gfn_aligned_octet_shift import octet, source, vector
from gfn_dither import shift, square, value
from gfn_five_sources import _replace


def reduced(s):
    base, d = 512*s, (s-1)//512
    assert s == 512*d+1
    for length in (4, 16, 32):
        initial = [25*s+1]*length
        coefficients = square(initial)
        for a in (1, 3):
            u = [a*(2*i+2-length) for i in range(length)]
            assert [a*c for c in coefficients] == [(25*s+1)**2*v for v in u]
            for draw in (4, 32772, 65532):
                exact = [Fraction(a*(c*base+p), base**2) + Fraction(draw, 65536)
                         for c, p in zip(coefficients, shift(coefficients), strict=True)]
                z = [int(y//1) for y in exact]
                w = [k-625*v*d for k, v in zip(z, u, strict=True)]
                small = [675*512*v + 625*p + 4*draw for v, p in zip(u, shift(u), strict=True)]
                assert all(-1 < x-(y << 18) < (1 << 18)+1 for x, y in zip(small, w, strict=True))
                digits = [a*c-base*k+p for c, k, p in zip(coefficients, z, shift(z), strict=True)]
                formula = []
                for i, v in enumerate(u):
                    h = 675*v-512*w[i]
                    sign = 1 if i else -1
                    formula.append((512*h+sign*625*u[i-1])*d + h + v + sign*w[i-1])
                assert digits == formula
                assert value(digits, base) == a*value(initial, base)**2 % (base**length+1)


HOST = r"""
#include "gfn_dither_carry.cuh"

namespace test {
namespace carry = dither_carry;
using I = int64_t;
constexpr I D[] = D_MOD;
constexpr I initial[] = INPUT_MOD;
constexpr I inverse[] = INVERSE_MOD;
constexpr I out_scale[] = OUT_MOD;
constexpr I unit = 1 << 18;
constexpr I radix = I(1) << 32;

I mod(I x, I q) {
    const I r = x%q;
    return r<0 ? r+q : r;
}

template<int A>
void check(const std::vector<U>& input, const std::vector<uint16_t>& draws) {
    constexpr auto plan = carry::parameters<A>();
    std::array<carry::Lift,carry::threads> lifts;
    std::array<carry::Slope,carry::threads> slopes;
    std::array<carry::Quotient,carry::threads> quotients;
    std::array<I,carry::threads> correction;
    int positions = 0, alternate = 0, absent = 0, wrong_wrap = 0;
    for (int start=0; start<size; start+=carry::payload) {
        for (int lane=0; lane<carry::threads; ++lane) {
            const U i = U(start+lane-2)&(size-1);
            slopes[lane] = carry::lift<true,A>(input.data(),nullptr,size,i,lifts[lane]);
        }
        for (int lane=1; lane<carry::threads; ++lane) {
            const U i = U(start+lane-2)&(size-1);
            auto& z = quotients[lane];
            z = carry::quotient<true,A>(lifts[lane],slopes[lane-1],i,draws[i]);
            const I u = A*(2*I(i)+2-size);
            const I g = 625*(u-2*A);
            const I q = plan.q[0];
            I w = mod(I(z.z[0])*radix%q-625*u*D[0],q);
            if (2*w>q) w -= q;
            const I residual = 675*512*u+g+4*draws[i]-unit*w;
            assert(-17<residual && residual<unit+17);
            correction[lane] = w;
            if (lane>=2 && start+lane-2<size)
                alternate += residual<0 || residual>=unit;
            for (int j=0; j<carry::fields; ++j) {
                const I p = plan.q[j];
                I seen = I(z.z[j])*radix%p;
                if (j>=5) {
                    assert(z.source[j-5]==lifts[lane].t[j+1]);
                    const I diagonal = I(plan.diagonal[j-5])*z.source[j-5];
                    seen += diagonal;
                    absent += diagonal%p != 0;
                }
                assert((seen-625*u*D[j]-w)%p==0);
            }
        }
        for (int lane=2; lane<carry::threads && start+lane-2<size; ++lane) {
            const int i = start+lane-2;
            // A two-slot scratch plane preserves the emit sign for either position.
            std::array<U,2*carry::fields> slots;
            const int flag = i!=0;
            carry::emit<A>(lifts[lane],quotients[lane],quotients[lane-1],
                           slots.data(),nullptr,2,flag);
            const I u = A*(2*I(i)+2-size);
            const I g = 625*(u-2*A);
            const I v = 675*u-512*correction[lane];
            const I high = 512*v+g;
            const I low = v+u+(i ? correction[lane-1] : -correction[lane-1]);
            assert(std::abs(high)<=unit && std::abs(low)<(I(1)<<40));
            if (high==unit) assert(low<=512);
            if (high==-unit) assert(low>=-512);
            for (int j=0; j<carry::fields; ++j) {
                const I q = plan.q[j];
                const I out = S(slots[2*j+flag]);
                assert(-q<out && out<q);
                assert((out*out_scale[j]-high*D[j]-low)%q==0);
                if (i==0) wrong_wrap += (2*((g*D[j]-correction[lane-1])%q))%q != 0;
            }
            ++positions;
        }
    }
    assert(positions==size && absent && wrong_wrap);
    std::cout << "a, digits, changed model floors, absent diagonals, wrap differences "
              << A << " " << positions << " " << alternate << " " << absent
              << " " << wrong_wrap << std::endl;
}

int connected() {
    std::vector<U> data(words);
    std::vector<Bank> bank(1);
    std::mt19937 rng(2026122195);
    int damaged = 0;
    for (int j=0; j<fields; ++j) {
        const I q = primes[j];
        detail::make_roots(bank.data(),U(q));
        U* plane = data.data()+j*size;
        for (int i=0; i<size; ++i) plane[i] = U(initial[j]-((rng()&1) ? q : 0));
        replay(plane,bank.data());
        int changed = 0;
        for (int i=0; i<size; ++i) {
            const I out = S(plane[i]);
            const I expected = (2*I(i)+2-size)*inverse[j];
            assert(-q<=out && out<=q && (out-expected)%q==0);
            changed += (out-4*expected)%q != 0;
        }
        assert(changed);
        damaged += changed;
    }
    std::cout << "Words and wrong inverse scale " << words << " " << damaged << std::endl;
    std::vector<uint16_t> draws(size);
    for (auto& u : draws) u = uint16_t((rng()&65528)+4);
    check<1>(data,draws);
    check<3>(data,draws);
    return 0;
}
}
int main() { return test::connected(); }
"""


def study(folder):
    left, right, masks, _, largest = population()
    chosen, _ = choose(lambda: (left, right))
    _, i, j = max((y*left[mask.bit_length()-1][0], mask.bit_length()-1, j)
                  for j, ((y, _), mask) in enumerate(zip(right, masks, strict=True)) if mask)
    assert largest == left[i][0]*right[j][0]
    group = left[i][1] + right[j][1]
    assert prod(group) == largest
    ratio = Fraction(N*(25*largest+1)**2, largest*T)
    assert Fraction(45, 100) < ratio < Fraction(495, 1000)
    print("Row, pair and guard ratio", i, j, float(ratio))
    reduced(largest)
    code = vector.host_source(octet.host_source()).split("#ifdef DITHER_COMBINED")[0] + HOST
    code = _replace(code, "D_MOD", initializer((largest-1)//512 % q for q in group+FIXED))
    for token, num, power in (("INPUT_MOD", 25*largest+1, -2),
                              ("INVERSE_MOD", (25*largest+1)**2*(N//8), -5),
                              ("OUT_MOD", 1, 2)):
        code = _replace(code, token, initializer(num*pow(R, power, q) % q for q in group+FIXED))
    body = folder / "square.cpp"
    body.write_text(code)
    (folder / rounded.LAYOUT).write_text(source(False))
    (folder / rounded.ARITHMETIC).write_text(arithmetic(group+FIXED))
    (folder / KERNEL).write_text(vector_transfer(generate("forward"), True, source_count=6))
    plans = [FiveField(group, chosen[i], a) for a in (1, 3)]
    (folder / PLAN).write_text("".join(plan_text(plan, "forward") for plan in plans))
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", rounded.ROOT, body, "-o", folder / "square"], check=True, timeout=30)
    run([folder / "square"], check=True, timeout=40)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
