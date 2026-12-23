# Quartic square reconstruction

[The C++17 routine](prime_norm_window_wheel_quarticcarry.hpp) consumes canonical
residues of the [four native rows](prime_norm_window_wheel_quarticrows.md).
For odd \(v\) and \(t=\pm1\), the caller must separately certify that each
signed coefficient lies strictly between \(-pq\) and \(pq\). Two residues
alone cannot detect a violation.

At limb \(k\), every off-diagonal term of a square occurs twice. The diagonal
can be odd only when both \(k\) and \(e_k=\lceil ka/n\rceil\) are even,
since \(2e_{k/2}\) is then exactly \(e_k\). Reducing the four rows mod two
therefore needs only the corresponding recoded input bits. The resulting
bit distinguishes \(u\) from \(u-pq\) in the CRT lift. Splitting that signed
value at the limb boundary before scaling handles magnitudes above \(2^{127}\).
The correction for the input top digit follows the parity lift.

Each independent block carry represents an exact decomposition into its
balanced body and an integer times \(X=2^a\). Adding each outgoing carry
to the next body in order recovers the sequential scan by uniqueness of the
balanced digits. Carry propagation can end as soon as the carry is zero.
The second scan replaces the first outgoing \(HX^4\) by
\(-H-vHX^2-tHX^3\) and retains the final trit.

## Small independent replay

The test below uses polynomial long division and Python integers. Its 2,160
squares check the endpoint congruence, and 364 synthetic inputs exercise the
signed limits and carry chains. Both field orders agree on every one of the
73,584 digits and all output trits, including in-place writes. The replay
took about 1.4 seconds with one low-priority thread including compilation
under Clang's undefined-behavior sanitizer. Run from this directory.

```sh
nice -n 19 python3 -B - <<'QTEST'
from itertools import product
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path

program = r"""
#include "prime_norm_window_wheel_quarticcarry.hpp"
#include <iostream>
int main() {
    uint64_t p, q;
    int n, a, t, v, top, scale;
    while (std::cin >> p >> q >> n >> a >> t >> v >> top >> scale) {
        std::vector<int64_t> d(4*n), out;
        std::vector<uint64_t> u(4*n), w(4*n);
        for (auto &x : d) std::cin >> x;
        for (auto &x : u) std::cin >> x;
        for (auto &x : w) std::cin >> x;
        int h = finish_square(d, top, u, w, p, q, a, t, v, scale, out);
        int other = finish_square(d, top, w, u, q, p, a, t, v, scale, d);
        if (other != h || d != out) return 1;
        std::cout << h;
        for (auto x : out) std::cout << " " << x;
        std::cout << "\n";
    }
}
"""
rng = Random(20261220449)
fields = 18446743888991354879, 18446744069335941119
tests, expected = [], []

def check(n, a, t, v, top, scale, p, q, artificial=None):
    e = [(i*a+n-1)//n for i in range(8*n+1)]
    bases = [1 << (e[i+1]-e[i]) for i in range(4*n)]
    d = [rng.randrange(1-b, b) for b in bases] if artificial is None else [0]*(4*n)

    def rows(trit):
        source = d+[trit]
        raw = [0]*(8*n+1)
        for i, x in enumerate(source):
            for j, y in enumerate(source):
                raw[i+j] += x*y << (e[i]+e[j]-e[i+j])
        result = [0]*(4*n)
        for i in range(n):
            c = raw[i::n]
            for _ in range(2):
                u = c.pop(0)
                c[1] -= v*u
                c[2] -= t*u
                c[3] -= u
            while len(c) > 4:
                u = c.pop()
                c[-1] -= t*u
                c[-2] -= v*u
                c[-4] -= u
            result[i::n] = c
        return result

    def scan(values):
        carry, digits = 0, []
        for x, b in zip(values, bases):
            carry, z = divmod(x+carry+b//2, b)
            digits.append(z-b//2)
        return digits, carry

    coeff = rows(0) if artificial is None else artificial
    assert max(map(abs, coeff)) < p*q
    corrected = rows(top) if artificial is None else coeff
    first, h = scan([scale*z for z in corrected])
    first[0] -= h
    first[2*n] -= v*h
    first[3*n] -= t*h
    final, trit = scan(first)
    assert abs(trit) <= 1
    if artificial is None:
        x = 1 << a
        modulus = x**4+t*x**3+v*x**2+1
        def pack(vals, high):
            return sum(z << e[i] for i,z in enumerate(vals+[high]))
        assert (pack(final, trit)*x*x-scale*pack(d, top)**2) % modulus == 0
    args = [p,q,n,a,t,v,top,scale]+d+[z%p for z in coeff]+[z%q for z in coeff]
    tests.append(" ".join(map(str, args)))
    expected.append([trit]+final)

cases = product((3,4,7,16), (-1,0,1), (-1,1), (-239,1,239), range(-2,3), (1,3,6))
for n, s, t, v, top, scale in cases:
    check(n, 53*n+s, t, v, top, scale, *fields)
    check(n, 7*n+s, t, v, top, scale, 65537, 65539)
known = len(tests)
Q = fields[0]*fields[1]
pool = [0, 2, 2**52-2, 2**52, 2**52+2, 2**127-2, 2**127, 2**127+2, Q-3, Q-1]
pool += [-z for z in pool]
for scale, t, v in product((1,3,6),(-1,1),(-239,1,239)):
    vals = [pool[i%len(pool)] for i in range(24)]
    for shift in range(len(pool)):
        check(6,318,t,v,0,scale,*fields,vals[shift:]+vals[:shift])

# Force a borrow or carry all the way through the last balanced block.
B = 2**53
check(6,318,1,1,0,1,*fields, [0]*18+[-B//2]*5+[2*B-B//2])
check(6,318,-1,1,0,1,*fields,[0]*18+[B+B//2-2]*5+[2*B+B//2-2])
assert [x[0] for x in expected[-2:]] == [-1,1]
# First-pass carries cross multiple block boundaries before vanishing.
for s in (-1,1):
    check(12,48,s,239,0,6,*fields, [s*(Q-1)]+[0]*47)

with TemporaryDirectory() as temp:
    exe = str(Path(temp)/"test")
    flags = ["-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all"]
    run(["clang++", *flags, "-xc++", "-", "-o", exe], input=program, text=True, check=True)
    actual = run([exe], input="\n".join(tests)+"\n", capture_output=True, text=True)
    assert actual.returncode == 0, actual.stderr
    for i, (line, output) in enumerate(zip(actual.stdout.splitlines(), expected, strict=True)):
        assert list(map(int,line.split())) == output, (i,line,output)

print(known, "squares,", len(tests)-known, "synthetic,", sum(len(z)-1 for z in expected),
      "digits per ordering,", 2*len(tests), "calls, trits", sorted({z[0] for z in expected}))
QTEST
```
