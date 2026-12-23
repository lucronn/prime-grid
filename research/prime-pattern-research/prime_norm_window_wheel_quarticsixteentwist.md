# Moving terminal twists through the paired FFT16 square

## Decision · December 20, 2026

Keep the current two-row kernel. The best shared-table adjustment
below removes four of 284 scalar products in the uniform FFT16 count.
Even removing six products, a proportional model saves .07743 ms
of the .27963 ms whole-square gap measured in the
[short FFT16 comparison](prime_norm_window_wheel_quarticsixteen.md#short-t4-result--december-20-2026).
Reopen this placement if a separate improvement to the center can
close the remaining gap or direct timings supersede that model.
The calculations here give zero forecast credit.

## Why pair frequencies 256 apart

Use the [signed bridge and right conjugation](prime_norm_window_wheel_quarticsixteen.md#signed-bridge-and-terminal-identity).
For row offset \(d\), cubic component \(h\) and frequency \(j\),
set \(g=\Omega^d\zeta^h,\ t=w^j,\ q=gt\). Frequencies \(j,j+256\)
then have phases \(q,-q\). After the fixed sum and difference
change of coordinates, the [center](prime_norm_window_wheel_quarticshearspre.md#model-and-objective)
is \(F_q(B,A)=(B^2-qA^2,2AB)\). Its two arguments are
\(B\pm tV,A\pm tU\) in a radix-two split. For \(\eta^2=-q\),
the four-point transform of
\[
  (B,\eta A,tV,\eta tU)
\]
has values \(B+tV\pm\eta(A+tU)\) and
\(B-tV\pm i\eta(A-tU)\). Squaring, taking the normalized inverse,
and dividing out the input diagonal returns the normalized inverse
butterfly of the two centers. In particular its coordinates are
\[
 \left(B^2+t^2 V^2-2gt^2 AU,\quad
       2(AB+t^2 UV),\quad
       2BV-g(A^2+t^2 U^2),\quad
       2(BU+AV)\right).
\]
For generic full-price rotations this takes 26 scalar products
(four squares and six rotations), compared with 30 for two
nine-product centers plus four rotations. The actual
[FFT8 terminal split](prime_norm_window_wheel_quarticshuffle.md#register-exchange)
already absorbs most of \(t\) into the input twists. Use the complete
interleaved FFT16 below for the cost comparison.

## A phase choice that survives squaring

Let \(\mu=w^{32}\) have order 16 and \(\mu^4=i\). For \(0\le s<64\)
and \(0\le x<8\), the ordinary external weights on interleaved
sums and differences are
\[
 E_{2x}=w^{sx},\qquad E_{2x+1}=-i\alpha w^{sx},
 \qquad \alpha^2=g w^s .
\]
The reverse weights are \(\overline E_n\). Write \(n=r+4k\)
and use \(a\) for the frequency of the first FFT4 over \(k\).
In the second FFT4 over \(r\), each input normally has the
cross factor \(\mu^{ra}\). Choose four-entry integer vectors
\(c,d',b\). The symbol \(d'\) denotes inverse shifts, independent
of the signed row offset \(d\).

| Site | Forward | Inverse |
|---|---|---|
| External | \(E_n\mu^{-c_r}\) | \(\overline E_n\mu^{d'_r}\) |
| Between the FFT4s | \(\mu^{ra+c_r+b_a}\) | \(\mu^{-ra-d'_r-2b_a}\) |

The external shift is constant down each first FFT4, so \(c_r\)
cancels before the second FFT4. Every output of that transform
is scaled by \(\mu^{b_a}\). Squaring doubles the exponent.
After the first inverse FFT4 the inverse cross factor cancels
\(2b_a\), and the remaining shift cancels at the external exit.
This preserves the unnormalized output and the existing overall
factor of eight. Both signed bridge exceptions keep their original
treatment.

## Exact counts within this family

Charge a power \(\mu^e\) by \(C(e)=(0,3,2,3)_{e\bmod 4}\)
for quarter turns, general rotations and eighth turns. Quarter turns
include the signs and coordinate swaps needed to restore the exact
exponent. The cross-factor cost is
\[
 \sum_{r,a=0}^3 \big(C(ra+c_r+b_a)+C(ra+d'_r+2b_a)\big).
\]
For each of the 256 choices of \(b\) modulo four the minimization
separates by \(r\). A common forward and conjugate-inverse table
requires \(c_r=d'_r\) modulo four wherever the same coefficient
is reused. Signs alone cannot affect this count. The pinned column
below requires \(c_0=d'_0=0\) to preserve the trivial \(x=0\) slot.

| External choices | Pinned | Free |
|---|---:|---:|
| All external weights fixed, only \(b\) adjustable | 40 | 40 |
| Conjugate reuse at every slot | 36 | 36 |
| Conjugate reuse on odd slots, separate even addresses | 36 | 34 |
| Independent forward and reverse weights | 34 | 34 |

The practical 36-product choice is
\(c=d'=(0,2,0,0),\ b=(0,1,0,3)\). Absorb \(\mu^{-2}\)
into the odd triples for even \(x\). Both directions can use
that one table. For \(a=0,1,2,3\) the forward counts are
\((2,6,2,6)\) and the reverse counts are \((2,8,2,8)\).
Doing these products on the owners of \(a=0,1\) and \(a=2,3\)
after the forward exchange and before the reverse exchange gives
each lane eight forward and ten inverse products.

Two 34-product constructions illustrate the extra freedom.

* With odd triples reused, take \(c=(3,1,3,3),\ d'=(2,1,2,3),\)
  \(b=(1,1,1,0)\). The even-slot coefficient addresses change in
  each direction, including at \(x=0\). Reduce exponents by quarter
  turns before indexing the bounded root table. The forward lane
  counts on the same owners are ten and eight.
* With \(x=0\) preserved, take \(c=(0,3,2,3),\ d'=(0,2,2,2),\)
  \(b=(1,0,0,0)\). The odd triples now require different coefficients
  on the two passes. The forward lane counts are eight and ten.

Both have eight inverse products per lane. The raw 34-product
counts grant perfect balance. Charging twice the larger lane
count in each direction gives 36 on both examples. The enumeration
minimizes raw cross-factor products over the displayed family.
Scheduling, loads, address changes and the cost of restoring signs
require separate measurement.

## Whole-square sensitivity

Per eight paired frequencies, keep the 116 common products,
96 uniformly charged external products and 32 square products
from the [FFT16 accounting](prime_norm_window_wheel_quarticsixteen.md#lane-and-arithmetic-costs).
The total drops from 284 to 280 for the balanced construction,
or 278 at the optimistic arithmetic floor. In the count that
waives the two trivial rotations, the pinned shared choice changes
278 to 274. Applying that waiver to a displaced \(x=0\) slot
would undercharge its work.

The measured FFT16 center took 3.665002 ms versus 3.369594 ms
for the turn control. Matching the control center would require
an 8.06024% cut from FFT16. The measured complete squares took
11.85301846 and 11.57339120 ms, so even closing only the
whole-square gap would require 7.62966% of the FFT16 center time
with other stages held fixed. The optimistic arithmetic cut is
\(6/284=2.11268\%\). At proportional cost that leaves a
3.58757 ms center and an 11.77559 ms whole square. This stopping
rule is conditional on the throughput model.

## Reproduction

The standard-library check uses \(p=8191\) and a Gaussian unit
of order 8192. It samples 64 lanes with five choices of the
unit factor \(-i\alpha\) per lane. The arithmetic test starts at
the interleaved terminal inputs. The full bridge and group mapping
are covered by the earlier FFT16 tests. All 5,120 Gaussian outputs
per plan matched the independent dense DFT16, pointwise squares and
unnormalized inverse. Using \(-b_a\) in place of \(-2b_a\) on
the shared plan changed all 5,120. One low-priority M4 run took
.17 user seconds and .19 elapsed seconds, maximum RSS 16,859,136 bytes.

Run the embedded check from the project directory with Python 3.10+.

~~~sh
rtk proxy sed -n '/^~~~python$/,/^~~~$/{ /^~~~/!p; }' prime_norm_window_wheel_quarticsixteentwist.md | rtk proxy nice -n 19 python3 -B -
~~~

~~~python
from itertools import product

residues = range(4)
phases = list(product(residues, repeat=4))
zero = (0, 0, 0, 0)
shared = ((0, 2, 0, 0), (0, 2, 0, 0), (0, 1, 0, 3))
odd_shared = ((3, 1, 3, 3), (2, 1, 2, 3), (1, 1, 1, 0))
independent = ((0, 3, 2, 3), (0, 2, 2, 2), (1, 0, 0, 0))


def cost(e):
    return (0, 3, 2, 3)[e % 4]


def columns(c, d, b):
    forward = [sum(cost(r*a + c[r] + b[a]) for r in residues) for a in residues]
    inverse = [sum(cost(r*a + d[r] + 2*b[a]) for r in residues) for a in residues]
    return forward, inverse


def minima(pin_zero):
    best = [1000]*4
    for b in phases:
        total = [0]*4
        for r in residues:
            shifts = [0] if pin_zero and r == 0 else residues
            f = [sum(cost(r*a + j + b[a]) for a in residues) for j in shifts]
            g = [sum(cost(r*a + j + 2*b[a]) for a in residues) for j in shifts]
            same = min(x+y for x, y in zip(f, g))
            free = min(f) + min(g)
            total[0] += f[0]+g[0]
            total[1] += same
            total[2] += same if r % 2 else free
            total[3] += free
        best = list(map(min, best, total))
    return best


assert minima(True) == [40, 36, 36, 34]
assert minima(False) == [40, 36, 34, 34]
assert columns(*odd_shared) == ([2, 8, 2, 6], [6, 2, 6, 2])
assert columns(*shared) == ([2, 6, 2, 6], [2, 8, 2, 8])
assert columns(*independent) == ([6, 2, 8, 2], [2, 6, 2, 6])

p = 8191
generator = (2410, 1445)


def mul(x, y):
    a, b = x
    c, d = y
    return ((a*c-b*d) % p, (a*d+b*c) % p)


roots = [(1, 0)]
for _ in range(8192):
    roots.append(mul(roots[-1], generator))
assert roots[4096] == (p-1, 0) and roots[8192] == (1, 0)


def phase(t):
    return roots[512*(t % 16)]


assert phase(4) == (0, 1)


def transform(row, sign):
    n = len(row)
    result = []
    for k in range(n):
        real = imag = 0
        for j, x in enumerate(row):
            a, b = mul(x, phase(sign*k*j*(16//n)))
            real += a
            imag += b
        result.append((real % p, imag % p))
    return result


def weight(row, exponents):
    return [mul(x, roots[e % 8192]) for x, e in zip(row, exponents, strict=True)]


def direct(row, e):
    v = transform(weight(row, e), 1)
    y = transform([mul(x, x) for x in v], -1)
    return weight(y, [-j for j in e])


def split(row, e, c, d, b, power=2):
    v = weight(row, [j-512*c[n % 4] for n, j in enumerate(e)])
    first = [transform(v[r::4], 1) for r in residues]
    middle = []
    for a in residues:
        u = [mul(first[r][a], phase(r*a+c[r]+b[a])) for r in residues]
        z = transform(u, 1)
        y = transform([mul(x, x) for x in z], -1)
        middle.append([mul(y[r], phase(-r*a-d[r]-power*b[a])) for r in residues])
    last = [transform(list(col), -1) for col in zip(*middle)]
    return weight([last[n % 4][n//4] for n in range(16)],
                  [-j+512*d[n % 4] for n, j in enumerate(e)])


def samples():
    seed = 72
    while True:
        seed = seed*16807 % 2147483647
        yield seed % p


values = samples()
checked = mismatches = 0
for s in range(64):
    for group in range(5):
        e = [16*s*(n//2) + (8*s+37*group)*(n % 2) for n in range(16)]
        row = [(next(values), next(values)) for _ in e]
        ref = direct(row, e)
        for plan in ((zero, zero, zero), shared, odd_shared, independent):
            assert split(row, e, *plan) == ref
        bad = split(row, e, *shared, power=1)
        mismatches += sum(x != y for x, y in zip(ref, bad))
        checked += len(ref)
assert checked == mismatches == 5120
print("Outputs per plan and mismatches under the wrong inverse exponent", checked, mismatches)
~~~
