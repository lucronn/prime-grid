# The signed local product for the circle count

## Protocol before the check · December 21, 2026

For the nonprincipal character \(\chi_4\) modulo four and
\(Y=2^{26}\), bound the *finite* product
\[
    C(Y)=\frac{\pi}{4}\prod_{3\le p\le Y}
                   \left(1-\frac{\chi_4(p)}p\right)
\]
over odd primes. Require \(0.985<C(Y)<1.015\) by
rational inequalities. Split both quotient counts and first
moments by residue modulo four, starting from the
[unsigned sieve](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
and using a grid four times finer at the upper endpoint.
Keep the small factors exact. On the rest compare logarithms
to reciprocals, then apply Cauchy–Schwarz and a secant in
each class separately.

Check every quotient against a direct sieve at \(2^{10}\)
and \(2^{14}\), including the two class sums. Require the
bounded products there to contain direct finite products.
Reject on any mismatch or if the physical count disagrees
with the prior count of 3,957,808 odd primes. Aim for one
low-priority M4 CPU second. No candidate or prime-rate model
enters this local calculation.

## Quotients for two residue classes

Put \(Q=4Y\) and \(D=\sqrt Q=16384\). Take every
\(\lfloor Q/i\rfloor\) with \(4\le i<D\), followed by the
integers from D down to one. This includes Y, and the
quotient of any entry by a positive integer, rounded down,
is present whenever positive. The identity
\(\lfloor\lfloor Q/i\rfloor/p\rfloor=\lfloor Q/(ip)\rfloor\)
gives this closure.

At each x initialize counts and sums in the two odd
classes, omitting one. For the classes 1 and 3 the counts
are \(a=\lfloor(x-1)/4\rfloor\) and
\(b=\lfloor(x+1)/4\rfloor\), and the sums are
\(a(2a+3)\) and \(b(2b+1)\). Process odd primes p in
increasing order through \(\sqrt Y\). Visit the entries
\(x\ge p^2\) in decreasing order. Subtract multiples
of p with cofactor in \((p-1,\lfloor x/p\rfloor]\)
from the current table. Multiply cofactor sums by p
and interchange the classes exactly for \(p=3\bmod4\).
The two smaller endpoints still have their pre-step
values. Each odd composite is removed at its least
prime divisor. The step at p is needed exactly when
the entries at p and \(p-1\) differ.

The [checker](gfn_theta_line_circle_mass.py) gives 32,764
rows and the following final values at Y.

| \(p\bmod4\) | Count | Sum |
| ---: | ---: | ---: |
| 1 | 1,978,493 | 64,293,201,041,749 |
| 3 | 1,979,315 | 64,322,713,597,873 |

## Signed log bounds

Compute the finite product through D as an exact rational.
For the remaining primes use consecutive cells
\((A,B]=(\lfloor Q/(i+1)\rfloor,\lfloor Q/i\rfloor]\)
for \(4\le i<D\). Let \(c,s\) denote the count and sum
in a single nonempty class of that cell. The contribution
from class 1 satisfies
\[
 -\frac{(A+B-1)c-s}{(A-1)(B-1)}
 \le -\sum\frac1{p-1}
 \le \sum\log(1-1/p)
 \le -\sum\frac1p \le -\frac{c^2}{s}.
\]
For class 3 use
\[
 \frac{c^2}{s+c}\le\sum\frac1{p+1}
 \le\sum\log(1+1/p)
 \le\sum\frac1p\le\frac{(A+B)c-s}{AB}.
\]
The outer bounds use Cauchy–Schwarz and the chord
above a convex reciprocal on \([A,B]\). Rounding each
class outward to multiples of \(10^{-12}\) gives total
logarithm in \([0.000402701581,0.000851441358]\)
for the part above D.

For \(|x|<1\) use the exponential series through degree
12 with absolute tail bounded by \(2|x|^{13}/13!\),
since successive absolute terms in the tail have ratio
below \(1/14\). In Machin's identity
\(\pi/4=4\arctan(1/5)-\arctan(1/239)\), bound each
arctangent by the alternating sums of eight and nine
terms. Multiplying the rational bounds and rounding
outward gives
\[
      \boxed{0.999774148747<C(Y)<1.000222887853}.
\]
This is a finite local factor. Its derivation uses
no independence of prime events or asymptotic tail.

## Controls and cost

Run `nice -n 19 python3 -B gfn_theta_line_circle_mass.py`.
At \(2^{10}\) and \(2^{14}\) all 124 and 508 rows matched
an independent Eratosthenes sieve, including all four
entries per row. Both bounded products enclosed the direct
rational products over 171 and 1,899 odd primes. The full
count agrees with the earlier unsigned quotient sieve.
One run including controls took 0.25 CPU and 0.26 elapsed
seconds on one M4 thread with 27,803,648 bytes peak RSS.
