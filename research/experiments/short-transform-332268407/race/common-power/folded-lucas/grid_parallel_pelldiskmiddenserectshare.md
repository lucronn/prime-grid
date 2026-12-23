# Interpolating a fixed-exponent prime check across bases

For the [two-exponent rectangle](grid_parallel_pelldiskmiddenserectangle.md),
one base gives a small output that counts selected primes modulo four.
On **67,108,864 consecutive bases starting at zero**, that output
needs interpolation degree at least **48,828,125** whenever the prime
count is nonzero modulo four. This includes a single prime. The bound
applies even to rational interpolation with integer-valued numerator
and denominator and unit denominator modulo five.

On five reduced panels I tested 4,096 consecutive bases each. Every
nonempty panel had degree 4,094 or 4,095 and full rank in a 64 by 64
layout. On a geometric progression of bases six values suffice for
all powers. That progression repeats the same
unknown prime product. [Replay](grid_parallel_pelldiskmiddenserectshare.py)

## The base as the interpolation variable

Fix any selected subset of the rectangle and put
\(D=2^{166096406}3^{104795165}\). Let P denote the product of
the selected prime labels, with empty product one. Use the
[rectangle calculation](grid_parallel_pelldiskmiddenserectangle.md#which-modulus-is-really-needed)
with initial power \(b^{D/6}\), and write G for its exact result.
For every integer b,
\[
    G(b)=\prod_{\substack{p\mid P\\b\ {\rm primitive}\bmod p}}p,
    \qquad R(b)=G(b)\bmod5 .
\]
Here and below p denotes a prime. Every \(p-1\) has exactly the two
prime divisors 2 and 3, five generates each group and \(p=3\bmod5\).
Thus \(R(0)=1\) and \(R(5)=3^{\#\{p\mid P\}}\bmod5\).

Let \(m=2^{26}\) and \(H=5^{11}=48828125<m\).
Since 11 is coprime to six, \(G(H)=G(5)=P\). On the other hand
every polynomial of degree below H that is integer-valued on the
interval \(0,\ldots,m-1\) has equal values at zero and H modulo five.
Indeed its expansion in \(\binom{x}{j}\) has integer coefficients
given by the forward differences at zero, and
\(5\mid\binom{H}{j}\) for \(0<j<H\). This carries over to quotients
with a unit denominator at both points. In fact
\[
       \Delta^H R(0)=R(H)-R(0)=R(5)-1\bmod5 .
\]
The high difference already asks for the desired count signal.
The ratio \(m/(H+1)<1.375\) bounds the potential reduction in
samples from a generic degree-plus-one interpolation plan in the
nonzero-count case. The argument allows specially structured formulas
outside that plan.

## Multiplicative spacing

For arbitrary fixed v let \(G_j=G(v5^j)\). At primes not dividing v
write \(v=5^{e_p}\bmod p\). The prime occurs in \(G_j\) exactly when
\(j+e_p=\pm1\bmod6\). These two positions differ by two around the
cycle, so any four consecutive positions include at least one.
Consequently
\[
   G_{j+6}=G_j,\qquad
   \operatorname{lcm}(G_0,G_1,G_2,G_3)=P/\gcd(P,v),\qquad
   \prod_{j=0}^{5} G_j=(P/\gcd(P,v))^2 .
\]
For \(v=1\), the only values are 1 and P. A periodic representation
is very short, but polynomial interpolation in j has degree exactly
\(m-1\) modulo five if \(R(5)\ne1\). To see this compute
\((X-1)^{m-1}\bmod(5,X^6-1)\). The sum of the coefficients at
positions one and five equals three, giving the last forward difference
\(3(R(5)-1)\ne0\).

## Randomly translated consecutive bases

Assume \(P>1\) and take the origin U uniformly modulo P. This
distribution is for analysis. The deterministic result above uses
the actual origin zero. At a random origin, even when the number of
primes is a multiple of four, the following hold for the vector
\(R(U+i)\), \(0\le i<m\).

* The probability of lying in any specified linear subspace of
  codimension at least 438 over \(\mathbf F_5\) is below \(2^{-256}\).
  This includes the Newton polynomials of degree at most \(m-439\).
* In any fixed 8,192 by 8,192 layout the probability of rank at most
  8,160 over \(\mathbf F_5\) is below \(2^{-300}\).

To prove this, choose one \(p\mid P\) and condition on U modulo the
other primes. The remaining residue modulo p is uniform. At each
index the known nonzero contribution from the other primes is
multiplied by either one or three according to the primitive-root
indicator modulo p. These factors are within total variation
\[
 \epsilon\le m/p+m3^m/(2\sqrt p)<2^{-59730000}
\]
of independent factors with probability \(1/3\) for three.

For the estimate, take a multiplicative character \(\chi\) of
order six modulo p. Away from zero the primitive-root indicator is
\[
      I(x)=\frac16\sum_{t=0}^5 c_t\chi^t(x),\qquad
      c=(2,1,-1,-2,-1,1).
\]
Extend the constant term as constant and other characters by zero.
At zero this assigns probability \(1/3\) instead of zero, costing
at most \(m/p\) over the translated window. Expand any binary pattern
using I and \(1-I\). The constant product gives its independent
probability. Each other term has a character sum bounded by
\(m\sqrt p\) by the Weil bound for multiplicative characters, since
the distinct linear factors \(X+i\) have exponents from zero through
five with some exponent nonzero. The sums of absolute coefficients
of I and \(1-I\) are \(4/3\) and \(5/3\). Summing over all patterns
and dividing by two gives the stated bound.

In the independent model the largest atom at each position is \(2/3\).
In a subspace of codimension c, the values outside c pivot positions
force all those positions. This gives probability at most
\((2/3)^c+\epsilon\) after the approximation. For the rank claim
choose 8,160 rows that span all rows, padding a smaller spanning
set as needed. The remaining 32 rows must each obey at least 32
independent constraints. The union bound is
\[
       \binom{8192}{32}(2/3)^{1024}+\epsilon <2^{-300}.
\]

## Checks

For each base the replay evaluated the shared recurrence modulo the
product of the labels and compared the gcd against separate generator
tests on the FLINT prime positions. It then computed the forward
differences and matrix rank modulo five.

| Rectangle parameters A, B, side | Prime count | Degree | Rank |
|---|---:|---:|---:|
| 6, 5, 2 | 0 | 0 | 1 |
| 4, 3, 1 | 1 | 4094 | 64 |
| 4, 3, 3 | 2 | 4095 | 64 |
| 6, 5, 4 | 3 | 4095 | 64 |
| 12, 3, 3 | 4 | 4095 | 64 |

The geometric tests included v divisible by selected primes.
A separate enumeration of all 1,769,473 translated five-base
windows for the prime \(1+2^{16}3^3\) found total variation
0.001097 from the independent law. No full-size power was run.
