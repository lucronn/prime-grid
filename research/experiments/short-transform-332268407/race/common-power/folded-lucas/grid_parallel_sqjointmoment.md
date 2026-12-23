# Recovering a prime from a product of directions

One product of Gaussian directions recovers the underlying prime in a
marked circle without computing a gcd for each representation. The
decoder needs the product and count **for a single label**. It also
needs a bound on the prime and a way to choose among the candidate
norms. On a known label the square-quotient test does that.

The replay recovered the underlying primes on all **32,548 marked
labels** of 216,960 small grid positions. Of these, 27,987 labels
were themselves prime. A constructed 100,000,002-digit composite
gave its four-digit prime core using only 12 low bits of each
coordinate. A separate calculation shows why the available group
measurements of even the new product can give a spurious small prime
if interpreted as single-label data.

[Decoder and replay](grid_parallel_sqjointmoment.py) ·
[Shared calculation](grid_parallel_sqjointkernel.md) ·
[Earlier primitive-direction method](grid_parallel_sqjointangle.md)

## One product removes all other directions

Suppose \(n=5\bmod8\) is positive. Use the \(C\) representations
\(n=x^2+y^2\) with x odd and x,y positive. For signed
\(z=x+iy\) with x odd and y even define
\[
 \epsilon(z)=(-1)^{(x^2-1)/8+\lfloor ((xy/2)\bmod4)/2\rfloor}.
\]
This is a multiplicative character, as can be checked on the 16
residues modulo eight by the 256 products in the replay. It respects
negating both coordinates. It changes sign under conjugation exactly
when the norm is five modulo eight. Thus
\[
 U(n)=\prod_{\{z,\bar z\}}\left(\frac{z}{\bar z}\right)^{\epsilon(z)}
\]
uses one representative of each pair up to signs. It is well defined
on the [signed sphere](grid_parallel_sqjointmarks.md). Equivalently,
multiply \(x+i\epsilon(z)y\) over those representatives to get P.
Then \(U=P/\bar P\). The only information needed from P is its
slope, imaginary part divided by real part, modulo a power of two.

To see what remains in U, use Gaussian factorization for \(C>0\).
Every inert prime occurs to an even power in n and supplies a common
real scalar. For each split prime \(q=\pi_q\bar\pi_q\), choose
\(\pi_q\) with odd real part and let \(e_q=v_q(n)\). Before identifying
conjugates, each representation independently uses
\(\pi_q^{a_q}\bar\pi_q^{e_q-a_q}\) with \(0\le a_q\le e_q\). Thus
\(2C=\prod_q(e_q+1)\) over the split primes.

Call a split prime distinguished when \(q=5\bmod8\).
Up to one constant sign, the character of the whole representation
is \((-1)^{\sum a_q}\) with sum over distinguished primes only.
The exponent of \(\pi_q/\bar\pi_q\) in U is half of the signed sum
of \(2a_q-e_q\) over all choices. This division by two simply
identifies the conjugates. For a nondistinguished prime the sum is
zero by symmetry. Each other distinguished prime contributes
\(\sum_{a=0}^{e_q}(-1)^a\), zero at odd exponent and one otherwise.

As \(n=5\bmod8\), an odd number of distinguished primes have odd
exponent. If there are three or more then \(U=1\). For a single
such prime p the absolute value of
\(\sum_{a=0}^{e_p}(-1)^a(2a-e_p)\) is \(e_p+1\). Consequently
\[
 U(n)=\left(\frac{\pi_p}{\bar\pi_p}\right)^{\pm h},\qquad
 h=\frac{e_p+1}{2}\prod_{q\equiv1\bmod8}(e_q+1).
\]
Here \(h\mid C\). This also explains a limitation on unmarked
labels. For example, 125 has \(C=2\) and \(h=2\), so an even count
can still give a nonidentity direction.

A **mark** means C odd. This requires exactly one odd prime exponent,
at the prime p, and \(e_p=1\bmod4\). Write \(n=p s^2\).
Both h and C are odd, even when p divides s. This projection is
different from a rule that first reads each primitive direction.
Common scalar factors of a representation drop out of its slope.
Their possible effect on the character is included in the overall
sign of the exponent.

## Inverting the product at finite precision

Take \(M=2^b>p\) with \(b\ge3\). Slopes of these Gaussian integers
are even modulo M and compose by
\[
                    u\star v=(u+v)/(1-uv).
\]
All denominators are odd. This group has \(M/2\) elements. For
each positive divisor d of the odd count C, raise P to the power
\(d^{-1}\bmod M/2\) and take its slope r modulo M. At \(d=h\) the
result is the slope of \(\pi_p\) or its conjugate. Indeed equality
of the ratios to the conjugates over the rationals means that the
two numbers differ just by a rational scalar. Their odd real parts
make this scalar a binary unit.

Find a shortest nonzero vector in \(y=rx\bmod M\) by Gauss reduction.
At the correct d its squared length is p. The primitive direction
of norm p lies in the lattice. Two independent vectors no longer
than it would have determinant at most \(p<M\), whereas all such
determinants are multiples of M. Primitivity gives the claim.

For an exact n retain norms D with \(n/D\) an integer square.
The smallest is p, since any such D is p times a square and the
correct branch returns p. When n is unavailable, extra conditions
are needed to identify the right output. The order of the slope
group and the precision bound concern p. The incidence producer
still has to account for the full label.

## A controlled large input

Take
\[
     n=2957\left(29\cdot73\cdot7^{59164728}\right)^2.
\]
Its base-ten logarithm lies between 100,000,001 and 100,000,002.
The factors were chosen in advance. This is a decoder test on a
composite with no prize-size prime factor.

Seven is inert. Use \(2957=29^2+46^2,\ 29=5^2+2^2,\ 73=3^2+8^2\).
Each squared split factor gives three choices. Fix the conjugate
choice at 2,957 and take all nine products modulo 4,096. The
oriented product has slope 3,154. The three trial exponents
1, 3, 9 give squared lengths 1,933, 2,957, 2,941. Only 2,957
is five modulo 24 as required by the label. The contributions
from 29 and 73 play different roles, giving \(C=9,\ h=3\).

On the [random strip](grid_parallel_sqjointpick.md), outside the
stated exceptional event, a screened mark has \(s\le2^{128}\)
with all prime factors exceeding four million and \(p>s\). Thus
s has at most five prime factors counted with multiplicity.
There are at most **17 possible h values**, each at most 243.
The inequality \(s<10^{555}\) for a prize-size core on that strip
alone allows 84 prime factors and gives a looser upper bound of
11,294,763 possible h values.

To count the arithmetic possibilities, a factor \(2a+1\) in h costs
a units from the multiplier budget. Replacing a composite \(uv\)
by its two odd factors never increases this cost because
\((u-1)+(v-1)\le uv-1\). Hence count products of odd primes q
where q costs \((q-1)/2\). The replay counts these products by a
one-dimensional recurrence. This does not predict a mark on the strip.

## A check at the actual large exponents

Let \(J=201326595,\ E=3^J\). For the signed t classes modulo
\(9\cdot2^B\), the count modulo \(2^{k-1}\) and the oriented
product slope modulo \(2^k\) agree at the following pairs when
\(3\le k\le B,\ B+k\le28\):
\[
                   (27,E),\qquad (9,E/3).
\]

For the proof, retain the **whole binary triple**. In the
[formal-series calculation](grid_parallel_sqjointmarks.md) use
the rectangular quotient with \(X_i^{2^{B-1}}=0\) for all i.
It represents all triples of the prescribed parity because the
products of the three binomial bases form a basis. Total degree
is at most \(3(2^{B-1}-1)\). Each branch has identity linear part
modulo two. On the ternary cone modulo nine let R multiply all
coordinates by four. The commuting projector
\(I-(I+R+R^2)/3\) is defined over the binary integers. Modulo
two it is \(R+R^2\). On its image the ternary transition cubed
is the identity modulo two, checked on every column. The cube
of the joint transition minus identity therefore raises total
degree by at least one over the binary field.

The period on this projected space modulo two divides
\(3\cdot2^{B+1}\) in depth. The binary-only component has the
same bound. The complementary ternary average, on summing over the
other two ternary coordinates at a specified t, gives one third
of the binary-only count. Repeated squaring of a matrix equal to
the identity modulo two yields identity modulo \(2^{k-1}\) after
\(k-2\) more squarings. The sufficient depth period is therefore
\(3\cdot2^{B+k-1}\). Both depth differences are multiples of it.
The orientation and slope use only the retained binary residues,
and the exponent of the slope group divides \(2^{k-1}\).
An independent finite walk checked 27 smaller projected returns
from depths 1, 4 and 13.

At \(B=23,\ k=5\), three rows of the E calculation give

| Signed t representative | Count modulo 16 | Slope modulo 32 | Shortest squared length |
|---:|---:|---:|---:|
| 1 | 1 | 18 | 20 |
| −3,185 | 1 | 2 | 5 |
| 91 | 1 | 6 | 29 |

All three positions are one modulo nine. Every inherited prime
from the preceding exponent divided by three is at signed t
equal to seven modulo nine by the cubing formula. Thus all marks
on these rows have full class order \(2E\). Neither 5 nor 29 can
be such a prime. At \(B=k=14\) the exponent \(E/3\) gives the
same count residue 3 modulo 8,192 and slope 8,674 modulo 16,384
as the source at \(e=9,\ t=-179\). The source has
\(n=7325=293\cdot5^2\) and decodes to 293. The target row
has only full-order marks, with prime cores above
\(10^{192114378}\) by the elementary class-number bound.
These examples distinguish an aggregate measurement from a
single-label product with a known count and adequate precision.

## Measurements

For all odd e through 23 I enumerated the signed sphere, multiplied
the oriented projections, decoded every marked label and compared
with independent factorization and FLINT primality. Example Python
CPU times in milliseconds on one low-priority thread were

| e | Labels | Marks | Primes | Walk and products | Decode | Direct FLINT primality |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 1,786 | 413 | 342 | 1.56 | 1.80 | 0.27 |
| 19 | 16,071 | 2,791 | 2,394 | 17.80 | 16.91 | 2.54 |
| 23 | 144,640 | 20,481 | 17,662 | 178.76 | 132.60 | 26.77 |

At e equal to 23 there were 20,449 marks with h equal to one
and 32 with h equal to three. The timing for each method covers
the primality decisions on the same grid. The angle procedure also
returns the underlying prime of each composite mark. The separate
factorizations used for verification are outside the timings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointmoment.py
~~~
