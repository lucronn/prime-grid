# Swapping the entire row with the half-divisor sum

## Protocol before the tests · December 21, 2026

For the [40-bit row rule](gfn_theta_row.md), try summing
the two y progressions **before** extracting a divisor
coefficient. All first-stage replies use the complete y
axis. Compare two continuations of the literal half-divisor
sum in the common coefficient t of \(D^L\), where \(D=xy\).
One fixes each physical cutoff and one moves it linearly.
Try to represent either by short constant-coefficient
recurrences or a cheap separated sum of low and high bits.
The earlier [single-index analysis](gfn_lambert_rank.md)
uses one cutoff. Here each row and column has a different
cutoff, and all cancellations between their impulses count.

* Predict a finite rank of at least \(2^{3979920}\) in the
  combined wheel index for the fixed cutoffs, preserving
  8,000,000 low zero bits and all 9,748 prime-square
  residues through 40 bits. Predict rank at least
  \(2^{3200078}\) across a cut of the raw binary t
  **before** dividing by the odd wheel. Require the result
  for every nonempty set of distinct physical products.
  Use an interval below the actual argument, terminating
  the reader at the actual value. Keep the domain explicit.
* For the moving cutoff, also allow discarding every
  denominator with a prime outside the progression, every
  screened prime, and even all repeated prime factors in
  a squarefree-only variant. Try constructing a surviving
  denominator from 45,000 distinct progression primes
  between 40 and 43 bits. Require all of them, otherwise
  report failure. Verify the wheel size and interval
  margins using only bit lengths.
* Use exponents two and four on small progressions,
  reserving eight and sixteen as transfer. Verify direct
  circle counts against both divisor formulas at physical
  arguments. For the extended reader compare exact fixed
  and reflected counts on small arguments and require
  failure when a square is allowed. Verify finite ranks
  on a complete y axis and two combined rows, with and
  without a small squared wheel. Include a rank failure
  after duplication and loss of the last primitive period
  when that prime enters the wheel. Reject on any missed
  identity or failed lower bound. Use below two M4 CPU
  seconds and no target powers, cloud or GPU.

### A physical inverse sum before the extra control

A large divisor exceeding the square root of a candidate
cannot divide any other candidate on this board. Predict an
exact inverse-coordinate formula with a common binary modulus
for the whole board, and a smaller exceptional range for a fixed
x. Keep the representative condition on a central pair and
test failure of dropping it, of ignoring the exceptional range,
and of replacing the large divisors by divisors of the full
product. Use two rows with y equal to five and seven at exponent
two, a single row at powers two and four including a nondyadic
common base, and a short \(\{1,2\}\) panel at exponent eight
for transfer. Compare **every pair** with direct trial divisors
and require a repeated small divisor. This test is separate
from the auxiliary interpolation experiment. Use at most
.35 additional M4 CPU seconds.

## An exact large-divisor sum at the actual powers

Write \(N_D=1+HD^L,\ X_D=\sqrt{H}D^{L/2}\). Use either
\(H=2^{44L},D=xy\) on an entire query or
\(H=(2^{44}x)^L,D=y\) on a single row. Let
\(A=2L,\ L=2^{22}\) and \(M=\max_D D^L\).
In both coordinates
\[
                  M<X_{\min}\le X_{\max}<H .
\]
For the whole board use \(2^{35}<D<2^{36}\) so
\(M<2^{36L}\) and \(X_{\min}>2^{79L/2}\).
For the single row \(M<2^{17L}\).
The [ordinary bit](gfn_theta_row.md) is the parity
of the number of divisors a above \(X_D\), since
\(X_D^2+1\) is a nonsquare and all its prime divisors
are one modulo A. **No such large divisor is shared
between any two cells.** A common divisor must divide
\(D^L-E^L\), as it is coprime to H, and this difference
has absolute value below M.

The small complement b is below H, hence recoverable
from a by \(b=a^{-1}\bmod H\). The other direction
gives a useful split. Iterate \(b\le X_{\max}\) one
modulo A and coprime to H. Put
\[
 a_0=b^{-1}\bmod H,\quad 0<a_0<H,\qquad
 r_0=(a_0 b-1)/H,\qquad 0\le r_0<b.
\]
The number of relevant pairs at b is exactly
\[
 \begin{cases}
 \#\{D:D^L\equiv r_0\bmod b\},& b\le M,\\
 [a_0>b]\,[r_0\in\{D^L\}],& b>M.
 \end{cases}
\]
In the first case each match gives the large divisor
\(a=a_0+H(D^L-r_0)/b\), automatically larger than b.
In the second, a positive shift by H would require
\(D^L\ge b>M\), so the displayed orientation and exact
membership are necessary and sufficient. Summing this
one function of b modulo two gives the entire answer.
This specializes the [earlier inverse approach](dyadic.md)
to the sparse powers and the plus-one sign. The raw
lower interval shortens by more than 75 million bits
when one x is factored out instead of using a common
grid-wide modulus.

For \(D=y\) use just 15 informative low bits as an
initial membership test in the second branch. The first
24 bits of \(y^L\) are fixed. For distinct odd y,z here
\[
 \nu_2(y^L-z^L)=22+\max(\nu_2(y-z),\nu_2(y+z))\le38.
\]
The sum lies between 193,018 and 209,606 and misses
all multiples of \(2^{17}\). The difference is smaller
than 8,295 in magnitude. Thus the 39-bit lookup has
2,766 distinct keys. At width 38 there are 2,167.
The pair 96,509 and 100,099 sums to \(3\cdot2^{16}\)
and attains the valuation limit. After a hit verify
the full power. Lookup alone cannot validate membership.

The extra replay compared all 33 pairs on five small
boards with trial division, including a two-row case,
nondyadic H and a transfer case at \(L=8\). Five pairs
used the second branch. Omitting positive shifts lost
25. Dropping the orientation would admit three extras.
The initial tests only repeated the divisor one. The
added \(H=64^2\), y equal to 5, 7, 11 and 13 panel
has the repeated smaller divisor five on y equal to
7 and 13. The product-divisibility control found 18
ordered combinations of small factors that exceeded
the largest square-root cutoff and divided the product
of all inputs but none of the individual inputs.

Even after factoring out x, a literal walk through
the first branch encounters a progression of more
than \(2^{16L-23}\) positions before skipping nonunits.
The second branch still reaches the largest square root.
The inverse test saves the loop over y in its upper
branch and supplies no practical annual price. This
leads to the question whether a linear recurrence can
collapse the full, swapped sum.

## Finite rank for the common half-divisor reader

Use \(D=xy,\ k=L/2,\ X_D=2^{44k}D^k,\ t_0=2^{44L}\).
Take **any nonempty set of distinct physical products**
in the [grid](gfn_rectangle.md#census-and-proof), including
a full row, a first-stage query or such a mask restricted
to 40-bit survivors. Extend the literal reader to
\[
 C(t)=\bigoplus_D\sum_{\substack{a\le X_D\\a=1\bmod A}}
                         [a\mid 1+tD^L]\pmod2 .
\]
At \(t_0\) this is the required parity. Consider only
\(0\le t\le t_0\) agreeing with \(t_0\) modulo
\(w=2^s W,\ s=8000000,\ W=3\prod_{q<2^{40}}q^2\),
where q runs over the 9,748 progression primes.
Then \(W<2^{779842}\). Write \(t=r+wj\) with
\(0\le r<w\). This preserves all the screen residues.
It also makes every \(n_D=1+tD^L\) two modulo three
and one modulo A. None is square. Pairing all divisors
one modulo A gives an even number because their
complements are also in that class. It follows that
\[
 C(t)=\bigoplus_D\sum_{\substack{a\le t/B_D\\a=1\bmod A}}
                          [a\mid n_D]\pmod2,\qquad
 B_D=X_D/D^L=(2^{44}/D)^k .
\]
Indeed the divisors above \(X_D\) have complements
satisfying \(aX_D<n_D\), equivalently
\(aX_D\le tD^L\). The fixed and moving descriptions
also coincide at \(t_0\).

### Separating the largest product in the sum

Let \(D_*\) be the largest selected product and
\(B_*=B_{D_*}>2^{8k}\). Use \(T=2^{1990000}\)
and the real interval \(TB_*\le t<(T+1)B_*\),
entirely below \(t_0\). The top cutoff is T. For
any smaller D,
\[
 B_D/B_*=(D_*/D)^k>1+2^{-15}.
\]
This uses the integer gap, \(D<2^{36}\) and
Bernoulli's inequality. All the lower cutoffs are
strictly below \(T(1-2^{-16})\). Each changes at
most once inside the interval. Split at the changes.
There are at most \(2766^2<2^{23}\) pieces, hence
one of length at least \(2^{16777216-23}\).
Its admissible wheel indices j contain at least
\(2^{7997351}\) consecutive integers. Throughout that
piece every cutoff is constant.

Each surviving denominator gives one periodic impulse
in j, with period \(a/\gcd(a,wD^L)\), if its linear
congruence is soluble. All periods are odd and at
most T. Over a splitting field of characteristic two
each period-m impulse is a sum of powers of all mth
roots of unity with nonzero coefficients, by finite
Fourier inversion. Write R for the total number of
nonzero frequencies after adding every cell. Then
\(R\le\sum_{m\le T}m\le T^2\). Any a in the top
band \(T(1-2^{-16})<a\le T\) with \(a=1\bmod A\)
and \(\gcd(a,WD_*)=1\) contributes **all**
\(\varphi(a)\) primitive frequencies of order a.
Only the top cell reaches a and every other period
is too small to be a multiple of a.

### Counting surviving primitive frequencies

Restrict further to \(a=1\bmod 3AD_*\). The modulus
is below \(2^{61}\), giving at least
\(J=2^{1990000-78}\) such integers in the band.
Use J consecutive positions of this progression and
pair each with each integer \(1\le b\le F=T/2\).
The wheel eliminates at most
\(9748(J/2^{23}+1)<.002J\) possible a, since all
sieve primes exceed all factors of \(3AD_*\).
A shared prime of a and b must be at least five.
Summing over such primes and bounding by all integers
at least five removes at most
\[
 F\sum_{i=5}^F(J/i+1)/i\le F(J/4+\log F)
\]
pairs. Here the progression bound \(J/p+1\) is
needed only at primes p coprime to \(3AD_*\), and
the others remove no pairs. More than \(JF/2\) pairs
remain. Each contributes to the corresponding totient
since \(b<a\). This proves \(R\ge2^{3979920}\)
without any assumption about a physical positive bit.

### Rank on admissible indices and on raw bits

Set \(H'=2^{3980000}\ge R\). An aligned block of
\(H'^2\) consecutive wheel indices fits in the piece
since \(7997351>2\cdot3980000+1\). Start it at
\(j_0\) a multiple of \(H'\). For \(0\le i,j<R\)
take indices \(j_0+i+H'j\). The matrix of values is
a product of two Vandermonde matrices and an invertible
diagonal, using the distinct frequencies and their
\(H'\)th powers. Frobenius preserves distinctness.
Therefore the rank across this binary cut is R. The
same proof at stride one gives an order-R Hankel
minor inside the piece. Any homogeneous forward linear
recurrence for the entire interval needs order at
least R, and any sum of separated low and high bit
functions needs at least R terms on these wheel indices.

For the raw binary t cut at \(2^sH'\), the values
\(r+w(j_0+i)\) can occupy at most W high parts,
since \(R\le H'\) and their step is \(2^s W\).
Some common high part has at least \(R/W\) rows.
Adding \(wH'j\) changes only the high part, equally
on each such row. A subset of the nonsingular matrix's
rows stays independent. Thus the actual t bits have
separated rank **at least \(2^{3200078}\)** on a
Cartesian submatrix made entirely of admissible inputs.

### A smaller rank that survives stronger arithmetic filters

For a different reader start directly with the moving
cutoffs. Allow only denominators all of whose prime
factors are in the progression and above 40 bits.
At \(t_0\) this is correct after deleting the known
struck cells. If one removes repeated prime factors
as well, the identity at the target is conditional
on no squared prime, subject to the separately priced
[square law](gfn_theta_row_mass.md#signed-dependence-squaring-and-sampling).
The moving formulas on auxiliary t then define their
own continuations. Reflection from fixed cutoffs with
these extra restrictions has not been assumed.

The prime sieve found 62,968 eligible primes between
40 and 43 bits. Take T equal to the product of the
first 45,000, ending at 6533945491457. The top cell
alone contributes the T-period impulse, with all
\(\varphi(T)\ge2^{1800000}\) primitive frequencies,
since every prime minus one is at least \(2^{40}\).
Now \(T<2^{1935000}\) so the same interval argument
applies with \(H'=2^{3870000}\). It gives rank at
least \(2^{1800000}\) on the wheel index and
\(2^{1020158}\) on the raw bits. No giant product
was constructed.

## Exact checks and scope

The [checker](gfn_theta_row_divisor.py) compared twelve
direct circle and divisor counts, six positive, and
171 reflected prefix cases. In the exhaustive small
panels all 2,046 admitted arguments passed. Ignoring
the square condition caused 45 failures at positive
arguments, each accounted for by the square diagonal.
The 32 small rank controls used one or two rows on
the full y list 5, 7, 11, 13, with odd wheel 3 or
\(3\cdot17^2\), and both moving variants. The binary
and Hankel ranks agreed in every case.

| L | Top prime | Primitive floor | Observed rank range |
| ---: | ---: | ---: | ---: |
| 2 | 41 | 40 | 104–157 |
| 4 | 41 | 40 | 41–80 |
| 8 | 97 | 96 | 96–161 |
| 16 | 97 | 96 | 97 |

Duplicating all cells canceled the entire sequence,
and admitting the top prime to the wheel removed the
primitive period. The original helper for a secondary
prime check was limited to moduli below 3474749660383.
The corrected check supplied Proth witnesses for 91
sieve positions through the last chosen prime. Both
runs together used 1.61 CPU / 1.75 elapsed seconds
on the local M4, peak RSS 35,192,832 bytes. Three
additional inverse checks used .22 CPU / .28 elapsed
seconds, peak RSS 18,841,600 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_divisor.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_divisor.py --inverse
~~~

The rank obstruction applies to a whole finite reader
below the physical argument, including many auxiliary
nonpowers at smaller digit lengths. It leaves open an
isolated evaluation, shorter local domain or nonlinear
representation. The combinatorial controls use no
training, inference, physical labels, GPU or cloud.
The [row requirement](gfn_theta_row.md) still leaves
26,074,727.385 seconds for additional setup and all
22 replies after proof, retries and independent replay.
No method here reads a full row at that price. Credit
0% saved and 1.0000× against the matched conventional
rectangle price. The [wider campaign estimate](gfn_wave_extend.md)
remains conditional on the new screening interval.
Next test cancellation of the two inverse branches
at the lone target using only the middle interval of
the modular hyperbola, with its endpoints retained.

## Lattice corollary

The [two-progression lattice](gfn_theta_lattice.md) also
satisfies the physical inverse split with \(H=2^{80L}\),
\(L=2^{21}\), \(D=5xy\). Indeed \(2^{78}<D<2^{79}\)
gives \(M<2^{79L}<X_{\min}\). After folding \(5x\) into
the common base on one row, **14 informative bits** of
\(y^L\) suffice to single out y. Differences have 2-adic
valuation at most 12. For sums, \(y_j+y_k=2(u+6+15(j+k))\)
reaches valuation 15 at \(j+k=1295\). This is the only
such index sum modulo \(2^{14}\) and the next bit is
nonzero. Hence raw width 37 suffices and width 36 fails.

Even across all 6,097,410 products, **37 informative
bits** of \(D^L\) suffice and are minimal among low-bit
windows starting after the 23 fixed bits. For distinct
products the valuation of the power difference is 21
plus the larger valuation of the sum and difference.
Remove the common odd factor five and write
\[
 xy=u(u+6)+30us+180c,\qquad
 s=i+j\le5021,\quad c=i(1+5j)\le30463992.
\]
For a positive product difference, the difference S
of the s values is nonnegative since \(180\max c<30u\).
For a sum take the sum S. For divisibility by \(2^{39}\),
the signed combination C of the c values satisfies
\[
 180C\equiv -(1\pm1)u(u+6)-30uS\bmod 2^{39}.
\]
Divide by four when possible and invert 45 modulo
\(2^{37}\). The bounding interval for C has length
below this modulus. Over \(0\le S\le5021\) for differences
and \(0\le S\le10042\) for sums, the only nontrivial
possibilities are as follows.

* Difference \((3310,-16265013)\) is impossible. The smaller
  s is at most 1,711 and \(1711(1+5\cdot1711)<16265013\).
* Sums \((221,6901115)\) and \((8229,50595279)\) exceed
  \(S+5(h^2+(S-h)^2)/4\) with \(h=\min(S,5021)\).
  This bound follows from \(ij\le s^2/4\) and convexity.

So 60 raw bits suffice. The cells \((1547,2825)\)
and \((365,3)\) agree on the first 59 bits and differ
at bit 60. This is a shortlist for the upper branch.
Verification of the entire power is still required.
The added exact check used .04 CPU / .05 elapsed seconds,
peak RSS 18,808,832 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_divisor.py --lattice
~~~
