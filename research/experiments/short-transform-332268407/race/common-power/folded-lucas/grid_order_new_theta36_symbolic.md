# Can one symbolic formula carry the affine Euler powers?

The [independent sampler](grid_order_new_theta36_screenyield.md) needs
4,759,883 screened positions for 50% discovery under its analytical
estimates. In the [explicit operand model](grid_order_new_theta36_chaincost.md)
a fixed-order full Euler search has **under 4.894%** chance in one T4-year.
For compressed gate descriptions that can decode rationals as wide as
\(2^{96}\) bits, the corresponding ceiling is **7.110%**. The two
models charge operands differently. Both give away all arithmetic,
setup and final proof costs. [Calculation and toy batches](grid_order_new_theta36_symbolic.py)

For a grid with two common random inputs, a
[weighted prefix calculation](grid_order_new_theta36_rowpower.md)
handles correlations and repeated rows in the explicit operand model.

At \(n=1+qh\), one polynomial or rational function evaluated at h
has the same residue as its evaluation at \(-1/q\), provided the
denominators are units. This lets a single rational represent many
different residues even when the symbols include h. We can bound the
length of a description of each nontrivial reduction by counting how
many independent draws could use it.

## Reduced calculation

For \(q=53,59,61,67\), take \(K=\lceil2^{16}/q\rceil\). Draw eight
different h in \([K,2K)\) screened through 37, rejecting a batch when
a node difference fails to be a unit at any label. These extra rejections
keep the interpolation experiment well-defined. The large-sample bounds
below use independent draws with replacement.

In each of 16 batches compute the common table of powers
\(2^{2^j}\) for \(0\le j<16\). At each square compare three encodings.
First store all eight least residues. Second store one residue modulo
the product. Third interpolate the eight residues by divided differences
over the rationals and evaluate the Newton polynomial at \(-1/q\).
Check every projection against direct modular powering. Combine the
selected entries for each exponent \((n-1)/2\). All 128 Euler decisions
agreed with FLINT, with 77 primes.

| Encoding | Squares | Ideal operand bits in the square table |
|---|---:|---:|
| Separate | 1,920 | 51,105 |
| One product modulus | 240 | 39,923 |
| Newton coefficients | 240 | 335,187 |

Each square reads one input and writes one output. The Newton cost uses
the absolute integer coefficient widths plus one common denominator,
with the initial 2 treated as a literal. The table omits framing,
signs, nodes, reconstruction, projection and the final multiplications.
These favorable width counts measure just the repeated-square table.
Interpolation itself used the separate residues as a reference.

## Mean order available in a fixed prefix

Use \(N=332192810,\ H=N+44,\ L=221243946,\ T=221000000\),
\(Y=150000000,\ M=4759883\). Conditional on a valid q, the M labels
are independent, \(2^N<n<2^H\), and \(K\ge2^L\). Set
\[
 V(n)=\min(T,\max_{p\mid n}\log_2 p).
\]
For any prime \(Y<p\le2^T\),
\[
      \Pr(p\mid n)\le(1+2^{-80})/p .
\]
If p divides q the probability vanishes. Otherwise apply even
Bonferroni through order 80 for the screen inside the residue
\(p\mid n\). Each intersection of j small-prime conditions has one
allowed residue modulo p times their product. The total rounding
error, relative to \(K/p\), is at most \(81\cdot2^{28\cdot80+T-L}\).
The gap in the product model is at most \(4^{81}/81!\), since
\(\sum_{r\le Y}1/r\le\log\prod_{r\le Y}(1-1/r)^{-1}<4\)
over primes r. Divide by the [screen survival fraction](grid_order_new_theta36_screenyield.md#main-prime-probability),
which is above \(1/35\) with relative error below \(2^{-100}\)
from the complete-period value.

Repeated prime powers contribute less than one expected bit beyond
the first occurrences. For \(j\ge2\), use
\(\Pr(p^j\mid n)\le35(p^{-j}+2^{-L})\) and \(p<2^{H/2}\).
Summing \(\log_2 p\) for these events gives at most
\[
 35\left(\frac{2(\log Y+1)}{Y\log2}+H2^{H/2+1-L}\right).
\]
Here the first term follows by integrating \(2\log t/t^2\) above Y,
and each p costs at most H in repeated logarithms in the rounding term.

For \(0\le t<T\), if \(V\le t\), the logarithms of primes up to
\(2^t\) with multiplicity contribute at least N. For the first
occurrences, partial summation of \(\sum_{Y<p\le2^t}(\log p)/p\)
with the [theta bound](grid_order_new_theta36_chaincost.md#why-most-draws-satisfy-both-conditions)
\(\theta(x)\le(1+0.05/\log^2 Y)x\) gives at most
\((1+0.05/\log^2 Y)(1+t\log2)\). Markov's inequality now gives
\[
 \Pr(V\le t)\le\frac{1.00016t+4}{N},\qquad
 \mathbb E V \ge T-\frac{1.00016T^2/2+4T}{N}>147470000.
\]

Except with probability below \(2^{-950}\) across all labels,
\(2\log_2\operatorname{ord}_n(2)\ge V-1026\).
Indeed, for each even b between 1024 and T, if \(V\ge b\)
and the order is at most \(2^{(b-1024)/2}\), a prime at least
\(2^b\) dividing n also divides
\(\prod_{j=1}^{2^{(b-1024)/2}}(2^j-1)\).
There are at most \(2^{b-1024}\) such primes by bit length, each
costing at most \(35(2^{-b}+2^{-L})\). Sum over b and M positions.

For a fixed prefix of k positions, Hoeffding bounds the probability
that the average V falls below \(147470000-1700000\) by
\(\exp[-2k(1700000/T)^2]\). Thus outside these events the mean of
\[
 J_i=\max(0,(V(n_i)-1026)/2)
\]
is at least **72,884,000**. This improves the earlier 7,000,000
uniform threshold by using the average. The result concerns full
Euler powers or formal exponents with magnitude at least \(2^{T/2}\).

For the explicit model, apply the [valuation minor bound](grid_order_new_theta36_chaincost.md#a-large-power-forces-expensive-discrepancies)
with each \(J_i\) and add over the prefix. The lower bound per label
averaged over the prefix becomes
\[
 \frac{(N-20000-2^{20}-1)(72884000-70)}
 {2\log_2(2\cdot4785000H)}>2.34318\cdot10^{14}\ \text{bits}.
\]
The earlier private-divisor exception for independent draws is below
\(2^{-72}\). At 320 GB/s, a 365-day year covers at most **344,540**
positions outside the exceptions, versus 3,587,387 under the uniform
order bound for shorter powers.

## Counting encoded reductions

Each gate is as in the explicit model, with rational operands and output
of at most \(2^A\) bits per numerator or denominator, \(A\ge60\).
The same gate serves any subset of the labels. A charge of s bits
allows a description of length at most \(s+256\) for the entire
operation, including the shift, inputs and output. The decoder can
depend on q and arbitrary tables fixed before drawing the labels.
It returns common rational values and does not receive the sampled
labels as free side information. A formula in h fits by substituting
\(-1/q\) as above, if its resulting rational fits the size bound.
An index into uncharged state constructed from the draws would require
another analysis. This is a bound for explicit per-gate transfers.

Write \(B=65536,\ F=2000000,\ R=\lceil H/B\rceil\). Except with
probability below \(2^{-106}\), the part of every label supported
on primes at most \(2^B\) is below \(2^F\). Otherwise multiplying
these primes until crossing \(2^F\) supplies a divisor in
\([2^F,2^{F+B}]\). The [smooth-tail calculation](grid_order_new_theta36_chaincost.md#why-most-draws-satisfy-both-conditions)
with tilt 4 and a factor \(35M\) gives the stated exception.

Let \(g=Z/(2^dXY^{\pm1})\ne1\) be the gate discrepancy. The nonzero
difference D between its numerator and denominator has fewer than
\(2^{A+4}\) bits, so it has fewer than \(2^{A+4}\) possible distinct
prime divisors. A label with the bounded small part dividing D can be
specified by F bits for its small part and R slots, each using A+5
bits, for the larger primes with multiplicity and padding. Thus for
each fixed description the probability that one draw has bounded
small part and divides D is at most
\[
 35\cdot 2^{F+(A+5)R-L}.
\]
This counting argument requires no divisor computation. For m labels
take the m-th power by independence. There are at most \(2^{23m}\)
choices of positions. Define \(E=L-F-(A+5)R-512\). The probability
that **any** such nonexact gate costs less than mE bits is at most
\[
 \sum_{m\ge1}2^{mE+257+23m+m(6+F+(A+5)R-L)}
 =\frac{2^{257-483}}{1-2^{-483}}<2^{-225}.
\]
This includes descriptions selected adaptively after reading the labels.

The valuation vector of each discrepancy has 1-norm at most
\(2^{A+4}\) by the operand widths and \(|d|\le2^{20}\). The terminal
column has norm at most \(2^{A+1}\). Hence the same minor argument
requires at least \((J_i-A-2)/(A+4)\) nonexact ancestors for label i.
Summing the charges gives an average lower bound of
\(E(72884000-A-2)/(A+4)\) bits per completed position.

| A | Minimum description bits per label per nonexact gate | Capacity in one year | Discovery ceiling |
|---:|---:|---:|---:|
| 60 | 218,913,949 | 323,833 | 4.607% |
| 96 | 218,731,465 | 506,411 | 7.110% |
| 128 | 218,569,257 | 668,959 | 9.283% |
| 256 | 217,920,425 | 1,321,573 | 17.507% |
| 512 | 216,622,761 | 2,638,536 | 31.903% |
| 896 | 214,676,265 | 4,643,850 | 49.148% |

For each row and the explicit bound take k equal to capacity plus one.
The combined probability of exceptions, including seed loss, is below
\(2^{-40}\). For an order fixed independently of the sampled labels,
the chance of returning a prime is at most
\(1-(1-p_+)^{k-1}+2^{-40}\) with the sampler's per-position upper
bound. The argument allows stopping at the first pass. A different
candidate-ranking signal, an earlier diagnostic, or a fused
implementation that avoids these transfers needs its own evaluation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_symbolic.py
~~~
