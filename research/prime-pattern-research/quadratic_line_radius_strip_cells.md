# One selected strip position after revealing the sieve and wraps

## Protocol · 2026-12-18

For a [single signed progression](quadratic_line_radius_strip.md)
give the selector the actual stride, every ordinary and signed
wrap, and the start modulo every split prime through \(2^{24}\)
or \(2^{25}\). Also price just the primes above the original
\(2^{20}\) wheel. Allow any function of the observations and
independent information, including the other arrays. Seek an
upper bound below \(1.6\cdot10^{-6}\) on the probability that
one selected position is prime, without a prime-mean assumption.

* Count the split primes in classes 1 and 7 modulo eight.
  Certify the product bit lengths and Euler products with
  outward integer rounding. Keep one root when a prime
  divides the fixed coordinate. Optimize the dyadic Selberg
  level for the averaged selector and for all but a small
  exceptional family of conditional cells. Count every
  short cell, including ones of length one.
* At toy periods 29, 35 and 53 take every start and stride,
  eight slots, \(X=512,L=1\), and start moduli 1, 7 and 17.
  Check the joint wrap intervals and conditional counts.
  Use active primes 7, 17 and 23 through level 23. Compare
  actual prime and square-majorant counts to the complete
  mean with the endpoint term. Deliberately ignore merged
  roots and short cells. Require failures of both shortcuts.
  Use one local thread, no production powers, accelerator,
  fitting or new holdout.

### Price extension after the cell replay

Apply the conditional ceilings to the three
[whole 64-bit words](quadratic_line_radius_strip_direct.md).
Allow individual true core-prime probes. Check the necessary
zero-path caps, expected reads, a union-error budget and
the separate task of selecting a single prime. Retain
the low-end density condition for the word calculations.

## Observations and conditional populations

Keep \(X=2^{166096417}, A=X-1\), the original wheel
\(L\) of primes splitting two through \(2^{20}\),
\(Y=A/(L\sqrt X)\), and the [signed-sampling modulus](quadratic_line_radius_strip.md)
\(Q>Y>2^{82292758}\). Let \(a,b\) be independent uniform
residues in \([0,Q)\), and \(0\le i<T\le2^{22}\).
Write \(B=2^{24}\) or \(2^{25}\). Give the selector

* the whole stride \(b\),
* \(a\bmod P\), with \(P\) the product of every odd
  prime \(q\equiv1,7\bmod8\) through \(B\), or just
  those in \((2^{20},B]\),
* for every position the two actual quotients
\[
 u_i=\left\lfloor(a+bi)/Q\right\rfloor,\qquad
 w_i=\left\lfloor(a+bi+(Q+1)/2)/Q\right\rfloor .
\]

Thus \(y_i=1+2(a+bi-Qw_i)\) is in \([-Q,Q)\).
The observations give the full conventional strike table
for \(A^2-XL^2 y_i^2\), including when \(b\) is a nonunit.
The old wheel already rules out its primes. For the added
split primes, reducing \(y_i\) requires the signed wrap
when \(q\nmid Q\). One can also compute the unsigned
residues using \(u_i\). The start itself stays hidden.
No model for prime density is needed for the sieve bound.

Fix **any** \(b\). As \(a\) increases, each quotient
changes at most once and \(u_0\) is constant. Hence there
are at most \(2T\) consecutive integer intervals for the
joint wrap pattern. A transcript fixes one such interval
and one residue modulo \(P\). The resulting cell is
uniform on a progression of length \(V\), with
\[
                a=a_0+Pj,\qquad y_i=y_{i,0}+2Pj .
\]
The number of nonempty cells is at most \(2TP\).
This remains true at \(b=0\), on coincident wraps and
when \(P,Q\) have common factors. Each chosen position
is fixed on a cell after conditioning on independent coins
and any independent data.

## Finite one-position upper sieve

Put \(z=2^v\) at the levels below. For \(q>B\) splitting
two, \(X\) has a square root modulo \(q\) and \(2PL\)
is invertible. The forbidden classes of \(j\bmod q\)
therefore have cardinality
\[
 \nu(q)=
 \begin{cases}
  1 & q\mid A,\\
  2 & q\nmid A.
 \end{cases}
\]
They come from \(Ly_i=\pm A/\sqrt X\bmod q\).
Primes of \(b\) or \(Q\) cost no extra deletions.
The [divisor census](quadratic_line_radius_pair_check.md)
excludes every prime of \(A\) through \(2^{25}\) and
gives \(\sum_{q\mid A}1/q<.00003714\). If an already
revealed sieve prime hits the chosen label the prime
probability is zero. Otherwise apply the Selberg square
over the whole cell, giving zero prime credit outside
the chosen positive range. All positive labels exceed
\(5X\) by the [high-word calculation](quadratic_line_radius_pool_geometry.md).
In particular every credited prime exceeds \(z\).

Write \(G(z)=\sum_{d\le z}\prod_{q\mid d}\nu(q)/(q-\nu(q))\)
on squarefree products of the active primes. The
[Selberg weights](quadratic_line_cells.md) of magnitude
at most one give the conditional prime ceiling
\[
 \min\left(1,\ \frac1{G(z)}
            +\frac{z^2(1+\log z)^2}{V}\right).
\]
Indeed the finite error for each lcm of two weight indices
is at most its number of forbidden roots by CRT. Summing
the individual root counts through \(z\) costs at most
\(\sum_{d\le z}\tau(d)\le z(1+\log z)\). This also covers
the core alone and a label chosen using the entire pattern.

### A harmonic sum without a fixed truncation

Use the [odd ideal coefficients](quadratic_line_triple_sum.md)
with \(\chi(m)=(2/m)\) on odd integers, zero otherwise.
Let \(\ell=\log(1+\sqrt2)/\sqrt2=\sum_{m\ge1}\chi(m)/m\).
The partial character sums have absolute value at most
one. For each odd \(r\le z\) the tail beyond \(z/r\)
has absolute value at most \(2r/z\) by partial summation.
Summing the error after division by \(r\) costs at most
one, since \(z\) is even. Pairing consecutive odd and
even terms in the harmonic sum then gives
\[
 I(z)=\sum_{\substack{r\le z\\r\ {\rm odd}}}\frac1r
                \sum_{m\le z/r}\frac{\chi(m)}m
          \ \ge\ \frac{\ell}{2}\log z-1 .
\]

Delete all inert factors, both split factors through \(B\)
and **one** split factor at each \(q\mid A\). The product
of the deleted Euler sums is at most
\[
 D_B=\frac{\pi^2}{8}
       \prod_{\substack{q\le B\\q\ {\rm split}}}
                  \frac{q+1}{q-1}
       \exp\!\left(\frac{.00003714}{1-2^{-25}}\right).
\]
The first two factors include an extra inert-type
\((1-q^{-2})^{-1}\) for split \(q>B\), harmless for
an upper bound. Each remaining local series has
\(\nu(q)\) factors. Collapsing all positive powers to
one occurrence decreases the argument, and the combined
weight \((1-1/q)^{-\nu(q)}-1\le\nu(q)/(q-\nu(q))\).
The ideal coefficients are nonnegative, so
\(I(z)\le D_B G(z)\). The merged case retains a factor
with weight \(1/(q-1)\).

## Short cells and level choice

Let \(h\) be the bit length of \(P\) and
\(s=82292758-h-23\), using \(2T\le2^{23}\).
For a selector choosing one position after the disclosures,
average the endpoint term **before** taking the maximum
over strides. Each cell has mass \(V/Q\), cancelling its
denominator. The total contribution is at most
\(2TP z^2(1+\log z)^2/Q\). Alternatively the total mass
of cells with \(V<2^{s-100}\) is below \(2^{-100}\)
for every stride. Thus define
\[
 F(v,t)=\frac{D_B}{\ell v\log 2/2-1}
                  +(1+v\log2)^2 2^{2v-t}.
\]
The averaged selector is bounded by \(F(v,s)\). On every
cell outside the stated exceptional mass, **each** position
has conditional probability at most \(F(v,s-100)\).
Small cells may be singletons, so the conditional statement
needs its exception. No union bound over positions is
required to obtain the simultaneous conditional bound.
The rational replay minimizes its outward-rounded version
of \(F\) over integer \(v\) by successive differences.
Both summands are convex on the range of positive
denominator and the bracket has opposite endpoint slopes.

| \(B\) | Split primes | Bits of full \(P\) | Bits above wheel | Upper \(D_B\) | Additional survival |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(2^{24}\) | 538,765 | 12,094,986 | 11,339,536 | 9.233346738151 | .83347300567645 |
| \(2^{25}\) | 1,031,727 | 24,199,214 | 23,443,764 | 9.618108694041 | .80013082504758 |

The last column gives the product of \(1-2/q\) over the
additional split primes, to the displayed precision.
Each slot at fixed stride has a uniform start. Its actual
survival differs by at most the extra modulus divided by
\(Q\), by counting complete periods. This comparison
concerns the additional strikes alone.

| Cutoff and residues | Averaged \(v\) | Averaged ceiling | Conditional \(v\) | Conditional ceiling |
| --- | ---: | ---: | ---: | ---: |
| \(2^{24}\), full | 35,098,827 | .000001217940595 | 35,098,777 | .000001217942330 |
| \(2^{24}\), above wheel | 35,476,552 | .000001204972969 | 35,476,502 | .000001204974667 |
| \(2^{25}\), full | 29,046,714 | .000001533035649 | 29,046,664 | .000001533038288 |
| \(2^{25}\), above wheel | 29,424,439 | .000001513355888 | 29,424,389 | .000001513358460 |

These optimize the displayed dyadic upper estimate.
The looser bounds at the deeper sieve arise because
revealing more of the start shrinks the conditional
population. A comparison of measured prime yields would
require actual labels.

## Adaptive true-prime reads on long words

Take one of the [three 64-bit words](quadratic_line_radius_strip_direct.md).
Let \(x\) be the true core-prime marginal. The full
progression law gives pairwise independence **before**
the observations. Denote its length by \(n\) and its
number of core primes by \(C\). Unconditionally
\[
       \Pr(1\le C\le2)\ge h_n(x)=nx-\binom n2x^2 .
\]
After observing the stride, wraps and all split residues,
use only the one-site conditional ceiling \(t\) from the
last column, with \(\xi=2^{-100}\) exceptional mass.
Allow additional adaptive probes of true core-prime flags.
Fix the independent information and one nonexceptional
transcript. On the hypothetical all-zero path let \(m\)
be the number of distinct probes. The chance of ever
seeing a prime is at most \(\min(1,mt)\), since the first
hit lies among these fixed sites. For the actual count
\(D\) of distinct probes on the realized input,
\[
 \mathbb E(D\mid\text{transcript})\ge
 \sum_{j=0}^{m-1}(1-jt)_+
 \ge \frac{\min(1,mt)}{2t}.
\]
The last inequality follows by integrating the decreasing
piecewise-linear function. No pair law conditional on
the observations is assumed.

The norm-one tags give a unique support of size one or
two for any word admitting such a support. On \(1\le C\le2\),
a correct zero-path guess can therefore name a true prime
by selecting one fixed address from that support. This
costs probability at most \(t\) per ordinary transcript.
For error probability \(e\) on the true core-prime word,
\[
 \boxed{\qquad e+t+\xi+2t\,\mathbb E D\ \ge\ h_n(x).\qquad}
\]
A deterministic zero-path cap must be at least
\((h_n(x)-e-t-\xi)/t\), rounded up. For joint predictors,
fix the independent other arrays in full and apply this
argument separately, then sum. It prices exact prime
flags as inputs. A prior answer on an overlapping mask
of the hidden array would supply additional information.

The following figures test the low endpoint
\(x=(1-2^{-27}).87/2^{23}-2^{-100}\), with .00641966
error per word. They hold up to \(x=1/(2^{22}-1)\)
by monotonicity of each \(h_n\). The unconditional sieve
upper endpoint is larger and this lower bound can become
vacuous there. Counts of expected reads are rounded down.

| Full cutoff | Slots | Minimum zero-path cap | Necessary expected reads |
| --- | ---: | ---: | ---: |
| \(2^{24}\) | 1,048,576 | 79,163 | 39,581.44 |
| \(2^{24}\) | 2,097,152 | 153,888 | 76,943.71 |
| \(2^{24}\) | 4,194,304 | 274,206 | 137,102.81 |
| \(2^{25}\) | 1,048,576 | 62,892 | 31,445.89 |
| \(2^{25}\) | 2,097,152 | 122,258 | 61,128.83 |
| \(2^{25}\) | 4,194,304 | 217,847 | 108,923.02 |

With error sum at most .01925898, even allowing a different
allocation, the necessary expected totals are **253,627.97**
and **201,497.75** respectively. If only the probability
of any error is bounded by .01925898, charge that amount
in each of the three inequalities, giving 237,815.25 and
188,935.13 respectively.

### Selecting a prime without approximating any word

For up to three independent arrays, the exceptional
probability is below \(3\xi\). Fix their joint disclosure
and use a single hypothetical zero path across all arrays.
An algorithm with one final guess has success probability
at most \(t+3\xi+2t\,\mathbb E D\). A fixed list of
\(m\) choices costs at most \(mt+3\xi\) in probability,
also valid for \(m\) attempts when stopping at the first
success. These conclusions require no assumed prime mean.

| Full cutoff | List size needed at half odds | Expected reads needed with one final guess | Ten guesses, upper probability |
| --- | ---: | ---: | ---: |
| \(2^{24}\) | 410,529 | 205,263.73 | .000012179424 |
| \(2^{25}\) | 326,150 | 163,074.35 | .000015330383 |

## Reproduction and cost

Run the [integer control](quadratic_line_radius_strip_cells.py) with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_cells.py

The control sieves the two progressions by odd multiples
starting at each square. Products of 48 successive primes
update a running interval mantissa, dropping common powers
of two with outward rounding at 96 bits. Agreement of the
two endpoint bit lengths certifies each reported size.
The Euler ratio rounds up on a \(10^{-24}\) grid, and
survival rounds down, accumulating less than \(10^{-18}\)
absolute error in the latter. The geometric bound on
the exponential tail, the series
\(\ell=\sum_{j\ge0}1/((2j+1)2^{j+1})\), and rational
logarithm bounds give the sieve constants. The
[independent interval sieve](quadratic_line_square_tail.md)
agrees on the full 25-bit cutoff product length.

At toy scale all 10,945 cells and 87,560 selected-position
checks agreed. There were 9,425 singleton cells and
14,870 singleton position checks with prime labels.
Of the checks, 51,640 included the one-root prime 7.
Omitting the endpoint term understated the observed
quadratic sieve sum at 64,382 checks. The M4 census
and controls used .98 CPU seconds, 1.73 elapsed seconds
and 27,312,128 bytes peak RSS. The added price calculation
used .02 CPU and .04 elapsed seconds in isolation.

Giving the disclosures for free favors the selector.
At the two cutoffs a packed full residue needs 1,511,874
or 3,024,902 bytes. With the stride known, each quotient
sequence can be stored as initial values and wrap bits.
There are 497,762 or 990,724 additional split primes.
A direct table generator may reduce \(a,b,Q\) and compute
the roots once per prime, then advance the progression
and correct for the signed wrap at each slot. That
implementation uses one small-modulus update per prime
per slot. Faster strike generation would still be subject
to the same information bounds.

For the three-word error-sum plan, reserve 75 days for
initialization, sampling, mask generation, validation,
retries and decoding, 1 ms per nominal slot and two
[modeled T4 paths](quadratic_line_radius_moments.md)
for deterministic proof and independent replay. Dividing
the remaining seconds by the necessary expected reads
gives the following upper budgets. The last column prices
each probe as a full deterministic path under the same
separate proof reserves.

| Cutoff | Seconds/read, free doubling | 1 ms doubling | Doubling as square | Full-probe T4-years |
| --- | ---: | ---: | ---: | ---: |
| \(2^{24}\) | 81.23 | 79.92 | 72.47 | 17,873–26,811 |
| \(2^{25}\) | 102.25 | 100.60 | 91.22 | 14,199–21,300 |

The arithmetic replay checks finite bounds and prices.
It supplies no production timing for direct aggregate
acquisition, which lies outside this individual-flag model.
