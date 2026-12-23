# Prescribing bits on every mixed row

Use the [mixed cohort](prime_norm_fan_mixed.md) at minimum
spacing \(F=2^{55535036}W,\ D=F/8\), with \(n\ge2^{111070928}\)
passing labels \(Z_j=Z_0+F^2 j\). The slot, slope and
passing residue modulo \(W\) are arbitrary. Write \(C\)
for their total number of positive points. The mixed
discrepancy estimate gives
\[
 |C-\mu n|<2^{110815966},\qquad
       1.1157479383<\mu<1.1157479967 .
\]
Take a coarse pair \((x_0,y_0)\bmod F\) and force the
two further bits of \(y_1=y_0\bmod F\) as in that lift.

## Make the index a permutation

On the lattice
\[
 \Lambda=\{(a,b): x_0a+3y_1 b=0\bmod D\}
\]
the function
\[
             (a,b)\longmapsto (x_0a+3y_1b)/D\bmod2       \tag{1}
\]
is additive and onto since \((D,0)\) maps to one. At
least one member of **every** lattice basis maps to one.
Use the first such member \(H=(a,b)\) of a Euclidean
Gauss-reduced basis, in increasing order of length.
Orient the complement for positive determinant \(D\).
Unlike imposing a slope condition before sampling, this
works at every coarse pair, even if both coefficients
have nontrivial gcd with the odd wheel.

Write a physical row as
\[
          (x,y)=(x_*,y_*)+F(a,4b)t,\qquad t\in\mathbb Z.
\]
All these points already have \(Q=Z_0\bmod F^2\).
With \(A=a^2+12b^2\) their index is the integer polynomial
\[
 j(t)=\frac{Q(x_*,y_*)-Z_0}{F^2}
        +\frac{ax_*+3by_*}{D}t+4At^2.                    \tag{2}
\]
The linear coefficient is odd by (1) since \(F=8D\).
The difference \(j(t)-j(u)\) equals \(t-u\) times an
odd integer. Thus for every \(e\ge0\) it permutes residues
modulo \(2^e\). For a prescribed \(s\bmod 2^e\), one
precision-doubling solve gives \(t_s\), starting modulo
two and using the odd derivative in (2). Use the sole
residue at \(e=0\). On each integer clip \([l,r]\) the
number of matching points is exactly
\[
       \left\lfloor\frac{r-t_s}{2^e}\right\rfloor
       -\left\lfloor\frac{l-1-t_s}{2^e}\right\rfloor .
\]
The first parameter is \(l+((t_s-l)\bmod 2^e)\) and
successive ones have step \(2^e\). This supplies ranks as
well as counts. A shortest vector with **even** quotient
makes every index on its row have the same parity.

## How much longer are the new directions?

Let \(\lambda\) be the sup minimum in the same lattice.
The first reduced Euclidean length lies in
\([\lambda,\sqrt2\lambda]\). The second is at most
\(2D/(\sqrt3\lambda)\) from the determinant and the
angle bound. Since \(\lambda^2\le D\), either member
has sup length \(V\le 3D/(2\lambda)\). The
[reciprocal minimum estimate](prime_norm_fan_mixed.md)
gives \(\mathbb E V<27\sqrt D\) over coarse pairs.
The row estimate there scales linearly in \(V\) after
the first row. In particular the **sum** of visits is
bounded by
\[
  2.5F+135\sqrt{X/F}<2^{110815964},\qquad X=2^{332192840}.
\]
There are fewer than \(M=2^{110815965}\) nonempty clips,
allowing two per row. This is an upper bound for the
whole exact scan. Even before the rows, it visits more
than \(2^{110560928}\) coarse pairs.

## Distribution of the identity of a clip

Fix any suffix, even one chosen after the rows are known.
For clip \(i\) let \(a_i\) be its length in integer points
and \(b_i\) its count after prescribing the suffix. Write
\(C_e=\sum b_i\). The count bounds hold for every suffix.
For the total variation bound require \(C_e>0\).
The permutation gives
\[
 \sum_i |b_i-2^{-e}a_i|<M,\quad
 |C_e-2^{-e}C|<M,\quad
 \left\|\frac{b_i}{C_e}-\frac{a_i}{C}\right\|_{\rm TV}
              <\frac{M2^e}{C} < 2^{e-254963}.              \tag{3}
\]
For the middle normalization in the triangle inequality
use \(b_i/(2^{-e}C)\), then divide the resulting sum
of absolute differences by two. This bounds the change
in the distribution of the full clip identity, including
the class, direction and row index, for a uniform point.
It also bounds the change in the probability of every
event determined by that identity.

At \(e\le254700\) the last bound is below \(2^{-263}\)
and \(C_e>1.115\,\lceil n/2^e\rceil\). At least
\(2^{110816228}\) distinct original candidate labels
satisfy the suffix at the endpoint. The wheel excludes
all primes through \(2^{21}\), so any label has at most
15,818,706 prime factors with multiplicity. Its number
of positive points is bounded by the divisor count,
at most \(2^{15818706}\). Thus more than
\(2^{94997522}\) distinct labels have at least one
point. The count and rank calculation applies
even at \(e=\lceil\log_2 n\rceil\) for an exact supplied
label. At that precision (3) provides no useful mass
guarantee and the global scan still costs all the pairs.

## Prime odds for selection by intervals

All labels are 31 modulo 96 and units at wheel primes.
Each prime has exactly one positive point by the
[norm count](quadratic_line_radius_strip_riesel.md).
For \(J\ge2\) consecutive labels in a batch, or consecutive
positions after prescribing a suffix, the step \(q\) has
precisely the prime support of \(m\). The residue is a
unit and \(q/\varphi(q)<29\). The
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
therefore gives fewer than \(58J/\log J\) primes.
Use an interval of length \(qJ\) ending at the last label.

* Any uniform label from a chosen interval of at least
  \(2^{110730966}\) labels has prime probability below
  .000000756. This covers every whole mixed batch at
  \(h=55705017\) or at the minimum spacing.
* At minimum spacing any interval of at least
  \(2^{110815980}\) consecutive original batch positions
  has more than \(1.115J\) points. Apply the same shell
  discrepancy estimate to that subinterval. A uniform
  point thus has prime probability below .000000678.
  After any fixed suffix through 254,700 bits, use
  \(C_e>1.115\,\lceil n/2^e\rceil\) and apply
  Brun–Titchmarsh to that progression. Its length exceeds
  the same threshold, giving the same cap.

These bounds hold even if the interval or suffix was
chosen using the counts. They apply to the uniform
draws specified here. Arbitrary ranking inside an
interval can change the distribution.

## Weighting and trimming the rows

Allow an arbitrary selection of clips after prescribing
\(e\) bits. Within each clip select any **one** subinterval
of its matching parameters in progression order. Assign
the clip any probability and draw uniformly within this
subinterval. Require that the resulting mass per point
is at most \(2^b/C_e\) for \(b\ge0\). For example the
uniform law on any such union retaining a fraction at
least \(2^{-b}\) satisfies this requirement.

The [split-prime sieve](prime_norm_sections_sieve.md)
applies on each subinterval with physical step
\(F2^e(a,4b)\). To check its hypotheses, put
\(p_0=4b x_*-a y_*\), constant on the row. The
common coordinate content divides \(D\) by the determinant,
so at every split prime outside the wheel the direction
is nonzero. For \(p_0=0\) the points are integer multiples
of the ordinary primitive vector parallel to \((a,4b)\).
Its norm is at most \(4A\), below the smallest original
label. Every point in the shell is then a multiple by
an integer of absolute value at least two and has
composite norm. For \(p_0\ne0\) the discriminant is
\(-48(F2^e)^2p_0^2\). The two-root, one-root and
identically zero cases in that sieve apply. For a row
with a point use it to bound \(|p_0|\le5V2^k\).
Since \(V\le3D/2<2^{110560928}\),
\[
 \log_2(A|p_0|)<3\cdot110560928+166096420+7<2^{29}.
\]
There are fewer than \(2^{24}\) prime divisors above
\(2^{32}\). Using that number in the explicit Mertens
estimate still keeps the total loss below 1.55.

At sieve level \(2^y\), sum the main terms with the
actual clip probabilities and the rounding errors
with the maximum mass per point. Since \(C_e>n/2^e\)
for the range here, the latter sum costs less than
\[
 \frac{M2^b}{C_e} 2^{2y}(1+y\log 2)^2
 \le 2^{2y-(254963-e-b)}(1+y\log 2)^2.
\]
The existing outward [price code](prime_norm_sections_price.py)
uses a further factor eight on that error. With
\(\mu_-=1.1157479383,\ L=\pi/(3\sqrt3)\), the main
term is bounded by
\(29\cdot1.55/(\mu_-(y\log2-1/L))\).

| Selection law | Sieve exponent | Prime cap | Primaries for half odds, lower | Years at the two prices, lower |
| --- | ---: | ---: | ---: | ---: |
| Uniform label in long interval | — | .000000756 | 916,862 | 107,546.25 / 130,046.50 |
| Uniform point in long interval or prescribed cohort | — | .000000678 | 1,022,341 | 119,918.71 / 145,007.47 |
| Weighted clips, \(e+b\le250000\) | 2,400 | .0243 | 29 | 3.72 / 4.46 |
| Weighted clips, \(e+b\le253900\) | 500 | .117 | 6 | 1.02 / 1.19 |

The check at \(e+b=0,\ y=126900\) gives .00046 by
the row sieve, superseded by the uniform point bound.
Each cap can be used conditionally on past failures if
the next draw obeys the same law. The probability of
at least one prime in \(r\) draws is then at most
\(1-(1-\text{cap})^r\), by successive conditioning.
The most permissive priced case gives at most 46.322%
in five primaries and 39.209% in four. These are upper
limits, with free choice of interval, cohort and rows.
They give no evidence of achieving those rates.

Use the [original proof prices](prime_norm_budget.md)
for a full primary on every draw and one independent
replay on success. Each path costs 553,315,605 squares
at .0066899224 projected T4 seconds each and
774,438,373 linear steps at zero or .001 seconds each.
Include 75 reserve days, two setup hours and 12 or 60
seconds for inputs. Long years use 365.25 days. Even
with perfect execution and free selection the one-year
limit allows five or four primaries. A cheaper preliminary
test that changes which labels reach a primary would
require a separate analysis.

## A necessary degree of concentration

Two refinements allow a wider class of selections.

First, for arbitrary individual point weights of at most
\(2^b/C_e\), multiply the uniform-point prime cap by
\(2^b\). This holds without a restriction on interval
structure. Up to \(e=254700,\ b=17\) the result is
below .089. At \(e=254963\) the count in (3) still gives
\(C_e>.115\lceil n/2^e\rceil\), using
\(M\le n/2^e\) and the lower mean 1.1157479383 with
the stated discrepancy. Brun–Titchmarsh and \(b=14\)
then give an upper below .109.

Second, fix any suffix with at least one point. Let
\(w_i(t)\) denote the actual probability assigned to
the successive matching points on clip \(i\), indexed
in progression order. Extend each sequence by zero and put
\[
       J=\sum_i\sum_t \max(0,w_i(t)-w_i(t-1)).
\]
Each indicator of a superlevel set \(w_i(t)>u\) is a
disjoint union of integer intervals. The integral over
\(u\ge0\) of their number, summed over the clips, is
exactly \(J\), by counting upward crossings. Apply the
row sieve to all those intervals and integrate. The main
term uses unit total mass. The new error bound is
\(J\,2^{2y}(1+y\log2)^2\). This argument includes any
fragmentation, with its cost measured by \(J\). For a
unimodal sequence per clip its contribution is its
maximum point weight.

In the Mertens estimate split at \(2^{29}\) instead of
\(2^{32}\). At most \(2^{29}/29\) prime divisors of
\(A|p_0|\) exceed the cutoff, so the loss is bounded by
\[
 \frac{29}{21}\,
 \frac{1+1/(2(29\log2)^2)}{1-1/(2(21\log2)^2)}
 \exp\!\left(2^{-21}+\frac{2^{29}}{29(2^{29}-1)}\right)
 <1.44 .
\]
With \(y=420,\ J\le 2^{-870}\) this yields
\[
 \Pr(\text{prime})<
 \frac{29\cdot1.44}{\mu_-(420\log2-1/L)}
          +2^{-30}(1+420\log2)^2 < .1294 .
\]
At the older loss 1.55 the same rounded cap holds
for \(y=452,\ J\le2^{-934}\). The stronger result
includes a uniform choice from any single contiguous
run of at least \(2^{870}\) matching points on any
one clip, or mixtures of such choices. For unimodal
weights with the given point cap the stronger bound
also follows from \(e+b\le254093\) since
\(J\le M2^b/C_e<2^{e+b-254963}\).

Under the full-primary calendar, five successive choices
satisfying this restriction, each conditional on the
previous failures, have discovery probability at most
\(1-.8706^5<.499859\). With four it is below .425521.
Thus to reach half odds a five-primary selector needs
a conditional distribution with \(J>2^{-870}\) somewhere
or a change to these test and calendar assumptions.
A larger \(J\) alone gives no lower bound on prime yield.


