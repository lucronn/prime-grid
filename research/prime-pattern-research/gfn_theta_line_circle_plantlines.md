# One coordinate fixed before drawing a real norm record

## Protocol before the arithmetic replay · December 21, 2026

The [two-dimensional cell bound](gfn_theta_line_circle_plantcells.md)
leaves open selecting an entire lift of one coordinate.
Allow any integer affine line inside one rank, including
constant x or y, with all its consecutive parameter values
eligible. The line can depend on every label. Draw
uniformly on the segment or after removal of all common
content, choosing a fresh segment after each failure.

Predict an upper prime fraction below \(1-1/\sqrt2\)
for every segment with at least \(2^{384}\) terms.
At the existing deterministic proof tariff the year
allows at most two attempts with a 75-day reserve
and one replay. Price longer segments with the same
method. Count coinciding roots, missing slopes, fixed
divisors, constant-coordinate cases and radial segments.
Use the combined bit budget of the step norm and twice
the determinant. Bound the harmonic sum on ideals
including the constant term. A coarse negative
constant projected an obstruction only for segments
above 440 bits.

Require complete small checks of the local cases, the
forced common step divisor and the prime upper bound
on small line segments with trial-division labels.
Check primitive conditioning on the same segments.
Use two wheels and hold out the latter. Show failures
of counting two roots at every split prime and of
ignoring repeated congruences. Reject the bound on a
single counterexample. Use no learned selector, raw
target candidate, GPU or cloud. Aim for less than one
low-priority M4 CPU second.

## What choosing the line can achieve

On the [uniform record supply](gfn_theta_line_circle_plant.md#generating-the-point-first)
fix any one rank. Select integers a, b, c, d with
\((c,d)\ne(0,0)\). For **every** \(0\le j<T\) require
\[
 (x_j,y_j)=(a,b)+j(c,d),\qquad 0<2y_j<x_j,\qquad
 f(j)=x_j^2-2y_j^2\in\{N_0,N_0+L,\ldots,N_0+(W-1)L\}.
\]
Here \(L=6\cdot2^{112000000}Pk,\ k=1+3i,\ i<2^{23}\),
and P uses the primes from five through \(Y=2^{25}\).
This includes both possible fixed-coordinate choices,
arbitrary spacing and a line selected with knowledge
of all the prime labels. Give common-content removal
at zero cost. Within a nonempty selection make a
fresh uniform draw. A prime level occurs once by
the real unit interval.

For \(T\ge 2^h,\ h\ge384\) an integer, set
\(z=\lfloor(h-8)/2\rfloor\). The probability that
the draw has prime norm is below
\[
 \boxed{\frac{1+1/256}
 {.0224\cdot .808\cdot .99998\cdot(z+1.5)}} .             \tag{1}
\]
The same bound holds at each step when the chosen
line changes after every failure. It requires no
prime density model. If the right side is p, at
least \((1-p)^r\) of runs fail in r attempts by
conditioning on the full history. The following
prices grant free line selection and generation.

| h | Probability of success in two draws, upper | Necessary draws for 50% | Necessary T4-years at current tariff |
| ---: | ---: | ---: | ---: |
| 384 | .499737 | 3 | 1.142144 |
| 2,048 | .105653 | 13 | 3.484159 |
| 100,000 | .002218 | 625 | 146.815424 |
| 1,000,000 | .000222 | 6,248 | 1,463.729973 |
| 5,600,000 | .000040 | 34,990 | 8,195.147007 |

The [generic price](gfn_theta_line_circle_cofactor.md)
charges 7,390,834.534344016 seconds for each deterministic
base-three test, the same again for one independent
replay, and 75 days of preparation and reserves. A year
then fits two attempts. The timing conclusion requires
this tariff. The probability ceiling applies to uniform
draws within the segment. A more selective rule inside
a segment or a shorter segment needs separate analysis.

## Missing roots and common content share a budget

Put \(s=c^2-2d^2,\ R=ac-2bd,\ \Delta=ad-bc\).
If \(\Delta=0\), the points are distinct positive
integer multiples of a common primitive vector in
the cone. Their norms have relative spread below
\(2^{-26}\). A multiplier of one and a multiplier
of at least two cannot coexist, so all have common
content and there is no prime. Otherwise \(s\Delta\ne0\).

The first three terms give \(L\mid 2s\) and
\(L\mid2R+s\). At each odd prime dividing L,
both s and R vanish modulo that prime. The base
norm is a unit there, so
\[
 (a^2-2b^2)s-R^2=-2\Delta^2
\]
forces \(\Delta=0\) in the residue field.
The two equations \(R=\Delta=0\) have determinant
\(a^2-2b^2\), so both c and d vanish there. At two,
\(v_2(s)=\min(2v_2(c),1+2v_2(d))\ge112000000\),
with valuation infinity at zero. Therefore
\(g=2^{56000000}P\) divides both c and d.
The [exact bit length of P](gfn_theta_line_circle_splitwheel.md#the-matched-populations)
gives \(g>2^{104402917}\).

Write \(X=2^{166096418}\). The cone gives
\(x<\sqrt2 X,\ y<X/\sqrt2\). Differences of the
two endpoints bound \(|c|<\sqrt2 X/(T-1)\) and
\(|d|<X/(\sqrt2(T-1))\). Hence \(|s|,|\Delta|<2X^2\)
and \(|s|<N_0\). In particular any prime dividing
every value of f is smaller than those values, as
it divides \(2s\). Such a segment has no prime.

For a split \(p>Y\) take the two linear factors
\(x_j\pm\sqrt2 y_j\) in the field. Write \(r_p\)
for the number of distinct roots in j. For any
\(p>Y\) let \(b_p=1\) when a residue of j has
\(x_j=y_j=0\bmod p\), and zero otherwise. After
excluding fixed divisors there is at most one
such residue and \(b_p=1\) implies \(p\mid\Delta\).

* When \(p\mid c,d\) the two split factors are
  constant units. The loss of both roots is paid
  by \(p^2\mid s\). There is no common residue.
* At a split prime with a nonzero step modulo p and
  \(p\mid s\), one factor has zero slope and must
  be a unit. The other has one root, and \(b_p=0\).
* With both slopes nonzero the roots coincide
  precisely at a common zero. One lost root and
  one common residue are both paid by \(p^2\mid\Delta^2\).
* At an inert prime only the common residue needs
  to be charged.

Consequently, setting
\(m_p=b_p+{\bf1}_{\chi_8(p)=1}(2-r_p)\), we have
\[
 0\le m_p\le2,\qquad
 \prod_{p>Y}p^{m_p}\ \mid\ |s\Delta^2|/g^4
          <2^{578966843}.                                  \tag{2}
\]
The power of g divides the integer in the numerator
and has no prime above Y.

Take \(U=235000000\). The [explicit bounds for the
prime sum](gfn_theta_line_circle_plantbands.md#pricing-whole-primes)
give \(2(\theta(U)-\theta(Y))\ge
2(U-Y-.0004(U+Y))>578966843\log2\).
In the two-copy list of increasing primes above Y,
the prefix ending at U therefore exceeds the entire
bit budget. Replacing each term in (2) by its
ordered counterpart in this list only decreases
the survival product. With \(v=\log(\log U/\log Y)\),
\[
 \prod_{p>Y}(1-1/p)^{m_p}
 \ge\prod_{Y<p\le U}(1-1/p)^2
 \ge \exp(-2[v+.0004(v+2/\log Y)+1/(Y-1)])>.808 .
\]

To count primitive points separately let
\(B=\prod(1-1/p)^{b_p}\). The number of primes
with \(b_p=1\) is at most
\(332192837/25<2^{24}\), by the determinant.
Their reciprocal sum is below .4. Bonferroni
through order nine bounds the actual surviving
fraction from below by
\[
 B-.4^{10}/10!-2^{216}/T > B(1-10^{-9}).
\]
Indeed each intersection specifies one residue
by CRT, and fewer than \(2^{216}\) subsets are
used. Here \(B\ge1-.4\). This count allows several
common primes on the same point.

## Harmonic sum with a positive constant

Let \(A(n)=\sum_{d\mid n}\chi_8(d)\) count integral
ideals of norm n in \(\mathbb Z[\sqrt2]\) and write
\(\ell=L(1,\chi_8)\). For \(D=2^z,\ z\ge188\),
\[
 \sum_{n\le D}\frac{A(n)}n
 =\sum_{d\le D}\frac{\chi_8(d)}d H_{\lfloor D/d\rfloor}
 =\ell(\log D+\gamma)+L'(1,\chi_8)+E,\qquad
 |E|\le12(1+\log D)/\sqrt D .
\]
To verify the error, cut at \(\sqrt D\). In the
first part replace the harmonic number by
\(\log(D/d)+\gamma\) at cost at most \(2d/D\)
per term before its \(1/d\) weight. In the second
part \(H_{\lfloor D/d\rfloor}/d\) is decreasing.
Every interval sum of the character is bounded by
two, so the tail costs at most
\(2(1+\log D)/\sqrt D\). Extending the main terms
to infinity uses the decreasing weights \(1/d\)
and \((\log d)/d\) beyond the cutoff and the same
partial-sum bound.

Now \(\gamma\ge H_{64}-\log65>.56\). The first
127 terms of \(-\sum\chi_8(d)\log(d)/d\), minus
\(2\log(128)/128\) for the tail, exceed .31.
As \(.623<\ell<.624\) and \(|E|<.001\), the
harmonic sum is above \(\ell(\log2)(z+1.5)\).
The positive constant permits the shorter segment
threshold in (1).

## Large sieve over the parameter

Apply the [additive large sieve](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots)
to the prime indices j with spacings at least
\(D^{-2}\) between reduced fractions of denominator
at most D. Here D lies below every candidate because
the points are distinct and the cone bounds the
coordinate ranges. Each split prime above Y through
D forbids \(r_p\) residues. The zero-mean local
function argument works with this number separately
at each prime. Thus the prime count is at most
\[
 \frac{T-1+D^2}{G},\qquad
 G=\sum_{d\le D}^{*}\prod_{p\mid d}\frac{r_p}{p-r_p},
\]
over squarefree products of these split primes.

In the ideal harmonic sum keep only the \(r_p\)
orientations at split primes above Y. Group the
remaining ideals by the radical of their rational
norm. For one or two orientations at p, summing
all positive powers costs at most
\((1-1/p)^{-r_p}-1\le r_p/(p-r_p)\).
The retained harmonic sum is therefore at most G.
Conversely, stripping the removed ideal primes and
bounding all their powers by infinite geometric
series gives a lower bound on the retained sum.
The loss at primes through Y, multiplied by
\(\ell\log2\), is above \(.0224\cdot.999986\)
by the [two wheel products](gfn_theta_line_circle_plantcells.md#finite-lower-bound-on-g).
Above Y the omitted inert ideals contribute
\(\prod_{\chi_8(p)=-1,\ p>Y}(1-1/p^2)>1-1/Y\).
The omitted split orientations contribute
\(\prod_{\chi_8(p)=1,\ p>Y}(1-1/p)^{2-r_p}\).
After multiplying by the primitive denominator B,
the last product becomes exactly the product in
(2). Combining the bounds and \(D^2/T\le1/256\)
proves (1) for primitive draws. Ordinary draws
have the same prime numerator and a larger or
equal denominator.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantlines.py
~~~

The [checker](gfn_theta_line_circle_plantlines.py)
enumerated all base and direction residues at
3, 5, 7 and 17. It saw 9,208 lost slopes, 4,604
coincident cases, 292 constant split cases and
676 fixed divisors. The forced step check passed
230 three-term cases. Two terms alone allowed 988
violations. Separate fixtures include a radial row
in a narrow band, a fixed common divisor and a
fixed split divisor on primitive points.

On 32 short rows at steps 48 and 480, the 2,464
incidences gave 447 prime labels by trial division,
162 common-content points and five excess marks
from repeated hits. These toys use the congruence
and cone but a wider level range. Direct survivor
counts passed the finite large sieve at three
cutoffs per row. The replay also checks the ideal
harmonic convolution and all scalar margins. The
price comparison counts the same proof and replay
on every arm. No physical tests, training, GPU
or cloud work. The two M4 runs used .74 CPU /
.84 elapsed seconds in total, peak 22,249,472 bytes.

## Additional screen protocol after the line replay

A competitive user of the line would first eliminate
other known composites. Give the selector any
\(2^b\) further rational primes for free, with
integer \(25\le b\le512\), chosen separately for
each line. Allow either or both zero lines at split
primes. Test whether \(h\ge16(b+8)\) still rules
out success at 50% in two draws. This includes
\(2^{80}\) arbitrary primes on a \(2^{1408}\)-term
segment. Combine the common-content residue with the
extra exclusions before applying Bonferroni through
order 15. Compare to direct survivor counts on all
menus of short lists with both kinds of prime,
including cases of identical content and divisibility
marks. Extend the M4 budget by half a second.

### Uniform bound after all those screens

Let \(M\le 2^b\) be the number of additional primes,
\(25\le b\le512\) integral and \(h\ge16(b+8)\).
Menus are fixed before the fresh draw on a line.
Where only some of the tests are desired, the
numerator is at most the original prime count and
the denominator is at least the count after all
chosen tests and common-content removal. Even if
some oversized test primes coincide with candidate
levels, both inequalities still hold.

At inert primes the common-content residue already
catches all norm zeros. At a split prime combine
the common residue with the desired zero lines.
There are at most two forbidden residues. Write
\(u_p\) for the resulting number at a prime p,
including the common-content conditions outside
the menu. The sum of \(u_p/p\) is bounded by the
previous .4 plus at most
\[
  \sum_{\substack{Y<p\le2^{b+8}\\\chi_8(p)=1}}\frac2p
       +2^{b+1}/2^{b+8}
 \le \log((b+8)/25)+E_1(Y)+E_2(43\log2)+1/128 .
\]
Use the [four-class error bound](gfn_theta_line_circle_plantbands.md#controlling-all-prefixes)
with weight two on the two split classes, splitting
at \(2^{43}\) if needed. The error term depends
on the sum of absolute coefficients, four here.
For the sum of \(-\log(1-2/p)\) over the chosen
split primes, the same estimate without .4 applies
with an extra \(4/(Y-2)\) by summing the quadratic
tail over all integers. The errors including the
\(1/128\) term total less than .0082.

The forbidden mass sum is below 3.45. Over a complete
period, survival is at least
\(B\cdot25e^{-.0082}/(b+8)\), since multiplying
a common-content survival factor by \(1-2/p\) can
only undercount the true survival at a selected split
prime. Up to order 15 every intersection indexed by
j primes has at most \(2^j\) residue classes. There
are fewer than \(2^b+2^{24}\) relevant primes.
Thus the empirical lower bound differs from the
product by at most
\[
 3.45^{16}/16!+2^{15(b+2)}/T<.000020 .
\]
Indeed the latter numerator bounds the sum of
class counts by expanding \((1+2(2^b+2^{24}))^{15}\).
This also covers primes larger than the segment.

With \(B>.6\), the retained fraction exceeds
\(.991B\cdot25/(b+8)\). Use this bound instead of
\(B(1-10^{-9})\) in (1). Conservatively multiply
the right side of (1) by \((b+8)/(.991\cdot25)\).
At \(h=16(b+8)\) the inverse exceeds 3.53 for all
488 values of b. At \(b=80,\ h=1408\) two draws
succeed with probability below .482832 even with
these free filters. The conclusion also applies
to every longer segment.

The [extended checker](gfn_theta_line_circle_plantlines.py)
verified all 488 thresholds and the local union
on 384 menus over three small lines. One coincident
residue needed merging. This replay included the
previous controls and used .39 CPU / .44 elapsed
seconds, peak 22,380,544 bytes. There is no measured
improvement in the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

### Allowing dependence between the two proposals

Suppose each marginal law is a mixture of the
specified uniform draws, but their joint law may
couple them arbitrarily. Use the union bound instead
of multiplying failure probabilities. At \(h=450\)
with no extra menu the inverse in (1) is above
4.01132, so the probability of either prime is
below .499. With the extra menu increase the
threshold to \(h=18(b+8)+4\). This changes
\(z+1.5\) from \(8(b+8)-2.5\) to \(9(b+8)-.5\).
The same .499 ceiling holds at all 488 menu sizes.
This includes proposals drawn without replacement
from one fixed screened line. A rule that changes
the marginal law using additional labels inside
the line requires a separate argument. The final
replay took .36 CPU / .39 elapsed seconds, peak
22,691,840 bytes. Independent review checked the
local charge, the shared-residue product and the
finite truncation margins.
