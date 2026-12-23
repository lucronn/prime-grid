# How much can a choice of screening primes buy?

## Protocol before the parent checks · December 21, 2026

Start from the [uniform real norm records](gfn_theta_line_circle_plant.md)
on all ranks with the 25-bit wheel. The first 200,000
extra primes gave an advantage that disappeared on a
small shared inert extension. Test the proposed
uniform bounds from explicit prime counts in residue
classes. Use every real cutoff \(2^{25}\le Z\le2^{16384}\),
and compare three allowances on the same underlying
levels and with the same prime numerator.

* Allow any subset through Z versus direct screening
  through Z. Test a direct continuation to \(1.006Z\)
  and a shared inert continuation to \(1.013Z\).
* Give a direct prime and an individual split line
  one unit each. Allow all inert checks and removal of
  common content free for records. Try to prove a
  multiplier below 1.000263 even for arbitrarily
  located individual lines by pricing an excess line
  at the last direct prime and using weighted prefixes.
* Instead give both methods m extra primes, with both
  lines at a split prime. Try for a multiplier below
  1.036. In both count comparisons bound the mth
  direct prime by \(2^{16384}\).

Use small-product inclusion-exclusion on the actual
starts. Bound the truncation, the accumulated lattice
errors and the loss from common divisors. Include
arbitrarily large selected primes by estimating the
number of points on a single congruence, with no
credit for possibly lost prime levels. Check the
scalar inequalities with outward slack. On small
data enumerate the allowable line sets, check both
local orientations, the partial-sum comparison and
the finite-interval error, then transfer to a new
cutoff. Require a counterexample to treating one
line as a whole split prime. One low-priority CPU
thread, target under one second. This study prices
proof yield. Generation and sieve work still enter
the campaign separately.

## Result

For uniform records the direct prime yield per
accepted draw can be matched or exceeded throughout
the stated range. Extending the direct cutoff by
**0.6%** suffices. Alternatively, add the **same
inert primes** up to \(1.013Z\) to both lists.
These statements include free removal of common
content from the records. For equal numbers of
individual split lines and direct primes the
one-draw multiplier is below 1.000263. For equal
numbers of whole primes it is below 1.03584.
The distinction matters because each split prime
can remove two different lines.

Use the [same nW levels and mass \(\mu\)](gfn_theta_line_circle_plant.md#generating-the-point-first)
with zero prior exclusions. Divide the surviving
direct level count and record count by nW. Their
ratio in that order is the prime-rate multiplier
if any primes exist, because a prime contributes
one record and one level. A screen that also
discards some primes can only lower this upper
bound if its mass is still counted. The only
allowed paid tests here are divisibility checks
or the indicated norm-zero lines, selected before
the draw. Extra information about the coordinates
requires a different bound.

## Controlling all prefixes

Write \(Y=2^{25},\ t=\log Z,\ T=2^{43},\ s=\log T\)
with natural logarithms. Initially work with the ideal
survival products, normalized as in the
[finite screen](gfn_theta_line_circle_plant.md#extra-primes-on-identical-inputs).
For the full prefix \((Y,Z]\) the ordinary record
mass divided by direct mass is
\[
 R(Z)=\mu\prod_{Y<p\le Z}(1-\chi_8(p)/p).
\]
The following estimates also apply up to \(2^{32769}\).

Use Bennett, Martin, O'Bryant and Rechnitzer,
[Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8)
and [Theorem 1.2 and its table](https://arxiv.org/pdf/1802.00085#page=5).
For the sum of log primes in each reduced class mod
eight, the error about \(x/4\) is bounded by
\(2.072\sqrt x\) through \(10^{13}\), and by
\(.0005840x/\log x\) starting at 2,261,078,657.
On any interval \((u,v]\) the error in the sum of
reciprocals about the log-log integral, summed over
four classes with any signs, is at most
\[
 E_1(u)=\frac{24.864}{\sqrt u\log u}\quad (v\le T),
 \qquad
 E_2(\log u)=.002336\left(\frac1{\log u}
                +\frac3{2\log^2 u}\right)\quad(u\ge T).
\]
Apply partial summation with \(f(x)=1/(x\log x)\).
For a differentiable error envelope g the two
endpoints and the integral of \(g|f'|\) total
\(2g(u)f(u)+\int_u^v g'(x)f(x)\,dx\). Inserting
the two envelopes gives the displayed bounds. In
the signed character sum the main terms cancel.
The reciprocal series converges and the higher
prime powers in the log product have absolute tail
at most \(1/(\lfloor u\rfloor)\), using
\(\sum_{n>u}1/(n(n-1))\). Thus the Euler product
at one follows by taking the limit from the
absolutely convergent product above one, using
partial summation on the convergent signed series.

For \(Y\le Z<2Y\) start at the certified \(\mu\).
For \(Z\ge2Y\) use the Euler product tail, with the
[mean error](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
below \(2^{-5603500}\). Up to twice that error,
\[
 |\log R(Z)|\le
 \begin{cases}
 .000013397+E_1(Y)+1/(Y-1), &Z<2Y,\\
 E_1(Z)+E_2(s)+1/(Z-1), &2Y\le Z<T,\\
 E_2(t)+1/(Z-1), &Z\ge T.
 \end{cases}
\]
The largest bound is below .000261130. To bound
the product with t in the middle range, maximize
the convex \(24.864 e^{-t/2}+tE_2(s)\) at an
endpoint and bound \(t/(e^t-1)\) at the left
endpoint. In the first range use \(t\le\log(2Y)\).
The last scaled bound decreases. Even adding
\(2/(Z-1)\) to the unscaled error for common
content and the much smaller finite errors below,
\[
 \boxed{|\log R_{\rm actual}(Z)|<.000262,\qquad
 t|\log R_{\rm actual}(Z)|<.00471.}
\]
Here the actual ratio can use either all records
or just primitive records.

## Why the products apply on this finite supply

Take any set of primes up to \(2^{32769}\) above
Y. A direct exclusion has probability \(1/p\) over
a full period. At a split prime the invertible
change to \(x\pm\sqrt2 y\) over the residue field
gives survival \((1-1/p)^j\) for \(j=0,1,2\)
distinct lines. An inert prime loses one pair
in \(p^2\). Let \(h_p\) be the excluded fraction.
By the reciprocal bounds
\[
 \sum h_p\le2\sum_{Y<p\le2^{32769}}1/p
 \le 2(\log(32769/25)+E_1(Y)+E_2(s))<15.
\]

Use the two Bonferroni truncations of orders 159 and
160. For a set of at most 160 primes the product d
has at most \(160\cdot32769=5243040\) bits in its
logarithmic bound. Allow another 512 bits for a
separate common divisor. At each rank, with step L,
\(Ld<2^{166096404}\) even with those extra bits.
The [translated lattice error](gfn_theta_line_circle_plant.md#extra-primes-on-identical-inputs)
gives relative error below \(2^{-350000}\) on any
intersection, since \(36Xd/(W-1)\) is that small
for \(X=2^{166096418},\ W>2^{171789859}\).
The direct error \(d/W\) is smaller. Sum errors by
their **masses**, bounded in total by
\(\prod(1+h_p)\le e^{15}\). The ideal truncations
differ by at most \(15^{160}/160!<2^{-300}\).
The survival error is below \(2^{-299}\). Every
ideal survival is above
\(\exp(-15/(1-2/Y))>2^{-24}\), so taking ratios
and logs costs less than \(2^{-270}\) in absolute
log error.

For a possible common prime divisor \(q\le2^{512}\)
of x and y, either a selected test at q has already
removed the origin or the extra condition has
density \(1/q^2\) independently of all other primes
in the product. Apply the same two truncations with
this condition attached to every term. Both the
lattice error and the ideal truncation width then
carry its factor \(1/q^2\). For larger common
divisors use the [content bound](gfn_theta_line_circle_plant.md#removing-common-content)
starting at \(2^{512}\) before screening, then
divide by the survival lower bound. This contributes
less than \(2^{-480}\) of the survivors. After a
full prefix only \(q>Z\) can remain. The union
bound costs at most \(1/\lfloor Z\rfloor\) plus
the preceding tiny errors, or less than \(2/(Z-1)\)
in log mass plus \(2^{-260}\). For arbitrary
menus use \(Z=Y\). Removing common content also
rejects every inert divisor, at any size.

In the count comparisons allow up to \(2^{16386}\)
paid lines even beyond the product range. At such
a prime a single line imposes one x residue per y.
On each original class modulo L, count x with step
pL and y with step L. The same row and monotone
integral argument gives area divided by \(pL^2\)
with absolute error below \(3X/L\), even when p
exceeds the box width. Its relative frequency in
all records is at most \(1/p+40X/(W-1)\).
The union over the paid lines with \(p>2^{32769}\)
therefore removes less than \(2^{-16000}\) of the
original records. This also controls the loss upon
division by the preceding survival bound.

## Extending the direct cutoff

Fix \(Y\le Z\le 2^{16384}\). Among all subsets
through Z the full screen retains the fewest
records, and no prime label can be dropped at these
sizes. For \(\alpha=1.006\), the direct log mass
removed in \((Z,\alpha Z]\) is at least the sum
of reciprocal primes there. The increase of
\(\theta\) on the interval is at least
\((.006-.000717)Z\). For \(Z<2^{39}\) use the
modulus-one \(2.072\sqrt x\) bound through
\(10^{12}\) at both endpoints. Otherwise add the
two mod-three errors \(.0004015 x/\log x\),
applicable above 7,932,309,757. The weighted loss
is at least
\[
 \frac{(.006-.000717)Z}{\alpha Z\log(\alpha Z)}
 >\frac{.00524}{t}>\frac{.00471}{t}.
\]
Thus direct sampling wins in prime probability per
accepted draw even against the best subset and free
common-content removal.

For a shared inert extension take \(\alpha=1.013\).
The two inert classes give a log-prime sum at least
\((.0065-.00144)Z\), by the mod-eight bounds,
switching at \(2^{42}\). Each extra inert prime
increases the ordinary record/direct mass ratio
by \(1+1/p\). For primitive records the factor is
\(1/(1-1/p)\), even larger. Using
\(\log(1+1/p)\ge1/(p+1)\) gives a log increase
above \(.00499/t\). Both extensions clear the
worst bound by more than \(2^{-26}\) in log mass.
The finite errors fit inside this margin.

## Pricing individual lines

Give direct sampling the first m primes above Y,
ending at w. Here allow \(w\le2^{16386}\). Compare
any m distinct split lines at arbitrary primes,
granting primitive records for free. Since inert
conditions are automatic for primitive records,
first price just the selected lines, then remove
common content. Write \(a(p)=-\log(1-1/p)\).
Each chosen line at p removes log mass \(a(p)\)
in the ideal product. Price each at \(a(w)\) and
add all positive excesses at both lines of every
split prime up through w. Subtracting the direct
log removals bounds the excess by
\[
 \sum_{Y<p\le w}\chi_8(p)(a(p)-a(w)).
\]
The factor \(1-a(w)/a(p)\) decreases from at most
one to zero. Thus the last sum is a convex
combination of signed prefix sums including the
empty sum, by taking successive differences of
these weights. Every prefix satisfies
\[
 \sum_{Y<p\le v}\chi_8(p)a(p)
   =\log\mu-\log R(v)
       +\sum_{\substack{Y<p\le v\\\chi_8(p)=-1}}\log(1-1/p^2)
   \le\log\mu+.000262 .
\]
The cost \(-\log\mu\) of the initial record weighting
cancels from the upper bound. Including common
content and finite errors, the log prime multiplier
is below \(.000262+2/(Y-1)+10^{-30}\), hence the
multiplier is below **1.000263**. For \(m=0\) the
initial \(\mu\) and content bounds suffice.

This proof also covers adaptive membership queries
when each reply says only whether the given line
is hit and the lines use primes below every level.
Fix the coins and follow negative replies. All prime
records follow that path. Keeping the negative path
retains the population used above, and positives
can only add composites. Dropping the negative path
contributes zero primes. Use the same path rule
across ranks or retain each rank's negative path
when applying the common prime numerator argument.

## Pricing whole primes

Give the record rule both lines of every split
prime chosen. The preceding comparison now uses
the first \(2m\) direct primes. For \(m\ge1\)
let \(w\le2^{16384}\) be the mth direct prime and
\(V=2.1w-Y\). There are at least \(2m\) primes in
\((Y,V]\). Indeed \(|\theta(x)-x|\le.0004x\) for
\(x\ge Y\) by the same mod-one and mod-three
estimates including the single prime three.
Partial summation bounds the error in the count
on \((Y,u]\) by
\[
 .0004\left(\int_Y^u\frac{dx}{\log x}+
                       \frac{2Y}{\log Y}\right).
\]
On \([1.1Y,V]\) substitute \(x=2.1v-Y\). The
lower coefficient \(.9996\cdot2.1/(1+\log(2.1)/\log Y)\)
exceeds \(2.0008\). The spare segment \([Y,1.1Y]\)
has lower integral after the .9996 factor above
\(.0024Y/\log Y\), covering both endpoint errors.

For \(u=\log(w/Y)\ge0\), the tangent to the concave
\(\log(2.1-e^{-u})\) at \(u=\log14\) gives upper
bound \(.61441+.03522u\). Therefore
\(\log V/\log w<1.0355\). With
\(h=\log(\log V/\log w)\), partial summation of
the same theta bound gives
\[
 \sum_{w<p\le V}a(p)
    \le h+.0004(h+2/\log w)+1/(w-1).
\]
Multiply the individual-line bound by the cost
of this direct extension, using its unrounded
log bound. The result is less than
\[
 1.0355\exp\left(.000262+3/(Y-1)+10^{-30}
                    +.0004(.0355+2/\log Y)\right)<1.03584 .
\]
The cardinality comparison grants every split
prime two opportunities to reject an input.

## Controls and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantbands.py
~~~

The [replay](gfn_theta_line_circle_plantbands.py)
checks the scalar margins with 60-digit arithmetic
and the truncation by integer comparison. Across
cutoffs 7, 13, 31 and 59 it exhausts all 16,384
subsets of twelve split lines per cutoff in total.
Each of the 24 local tests distinguishes one from
two lines. On 177 menus the chosen lines remove
more mass than the direct prefix. All respect the
signed prefix ceiling. The single-line lattice
estimate holds on 10,578 translated classes with
both signs at 17, 97 and 10,007. An independent
check of 8,144 whole-prime subsets found 2,508
beating the first m record primes, illustrating
why the arbitrary subset bound is needed.

These are bounds on prime yield before generation,
extension and screening work. No prefix of the
theoretical size was enumerated. The bounds grant
the record filter free primitive testing and permit
all menu choices in their stated range. Timing a
direct extension, two congruence lines or a CRT
draw requires separate accounting. No elapsed
saving enters the [campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
