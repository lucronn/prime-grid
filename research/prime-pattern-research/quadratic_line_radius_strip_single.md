# A parity search with one coefficient per reply

## Design and controls · 2026-12-18

Use the [direct signed population](quadratic_line_radius_strip_direct.md)
and the same .87 lower mean assumption. Test a
one-dimensional plan, then deliberately repeat
parts of the true quadratic addresses using
rectangles. The earlier [address bound](quadratic_line_radius_strip_windows.md)
applies to a different distribution. A successful
plan needs half odds across the whole allowed
density interval, including sampling, composites
and exterior charges, with at most 23 binary
answers. A timing claim also requires acquiring
the coefficients and finishing the proof.

* At stage \(j\) use \(2^{23-j}\) slots in an
  independent group. On the original signed strip
  take two translates of one progression at stage
  one, then plain progressions. Test six and seven
  stages against 23 ordinary progressions. Check
  the reflection-symmetric conic obstruction to
  using stationarity and pairwise information alone.
* On a new signed strip cut each index into a low
  residue modulo \(2^{41146380}\) and a high
  quotient modulo an odd rough \(H\). Each rectangle
  samples their independent arithmetic progressions,
  with odd low step and unrestricted high step.
  Use balanced dyadic sides, longer side low.
  Try two translates on the first question and
  one thereafter at seven and eight stages. Try
  4, 2, 2, 1, 1 translates with five stages.
  Share both strides within each stage. Require
  a single product coefficient with a short sum
  of translates, including throughout descent.
  Check the conditional upper sieves. Bound ranks
  at both ends and at the central cut.
* For the probabilities use rational endpoints
  and certified interval minima. For arithmetic
  take every binary flag table on four
  low residues and three high residues (three
  rows with four bits, sampled two by two).
  Check the ordered pair laws and odd bound on
  all 4,096 supports. Test direct enumeration
  against the coefficients on actual signed
  markers at \(a=9,11,13\) with original odd
  periods 37, 53 and 101, and rectangular
  periods \(8\cdot5,8\cdot7,16\cdot7\).
  Use seed 231504, \(L=1\), and widths
  16, 8, 4, 2, 1. Check zero and repeated
  strides, sign collisions, cancellation, all
  descent branches on singleton supports, and
  failure of treating the low wrap as a carry.
  Test both address ends and the central cut on
  larger synthetic addresses. Use one low-priority
  offline process, with no production powers.

## One-dimensional sampling

Use \(X=2^{166096417},A=X-1\) and the 755,450-bit
wheel \(L\) with \(Y=A/(L\sqrt X)\). The prime flag
requires an odd argument \(|y|<(1-2^{-27})Y\) and
primality of \(N_y=A^2-XL^2y^2\). The marker is
\([q^{N_y}]\Delta^{17}\) modulo two for positive
labels, zero outside. The [source equality](quadratic_line_radius_euler_sources.md)
also permits \(\Delta^9\) at these labels. Each
core prime is marked. There are more than
\(2^{82292757}\) distinct positive-argument core
labels with at least 100 million digits. Keep
the original wheel alone for both plans here.

First take the [original odd period](quadratic_line_radius_strip_direct.md)
and its signed tape \(C(Z)\). In the first group
use two length-\(2^{21}\) progressions with one
shared uniform step \(b\) and independent uniform
starts \(a,a+c\). In every subsequent group take
one fresh ordinary progression. The first query is
\[
 [Z^a] C(Z)(1+Z^{-c})G_{2^{21}}(Z^{-b}),
 \qquad G_n(w)=\sum_{i=0}^{n-1}w^i,\quad Z^Q=1.
\]
A single progression omits the translate factor.
At the first odd answer, ask for the first half,
retain the odd half and repeat. Each restriction
fixes one binary digit and leaves the other factors
intact. A group of size \(2^{23-j}\) in position
\(j\) therefore takes at most 23 answers including
all earlier misses. If all initial answers are zero
the trial fails. Each draw uses the full law including
repeats, zero steps, both signs and edge cases.

Let \(x\) be the signed core prime fraction. On the
assumed lower mean of .87 primes per \(2^{23}\)
positive odd core arguments, the [same bounds](quadratic_line_radius_strip_slide.md)
hold for the odd and even periods here,
\[
 (1-2^{-27})\frac{.87}{2^{23}}-2^{-100}
 \le x\le8.67\cdot10^{-7}.
\]
In each length-\(n\) progression put \(\mu=nx\).
Since all nonzero index differences are units,
the flag count \(K\) has factorial second moment
\(n(n-1)x^2\). The inequality
\([K\text{ odd}]\ge K-K(K-1)\) gives the lower
bound \(\mu(1-(n-1)x)_+\) for one progression.

### Why sharing the step still helps

Conditional on the step, let \(g\) be the chance of
odd parity at a uniform start. Always \(g\le\mu\)
by the union bound, even when \(b=0\). Two independent
starts give odd parity with chance \(2g(1-g)\).
Thus \(2(1-\mu)_+\mathbb E g\) is a valid lower
bound. No assumption of independent prime locations
is needed. A single extra uniform offset on the
first group brings the charged seven-group bound
to **.502071896893**. An independent prime-researcher
using relaxed pair counts obtained .502071847751.

The low endpoint gives .498690419142 with six
groups. Using only the ordinary progression pair
bound for all 23 groups there gives .491977593778
before losses. A prime-researcher's exact example
explains why equal-gap translations and pair laws
alone give little room to improve this last bound.
In \(\mathbb F_q^2,\ q=9642049\) prime, mark
\(uv=1\) and take a uniform affine line with an
unrestricted step. The population is centrally
symmetric with density \(p=(q-1)/q^2\) in the
specified interval. Every nonconstant line meets
the marks at most twice, giving equality in the
pointwise bound. A constant marked line has chance
\(p/q^2\). For any even width \(n\le2^{22}\) the
true odd probability is exactly
\[
 np-n(n-1)p^2+n(n-2)p/q^2 .
\]
Use \(p\) at width one. All 23 independent groups
then give .491978238245 before charges. This is a
counterexample in the abstract affine model. The
cyclic prime tape has additional structure.

## A rectangle of actual argument digits

Take \(s=41146380,\ R=2^s\), the first
\(H>Y/R\) congruent to one modulo the primorial
through \(2^{22}\), and \(Q=RH\). Then
\[
 2^{41146378}<H<2^{41146380},\qquad
 0<Q-Y\le 2^{s+8388608}.
\]
The upper bound uses \(Y<2^{82292759.5}\) and
the primorial estimate in the [strip proof](quadratic_line_radius_strip.md).
Use \(0\le r<R,\ 0\le t<H\) with
\(y=2(r+Rt)+1-Q\). Since \(Q\) is even, these
are exactly the \(Q\) signed odd representatives.
Uniform single positions give the same core mass,
exterior and composite bounds as above, with the
negligible rounding allowance. All upper sieve
steps on \(r\) or \(t\) are powers of two.

For a progression of length at least \(2^J\)
along one axis fix the other digit. Use
\(v=\lfloor J/2\rfloor-330\) with the [one-slope sieve](quadratic_line_radius_moments.md)
at level \(2^v\). Mark nothing outside the core
and bound the square majorant over the whole axis.
The active odd primes see the original two roots.
The endpoint is at most \(2^{2v-J}(1+v\log 2)^2
<2^{-600}\). Hence either conditional fraction
is at most
\[
 \frac{7.696031554}{.31161166\,(v-20)\,.693147}
       +2^{-600}<1.732\cdot10^{-6}
                  <U=2\cdot10^{-6}.
\]
The bounds at \(J=41146378,41146380\) agree with
an independent prime-researcher's calculation.

Take a power-of-two number \(c\) of translates.
For one translate of width \(m\) and height \(l\)
use independent starts \((a,d)\) and shared steps
\(b\) uniform odd modulo \(R\), \(e\) uniform
modulo \(H\). Take
\[
            r_i=a+bi\bmod R,\quad t_j=d+ej\bmod H,
       \qquad 0\le i<m,\quad 0\le j<l .
\]
Each start is an independent uniform pair. Choose
\(ml=2^{23-j_0}/c\) at stage \(j_0\), with \(m=l\)
or \(m=2l\). High sites at distinct indices are
pairwise independent by roughness of \(H\).

For the low sites choose an ordered pair of
different indices uniformly in the progression.
Their difference has each valuation \(v<\log_2m\)
with probability proportional to \(m^2/2^{v+1}\).
An odd stride distributes it uniformly over all
residues of that valuation. The first site is
uniform independently. Hence the pair is uniform
conditional on distinct residues modulo \(m\).
For any common nonnegative function of the low
site, the mean product under this law is at most
the square of its average. Indeed removing the
equal-residue pairs removes the average of the
squares of the class means, at least the square
of the global mean. This calculation averages over
the ordered pairs, which suffices for the moment.

Write \(\mu=mlx\). For distinct indices on both
axes the joint mean averaged over those pairs is
at most \(x^2\), by applying the low-site result
to the conditional mean over the high digit. With
one index shared the bound is \(Ux\), by fixing
the shared digit first and using its conditional
ceiling. Consequently for one rectangle
\[
 \mathbb E K(K-1)\le\mu[(m-1)(l-1)x+(m+l-2)U],
 \qquad D=1-(m-1)(l-1)x-(m+l-2)U .
\]
This yields \(\mathbb E g\ge\mu D_+\) with both
steps fixed inside the definition of \(g\).
Conditional independent starts give odd probability
\(f_c(g)=(1-(1-2g)^c)/2\). For even \(c\) this
is concave on \([0,1]\), so on \(0\le g\le\mu\le1\)
its chord gives \(\mathbb E f_c(g)\ge f_c(\mu)D_+\).
Use zero when \(\mu>1\) for multiple translates.
For \(c=1\) use \(\mu D_+\) directly.

### A single coefficient, even during descent

With \(C(U,V)=\sum_{r,t} c_{r,t} U^r V^t\)
in the ring \(U^R=V^H=1\) over the binary field,
the answer is the constant coefficient of
\[
 C(U,V)G_m(U^{-b})G_l(V^{-e})
                      \sum_{(a,d)}U^{-a}V^{-d}.
\]
The two reductions are separate. Carrying a low
wrap into the high digit changes the query.
First bisect the list of translates, then the
high progression and then the low one. Advance the
applicable start on a right turn. This retains the
coefficient form throughout. An odd total implies
an actual marked slot at the end, regardless of
multiplicity. Reconstruct \(y\), require the
size cutoff and check the [deterministic quarter power](quadratic_line_proth_fold.md)
with independent replay. The probability charge
covers every case of an extraneous marker.

## Uniform probabilities and costs

Different groups have independent coins on a
fixed population. For row bounds \(h_i\) use
\(1-\prod_i(1-h_i)\) and subtract the full
\(2^{23}\)-position debit \(.0004+2^{-22}+2^{-100}\).
Every row floor has interval minimum at an endpoint.
On its positive interval it is the product of
two positive log-concave functions, a linear factor
and the concave parity function. Its clipped support
is an interval. The [rational replay](quadratic_line_radius_strip_single.py)
bisects until using the smaller row bounds on every
subinterval certifies the value at the global low
endpoint. The independent grid check on 2,048
intervals gave .500198637330 or more for the final
layout. Failure of the same calculation with one
extra translate only on the first of seven grid
groups is visible at the lower endpoint, .499609674297.

| Sampling | Translates by stage | Charged floor | Slots | Random bytes |
| --- | --- | ---: | ---: | ---: |
| Line | 2,1,1,1,1,1,1 | .502071896893 | 8,323,072 | 154,299,165 |
| Grid | 2,1,1,1,1,1,1,1 | .501301854089 | 8,355,840 | 174,872,387 |
| Grid | 2,2,1,1,1,1,1 | .501466506685 | 8,323,072 | 164,585,776 |
| Grid | 4,2,2,1,1 | .500484385167 | 8,126,464 | 154,299,165 |

Give each start and step one 82,292,888-bit block.
For grids take \(s\) bits for the low residue,
using the low bit forced odd for a step, and the
remainder as a block for \(H\). Reject the incomplete
final multiple of \(H\), abandoning the trial.
The line uses the same rule on the full block at
\(Q\). All failure charges fit \(2^{-100}\).
The exact visit cap through descent for every
schedule here is \(2^{23}-1\). One bit per position
on the five-stage grid costs 1,015,808 bytes if
individual markers are internally available.

Use the [T4 projection](quadratic_line_radius_moments.md)
with 75 days for wheel, period, preparation, decoding,
validation and retries, 1 ms per slot, and two
25.722–38.582 day paths for proof and replay.
The five-stage grid leaves 799,166–895,790 seconds
per answer, 2.191–2.456 seconds per visit or
2.262–2.535 per cached position. The seven-stage
line leaves 799,158–895,782 seconds per answer.
The prime fraction and time to acquire these
coefficients remain unverified.

## Where digit sharing helps

Let \(d=166096414,\ J=2^d-1\). Split the true
address \(T(y)=((Ly)^2-1)/8\) at bit \(b\).
A requested parity defines a binary matrix with
row \(\lfloor T/2^b\rfloor\), column \(T\bmod 2^b\)
and multiplicities taken modulo two. Complementing
the address to \(J-T\) permutes both axes.

For \(b\le s-1\), \(T\bmod 2^b\) depends only on
\(r\), since changing \(t\) changes \(y\) by a
multiple of \(2R\). This gives rank at most \(cm\).
For fixed \(t\), varying \(r\) changes \(T\) by
less than \(L^2QR/2<2^{124950039}\), using the
size bounds above. Thus for \(b\ge124950039\)
there are at most \(2cl\) distinct high parts.
For the first four \(1024\times1024\) rectangles
these two bounds are 4,096 and 8,192.

There is also a deterministic obstruction. For
every cut
\[
              82292760\le b\le83802800
\]
two equal low parts imply \(y=\pm y'\). Indeed
the even numbers \(y-y',y+y'\) have one valuation
exactly one for distinct absolute values, and
their product must be divisible by \(2^{b+3}\).
The larger valuation would force a difference
or sum of magnitude at least \(2^{b+2}>2Q\).
For \(|y|\ge2^{82292000}\), the distance to the
previous positive odd argument's address is
\(L^2(|y|-1)/2>2^{83802800}\). Thus the same
absolute values are also separated on the high
side. The rank on arbitrary section entries is
exactly the number of surviving absolute labels
of odd multiplicity in this range.

For the grid the probability of any small argument
is below \(2^{23}(2^{82292000}+1)/Q<2^{-734}\).
Clipping adds at most \(2^{23}(Q-Y+2)/Q\).
A pair in different translates or groups has
independent starts. For a single translate an
opposite pair requires \(2a+b(i+i')=-1\bmod R\),
with probability at most \(2/R\). Equal arguments
need equal low indices and a zero high step for
distinct high indices. The union bound on all
these exceptions is below \(2^{-733}\). The
ordinary line has the same conclusion by its
pair law. The central rank statement is about
independent section entries. Algebraic zeros of
the specific theta series can provide extra freedom.

## Exact controls

At the miniature sizes 2,490 of 4,096 supports
violated the naive pairwise-independence ceiling
on the rectangular grid. Every corrected bound
passed. Of 960 signed parity checks, 158 had
repeats, 175 opposite pairs and 220 cancellations.
All 330 odd queries recovered marks. The 186
singleton paths and 1,368 child checks passed.
Letting low wraps increment the high digit changed
86 results. At \(R=2^{62}, H=2^{61}-1,L=1\)
the first 4,096 taps had ranks 128, 4,096 and
150 at cuts 61, 122 and 186. The central rank
was full at each of the other four widths as well.
No miniature is used as a prime-density measurement.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_single.py
~~~

One M4 run used .18 user and .01 system seconds,
.21 wall seconds and 20,742,144 bytes peak RSS.
Separate prime-researcher line, conic and grid
checks used .20 CPU seconds and .27 summed wall
seconds, peaking at 15,777,792 bytes per process.
