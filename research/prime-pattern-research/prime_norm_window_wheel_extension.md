# Extending the wheel to one correction

## Protocol · 2026-12-20

Keep the [accepted population](prime_norm_window_free_period.md)
on the wheel through 105,250,000, without prior exclusions.
Change the odd rank factor to a multiple of this wheel.
Try a factor just above the square root of the label scale,
and one close to the maximum allowed by the digit and proof
budgets. Require a sparse extra factor or a construction
using only existing wheel primes. Check the exact primitive
conic modulo the odd factor and the next congruence modulo
its square, including signed clips. Predict that the second
congruence alone after the first is exact with no aliases.
Check whether the maximum step reduces the admissible
integer quotients to a short list.

Test the route of walking the CRT factors, pruning each
partial conic by true intervals and a full dyadic rank
condition. Require the number of partial states or a proven
method of combining them to fit the [50-term calendar](prime_norm_window_alias_projection.md).
Compare both orders of the factors with the direct integer
answer on small examples. Try perturbing a carry and deleting
the second condition. Reject any false signed identity, loss
of the .50 conditional floor or an unpriced enumeration.
Also test the possibility that the entire odd factor can use
at most four signed binary powers by imposing small complete
Mersenne divisors already in the wheel.

Use one low-priority local thread and tiny integer checks.
No production integers, training data, predictive holdouts,
GPU or cloud work. The candidate law, proof and replay costs
must include all setup changes. A reduced number of correction
digits alone earns no calendar gain.

### Additional width before the annulus test

At the parent's suggestion take a third target above the
original high-word ceiling per rank, with zero free high
bits and enough room for all the labels below twice the
lower scale. Count raw sites in a full annulus using only
the dyadic condition, compare the tiled and individual
forms on small passing populations and recheck the rate,
second moment, proof and digit debits. Charge even the
sites that cancel.

## Result

The two signed coordinates can each have a unique lift.
One further congruence then gives the exact rank. At the
widest step, an interval and the dyadic test already suffice.
Across the 35 starts the **expected number of true sites
is below 70,249,098** by a bound ignoring all wheel
restrictions in the numerator. Finding these sites remains
open. A CRT walk retaining every locally admissible pair
requires more than \(2^{55,365,250}\) states on one wide
start, even with the true clips and rank envelope.

### Three steps with the original radical

Use \(r=166096404,\ T=2^r,\ X=T^2,\ D=2^{110730965}\),
\(A=D/4,\ G=221461824\). Let \(W\) be the product of the
primes 5 through 105,250,000. Set
\[
 P\in\{T,2^{G-19},2^{221461820}\},\qquad C=2^{24}.
\]
For each target construct an odd \(M=WJh\) with
\[
 \operatorname{rad}(M)=W,\qquad P\le M<(1+2^{-22})P .
\]
Indeed \(WC<P<W^2C\). The [wheel counts](prime_norm_window_free_period.md)
give \(W<2^{151846106}\), and \(W>2^{118000000}\)
using the 3,982,565 primes above \(2^{25}\) plus at
least a million others above \(2^{19}\).

Start at \(J=1\) and visit the wheel primes in descending
order, multiplying \(J\) by each prime if \(WJC\le P\)
would still hold. The final ratio \(P/(WJC)\) is in
\([1,5)\). At the first omission the ratio is below
that prime. At each smaller prime either the new ratio
is below that prime or the division by it brings the
ratio below two by Bertrand's postulate. Round \(P/(WJ)\)
up to the next integer coprime to six, allowing equality.
This is \(h<5C+4<105250000\), and the upward error is
less than four. Every prime power in \(M\) is smaller
than \(2^{81}\), since it is at most \(p^2h\).
Construction can use a product tree, taking the longest
descending prefix that fits, then at most one extra
smaller prime after the first omission. This setup, the
products and the decoding cost must be charged.

For the first two targets put \(L=G-\operatorname{bits}M\).
For the third put \(L=0\). Use \(Y=M2^L\), with
\[
 N_i=X+1+D(3+18(u+iM)),\quad
 t_i=(N_i-17)/72=b+A(u+iM),\quad 0\le i<n\le 2^{18}.
\]
Here \(b\) is the level at \(u=i=0\).
Draw \(u\) uniformly on \([0,Y)\) subject to
\(\gcd(N_0,W)=1\). The mixed radix for the low class
has \(\varphi(M)=Jh\varphi(W)\) choices. Decode one
passing residue modulo \(W\) and an independent lift
in \([0,Jh)\). The same incomplete-block rejection
costs at most \(2^{-86}\), using \(\operatorname{bits}M+86\)
random bits before the \(L\) high bits. All three
cases fit 27,682,739 bytes per start. No old search
exclusions enter.

For \(P\le 2^{G-19}\), \(u+iM<(1.5+2^{-23})2^G\).
Thus \(N_i<(1+2^{-14})X\) and the nonleading part
above bit \(G-1\) of \(1+9(u+iM)\) is at most 13,
with at most three ones. In the third case write
\(s=221461820\). Now \(u+iM<nM\) and
\[
 N_i < X+1+3D+18(1+2^{-22})X/32 < 2X .
\]
In every case \(0<t_i<X/32\). The deterministic proof
and independent replay still use labels 17 modulo 72.

### The single correction

Write \(f(x)=2x^2+x,\ c(z)=9z^2-2z,\ F=f+c\).
Clip both exponents separately at \(X/32\). The
signed indices lie in \([-T/2,T/2)\). Starting with
one point \(0\le u_0,v_0<M\) of
\(F(u_0,v_0)=t_0\bmod M\), the only possible lifts
are \(x=u_0+M e,\ z=v_0+M g\), with \(e,g\) the
unique shifts to the centered interval of length \(M\).
Discard points outside the clips. Compute
\[
 i=A^{-1}\left(\frac{F(u_0,v_0)-t_0}{M}
         +(4u_0+1)e+(18v_0-2)g\right)\pmod M .
\]
Keep \(0\le i<n\). Expansion gives \(F=t_i\bmod M^2\),
and \(|F-t_i|<X/16<M^2\) makes this an exact equality.
There is no cyclic alias. Reversing the linear carry
sign changed 109 of 120 miniature starts.

An equivalent test on the centered coordinates is
\(F\equiv t_0\bmod AM\), \(t_0\le F<t_0+nAM\).
This also finds each rank directly. For \(P=2^{G-19}\)
the entire clipped range has fewer than or equal to
\(2^{36}\) possible integer quotients, since
\(AM\ge X/2^{40}\). Each signed pair with \(F=b\bmod A\)
determines just one low class of \(u\bmod M\). The
expected number of pairs passing the \(AM\) congruence
before the rank interval is below \(12\cdot2^{35}\)
for this middle target. Indeed the clips have at most
\(T/4+2\) horizontal and \(31T/256\) vertical indices.
Each vertical index fixes one horizontal class modulo
\(A\) since the difference quotient of \(f\) is odd.
Thus the count before the odd modulus is below
\(T^2/(32A)\). Divide by \(\varphi(M)>M/12\).

### Wide starts and the annulus

When \(Y=M\), all pairs \((u,i)\) before wheel
conditioning tile \([0,nM)\) via \(u+iM\). The
expected site count is exactly
\[
 \frac{\#\{(x,z): b\le F<b+nAM,\quad F=b\bmod A,\quad
                       \gcd(72F+17,W)=1\}}{\varphi(M)} .
\]
Both clips are automatic. Drop the gcd condition in
the numerator. The completed ellipse is
\[
 F+17/72=2(x+1/4)^2+9(z-1/9)^2 .
\]
For a sublevel set at either endpoint, each integer
\(z\) contributes one horizontal progression of step
\(A\), with rounding error at most one relative to its
real length divided by \(A\). Fewer than \(T+1\)
vertical indices contribute. The real section length
is unimodal and at most \(T\), so its sum differs
from its integral by at most \(2T\) by total variation.
The two sublevel errors together cost less than \(10T\).
The raw count is therefore within \(10T\) of
\(\pi nM/\sqrt{18}\). With \(B=M/\varphi(M)\) and the
upper endpoint of \(3B/(H\log 2)\) from the wheel rate,
\[
 E[\text{sites per start}]
 \le \frac{\pi B}{\sqrt{18}}n+\frac{10T}{\varphi(M)}
 <8.120577n+\frac{10T}{\varphi(M)} .
\]
Summing this over 8,650,752 slots and 35 starts gives
the stated bound. This is an expectation over accepted
starts, including multiple points on one level and
all even cancellations. The calculation supplies no
method for locating those points or bounding worst-case
runtime by their mean.

### Conditional credit and calendar

The same \(B\) enters both the prime marginal and the
first-prime Selberg bound. Every rank difference has
all its prime factors in \(6W\). The modulus used for
the prime endpoint estimate remains \(18D\) before
conditioning. The [original argument](prime_norm_window_free_period.md)
therefore applies unchanged to the first two targets.
For the widest use \(w=s\), \(H=2r+1\) and
\[
 z=\lfloor(w-r)/2\rfloor-200=27682508,\quad
 k_2=12.000099>H^2/(2rz)+2^{-200}.
\]
The endpoint charge before conditioning is still
\(2^{r+32+2z-w}\le 2^{-368}\). All prime logarithms
lie between \(2r\log 2\) and \(H\log 2\), within the
original \(10^{-6}\) margin. The proof guard and
false-mark bounds use \(Y\ge 2^s\), more than enough
for their partial-period errors. In particular the
guard overhead \(385\cdot2^{110730964}/Y\) stays below
\(2^{-80}\), and the large-square tail is bounded by
\(12(2^{-60}+2^{r+1-s})\).

Before conditioning the low \(s\) bits of \(1+9(u+iM)\)
have mass at most \(2/2^s\) per word since \(M<2^{s+1}\).
At most 22 further bits occur. The digit tail over
\(2^{24}\) slots is bounded by
\(2^{24}\cdot24\exp(-2\cdot150000^2/s)<2^{-259}\).
Allow \(s/2+150000+22=110880932\) small products and
332,192,807 squares. With the [50-answer path](prime_norm_window_alias_projection.md)
the exact rational lower bound is **.500453613356**
after execution, false-mark, guard, digit and even
the unneeded old alias charges. This is conditional
on Dirichlet GRH and timely reliable answers. The
first two targets retain .500453645426.

For the widest, the 16 additional products cost
.032 projected T4 seconds on the primary and .048
on its independent replay. Together these powers
cost about 4,999,094.86 T4 seconds plus one CPU second.
Allow 75 reserve days and .0010003 seconds per slot.
About 20,069,850.79 seconds remain for all preparation,
CRT inputs, acquisition, I/O and records. The old
4,700 seconds per start sensitivity leaves about
19,905,350.79 seconds. This is a break-even budget.
There is no measured acquisition price.

### A lower bound for partial CRT enumeration

Consider any traversal building an odd divisor of
\(M^2\) by at most one full prime-power factor per
step, in any order. At partial modulus \(d\) retain
each distinct conic pair with an integral lift that
passes both clips, the exact dyadic condition and the
interval from \(t_0\) to \(t_{n-1}\). Allow simultaneous
congruence checks for every processed factor by
considering just the pairs congruent to rank zero
modulo \(d\). Each local unit conic has
\(p-\chi_p(-2)\) points modulo \(p\), by the elementary
quadratic-character sum, and \(p\) lifts per additional
power since its gradient never vanishes there. Thus
there are at least \(d/B>d/12\) distinct pairs.

Every such pair survives for \(d\le 2^{18455147}\)
and \(n\ge 2^{16}\). To see this fix \(z=0\bmod A\)
and \(f(x)=t_0\bmod A\), using CRT to keep the two
given residues modulo \(d\). Put \(H_0=Ad\). Choose
the largest nonnegative \(x\) in its progression
with \(f(x)\le t_0\). The positive real root lies
between \(T/16\) and \(T/8\), so the gap
\(R=t_0-f(x)\) is below \(TH_0\). Choose the
first \(z\) in its progression at or above the
positive root of \(c(z)=R\). This root is at most
\(\sqrt R+1\). The derivative bound on this last
step gives
\[
 0\le F-t_0 <64 H_0\sqrt{TH_0}\le64AT
           <(n-1)AM .
\]
Here \(d^3\le T/A\). Both separate clips hold
because \(F\le t_{n-1}\).

For either larger target take \(d\le2^{55365416}\).
Choose \(0\le z<H_0\) in its progression and the
first \(x\) in its progression above the positive
root of \(f(x)=t_0-c(z)\). Now \(H_0\le T/2^{25}\),
so the root exists and \(F-t_0<TH_0\le(n-1)AM\)
by \(M/T\ge2^{55365401}\). Both estimates also
work for any consecutive subblock of the indicated
minimum size by changing its first target.

Each transition enlarges \(d\) by less than
\(2^{162}\). Immediately before the threshold is
exceeded the count therefore exceeds \(2^{18454981}\)
or \(2^{55365250}\), respectively. This rules out
enumerating those prefixes even once. It leaves open
an aggregate calculation, a large jump between moduli,
or a test using more than the partial congruence and
the full interval. The lifts certify membership in
that interval, without claiming equality to a rank.

### Can the entire stride be sparse?

No odd multiple of \(W\) below \(2^G\) has a
representation by four or fewer signed binary powers.
Combine or cancel repeated powers first. The largest
exponent is at most \(E=G+2\) since three lower terms
can cancel at most seven eighths of the leading one.
There is exactly one exponent zero.

The [small replay](prime_norm_window_wheel_extension.py)
checks by trial division that \(2^j-1\mid W\) for
each of the pairwise coprime periods
\[
 j=7,11,13,17,19,23,25,27,29,43,47,53,\qquad
 Q=\prod j=15592235646262275.
\]
On each side of a signed equality reduce the exponents
modulo \(j\) and repeatedly combine equal residues to
the next residue, cyclically. Fewer than \(j\) terms
give a unique ordinary mask below \(2^j-1\). Neither
side can be empty. With two versus two, even a collision
on one side forces a collision on the other at the same
residue. Thus the two original multisets agree modulo
each \(j\). Writing the exponents as \(0,e\) and
\(a,b\), this forces \(e=a+b\) since \(Q>2E\), and
\(Q\mid ab\), impossible as \(0<ab\le E^2/4<Q\).

With one term of exponent \(v\) versus one or two
terms, the opposing residues must be \(v\), or both
\(v-1\), respectively. Since \(Q>E+2\) either
case contradicts distinct exponents. With three
opposing terms their residues must be \(v-1,v-2,v-2\).
The sum of their exponents equals \(3v-5\) over the
integers since \(Q>3E+5\). Thus \(v\ne0\), and the
zero exponent on the other side gives
\(Q\mid(v-1)(v-2)\). The product is below \(4Q\).
None of \(1+4kQ\) for \(k=1,2,3\) is a square.
The remaining \(v=1,2\) contradict the sum of the
three distinct nonnegative exponents. Slightly
increasing a dyadic step does not remove this
obstruction to a four-term signed multiplier.

### Controls and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_extension.py
~~~

Both CRT orders agreed on 137,520 states at 120 toy
starts. The exact correction recovered all 373 sites
with 1,814 extras before correction. The interval
tests checked 6,264 near-tangent and 14,104 wide
lifts. All 25 small target constructions and 482
cyclic carry cases passed. The tiled annuli agreed
with 5,640 passing starts on 11,458 sites, or 12,185
raw before the gcd test. The complete low-priority
local replay took .19 user and .01 system seconds,
.21 wall, with 23,560,192 bytes peak RSS. An earlier
partial replay took .21 CPU and .24 wall seconds.
No production candidates, label fitting, GPU or cloud.
Independent confirmation of the site locator and its
physical cost remains open. The next test is a direct
aggregate count in the thin annulus that avoids
materializing the intermediate CRT conics.
