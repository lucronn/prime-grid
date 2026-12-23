# Sampling a candidate together with a known real norm point

## Protocol before the parent replay · December 21, 2026

Reverse the [moving-window search](gfn_theta_line_circle_variation.md).
Generate an actual point \(x^2-2y^2=N,\ 0<2y<x\)
and recover the start from it. Use exactly the
[112M-shift progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts),
all ranks and the entire 25-bit wheel. Test whether
uniform record sampling improves proof yield over
uniform candidate sampling. Every prime has one
record, while the [mean over the actual starts](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
is close to one. The first arithmetic audit projects
71 fewer proof attempts at each density. Require
a ratio proved for the actual finite population,
independently checked integer quotas at equal odds
including rejected draws, and the maximum allowed
extra cost per raw proposal. Test whether rejecting
common content as well changes the rounded quotas.
Account separately for existing sieve information
and for a still faster competing family.

Make an exact sampler with three stages. Equalize
the padded proposal volumes at each rank. Generate
a uniform local norm solution by projective charts
at odd primes and four binary branches. Lift the
residue pair to y, then x, by uniform slot numbers.
Use the cap \(\lceil8W/7\rceil\) on the large supply
only, and the actual maximum padded size on tiny
exhaustions. Include arbitrary odd prime powers
from the coefficient. Verify unique local choices
against direct pairs and exhaust the small global
distribution including misses, endpoints, ranks
with different volumes, common content and composite
multiplicity. Start with 5 at shift three, transfer
to 7 at shift four. Require multiple x and y slots
in the suite and failures on omitting a projective
chart, a binary lift, weighting the ranks equally
after their local padding, or treating a norm point
as a uniform occupied candidate.

Test the primary metric by exact counting of draws
and prime labels by division at the small scales.
For the physical supply use the certified mean and
the existing .99 sensitivity as a projection. Set a
hard proposal cap by a concentration bound for the
random draws and include random-integer restarts.
Do not credit an elapsed saving without end-to-end
pricing. Single low-priority M4 thread, target near
one CPU second, no physical candidates, training,
GPU or cloud.

### Matched extra screens before evaluating the local products

The no-extra-screen replay saved 71 proof attempts.
A small conventional screen may already remove that
many. For the next 200,000 primes after \(2^{25}\)
compare both sampling laws on the **same** split
subset, the same full list and the same inert
subset. Also give direct sampling the first m of
these primes where m counts the split subset,
or a short continuation after the full list.
Prove the survival fractions by comparing the
area to every translated lattice count. Aim for
absolute error below \(2^{-1000}\) and predict
roughly twice the removed fraction on the split
subset, negligible loss on the inert subset for
records, and less than .01% residual advantage
in either direction when screening on all primes.

Check a rational upper and lower product against
the nominal and .99 integer proof quotas. Quantify
both the largest apparent saving and what remains
after allowing the complete conventional screen.
Set hard raw caps for the full comparison, charge
its rejects and report break-even rates. On small
complete residues require the local formula for
each prime and a mixed product, including zero and
both kinds of singular point. Check the cone
boundary discrepancy by a direct count. An extra
low-priority second is allowed for the new sieve.

## Generating the point first

On the [full progression](gfn_theta_line_circle_mobile.md)
use zero-based \(i< n=2^{23},\ k_i=1+3i,\ Y=2^{25}\),
\(P=\prod_{5\le p\le Y}p,\ F=2^{112000000}P\).
There are \(W>2^{171789859}\) odd step-six starts
\(w=w_0+6j,\ 0\le j<W\), with \(Fw=1\bmod3\)
and \(2^{332192808}\le Fw<2^{332192808}(1+2^{-26})\).
At one rank put
\[
 L=6Fk_i,\quad N_0=1+Fw_0k_i,\quad
 N_j=N_0+jL,\quad N_r=N_{W-1},\quad X=2^{166096418}.
\]
The nW integers are distinct, have at least 100 million
digits and have no prime divisors through Y or proper
powers. Take zero prior exclusions. By the
[ideal count and real unit interval](prime_norm_window_wheel_quarticthreeforms.md#exact-criterion),
the number of records of a level is
\[
 R(N)=\#\{(x,y)\in\mathbb Z^2:x^2-2y^2=N,\ 0<2y<x\}
     =\sum_{d\mid N,\ d<\sqrt N}\chi_8(d).
\]
Every prime contributes one. Some composites contribute
many. Write \(\ell=L(1,\chi_8)\) and \(\mu\) for the
mean of R over all nW levels. The
[restricted character estimate](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
gives
\[
 \left|\mu-\ell\prod_{3\le p\le Y}(1-\chi_8(p)/p)\right|
       <2^{-5603500},\qquad
 8388495.624441678<n\mu<8388495.624441680 .
\]

### Local pairs with no missing branches

The norm modulo L is fixed. At an odd \(q=p^a\Vert L\)
the target is one, except at \(q=3\) where it is two.
For norm one use the two charts
\[
 \frac{(1+2t^2,2t)}{1-2t^2},\qquad
 \frac{(t^2+2,2t)}{t^2-2}.
\]
In the first use all t modulo q with unit denominator.
These give exactly the pairs with \(x+1\) a unit,
with inverse \(t=y/(x+1)\). In the second use only t
divisible by p. If \(p\mid x+1\), the norm requires
\(p\mid y\) and \(x-1\) is a unit. Then \(t=2y/(x-1)\)
is the inverse. Each identity follows by substituting
\(x^2-2y^2=1\) modulo q. At three finish by multiplying
by \(1+\sqrt2\), invertible of norm minus one.
There are \(q+q/p\) initial tags. The first chart
loses \(2q/p\) tags when \(\chi_8(p)=1\) and zero
otherwise. Draw uniformly and retry poles locally.
The retry probability is at most \(2/(7+1)=1/4\).

For \(q=2^a\Vert L,\ a\ge4\), the target is
\(1+q/2\). Use the first chart scaled by \(1+q/4\)
and take \(t\bmod q/2\). Its y runs bijectively over
the even residues. Equality for two parameters
requires \((t-t')(1+2tt')=0\bmod q/2\). Odd y
is impossible modulo eight. For each even y use x
with either sign and with or without adding \(q/2\).
These are four distinct roots, exhausting the roots
since the quotient of any two is a square root of
one modulo q. The Chinese remainder theorem gives
exactly
\[
 S_i=2L\prod_{3\le p\le Y}(1-\chi_8(p)/p)
\]
equiprobable pairs. All prime divisors of the
coefficient already divide \(6P\). Their exponents
can change with the rank.

### Lifts, padding and the rank distribution

Set
\[
 V=\left\lfloor\sqrt{(N_r-1)/2}\right\rfloor,\quad
 J_i=\lceil V/L\rceil,\quad
 K_i=1+\left\lfloor\frac{W-1}{2\sqrt{N_0}}\right\rfloor,
 \qquad H_i=S_iJ_iK_i.
\]
The cone implies \(2y^2<N_r\). Draw a uniform y slot
among \(J_i\), starting at the first positive lift and
advancing by L. Reject above V. Start the x slots
at the first lift at least \(\sqrt{N_0+2y^2}\).
The width through \(\sqrt{N_r+2y^2}\) is at most
\((W-1)L/(2\sqrt{N_0})\) by rationalizing. Choose one
of \(K_i\) slots uniformly with the same stride.
Reject a miss of the cone or level interval. For
each surviving pair \(j=(x^2-2y^2-N_0)/L\) is an
integer in range. Each record has exactly one encoding.

Take \(C=\lceil8W/7\rceil\). Both rounding increments
in the slot bounds cost a relative factor below
\(1+2^{-100}\) since \(L<2^{160403000}\),
\(2^{166096404}<\sqrt{N_0}\le\sqrt{N_r}<X\) and
\(W>2^{171789859}\). Thus
\[
 \frac{H_i}{W}\le
 \frac{\mu+2^{-5603500}}{\sqrt2\,\ell}
 \sqrt{\frac{N_r}{N_0}}(1+2^{-100})^2
 <1.135<8/7
\]
using \(\ell>.623\) and \(\sqrt{N_r/N_0}<1+2^{-25}\).
First choose i uniformly. Continue with probability
\(H_i/C\), then draw the local pair and slots.
Every actual record has raw probability \(1/(nC)\).
The acceptance probability \(W\mu/C>.8749882782\).
Skipping the first rejection would weight records by
\(1/H_i\) across unequal volumes.

If p is the **actual** fraction of prime levels, the
accepted prime fraction is \(p/\mu\). With fresh
independent draws and replacement the chance of one
or more primes in t accepted draws is exactly
\(1-(1-p/\mu)^t\), even for arbitrarily correlated
labels in the original list. Repeated draws consume
full price. This calculation requires no distribution
model for the labels until a numerical p is inserted.

### Removing common content

If \(r>1\) divides x and y then \(r^2\mid N\) and
\(r>Y\). Dividing the point by r gives an ordinary
record of \(N/r^2\), still a nonsquare one modulo
eight. Sum their counts over **all** possible r
to upper-bound the loss. For \((rd,6P)=1\),
\(r^2d\mid N\) selects one residue in the suffix
where \(r^2d^2<N\). All other terms vanish. Replacing
each count by suffix length over \(r^2d\) costs at
most \(X(1+\log X)/W\) in the mean, by summing
\(X/r\) possible d for each r. Extend the inner
restricted character sum to infinity by the same
partial sum bound as for R. Its error is at most
\(2^{2063691}r/\sqrt N\) before the \(r^{-2}\) weight.
Hence the mean loss is bounded by
\[
 (\mu+2^{-5603500})\sum_{r>Y}r^{-2}
 +\frac{X(1+\log X)}{W}
 +\frac{2^{2063691}(1+\log X)}{2^{166096404}}
 <1/Y+2^{-100}.
\]
This cannot save one further rounded test at either
density. A separate [split-only wheel](gfn_theta_line_circle_splitwheel.md)
changes both the supply and this calculation.

## Extra primes on identical inputs

For a fixed set of primes above Y with product G,
drop levels divisible by any of them. Count direct
survivors and surviving records per original level.
Their masses are, within \(2^{-1000}\),
\[
 A=\prod_{p\mid G}(1-1/p),\qquad
 \mu B=\mu\prod_{p\mid G}(1-1/p)(1-\chi_8(p)/p).
\]
These error bounds apply to any subset of the next
202,048 primes. One start class is lost at each p
for direct sampling, with period error at most G/W.
For records, a split p loses the two lines
\(x=\pm\sqrt2 y\) intersecting at zero, hence
\(2p-1\) pairs, and an inert p loses just the origin.
All eligible prime levels survive every screen.

To bound the error on the actual starts, use any
translated class of \((x,y)\) with step \(D=LG\).
Its count is within \(3\sqrt{N_r}/D\) of area
divided by \(D^2\). Indeed the real horizontal width
\[
 f(y)=\max(0,\sqrt{N_r+2y^2}
               -\max(2y,\sqrt{N_0+2y^2}))
\]
is decreasing on its support. Replacing each row count
by width over D costs at most one on each of at most
\(1+\sqrt{N_r/2}/D\) rows, counting a possible
endpoint. The monotone integral comparison costs
at most \(f(0)/D\). Here \(D<\sqrt{N_r}\).
With \(x=t\cosh z,\ y=t\sinh z/\sqrt2\)
the area is \((N_r-N_0)\ell/2>(W-1)L/4\).
Thus the relative discrepancy is below \(12XG/(W-1)\).
This holds after summing over any nonempty set of
classes by positivity, so also for the ratio of
screened to original counts with at most three times
that error. All primes used are below 39 million and
\(39000000^4<2^{101}\), leaving more than 500,000
bits of margin. The calculation rounds down products
scaled by \(2^{128}\). Each factor is between zero and
one, so adding one scaled unit per step encloses the
product. The numerical bounds include an additional
\(10^{-22}\) allowance for the lattice and decimal
rounding errors.

### What the comparator removes

The next 200,000 primes run from 33,554,467 through
37,035,529. Of these, 99,921 split. Values in the
next table are rounded. The prime multiplier at
equal screening depth is \(A/(\mu B)\).

| Screen | Direct mass | Record mass | Prime multiplier |
| --- | ---: | ---: | ---: |
| Split | .997170703592 | .994336091588 | 1.002850758439 |
| Inert | .997166081852 | .999986603709 | .997179440358 |
| All | .994344803439 | .994336091508 | 1.000008761555 |

With all 200,000 screened, give direct sampling the
next 324 or 325 primes. Its mass divided by the
original screened record mass goes from
1.0000000138452 to .9999999868484, reversing the
one-draw ranking at 37,041,379. Now give **both**
methods extra inert primes only, in order. The same
ratios are 1.0000000144221 and .9999999874290.
Each new inert prime multiplies this ratio by
\(p/(p+1)\), since its record survival is
\(1-1/p^2\). The 325th is 37,046,483. In both
comparisons the first direct tie in the integer
test quota occurs at 322 extra primes nominally
and 321 at .99 density. The checker verifies all
326 prefixes and the lower and upper quotas. Even
giving the record method a free choice of a subset
of the shared primes cannot improve on its full
screen in prime yield per accepted draw. Every
additional exclusion removes only composites.

## Equal odds and acquisition charges

Keep the [conditional rate and debits](gfn_theta_line_circle_cofactor.md)
\[
 p=\frac{1.781\cdot25\rho}{333192839}
     \left(1-\frac{1}{2(.69314\cdot25)^2}\right),\quad
 \rho=1,\ .99,\qquad
 \delta=.0040042001+\frac{1.2^2}{Y-1}+2^{-127}.
\]
This extrapolation concerns the prime fraction on
the original nW levels. For surviving mass M use
\[
 t=\left\lceil\frac{\log(1-.500087571661-\delta)}
                       {\log(1-p/M)}\right\rceil .
\]
Take independent uniform direct level draws or padded
record draws, including all screening misses and
repeated levels. Use the same deterministic
[base-three certificate and discriminator](gfn_theta_line_linear.md#certificate)
and price \(75\) days plus \((t+1)\) times
7,390,834.534344016 seconds. This includes a full
independent replay and assumes the original generation
and reserves fit their allowance.

| Screen | Direct t, nominal / .99 | Record t, nominal / .99 | Difference |
| --- | ---: | ---: | ---: |
| Wheel only | 5,257,258 / 5,310,361 | 5,257,187 / 5,310,290 | 71 / 71 |
| Split | 5,242,383 / 5,295,337 | 5,227,481 / 5,280,284 | 14,902 / 15,053 |
| Inert | 5,242,359 / 5,295,312 | 5,257,187 / 5,310,290 | −14,828 / −14,978 |
| All | 5,227,527 / 5,280,330 | 5,227,481 / 5,280,284 | 46 / 46 |
| Both add 325 inert | 5,227,481 / 5,280,284 | 5,227,481 / 5,280,284 | 0 / 0 |

With the wheel alone the modeled prices in T4-years
are 1,231,257.695553 / 1,243,694.493227 direct and
1,231,241.067253 / 1,243,677.864927 for records.
The gross saving of 16.628300 years is .0013505134%
/ .0013370084%, or 1.0000135053× / 1.0000133703×.
With split primes alone the gross saving grows to
.284259938% / .284268870%. Comparing to the first
99,921 direct primes gives .277278719% / .277282135%.
With all primes it falls to 10.773265 T4-years,
.000879957% / .000871157%, or 1.000008800× /
1.000008712×. Record prices here are 1,224,283.880056
/ 1,236,650.417306 T4-years. Another 2,048 consecutive
direct primes through 37,071,403 beat those quotas
by 243 / 246 tests.

Without extras cap raw record proposals at 6,018,295
/ 6,078,984. For a trials with acceptance at least b
use Hoeffding's \(\exp(-2(ab-t)^2/a)\) when \(ab>t\).
At \(b=.8749882782\) the shortage bounds are below
\(8.89\cdot10^{-12}\) / \(1.16\cdot10^{-11}\),
within the respective success margins above
\(1.17\cdot10^{-8}\) / \(1.80\cdot10^{-8}\).
With screens take \(a=\lceil(t+12000)/b\rceil\)
using the lower mass for direct draws and .874999999999
times the lower mass for records. The full screen uses
5,269,327 / 5,322,430 direct proposals and 6,022,087 /
6,082,777 record proposals. All caps are below \(2^{23}\).
At every crossover prefix one can conservatively
use the same formula with \(b=.86\) on both arms.
Shortage is below \(2\cdot10^{-15}\), inside the
verified margins above \(10^{-14}\).

Use at most 128 chart attempts per odd prime.
For each uniform integer draw use its bit width plus
192 independent fair bits. Abort on the incomplete
last multiple of the range. Fewer than \(2^{52}\)
integer draws and \(2^{45}\) local charts give
total abort risk below \(2^{-120}\) by a union
bound, including the \(4^{-128}\) pole risk.
Couple to unlimited draws up to the first abort.

Charge all extra setup, draws, chart retries, two
CRT reconstructions, big-integer lifts, square
roots, norm and range checks, screen computation
and discarded proposals relative to direct generation
and screening. On the wheel alone the entire
difference can pay at most 87.192345 / 86.321868
seconds per raw record proposal on average at the
caps. With all 200,000 primes the allowance is only
56.4552 / 55.8920 seconds. The additional 325 inert
primes leave zero test savings. The actual difference
in acquisition time has yet to be measured.

## Reproduction and adversarial checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plant.py
~~~

The [checker](gfn_theta_line_circle_plant.py) enumerates
all 1,416 pairs in 14 local tables. Omitting the sign
choice loses 368, dropping the second chart loses 70,
and 54 poles require rejection. At shift three, wheel
five, 521 starts and coefficients 1 and 4 there are
1,042 distinct levels. The 1,031 records include
343 primes. Only 646 levels are occupied and 293
carry several records. The two padded volumes are
62,976 and 64,512. At shift four, wheel seven, 37
starts and coefficients 1, 4, 7 and 10 the 148 slots
give 143 distinct integers because the toy ranges
overlap. Counted as slots there are 115 records,
54 primes, 83 occupied and 28 with multiple records.
Both runs matched literal cone enumeration, including
the two endpoints and 48 records with common content.
Small caps used the actual largest padded volume.
The local survival checks used ten primes and three
mixed moduli. The translated lattice bound held on
7,203 classes. Independent checks examined 741
records over 794 starting slots in 15 cases, then
reproduced the ordinary crossover with a separate
160-bit product calculation.

These are counts and conditional projections. The
[competitive campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
still costs 112,704.968230 / 113,828.111210 modeled
T4-years at .50008825 / .50008846 discovery and
proof probability. No full-size test or measured
campaign saving.
