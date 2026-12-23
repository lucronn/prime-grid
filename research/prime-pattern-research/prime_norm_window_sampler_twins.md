# Reusing one early mask across translated rows

At the original 768 × 16,384 layout a single early mask through
\(2^{22}\) gives a conditional **.50059453** floor with two
attempts, one independent replay, and 48 binary interval replies.
All 768 copies of the mask agree exactly. This saves **10.78%**
of explicit per-row starting residues through \(2^{25}\) and
**0.105%** through \(2^{32}\). In the [stopped price
model](prime_norm_window_sampler_meter.md) the mean service
bound rises from 1,909,619 to 2,034,914 seconds at that layout.
Reducing the slot count brings that bound down again.

All floors assume Dirichlet GRH, the previous slower T4 projections
and the hypothetical acquisition prices below. Producing the later
screening data at those prices remains open. The
[replay](prime_norm_window_sampler_twins.py) checks probabilities
and synthetic masks.

| Shared through | Rows × selected width | Final exponent | Positions | Random bytes | Cached floor | Modular floor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(2^{22}\) | 768 × 16,384 | 70,000,000 | 12,582,912 | 27,088,993 | .50145541 | .50059453 |
| \(2^{22}\) | 1,350 × 8,192 | 70,000,000 | 11,059,200 | 27,251,371 | .50063168 | .50025901 |
| \(2^{22}\) | 2,592 × 4,096 | 70,000,000 | 10,616,832 | 27,597,889 | .50038217 | .50019265 |
| \(2^{23}\) | 3,072 × 4,096 | 70,000,000 | 12,582,912 | 26,981,809 | .50251996 | .50211564 |
| \(2^{23}\) | 3,072 × 4,096 | 66,000,000 | 12,582,912 | 26,981,809 | .50114830 | .50072248 |

## One deterministic template

Keep the [original modulus and origin](prime_norm_window_sampler_origin.md)
\(m=8\cdot3^{69863450}\prod_{5\le p\le W}p,\ W=2^{20}\)
and \(o\), with \(H=332192840\). For \(Q=2^b\) use
\[
 D=\prod_{W<p\le Q}p,\quad M=mD,\quad
 K=2^k,\qquad
 (b,k)\in\{(22,215000000),(23,209000000)\}.
\]
For width \(w\) take the initial strip
\(o+mi,\ 0\le i<F=w+\pi(Q)-\pi(W)<W\).
Every extra prime excludes at most one column, so every strip
has at least \(w\) survivors. Take the first \(w\) indices \(i_j\)
that survive. Compute this mask once. With the [affine
walk](prime_norm_window_sampler_rails.md) on the shorter box
\([0,K)\), the selected labels are
\[
              n_{sj}=o+mi_j+M(2sK+x_s).
\]
Every column of the complete strip has the same residues at
all primes through \(Q\) on every row. The spacing is a multiple
of \(M\) and the shifts range over whole disjoint boxes. The
walk uses one uniform \(k\)-bit word and 279 bytes per move.
The earlier norm and tape bounds still apply since the centered
frequencies have smaller absolute value.

One can also translate the original strip just once by \(m t\),
where \(0\le t<D\) satisfies \(o+mt\equiv m\bmod D\).
Then all \(w\) initial slots survive, since each has residue
\(m(1+i)\) at every new prime. This trades the mask preparation
for one modular translation in setup. The table charges for
the entire \(F\)-slot strip in either case.

Integer [prime counts](prime_norm_window_sampler_cubic.py)
give 213,922 and 482,138 extra primes. Bound the bit length of
the product from 5 through \(Q\) by
\(\sum_{a=3}^{b}a(\pi(2^a)-\pi(2^{a-1}))\).
Together with \(3+110730949\) bits for the other factors,
this gives \(M2^{26}K<2^{H-30}\) in both cases. The row
ranges are disjoint, all labels satisfy the previous digit
and deterministic proof requirements, and each survivor is a
unit class modulo \(M\). Use zero prior exclusions.

## Perfectly correlated first bands

Condition on the entire selected template before sampling
the walk. The proof holds for **every** such template fixed
independently of the walk. A fixed column varies on a length
\(K\) progression of step \(M\). For any two selected columns,
every prime beyond \(Q\) sees distinct forbidden residues of
the row intercept, since \(0<|i_j-i_l|<W\). Thus the
[unit-step two-site proof](prime_norm_window_sampler_rails.md)
applies to these irregular gaps. The shared mask contributes
no random survival factors to this comparison.

Write \(C=(\varphi(M)\ln2/M)^{-1}\) and
\[
 C_\pm=e^\gamma\left(b\pm\frac{1}{2b(\ln2)^2}\right).
\]
The [Mertens estimates](quadratic_line_radius_strip_square_budget.md)
give \(C_-\le C\le C_+\). At final exponent \(h\) let \(p\)
be the prime lower bound and \(r\) the mark upper bound. The
[finite first-hit recurrence](prime_norm_window_sampler_mix.md)
and GRH give
\[
 p(C)=C/H-2^{-180},\qquad
 r(C)=C\frac{(1+E^+_j)e^{-\gamma}}{h-1/(2h(\ln2)^2)}
             +2^{-800},\quad j=\lfloor1024(k-1000)/h\rfloor.
\]
The GRH endpoint error is at most \(2^{H/2+30-k}\).
The recurrence uses \(D_*=k-1000\). At its smallest allowed
argument the natural log exceeds 442.09, the product error
is below \(3\cdot10^{-6}\) and the smooth terminal error below
.09662. The same rounded constants, mesh and 12 iterations
therefore apply. The anchor product lower bound only increases
with the enlarged wheel and shorter budget. The endpoint charge
is at most \(2^{D_*+90-k}\).

Use \(L=k/2-100\) and \(\epsilon=(1+2L\ln2)2^{2L-k}\).
The two-site upper bounds on a prime with an earlier mark,
and two marks respectively, are
\[
 P_M=\frac{(1+\epsilon)C_+^2}{hL-h^2/2},\qquad
 M_M=\frac{(1+\epsilon)C_+^2}{h^2-(2h-L)^2/2}.
\]
For independent intercepts the first-mark comparison uses
row occupancy \(u=wr(C)\) and success fraction \(\rho=p(C)/r(C)\).
Both increase with \(C\). Couple independent uniform coins for
each row's occupancy and its success conditional on occupancy.
Extra occupied rows increase the chance of at least two attempts,
and increasing \(\rho\) raises the success probability for every
fixed number of attempts. Equivalently, the gross probability is
\[
 G=E[1-(1-\rho)^{\min(2,J)}],\qquad J\sim{\rm Bin}(B,u)
\]
for \(B\) rows. The expected number of reached rows decreases
when either parameter increases, since an inserted failure brings
the second failure closer and an inserted success stops the search.
Use \(C_-\) for both the gross lower bound and the upper bound
\(G/(wp(C_-))\) on expected rows reached. Charge this latter
quantity times \(\binom w2 P_M\) for preemption. This keeps
the dependence on the same wheel product in the two rates.

With cached marks stop on the first win or after the first mark
of two occupied rows. For modular replies take three groups and
count modulo 32. Charge three upper binomial tails above eight
occupied rows per group with \(u=wr(C_+)\). Overflow on at most
eight occupied rows forces \(8\binom42=48\) within-row pairs,
costing at most \(B\binom w2M_M/48\). Each group has at most
\(2^{22}\) positions, giving at most 48 binary interval replies.
As in the affine proof, transfer the success event with two
live walk states for cached marks and 96 states for modular
replies, coupling the finite movement tape once.

## Prices and observed work units

Use the same 290 available days, setup, tape, two primary
attempts and one independent replay as the
[stopped price calculation](prime_norm_window_sampler_meter.md).
Charge the separate linear operations at 1 ms each, 250 ms
per transition and .031 seconds for each of the \(Bw+F\)
positions including the entire initial template. Starting at
\(a=b\), advance to \(z=\min(h,a+\lceil a/4\rceil)\)
until the first occupied interval, charging .01 seconds plus
.000250 seconds per bit advanced on each visit. Every row
starts with the same deterministic \(w\) eligible sites.

Use the [affine cost variance](prime_norm_window_sampler_rails.md)
with the updated \(C_+\), \(k\) and \(L\). The early occupancy
upper bound after the deterministic first stage is
\(C_+ e^{-\gamma}/(a-1/(2a(\ln2)^2))+2^{-352}\) through
one million, then \(C_+(1+2^{-180})/a\). For the rectangle
bound on cross-site costs replace \(36/\min(a,L/2)\) by
\(C_+/\min(a,L/2)\) and include the \(1+2^{-170}\)
endpoint factor. The early Bonferroni gap remains below
\(2^{-352}\) even at the shorter box. Recompute the
[first occupied wrap](prime_norm_window_sampler_scalar.md)
at modulus 16 and order \(\min(16,\lfloor(k-256)/z\rfloor)\).
Cantelli charges the chance of exceeding the time left.
The previous .002102 plus \(2^{-60}\) execution and arithmetic
debit applies throughout.

| Rows | Exponent | Visits upper | Mean seconds upper | Seconds available | Delay upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 768 | 70,000,000 | 61,613,532 | 2,034,914 | 3,377,962 | .004857 |
| 1,350 | 70,000,000 | 54,152,518 | 1,788,499 | 3,425,305 | .002230 |
| 2,592 | 70,000,000 | 51,986,418 | 1,716,959 | 3,438,835 | .001652 |
| 3,072 | 70,000,000 | 60,884,299 | 2,083,993 | 3,369,452 | .003661 |
| 3,072 | 66,000,000 | 60,884,299 | 2,075,626 | 3,369,452 | .003434 |

An explicit per-prime first-column sweep through \(Z>Q\) saves
\((B-1)(\pi(Q)-\pi(W))\) starting-residue calculations at a
fixed layout. For 768 rows this saves 164,078,174 calculations
and 500,000 tape bytes relative to the original affine rows.
For 3,072 rows this saves 1,480,645,798 calculations, or 24.32%
through \(2^{25}\) and .237% through \(2^{32}\) at that layout.
The larger row count still costs 3.99 times as many explicit
starts through \(2^{32}\) as the original 768-row sweep. An
irregular selected template also needs a mapping from original
strip positions. The CRT translation permits a contiguous strip.
These exact counts describe a work component. No timing saving
from this component is credited to the tables.

## Limit of this certificate at exponent 70 million

Forcing all residues through \(2^{24}\) to agree across rows
requires the corresponding product in each translation. For
this same box law bound its log from below using the dyadic
lower sum with \(a-1\) in place of \(a\). The requirement
\(MK<2^H\) then gives \(k\le197861495\). Even allowing
198,000,000 bits in the monotone finite-sieve table, the
comparison's success fraction is at most
\[
 \rho\le\frac{70000000e^\gamma}{H(1+E_j^+)},\qquad
 j=\lfloor1024\cdot198000000/70000000\rfloor .
\]
Two always-available attempts give \(1-(1-\rho)^2<.498972\)
before charging any losses. This ceiling limits the stated
comparison at that exponent. It gives no upper bound on the
actual prime yield of other selection rules.

The replay checked 2,048 translated synthetic masks and
found 2,024 disagreements with a deliberate one-unit shift.
The low-priority interval run used .76 CPU seconds, .79 wall
seconds and 84,901,888 bytes peak RSS. Five exploratory checks
used another 3.83 CPU seconds and 4.29 summed wall seconds,
with peak RSS 85,278,720 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_twins.py
~~~
