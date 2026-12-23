# A rotation-invariant two-coordinate tag at a quarter exponent

## Protocol before the arithmetic controls · December 21, 2026

Test whether the [gate sign](gfn_discovery_sign_price.md#what-the-gate-already-knows)
can remove **two** final squares on all 391 ladders. A prior
gate value gives a primitive eighth root w with \(w^2=i\)
and \(i^2=-1\). Put \(L=2^{23},\ E=L/4\). The keys
\(x^E\) and \(w(16y)^{-E}\) can differ by a power of i.
A direct canonicalization needing a full multiplication by i
for each of 4,800 keys would cost more than the squares saved.
Use the low 12 bits of each of \(z/2^s\) and \(iz/2^s\)
in the finite field for a common \(s=0,\ldots,12\). Since
\(q\equiv1\bmod 2^{24}\) the first coordinate uses one shift
after rounding up. Approximate the second by a guarded sum of
three terms with fixed coefficients per q. Choose s from the
root and q alone to minimize a proved error bound before ever
seeing the keys, with ties broken by lower s. Allow one signed
right shift of the top 20 bits for error correction. Fall back
to a full modular multiply on every ambiguous entry.

* Use all six prior 73–84 bit windows' first full roots for
  development. Then use 64 distinct accepted prime positions
  from Random(2026122101138), drawing k uniformly over the
  same high band. Require that the gate supplies both roots
  and record any fallback. Build the exact axis keys by direct
  powering. Verify all tags by a separate full product and by
  the four rotations. Include noncanonical gate inputs,
  deterministic near-boundary controls and an explicit failure
  of simply reading the unguarded high bits.
* Compare no correction at s=0, best available shift s alone
  and the combined rule. Lock the primary at the combined
  rule. Require fewer than 1% exact corrections on the 64
  fresh joins and fewer than two false tag confirmations per
  position on average. Compare 11-bit linked traversal, direct
  confirmations and hits with the conventional affine tags on
  full powers. Inject one hit at each rotation and a forced
  false collision. Require agreement of all dispositions.
* Charge underlying 32-bit integer products on the measured
  join. Compare against both the original and the one-square
  fold. Report a break-even for all unpriced integer work,
  coefficient setup, occupancy, fallback divergence and
  traffic. Charge extra verification at any ambiguous key.
  Reject an arithmetic claim if its remaining product margin
  is negative. Use only tiny offline single-thread M4 controls,
  no high-volume census, target powers, cloud or accelerator.

## Second guard protocol after the first panel

The 12-bit tests passed in scalar arithmetic, but the 73 false
tag matches and 742 ambiguous keys in 64 fresh joins can dominate
warp issues. A correction requested by one lane can activate an
entire warp. Keep those results and test 15-bit coordinates with
\(0\le s\le9\) and a 28-bit final tag. Use up to two signed
shifts of the high chunk, chosen by two nearest-dyadic steps.
For uncertain entries refine the high chunk with a single
high-half multiplication before paying for a modular product.
Recover all needed coefficients from 116 bits of \(i/q\) using
a single REDC quotient and one additional 29-bit division.
Require independent direct integer coefficient checks.

Recheck the 64 first-panel positions for actual counts of
active 32-lane corrections and false matches, and use
Random(2026122101139) on 64 new prime positions with the same
axes and pricing for the refinement. Require no wrong tag after
the second guard and exact fallback, and positive mean issue
balance after 26 fewer square issues less two root squares,
one scale multiply, one root conversion, two extra integer
products per terminal warp, all occupied correction warps
and a full divergent confirmation charge per false pair.
Report remaining headroom for coefficient setup, shifts,
memory and control costs. Even a positive issue margin will
require a full device test before crediting elapsed savings.

## Why two squares can be removed

Use the [high-band inverse gate](gfn_discovery_sign_price.md#what-the-gate-already-knows)
with \(q=1+2^{24}k,\ R=2^{87}\). At its last small-word
trigger j with \(z_j=-R\bmod q\), recover \(Rw=z_{j-2}\)
when \(j\ge2\). Then \(w^2=i,\ i^2=-1\). Store one root
per position, keep one extra step of history during capture,
and verify both squares before using w. Use full powers when
the root is absent or invalid. All 4,096 uniform passes in the
earlier panel had last triggers at step 12 or later. The
[host control](gfn_discovery_sign_quarter.py) reconstructs w
by direct powering from j and checks it against the preceding
recorded root. A device recorder and a shortened two-square
factor graph remain unimplemented.

For prime q let \(z=Rx^E,\ v=Rw(16y)^{-E}\bmod q\).
Then \((16xy)^L=-1\) exactly when \((z/v)^4=1\), hence
when \(z/v\in\{1,i,-1,-i\}\). Stop the 391 ladders two
squares earlier and multiply w into the common right-hand
scale once. Retain the complete earlier sieve for the
[composite CRT exception](gfn_discovery_sign_price.md#the-factor-graph-and-its-joins).
Every composite \(q<2^{84}\) dividing a target has a prime
factor below \(2^{42}\), covered by the 46-bit census.

For \(r=12\) or 15 and \(0\le s\le24-r\), form a pair
of low r-bit coordinates from the canonical unit z
\[
 f(z)=(2^{-s}z\bmod q)\bmod 2^r
   =\lceil z/2^s\rceil\bmod 2^r,\qquad (a,b)=(f(z),f(iz\bmod q)).
\]
Indeed, adding \(tq\) for
\(t=(-z)\bmod 2^s\) before division gives a canonical
residue, and \(q\equiv1\bmod 2^{r+s}\). Multiplication by i
sends \((a,b)\) to \((b,1-a)\bmod 2^r\). Exactly one of the
four rotations has both coordinates even. For each coordinate
d use \(\lfloor d/2\rfloor\) with sign positive for even d
and negative for odd d, modulo \(2^{r-1}\). Swap coordinates
if the parities differ, then pack this even rotation in
\(2r-2\) bits. Keep all indices in the 11-bit bucket table,
compare the remaining bits, replay any overflow and verify
each match by the full power. This deterministic projection
admits collisions and carries no affine hash guarantee.

## Guarded coordinate computation

Put \(B=2^{32}\), \(F=2^{32-r}\) and write
\(z=x_0+Bx_1+B^2x_2\), with \(x_2\le M=\lfloor(q-1)/B^2\rfloor<2^{20}\).
Define \(A_j=i2^{32j-s}\bmod q\), \(V=\sum_j A_jx_j\).
Since \(q\equiv1\bmod2^r\), the exact second coordinate
satisfies \(-b\equiv\lfloor V/q-V\rfloor\bmod 2^r\).
Use nearest-integer coefficients
\[
 C_j=\operatorname{round}(BFA_j/q)-BFA_j\bmod B^2\quad(j=0,1),
 \qquad C_2=\operatorname{round}(FA_2/q)-FA_2\bmod B.
\]
The integer base is the high 32 bits of \(x_0C_0+x_1C_1\)
modulo \(B^2\), plus \(x_2C_2\). Add the signed corrections
below to obtain P. Read \(-\lfloor P/F\rfloor\bmod 2^r\)
only when the guard accepts. Wrapping P by B preserves the
answer. Rounding the first two coefficients introduces less
than one unit of error in \(F(V/q-V)\). Flooring their sum
discards an additional fraction in \([0,1)\).

For r equal to 12 write \(\rho=FA_2/q-\operatorname{round}(FA_2/q)\).
Choose s and \(\epsilon\in\{0,\pm2^{-h}:1\le h\le12\}\)
minimizing \(|\delta|=|\rho-\epsilon|\), then smaller s.
Correct by the corresponding signed right shift of \(x_2\),
which adds less than one unit of rounding error. Guard widths
at the lower and upper boundaries of a cell of width F are
\[
 g_-=2+\lceil M\max(0,-\delta)\rceil,\qquad
 g_+=2+\lceil M\max(0,\delta)\rceil .
\]
Accept only for \(g_-\le P\bmod F<F-g_+\).
The true scaled value differs from P modulo B by a quantity
strictly between \(-g_-\) and \(g_++1\), counting the
discarded fraction. Since P is integral, acceptance prevents
crossing either cell boundary. Otherwise compute \(iz\bmod q\)
exactly and apply the first-coordinate rule.

For r equal to 15 obtain all coefficients from a common prefix.
With \(z_i=Ri\bmod q\) canonical, the three Montgomery
cancellation limbs for converting \(z_i\) give
\(t=-z_iq^{-1}\bmod R\). Since \(z_i+tq=Ri\),
\[
 \lfloor2^{116}i/q\rfloor=2^{29}t+\lfloor 2^{29}z_i/q\rfloor .
\]
One additional 29-bit quotient suffices. Let \(U_n=\operatorname{round}(2^ni/q)\).
The prefix yields these rounded values for \(n\le113\).
Use the low 64 bits of \(U_{49-s}-i2^{49-s}, U_{81-s}\)
and the low 32 bits of \(U_{81-s}\) respectively for
\(C_0,C_1,C_2\). Substitution of
\(A_j=i2^{32j-s}-q\ell_j\) proves the identities. The
denominator of \(\ell_j\) divides \(2^s\), so the added
multiple of \(q-1\) vanishes at each required precision after
scaling. The driver checks all selected coefficients against
direct division.

Let \(u=U_{113-s}-BU_{81-s}\), clipping positive overflow to
\(2^{31}-1\). Then \(|B\rho-u|\le1\). For each s from 0
through 9, greedily subtract at most two nearest signed powers
\(2^{32-h}\), \(1\le h\le16\), when they reduce the residual
magnitude. Choose the smallest absolute residual D, then
smaller s. Apply those signed shifts to \(x_2\). Two shifts
give widths \(3+\lceil M\max(0,1\mp D)/B\rceil\) at the
lower and upper boundaries respectively. On uncertainty,
replace the shifts by \(\lfloor ux_2/B\rfloor\) using one
signed high-half multiply. Now the coefficient error is at
most \(M/B<1\) and the multiply discards less than one unit.
Symmetric widths of three suffice by the same cell argument.
Use a full product for remaining ambiguities.

## Observations and falsification

The six development joins gave 28,800 keys. Exact fallback counts
at fixed s, best s and best s with one signed shift were 694,
430 and 50. Omitting the guard gave 32 wrong second coordinates.
There were eight false tag matches and zero true strikes.
The first fresh panel used 307,200 keys on 64 positions.
The corresponding fallback counts were 25,173, 4,938 and 742
(.24154% with the combined rule). Without the guard 399 second
coordinates were wrong. One failure occurred at
\(k=80033380015454652,\ z=533954177444820300552640,\)
\(i=861895839657497378180300,\ s=3\). The guarded rule matched
direct powering and all four rotations. Both development and
first fresh suites recovered the four planted orientations,
rejected a forced false tag and sent five near-boundary controls
to exact recovery. There were 73 false matches against zero
for the full affine tags, below two per position. Link visits
were 179,892 against 180,387 and both found zero natural hits.

The 15-bit rule on the other 64 positions checked both exact
coordinates on all 307,200 keys and invariance under one
quarter-turn. The first guard selected 2,024 entries in 1,530
warps, the second 14 entries in 14 warps. One false match,
zero natural hits and 179,639 link visits occurred. All 134
joins supplied both roots. Direct integer checks exercise
these two distinct prime samples on the same axes. Measured
rates depend on the position mix and keys within a join are
correlated. No independent implementation, target-prime yield
or timing inference follows from these counts.

## Issue cost and reproduction

Count source-level 32-by-32 products. A diagonal square uses
18, a general Montgomery multiply 21. Each projection uses
five products against three for the affine tag. For G exact
recoveries and H excess confirmations per position the first
fresh scalar margin averages
\[
 782\cdot18-2\cdot18-2\cdot21-4800\cdot2-21G-504H
 =3579.65625
\]
or .74576 per key. This charges two root checks, a scale
multiply and a root conversion. The [partitioned schedule](gfn_diagonal_join.md#arithmetic)
instead saves 26 square issues over 13 seed warps, leaving
\(26\cdot18-2\cdot18-2\cdot21-150\cdot2=90\)
products per join before fallback. The 742 recoveries occupy
676 warps, the 73 false matches another 73 confirmation warps.
Charging each occupied warp gives **−706.6875** products per
join. Reject the 12-bit issue saving. With 15 bits the balance
is \(90-(1530+14\cdot21+504)/64=\mathbf{53.625}\), just
.3575 products per terminal warp for all extra shifts, coefficient
setup, capture, traffic, occupancy and control costs. The
[one-square approach](gfn_discovery_sign_price.md#price-and-reproduction)
starts with \(13\cdot18-18-21=195\) before its own overheads.

For sensitivity only, the partitioned baseline counts
\(275\cdot18+231\cdot21+150\cdot3=10251\) products.
If the entire [variable screen](gfn_discovery_sieve_joint.md#cost-and-next-test)
scaled with this proxy and all other overheads were free,
53.625 would correspond to 9.72 T4-years. Hardware scheduling
and the underlying measured GPU plan differ. Credit **0%, 1×**
elapsed saving. Retain the [conditional 50% estimates](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years at nominal / .99
density with 1,562,267 / 1,578,064 paid jobs. Of 3.6 million
candidates 3,129,803 survived the 46-bit screen. Deeper supply
and target throughput remain modeled. The campaign includes
generation, screening, transfer, retries, recovery, testing,
proof, independent replay and audit. No training, inference,
cloud or GPU work was required. Prioritize the simpler one-square
tag for any matched device comparison.

SHA-256 on each ordered fresh k array as 64 little-endian uint64
values, first 12 bits then 15 bits

~~~text
449f02a2b4f8918ae5b11991bb6a50af819abe3549c322f087e7023c9cb2e5f3
bdfb030b14ed0b6790b6f52136bb696c845ca39e4b98af6538c1428152fe6a8f
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_quarter.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_quarter.py --wide
~~~

The first run used 2.41 CPU / 2.56 elapsed seconds, peak
79,872,000 bytes. The warp replay and second panel used
1.26 CPU / 1.28 elapsed seconds, peak 76,070,912 bytes.
Both used one low-priority M4 thread.
