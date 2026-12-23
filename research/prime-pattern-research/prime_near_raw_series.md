# One geometric field sum per unscreened line

## Protocol · 2026-12-20

Can a reader use just one geometric sum at a time,
without survivor ordering, an irregular split mask,
a cubic moment or any discovery sieve? Use independent
uniform starts and odd slopes on the [wrapped population](prime_near_affine_trials.md),
zero prior exclusions, no clustering assumption and only
the same global lower prime fraction. Give the reader a
fixed length \(n\) and return
\[
 F(A)=\sum_{i<n} z^i P((A+iB)\bmod 2^{2040})
\]
in a binary field with distinct nonzero powers, where
\(P\) is the [primitive representation parity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
Use one common field of degree 24 if possible and 28
as a control. Decode the first nonzero answer by an
inverse power lookup. Prove just one candidate and
budget a signed independent replay even after failure.

* Test geometrically increasing independent block lengths.
  Use a singleton as sufficient for success, a zero-mark
  block as sufficient to continue and count every earlier
  multiple-mark block as failure. Derive the best
  single-block bound from the first two inclusion moments
  given a later success floor. Compare doubling with
  growth factors 3/2, 4/3, 5/4 and 9/8. Start at one
  and round each next length up. Clip at \(2^{24}-1\)
  or \(2^{26}-1\), repeating the final length up to
  eight times in total. At high density one may truncate
  the proof of success at any prefix. Require a floor
  above .51 before .002002 execution loss for **every**
  admissible density. Rank qualifying menus by total
  raw indices then number of blocks. Test the same
  policy at a 10% lower density.
* Certify the full density interval with rational
  bounds or outward-rounded arithmetic, including
  intervals where the usable prefix changes. Check
  all subsets of eight sites, empty, singleton and
  multi-mark blocks, and an explicit multi-mark
  alias. Compare actual decoding and the sufficient
  event by independent enumeration. Verify irreducibility
  and power order, inverse lookup and boundary exponents.
  Charge raw generation, randomness, all failed blocks,
  table setup, storage, handoffs, one primary, one replay
  and 75 reserve days at both linear rates. Price a
  positive probability of reader failure. Record total
  and per-site time ceilings for the unknown computation.
* Test the exact endpoint reduction independently derived
  by two prime-researchers. Difference adjacent geometric
  sums, then use a forced zero in a short multiple of
  the length step, in either direction, to transfer
  [middle-cut rank](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md)
  to the all-start reader. Check small wrapped fields,
  planted negative controls and the full-width arithmetic
  constants. For imperfect independent readers try applying
  the [single-choice majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.md)
  separately by draw even if the final decoder combines
  all their outputs. Reject any argument that assumes a
  scalar prime density for the approximate selector or
  treats characteristic-two rank as real rank.
  No GPU, cloud, large sieves, training or new labels.

### Aligned starts before the arithmetic replay

A prime-researcher suggested shifting a uniform start
back to the preceding aligned point and paying for
changed endpoints. Test a direct alternative. Draw
\(A\) uniformly among multiples of \(h=2^a\) and \(B\)
uniformly odd. For \(h\mid n\) try to prove uniform
single-site inclusion and an upper pair factor
\(1+h/n\) relative to squared marginal. Claim **no
loss** when \(h^2\mid2n\). Split by the valuation of
the difference and condition on \(B\bmod h\) for low
valuations. Check all aligned lengths and distinct pairs
for periods through 32, and full slope versus
\(B=1\bmod4\) where the exact condition holds. Force
a counterexample to dropping the divisibility condition.

For the best unscreened menu test lengths rounded down
to the nearest positive multiple of \(h^2/2\) for
\(h\) the largest power of two with \(h^2\le n/8\),
using one when necessary. Compare to rounding down to
a multiple of the largest power of two at most \(n/32\),
using the general pair loss. Price actual lengths and
require the same .51 gross floor. Account for whether
the exact endpoint reduction still applies on the
restricted domain, and whether the real selector
obstruction changes. Keep the original unaligned
comparison even if a refinement succeeds.

For the uniform upper density use .07, already above
the global TF43 survivor upper bound regardless of
whether the sieve is run. Use a fixed-point denominator
of \(10^{16}\), successive intervals with ratio at
most 1.01 and the smaller of the two endpoint values
of the concave update on each interval. For menus that
do not certify .51 test a point upper bound on the
same guarantee at the low endpoint, at \(1/16\)
and at .069. A failure of this certificate alone
does not rule out success. For the selected menu
print a 10% density stress test, overflow-free calendar
at both linear prices and the effect of \(10^{-4}\)
absolute failure probability per field answer. Charge
1,060 seconds per draw plus .0010003 second per slot,
80 seconds per started 41,524,201 random bytes and
7,200 seconds for all inverse lookups and recovery.

For \(h^2\mid2R\) and \(h\mid n\), a prime-researcher
suggested the exact necessity witness \(x=1,y=1+h/2\).
Check the excess numerator \(h^2\min(r,h/2-r)\) over
\(n^2\) at denominator \(R^2\), with
\(r=(n/h)\bmod(h/2)\). Test the independent selector
bound at summed real output-indicator rank \(2^{490}\)
after balancing the remaining high and low digits.

## Results

**One field word per raw block is sufficient** in the
information model. Take 41 independent draws, starting
at length one, replacing \(n\) by \(\lceil3n/2\rceil\)
and clipping the last draw to \(2^{24}-1\). No physical
trial sieve, precomputed survivor order or split mask
is needed. Use just the first geometric sum on each
block. This gives a **.51712510** floor after the stated
error debits, subject to the global density assumption.
All sums together have **19,843,404 to 20,507,817 seconds**
to run. The experiment supplies no implementation of the
prime-dependent part of that computation.

### The weaker promise sufficient for the reader

Let \(R=2^{2040}\) and fix the entire set of prime
labels before the draws. Use the [original population](prime_near_supply.md)
of distinct 100-million-digit integers, zero prior
exclusions. Let \(\theta\) be the true prime fraction.
Assume \(\theta\ge\rho=3.6999/(332192808\log 2)\).
Also \(\theta\le2.999/43+3\cdot10^{-18}<.07\)
from the [finite TF43 survivor bound](prime_near_depth.py),
whether or not the sieve runs. This gives over
\(2^{2014}\) primes conditionally. Each draw is a
permutation prefix. Repetitions across draws are charged.

For each draw the reader need only return zero on an
empty block and the correct tag on a singleton. Responses
on blocks with two or more marks may be arbitrary.
Use the first nonzero word, treating invalid tags as
failure. If the first nonempty block is a singleton,
its tag recovers the precise physical slot. All earlier
responses must be zero. This permits individual readers
that never compute a representation count on dense blocks.

Specifically, the [field implementation](theta_decode.py)
verifies that \(X^{24}+X^4+X^3+X+1\) is irreducible
and \(z=X\) has order \(2^{24}-1\). Take the single
word \(\sum_{i<n}z^i P((A+iB)\bmod R)\) as an exact
specification. The inverse lookup needs at most 4,096
baby steps and 4,096 giant steps on a nonzero answer.
A table of powers and indices in two 32-bit words
per record fits 32 KiB before indexing overhead.
Check \(i<n\) and the power again. A multi-mark
alias never establishes primality. An accepted slot
requires the [deterministic proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
and independent signed replay on the original label.

### Bounding the entire density range

Let \(Y\) count marked positions of one draw of length
\(n\), and suppose \(EY=u=n\theta\) and
\(E[Y(Y-1)]\le c u^2\). The [odd-stride sampling law](quadratic_line_stride.md)
gives \(c=1\) for uniform starts and uniform odd steps.
The aligned versions below use the same calculation
with an explicit adjustment. For a probability floor
\(g\) on subsequent independent draws, the current
sufficient event has probability at least
\[
 \Pr(Y=1)+g\Pr(Y=0)\ge
 L(u,g)=g+(1-g)u-(1-g/2)c u^2 .
\]
Indeed \(g+(1-g)Y-(1-g/2)Y(Y-1)\) takes values
\(g,1,0\) at counts zero through two and decreases
thereafter. For \(cu\le1\) the bound is attained under
these two moments by masses \(1-u+cu^2/2,u-cu^2,cu^2/2\).
This sharpness concerns the moment constraints alone.
Apply \(\max(0,L)\) in reverse order starting at zero.
This works despite overlaps because the prime population
is fixed and the random seeds are independent.

On a density interval use the smaller endpoint value
of \(L\) by concavity in \(u\). Its slope in \(g\) is
\(1-u+cu^2/2\ge1/2\), so substituting any valid lower
bound on the entire suffix is safe. The [replay](prime_near_raw_series.py)
uses a denominator \(10^{16}\), rounds each stage
down by integer division, begins at a lower rounding
of \(\rho\) and advances by a factor at most 1.01.
A tail where every \(u\ge1\) may be ignored. At the
chosen menu the lowest certified interval starts at
\(1.60684616\cdot10^{-8}\). These inequalities are
uniform deterministic bounds on probabilities.

| Growth | Last length | Draws | Raw positions | Gross floor |
|---|---:|---:|---:|---:|
| 3/2 | \(2^{24}-1\) | 41 | 52,653,163 | .52322710 |
| 4/3 | \(2^{24}-1\) | 57 | 78,578,881 | .66003783 |
| 5/4 | \(2^{24}-1\) | 72 | 98,430,799 | .71632338 |
| 9/8 | \(2^{24}-1\) | 129 | 163,411,160 | .77328037 |
| 3/2 | \(2^{26}-1\) | 45 | 248,730,931 | .61394385 |
| 4/3 | \(2^{26}-1\) | 62 | 327,540,773 | .68348646 |
| 5/4 | \(2^{26}-1\) | 78 | 378,592,876 | .71632338 |
| 9/8 | \(2^{26}-1\) | 141 | 669,759,799 | .77328037 |

Doubling failed the .51 test even at eight copies
of either cap. At density \(1/16\) the singleton
certificate reaches only .47883618. This evaluates
the moment guarantee, leaving other decoding rules open.
The larger-cap control used degree 28, with generator
\(X\) modulo \(X^{28}+X+1\). At 10% lower assumed
density the selected 41-draw floor falls to .49291157
before losses.

### Exactly how far can the start be aligned?

Let \(h=2^a\mid R\). Choose \(A\) uniformly among
multiples of \(h\) and \(B\) uniformly odd. Suppose
\(h\mid n\), write \(m=n/h\) and let \(w=B^{-1}\)
modulo \(R\). For each physical site \(x\) and fixed
\(B\), exactly \(m\) ranks satisfy \(i=xw\bmod h\),
each giving one allowed start. The marginal is \(n/R\).
If \(h\nmid n\), site zero instead has inclusion
\(h\lceil n/h\rceil/R>n/R\).

For distinct \(x,y\) put \(v=\nu_2(y-x)\). If
\(v\ge a\), the signed rank gap \(k\) is a multiple
of \(h\). For each feasible gap the intersection of
the two rank intervals has exactly \((n-|k|)/h\)
ranks in the required residue. This is the original
pair law averaged over odd steps, bounded by
\((n/R)^2\). For \(v<a\), condition on \(w\bmod h\).
Given inclusion of \(x\), its rank is uniform among
the \(m\) allowed ranks and independent of the higher
bits of \(w\). The gap \((y-x)w\bmod R\) is uniform
in its class modulo \(h2^v\) when \(h^2/2\mid R\).
Thus if **\(h^2\mid2n\)** the other rank falls in
the block with conditional probability exactly \(n/R\).
For \(h\ge4\) the same proof works with \(B=1\bmod4\).
For \(v\ge a\) in that restricted case, pairing opposite
gaps preserves the total since their intersection counts
are equal and opposite slopes cover the two odd classes.

The condition is sharp for universal marginal and pair
control when \(h^2\mid2R\). For \(h\ge4\) put \(H=h/2\).
Take \(x=1,y=1+H\). Write \(w\bmod h=2u+1\), with
\(u\) uniform below \(H\). Given inclusion of \(x\)
its rank is \(2u+1+ih\), with \(i\) uniform below \(m\).
The partner's block number \(j\) obeys
\[
 j-i=u+[u\ge H/2]\pmod H.
\]
The high bits of \(w\) make all lifts equally likely.
The right side duplicates zero and omits \(H/2\).
For \(m=tH+r,\ 0\le r<H\), the number of block pairs
with difference \(c\bmod H\) is
\(Ht^2+2tr+|[0,r)\cap([0,r)+c)\bmod H|\).
The duplicated residue gives excess
\(r-\max(0,2r-H)=\min(r,H-r)\) in the sum over \(u\).
Multiplying by the marginal and the uniform lift
probability gives
\[
  \Pr(x,y\ {\rm included})=
     \frac{n^2+h^2\min(r,H-r)}{R^2}.
\]
This exceeds the target whenever \(H\nmid m\).
The cases \(h=1,2\) follow from the marginal and
sufficiency. The witness is for unrestricted odd slopes.

For coarser alignment use a uniform upper bound that
requires only \(h\mid n\). With \(v<a\) write the
absolute rank gap \(qh+r,\ 0<r<h,\ \nu_2(r)=v\).
For either sign at most \(m-q\) first ranks satisfy
the required class. Each gap has \(2^v\) possible
slopes, and there are \(h/2^{v+1}\) remainders for
each \(0\le q<m\). Summing these counts and dividing
by \((R/2)(R/h)\) bounds inclusion by \(n(n+h)/R^2\).
This gives \(c=1+h/n\). It allows a coarser grid
without assuming randomly distributed marks on it.

### Clock and sensitivity

Round each length of the selected menu as specified
in the protocol. All three schedules pass the .51
gross test. Debit .002002 execution probability and
.0001 per field answer, taken as an unconditional
bound on a wrong required response on each draw.
No independence between these errors is required.
The guarantee concerns the first singleton after
empty blocks, so incorrect outputs on larger supports
do not incur a further charge.

| Start grid | Maximum \(h\) | Raw positions | Gross floor | After debits | Gross at .9 density |
|---|---:|---:|---:|---:|---:|
| Uniform | 1 | 52,653,163 | .52322710 | .51712510 | .49291157 |
| Exact | 1,024 | 51,475,446 | .51736492 | .51126292 | .48688072 |
| Coarse | 262,144 | 52,004,155 | .51836643 | .51226443 | .48820773 |

Charge one M4 thread .0010003 second per raw slot,
1,060 seconds per draw, 80 seconds for all random
inputs and two hours for inversion, checks and recovery.
Generate the raw positions by modular addition in a
stream. The 41 start and step pairs use 20,910 bytes.
Even holding all ranks as 32-bit integers fits 202 MiB.
Use one T4 primary and a signed independent replay,
each charged 332,198,947 square equivalents at .0066899224
seconds, plus 332,200,996 and 332,211,232 linear actions
at zero or 1 ms respectively per action in the two
clock scenarios. Include two seconds per handoff and
75 reserve days. A full reader must pay its additional
arithmetic, storage, validation, failures and retries
within the remainder.

| Start grid | Fixed CPU seconds | Reader seconds, 0 ms | Reader seconds, 1 ms | Seconds per raw site, 1 ms |
|---|---:|---:|---:|---:|
| Uniform | 103,408.96 | 20,507,816.69 | 19,843,404.46 | .37687 |
| Exact | 102,230.89 | 20,508,994.76 | 19,844,582.53 | .38552 |
| Coarse | 102,759.76 | 20,508,465.89 | 19,844,053.66 | .38159 |

### Exact sums on every start

Fix any odd \(B\), \(1\le n\le2^{26}\), and nonzero
geometric weight \(z\) over any field. Write \(T\)
for cyclic shift by \(B\) on starts. Then
\[
      G=F-zTF=P-z^n T^n P.
\]
Two prime-researchers independently gave the following
way of eliminating the last unknown endpoint. Among
\(0,nB,\ldots,8192nB\bmod R\) a circular gap is at most
\(R/8193\). Thus some \(1\le t\le8192\) gives a signed
\(d=tnB\bmod R\) with \(0<|d|\le R/8193\).
The 207 active primes through 2927 have product greater
than \(R\), so one of them, \(q\), does not divide \(d\).
Choose a sign so \(A\pm sd\) stays in the physical
interval for \(0\le s<q\), using just the half of
the interval containing \(A\). Some such \(s\) forces
a known composite root modulo \(q\).

Telescope \(G\) for \(st\) steps of length \(nB\)
in the chosen direction. Backwards uses \(z^{-n}\).
The terminal prime bit is zero. At the middle digit
cut each cyclic translation costs at most a factor
two in rank by the two carry cases. Each translated
\(G\) therefore costs at most four times the rank of
\(F\). Whether a step is included depends on the
chosen half and \(A\bmod q\), of rank at most \(q\)
per direction, by grouping low digits by residue.
Entrywise products multiply rank upper bounds. Hence
\[
 {\rm rank}(P)\le8tq^2\,{\rm rank}(F)<2^{40}{\rm rank}(F)
\]
under the density hypothesis. The [prime-bit lower bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md)
give rank above \(2^{131}\) over any field and above
\(2^{933}\) for real geometric sums. This transfer
requires exact values at all starts, including \(A+B\).
It cannot be applied directly to an aligned or
singleton-promise reader.

### Approximate readers across independent draws

Even with arbitrary errors and no density assumption,
a restriction on **real output-indicator ranks** survives.
Fix all reader coins and slopes in advance. Each block
reports one word computed from its own start. Postprocess
the words jointly to choose at most one block and
one slot, or abstain. Let \(K\) sum the real matrix
ranks of all output-value indicators across all draws,
cutting each uniform \(A/h\) into balanced low and high
digits. For any fixed other outputs, each chosen-slot
indicator is a sum over disjoint sets of local values.
Its rank summed over slots in that draw is at most
that draw's contribution to \(K\).

In each block a chosen index has the form
\(h((A/h+\lfloor iB/h\rfloor)\bmod (R/h))+iB\bmod h\),
where the final residue denotes \((iB)\bmod h\).
Translate each selector to that coordinate before
applying the [single-choice sieve majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcut.md).
Translation preserves the normalized squared norm
and costs at most twice the rank. Each odd prime in
the same band still gives two roots because \(h\)
is a power of two. Both sides of the balanced cut
have size at least \(2^{1010}\) for \(h\le2^{20}\).
Thus the same large-sieve calculation bounds the
oscillating norm by
\(\epsilon=8(2^{-271}+2\cdot2^{746.5-1010})\).

For each block condition on all other outputs.
Independence makes its own start uniform. Average
the squared selector norms over the conditioning.
Their sum across blocks and slots is at most one,
since at most one choice is made. Cauchy bounds
the total oscillating contribution by
\(\epsilon\sqrt{2K}\). The constant term multiplies
the probability of any selection, also at most one.
With \(\mu\ge1.0131028\) the majorant therefore gives
\[
 \Pr(\text{prime selected})\le
 \frac12-\frac{(\mu-1)^2-\epsilon\sqrt{2K}}{4\mu-2}
 <.499947\qquad(K\le2^{490}).
\]
This applies even to an approximate reader judged
only by the final choice. For example, if every one
of the 24 output bits per block has real indicator
rank at most \(2^{19}\), the value indicators give
\(K\le41\cdot2^{24}(1+2^{19})^{24}<2^{490}\).
This is a restriction on separate low-rank real
readers with a decoder seeing just their outputs.
It leaves early mixing of the digits, nonlocal
computation and finite-field rank under nonlinear
decoding open.

### Checks

The [replay](prime_near_raw_series.py) tested 76,356
ordered pair cases through period 32, including 56
witness panels with ten strict excesses. All 256
eight-site supports passed the actual decoder versus
the sufficient event. There were 768 false tag aliases.
Of 34,816 endpoint differences, 2,304 failed when
the endpoint was omitted and 4,928 when the shift
weight was omitted. The product of the 207 active
primes has 2,050 bits. Both field generators and
boundary inverse powers passed. An independent
prime-researcher checked 222 alignment panels through
period 128 with 1,574,616 ordered pair comparisons
under exact divisibility and 59 strict counterexamples
outside it. Other independent endpoint checks used
1,966,080 decisions. These are finite controls and
algebraic bounds, with no measured prime enrichment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_raw_series.py
~~~

One low-priority M4 run took 1.18 CPU and 1.25 wall
seconds, peak RSS 61,767,680 bytes. Auxiliary checks
untimed. No new labels, target powers, GPU or cloud.
