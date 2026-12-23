# Private rows on a legal common high-word shift

## Protocol · 2026-12-20

Follow the [positive-displacement test](prime_norm_window_joint_sections.md)
with the actual [56-quartet schedule](prime_norm_window_strips.md).
The [sliding proof](prime_norm_window_zero.md) and
[mixed differences](prime_norm_window_mixedsteps.md)
already analyze legal high-word increments. Here the target is
a finite identity minor for the individual marks on one legal
common-shift interval. Fix the 56 passing wheel words arbitrarily.
Choose the relative high words once, keep all 7,284 guards, and
require every tested slot to continue passing the wheel.

* Align the 56 base labels modulo a shared pool of \(2^{18}\)
  primes \(3\bmod4\) between \(2^{25}\) and \(2^{26}\).
  Separate them at 55 spare primes. Predict that at most six
  exceptional gap types need larger primes. Test the budget
  for arbitrary low-word restrictions on the bases and the
  common shift. Keep just one factor of each prime in the
  modulus, then debit the forbidden square lifts under the
  Dirichlet GRH prime bound.
* Predict private prime rows and private composite marks with
  a fixed square cofactor on the same legal orbit, including
  all \(2^{3400000}\) residues of the common increment. Check
  the full rank of the joint mark and prime flags, including
  a constant column. Check which of the original displacement
  residues remain possible.
* Replay on two legal miniature quartets with two ranks, four
  translates, wheel through 11, one guard at 7, \(A=2\),
  \(Y=2^{60}, P=2^{73}\). Use the first and last passing
  wheel words. Prescribe opposite low bits on the starting
  high words. Use the first eight primes \(3\bmod4\) above
  11 to align, the ninth to separate, and greedy assignment
  in increasing compatible-pool size. Try both common low
  bits on the unwrapped interval, with square cofactor 13 for
  false rows. Verify primality by a deterministic bounded
  test. Require every rival valuation, all wheel residues,
  all real translates and the guarded fifth translate. Force
  a squared rival factor, break alignment, break the squared
  guard and check a repeated-row rank loss. Reject any failed
  identity or undetected control. Also check a direct signed
  enumeration on 512 small levels.

Use small exact offline arithmetic on one low-priority M4
thread. No production candidates, labels for training, holdout,
GPU, cloud or calendar credit.

## Result

Fix **any** 56 passing wheel words and any prescribed low
166,100,000 bits of each initial high word. The remaining
bits can be chosen once so that all 56 high words can move
together on one legal interval. Under Dirichlet GRH, for
every slot and every residue of this common increment modulo
\(2^{3400000}\), there are more than \(2^{166133390}\)
rows of **each** kind:

* the specified slot is prime and is the only parity mark,
* the specified slot is composite and is the only parity mark.

There are also empty rows unconditionally. All slots pass
the wheel and all guards on every row. The relative high
words in this construction are specially chosen. The
argument establishes exact finite rank on a legal set
of inputs, with no estimate of the cost of a single
evaluation at a random input.

The [shift-comparison refinement](#rank-on-typical-orbits)
also proves full joint rank for typical relative high words
with 30,000 low bits of the increment fixed. It uses a
different witness for each pair of shifts and mask.
The private rows above apply on the deliberately aligned
orbit.

## The legal variable

Use \(r=166096404,\ X=2^{2r}, P=X/2^{18}\),
\(A=2^{110730963}, K=AWJ\). The wheel \(W\) contains
the primes from 5 through \(2^{25}\), and \(J\) is
the product of the 7,284 guard primes. Put \(C=W/J\),
\(L=221229713-\operatorname{bits}(C)\) and \(Y=2^L\).
The [wheel size](prime_norm_window_middle_lanes.md)
gives \(K<2^{159249935}\) and \(J\ge2^{116054}\).
Thus \(C=K/(AJ^2)<2^{48286864}\) and \(L\ge172942849\).

For a fixed passing wheel word in quartet \(j\), let \(b_j\)
be its rank-zero, translate-zero label at high word zero.
Choose initial high words \(0\le z_j<Y/4\). For a common
integer \(Y/4\le h<Y/2\) use the label
\[
 N_{j,i,d}(h)=B_j+72(iK+dP)+72Kh,\qquad B_j=b_j+72Kz_j
\]
with \(0\le j<56,\ 0\le i<32768,\ 0\le d<4\).
The actual high words \(z_j+h\) stay in range, with
their integer differences fixed. Every allowed wheel
residue persists because \(W\mid K\), and every guard
square persists because \(J^2\mid K\). The physical
bounds \(X<N<2X\) hold throughout by the
[guarded construction](prime_norm_window_translates.md).

The change in the coefficient index is \(n=Kh\).
The earlier conjugate-column index \(n\bmod M\),
\(M=A/2\), is always zero. Even changing a wheel word
changes the index by a multiple of \(A\), as do rank
and translate changes. Hence on legal differences every
other original residue column vanishes. The new residue
is \(h\bmod 2^b,\ b=3400000\), equivalently
\(n/A\bmod 2^b\) up to multiplication by the odd unit
\(WJ\). This restriction uses genuine additional low
bits after the fixed ones.

## Making one pool serve every target

Use a pool of \(s=2^{18}\) primes \(p\equiv3\bmod4\)
in \((2^{25},2^{26})\), plus 55 distinct spare primes
of the same kind. Even the class \(3\bmod8\) suffices.
The [explicit small-modulus bound](quadratic_line_radius_strip_coset.md)
gives a count at least
\[
 \frac{2^{25}/4-2.072(\sqrt{2^{26}}+\sqrt{2^{25}})}{19}
 > 430000 .
\]
At the pool primes require \(B_j\equiv1\bmod p\)
for all \(j\). At the spares require \(B_j\equiv j+1\bmod p\).
The slope \(72K\) is a unit at all these primes.

Call \((i,d)\) a position. For two different positions,
write their difference as
\(g(a,e)=72(aK+eP)\), where \(|a|\le32767,\ |e|\le3\).
These gaps are nonzero since \(32767K<P\).
No pool prime divides a gap with \(e=0\).
For a fixed nonzero \(e\), a pool prime divides at most
one such gap as \(a\) varies, since \(65534<p\).
Therefore at most one \(a\) per \(e\) loses more than
half the pool. For each of at most six exceptional gaps
add a separate prime \(3\bmod4\) in \((2^{40},2^{41})\)
avoiding the gap, and require the same alignment as at
pool primes. The [large-prime bound](prime_norm_window_joint_sections.md)
gives over \(2^{40}/116\) choices, while a nonzero
gap below \(2X\) has fewer than \((2r+1)/40\) prime
divisors in that range.

Each \(z_j\) now takes one CRT class. The odd modulus has
fewer than \(26(s+55)+6\cdot41=6817420\) bits in its
base-two logarithm. Appending arbitrary low 166,100,000
bits still leaves the total exponent below \(L-2\).
Choosing least nonnegative representatives proves the
claimed range. This fixes the entire common-shift orbit
before choosing a target, its witness type or its residue.

## Choosing a private row

Fix an anchor slot \((j_*,i_*,d_*)\). For each of the
131,071 other positions choose a distinct aligned prime
which avoids its gap from the anchor position. Give any
exceptional gap its designated prime. Each remaining
position has at least \(s/2=131072\) choices, so greedy
assignment works. At each chosen prime the 56 labels of
that position are identical modulo the prime. Their gaps
from the anchor are nonzero modulo the prime. Assign
one spare to each of the other 55 copies of the anchor
position. Their gaps also avoid their assigned primes.

Let \(\mathcal P\) be the assigned primes and
\(Q=\prod_{p\in\mathcal P}p\). We have
\[
 \log_2 Q <26(131071+55)+6(41-26)=3409366 .
\]
Write \(N\) for the anchor label and \(g_s=N_s-N\)
for a rival slot's label gap. For every assigned prime
require \(N\equiv-g_s\bmod p\) at the slots assigned
to it. This is a single nonzero residue per prime.

Use \(f=1\) for the prime anchor and \(f=2^{31}-1\)
for the composite anchor. The latter is prime by trial
division in the replay and is outside the wheel and both
pools. Seek a prime \(\ell\) with \(N=f^2\ell\).
The restriction \(h\equiv\rho\bmod2^b\) fixes the anchor
class modulo \(72K2^b\), which is reduced because it is
odd, \(17\bmod72\) and passes the wheel. Combining the
classes and dividing by the unit \(f^2\) gives a single
reduced class for \(\ell\) modulo
\[
                          m=72K2^b Q .
\]
The \(\ell\) interval has length \(72K Y/(4 f^2)\),
with upper endpoint below \(2X\). Its logarithmic integral
divided by \(\varphi(m)\), denoted by \(D\), satisfies
\[
 D \ \ge\ \frac{Y}{4 f^2 2^b Q\log(2X)}
        \ >\ 2^{166133391}.
\]
Here \(\log(2X)<2^{28}\), \(f^2<2^{62}\).
For a rival assigned to \(p\), exclude the further
condition \(p^2\mid N+g_s\). It selects one reduced lift
modulo \(mp\) with exactly \(D/p\) main term. Several
rivals may forbid the same lift. The union bound loses
at most \((7340032-1)/2^{25}<1/4\) of \(D\).
This one-factor modulus and separate lift count preserve
the extra low bits of \(h\).

Every modulus used is below
\(2^{159249935+7+b+3409366+41}<2^r\).
The [two-endpoint bound](quadratic_line_radius_strip_grh.md)
under Dirichlet GRH costs less than \(2^{r+32}\) per
progression, allowing endpoint rounding. This follows by
using \(y\le2X\) and \(\log m'\le r\log2\) in the
displayed bound there, including the lifted modulus \(m'\).
There are fewer than \(2^{23}\) progressions including
the anchor. Hence the count after removing every forbidden
lift exceeds
\[
             \tfrac34 D-2^{r+55}>2^{166133390}.
\]
Every counted prime gives a different legal \(h\).
The anchor has \(\ell>f\) and is \(17\bmod72\).
By the [divisor identity](prime_norm_window_dissections.md)
its mark is \(\tau(f^2\ell)/2\bmod2=1\). Every rival
has an exactly single prime factor \(3\bmod4\) at its
assigned prime. Its label is \(1\bmod4\), so a second
such prime has odd exponent, making the divisor parity
zero. The rival labels are also composite.

For an empty row assign distinct pool primes to all
131,072 positions without any anchor. Impose divisibility
at all copies of each position, then choose a lift modulo
\(p^2\) avoiding at most 56 prohibited lifts. In the
variable \(h\) the CRT modulus, including any prescribed
\(\rho\), has logarithm below \(b+52\cdot131072<L-2\).
Thus every residue also has an empty row unconditionally.

## Rank and scope

For each \(\rho\) take columns equal to the slot mark
and the prime flag multiplied by \([h=\rho\bmod2^b]\).
A composite witness gives a unit vector on the mark
side, and adding the prime witness gives a unit vector
on the prime side. Thus on this single legal interval
the joint rank is exactly \(2\cdot7340032\cdot2^b\)
under Dirichlet GRH. Adding a constant column increases
the rank by one using an empty row. With separate residue
indicators instead, the empty rows add \(2^b\) dimensions.
In particular the ungated mark matrix has all 7,340,032
independent columns. In the original displacement matrix
this is the maximum attainable on legal differences
because all residues except zero vanish.

The aligned relative words are rare. For fixed wheel
words and a fixed first high word, matching its base
label on the common pool has probability at most
\(2^{-25s}+1/Y\) for each other independent uniform
high word. The total probability is below
\(2^{-55(25s-1)}\). This calculation concerns the
alignment event used in the private-row proof.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_guarded_rows.py
~~~

The [replay](prime_norm_window_guarded_rows.py) checked
64 private witnesses and two empty rows in 793 CRT trials,
discarding 43 square lifts after the anchor test. All
1,056 slot checks passed the wheel and guard, and 992
rivals had the prescribed single factor. The affine rank
was 65, dropping to 64 when the empty row was replaced
by a duplicate. Both damaged guards, eight misalignments
and 66 forced square lifts were detected. The 512 small
signed counts matched trial divisor parity and the prime
flags agreed with trial division. The larger toy labels
used the proven first-thirteen-base bound of Sorenson
and Webster, *Strong pseudoprimes to twelve prime bases*,
with the size cutoff checked on every call. The toy has
one guarded excess translate. At physical scale the
divisibility by \(J^2\) preserves all 7,284 separately.

The first offline M4 run took 0.06 CPU seconds and 0.08
wall seconds, with 17,088,512 bytes peak RSS. No physical
witness has been computed. Listing one bit per gated
column alone exceeds the annual \(2^{67}\)-bit traffic
allowance. The proof gives no lower bound on evaluating
one scalar. The [23-answer calendar](prime_norm_window_strips.md)
still requires preparation, acquisition, decoding, records
and overruns to fit 19,018,314.47 seconds after reserving
the proof and independent replay. The
[direct estimate](prime_norm_window_reciprocal.md) stays
about 138,222 years for half odds on one T4 with one
concurrent M4 thread.

## Typical-orbit refinement · protocol after the first replay

Compare two cyclic shifts of a **single** quartet mask.
On a wrap-free interval their difference has at most
262,144 labels in eight progressions. Predict that the
one-factor CRT argument separates all distinct shifts
on each segment of length \(Y/64\), with 30,000 low
bits fixed. Use injectivity to test typical joint rank
on random relative high words. Try an error radius via
the minimum pairwise Hamming distance. Require valid
modulus, prime-count and exception bounds.

For an independent finite control use the toy wheel and
guard again with \(Y=8192,\ P=2^{26}\), moving the initial
index to \(P+O(1)\) before the wheel adjustment. Factor
all labels on the two quartets by a segmented progression
sieve. For each half interval and each low bit, compare
all pairs among 16 equally spaced cyclic starts for each
quartet. Test rank 16 of the difference columns. Also test
rank 33, including a constant, over all \(16^2\) pairs
of starts of the two quartets. Record any deficient
miniatures, since the physical supply proof does not
apply at this height. Identical starts of the same
quartet must give rank zero in the difference. Compare
selected factorizations with the independent prime test.

## Rank on typical orbits

Fix arbitrary passing wheel words. Draw the 56 initial
high words independently and uniformly from \([0,Y)\).
Consider the legal cyclic motion
\[
             h\longmapsto ((z_j+h)\bmod Y)_{j=0}^{55}.
\]
Divide \(0\le h<Y\) into 64 consecutive equal segments.
In each segment restrict to any one residue of \(h\)
modulo \(2^{30000}\). Under Dirichlet GRH, except on
a single event of probability at most \(2^{-158232778}\),
**every** such segment and residue has the following
property. Every nonzero binary affine combination of the
7,340,032 mark columns and 7,340,032 prime columns has
more than \(2^{166096911}\) ones there. In particular the
joint affine rank is 14,680,065 on each restriction and
survives deletion of any \(2^{166096911}\) rows.
The joint rank with a separate constant
per residue is \(14680065\cdot 2^{30000}\) on each segment.

At most 56 segments contain a change of wrap in any high
word. At least eight segments thus give ordinary common
increments of legal high words after taking the left
endpoint as the starting draw. A version starting exactly
at the original random draw is given below.

### Separation of the words of one quartet

Choose any nonzero array of pairs of binary coefficients
on one quartet's positions. The two bits weight the mark
and prime flag respectively. For two distinct initial
words \(z,z'\), compare the resulting scalar words as
functions of \(h\) on a fixed segment. Split at their
two possible wraps. Some common piece has length at least
\(Y/256\), and there the two argument lists are ordinary
translates by a fixed nonzero difference. After adding
the two lists over the binary field, at least one pair
of coefficients survives. Indeed the highest supported
label of the larger translate is above the support of
the smaller one. Merge all repeated labels before
selecting a surviving anchor.

The remaining labels are contained in eight progressions
of at most 32,768 ranks apiece. Each has the same slope
\(72K\) in \(h\), and consecutive ranks have difference
\(72K\). We may use a fresh set of primes for this
comparison. Take \(2^{19}\) primes \(3\bmod4\) in
\((2^{25},2^{26})\), using both classes 3 and 7 modulo
eight in the earlier bound. For each such prime and
each progression, at most one rank has zero gap from
the anchor modulo that prime. Thus at most one distinct
nonanchor gap per progression loses over half the pool.
Give those at most eight exceptional gaps distinct larger
primes as above. Greedy assignment works for the remaining
at most \(2^{18}-1\) rivals. There is no need to align
the other 55 quartets for this step.

Choose \(f=1\) when the anchor coefficients have sum one,
and \(f=2^{31}-1\) for the pair \((1,1)\). The two possible
witness types then make the difference bit one at the
anchor alone. Impose the same reduced prime progression
and exclude all squared rival lifts as before. Now
\[
 \begin{aligned}
 \log_2 Q &<26(2^{18}-1)+8(41-26)=6815838,\\
 \log_2(mp)&<159249935+7+30000+6815838+41<r,\\
 D&>2^{L-8-30000-6815838-62-28}\ge 2^{166096913}.
 \end{aligned}
\]
The forbidden lifts cost less than \(D/128\), and the
endpoint errors cost less than \(2^{r+32+18}\). Thus
the two scalar words disagree in more than
\(2^{166096912}\) entries on the fixed segment and
residue. This bound holds for every nonzero mask and
every two distinct high words of that quartet.

### Conditioning and multiplicity

Fix a proposed global affine combination with some
nonzero slot coefficient. Choose one quartet where
the coefficient array is nonzero and condition on all
other high words. The other quartets and the constant
supply a fixed comparison word. By the triangle inequality
at most one value of the last high word has Hamming
distance at most \(2^{166096911}\) from this word.
Its probability is at most \(1/Y\). A constant one
alone has the full weight of the restriction.

There are \(2^{14680064+1}\) possible affine coefficients,
\(2^{30000}\) residues and 64 segments. The common
exception is therefore at most
\[
             2^{14680064+1+30000+6-L}
                         \le 2^{-158232778}.
\]
The same argument allows any prescribed 158,000,000
low bits in each independently sampled initial word.
The remaining exception bound is \(2^{-232778}\).
No independence between prime events enters the calculation.

For a common increment measured from the original draw,
keep the first interval \(0\le h<Y/2^{400}\). Its two-wrap
comparison piece has length at least \(Y/2^{402}\).
The main-term exponent falls from 166,096,913 to
166,096,519, still above the endpoint exponent 166,096,454.
The minimum affine weight exceeds \(2^{166096517}\).
For uniform initial words the probability of any wrap
on this interval is at most \(56\cdot2^{-400}\).
Including the rank exception gives failure below
\(2^{-394}\). Thus the original draw itself typically
starts an ordinary full-rank legal interval.

### Independent finite checks

The extended replay factored 65,544 labels by a segmented
sieve along the progression, including the terminal rank.
It found 444 false marks. All 264 sampled prime flags
agreed with the separate deterministic test. The 960
difference matrices all had rank 16, and all 1,024 joint
matrices had affine rank 33. Equal shifts gave rank zero
on the differences. This verifies the miniature linear
algebra and factor counts. The large bounds depend on
the explicit prime estimate under Dirichlet GRH.

The extended replay took 0.16 CPU and 0.17 wall seconds
with 20,021,248 bytes peak RSS. The two runs together
used 0.22 CPU and 0.25 wall seconds. Neither rank result
supplies a method to acquire the original bit within the
calendar. A next test would analyze one specified decision
mask on a shorter interval, where the relative number of
witnesses can matter for approximate prediction. The
distance bound here is an absolute count and its fraction
of a segment can be very small.
