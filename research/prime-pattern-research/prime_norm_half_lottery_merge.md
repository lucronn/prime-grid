# Exact whole-stride intersection and ordered comparisons

## Protocol · 2026-12-20

Take the [one-word TF25 row](prime_norm_half_lottery_window.md).
First section the ordinary seventh Euler power by the
entire Euler stride \(g=S/24\) at the one residue
\(e=(A-7)/24\). Then apply the register filter.
Compare costs of the two steps. Try to skip almost
all of the unary product using ordered intersections,
including an arbitrary common affine rearrangement
of residues modulo \(g\).

* Form the exact finite section using two sets of
  unary residues, one reflected around \(e\), each
  carrying the polynomial of its whole turns. Check
  both carries, every clip, zero coefficients and
  repeated residues against an independently expanded
  Euler product and positive norm counts. On
  \(N_j=127+480(a+j\Delta)\), take every
  \(0\le a<\Delta\) at slopes \(1,2,3,5,7,11\),
  lengths 1, 8, 17, 64 and 75. Require failures
  when dropping the carry or the last partial turn.
  Check phase reversal, a step sharing factors with
  the register period and a nonunit multiplier.
* Build a byte-at-a-time implementation of the
  register reduction after the section is supplied.
  Measure the physical length of 7,900,000 bits
  on a synthetic dense tape repeating hexadecimal
  A7, 19, D3, 45, 6B in order, most significant
  bit first. Verify its response independently by
  doubling a block polynomial and testing all three
  field evaluations. Compare the 64 output taps
  including real guards on the small rows with a
  literal rational series. Retain the normal setup,
  proof, independent replay and failure charges.
* For the expensive first step allow a sorted join
  with arbitrary skip distances, coordinate tests
  on entire congruence classes of the unary parameters,
  and an arbitrary common multiplier invertible modulo
  \(g\) and translation. Predict that whenever a
  weighted slot has a representation, even one
  relevant pair of turns forces over \(2^{13000000}\)
  mixed intervals or explicit records. Test a quadratic
  exponential sum for a missed interval, followed by
  the near-rational case on both lists simultaneously.
  Allow a common parameter period up to \(2^{49000000}\)
  and deletion of every residue repeated on either side.
  Test the constants against the physical bit limits,
  including the actual stride factorization.
* Use small whole-stride examples to compare minimum
  ordered separation cost under all affine unit
  rearrangements, and test the proof's common arc
  construction on actual sparse subsequences. Include
  two signs of the pentagonal input, a reflected partner,
  boundary coincidences, duplicate removal and the case
  where a common arc crosses zero. An interval certificate
  here can skip an entire interval when one support is
  absent. Implicit arithmetic on two nonempty supports
  is a separate question. No extrapolated timing from
  toy primes, training or physical prime search.

* Before the physical arithmetic also test the positive
  direction. Can each retained match be reported using
  just a key and two unique turn numbers, dropping
  every repeated unary residue altogether? Fix the
  slope. Use the strong dyadic restriction on the
  companion coordinate to bound the probability of
  losing any representation over the entire row.
  Aim below \(2^{-104000000}\). Test a \(2^{36}\)-event
  cap on matched keys with the exact wheel mean.
  Price both acquisition and emitting all the retained
  events into a bit array. Check presence of actual
  dropped matches at toy scale.

### Follow-up after the first replay

The listed slopes exercised no nontrivial common
factor with the physical period. Add slope 47 at
anchors zero and 46, and include a multiple of 47
in the rational-arc panel. Also test both signs of
the approximation error, real translations by integer
residues across the circle cut, and arcs on a later
turn. Compare every unit ordering at slope 11 with
its best cyclic cut. Check the grade of an interval
certificate by a second method at all the smaller
moduli. Keep the first run in the cost.

The second replay failed at the one-sided rounding
assertion in the new later-turn panel. Count every
one-sided miss there and allow the nearer of the two
adjacent lifts in the same residue class. Require
both methods to agree with the prescribed congruence
and the nearer lift to lie in the target subarc.
Keep the unrounded physical spacing test unchanged.

### Witness turns after the corrected replay

The existing later-turn control had carry zero.
Use the witness's actual two turns in every panel,
and test a carry of one, with a later turn on both
sides as well as only the right. Use ten times the
old parameters at gaps 14,000,000 and 8,900,000
so the integer mesh is finer than the test cells.
Require both nearest lifts to stay on their own
turns. Check the inverse and physical spacing panels
alone for this change.

## Result

At the physical length a supplied tape of marks took
**.078803–.103592 M4 CPU seconds** to turn into a
64-bit answer. The hard step is finding the matches
that supply the tape. At the stated dimensions one
can discard all ambiguous keys with a bounded loss
below \(2^{-104749030}\) per draw. Even after those
deletions, an ordered merge by any common affine unit
key requires over \(2^{13000000}\) records or runs on
a nonempty represented target. This last claim is for
the interval certificates specified below.

### Section before the register

Use [the window draw](prime_norm_half_lottery_window.md),
including its \(k=166096420,\ T=2^k,\ X=T^2,\ W=2^{23}\),
\(K=2^{k+400},\ J=K/2^{32}\). Here \(T\) denotes a
size. Use \(t\) for the register variable. Take
\(n=7900000,\ L=n\) or \(n+63\), \(I=e+(L-1)g\).
By Euler and Jacobi in characteristic two, the factors
\(E(z)^4,E(z)^3\) have respective exponents
\[
  a_u=2u(3u-1),\quad u\in\mathbb Z,\qquad
  b_v=v(v+1)/2,\quad v\ge0 .
\]
Clip each list to \([0,I]\). For \(0\le r<g\) put
\[
 P_r(t)=\sum_{a_u\equiv r\bmod g}t^{\lfloor a_u/g\rfloor},
 \qquad Q_r(t)=\sum_{b_v\equiv e-r\bmod g}t^{\lfloor b_v/g\rfloor}.
\]
Then
\[
   \sum_{0\le j<L} f_j t^j =
       \sum_{r<g}t^{[r>e]}P_r(t)Q_r(t)\pmod {t^L}.
\]
The two ordinary remainders add to \(e\) or \(e+g\)
according to the displayed comparison. The final
truncation is joint. Since \(e<g\), a rational factor
\(H(z^g)\) regular at zero moves outside this section
as \(H(t)\). No modular inversion of the stride is needed.

Pack the flags in order, first bit most significant.
With guards the bit array uses 987,508 bytes. Horner
evaluation of the core in bytes reduces the reversed
polynomial modulo the fixed degree-69 register
polynomial \(D\). For each possible outgoing byte
\(c\) store the remainder of \(ct^{69}\), viewing
the byte as a binary polynomial. Shift the low 61
bits by eight, xor that remainder and the next byte.
Multiply the result by the seed, read its high bit,
then shift modulo \(D\) and xor the seed for each
marked guard before the next high bit.

On 987,500 synthetic core bytes repeating A7 19 D3 45 6B,
the resulting state before multiplication was
\(\mathtt{0x189ecd7c8d4a898086}\). At seed
\(\mathtt{0x15a8326ca3182974db}\) and zero guards
the word was \(\mathtt{0x9b29699115eff879}\), with
the earliest output bit at the low end. Block doubling
and three independent finite-field evaluations agreed.
The timing includes the byte table and the word
calculation. It excludes constructing the input flags.

### A bound on losing any point by dropping repeats

Fix the slope, hence \(g=(m/24)\Delta\), and enlarge
each unary clip to \([0,Wg)\) independently of the
anchor. Call a degree bad if its residue occurs at
least twice in that enlarged list. Equal residues at
unequal degrees give a difference \(lg,\ 1\le l<W\).
Use
\[
 a_u-a_{u'}=2(u-u')(3(u+u')-1),\qquad
 2(b_v-b_{v'})=(v-v')(v+v'+1).
\]
A signed divisor specifying the first factor determines
at most one pair by the sum and difference. Allowing
both endpoints, both lists and \(\tau(2lg)\le
2l\tau(g)\), fewer than \(32W^2\tau(g)\) occurrences
are bad. Each deleted key on either side is charged
by at least one of these occurrences.

Here \(m>2^{k-458}\) gives
\(\Delta=\lfloor255X/(256Wm)\rfloor+b<2^{k+435}\)
even with \(b<J\). The [wheel count](quadratic_line_radius_strip_dense.md)
gives \(\tau(g)\le2^{28+2063688}\tau(\Delta)\), using
\(d<2^{28}\). The [elementary divisor inequality](prime_norm_half_lottery_isometry.md)
gives \(\tau(\Delta)\le21^{560000}\Delta^{1/21}\).
Rounding the exponent up and using \(21<2^5\)
bounds the total bad count by \(2^{12773142}\).

Each actual sum at a slot gives
\[
        N_j=4x^2+3y^2,\qquad x=6u-1,\quad y=2v+1 .
\]
Both coordinates are odd, \(|x|<T/2,\ 0<y<T\).
All labels are fixed modulo \(2^{d+1}\). Given \(x\),
there are at most four roots for \(y\bmod 2^{d+1}\).
Given \(y\), divide by four to get at most four roots
for \(x\bmod 2^{d-1}\). Thus a fixed bad coordinate
admits at most \(2^{k-d+4}\) companions. Each fixes
at most one anchor per slot. Over the entire random
row the probability of losing even one representation
is bounded strictly by
\[
  2^{12773142+23+k-d+4}/K
    =2^{12773142+23-d-396}\le 2^{-104749030}.
\]
This is a debit against random draws. The toy replay
includes genuine errors from ignoring repeated keys.

With unique turns on both sides, each retained match
passing the joint clip toggles a single bit, addressed
by a 23-bit index. Using the [fixed-slope wheel mean](prime_norm_half_occupied.md)
the expected number of **in-range** events is below
\(n+63\), even before deleting any. Markov's inequality
allows a cap of \(2^{36}\) events at a cost at most
.000114961047075. Subtracting both debits from
.50019250 leaves **above .50007753**, under the
original hypotheses including affordable acquisition.
The smaller 16,197,196-second allowance would permit
235.70 microseconds per event at the cap if every
other remaining cost vanished. Finding keys, rejecting
out-of-range matches and checking uniqueness are
additional work. No cap on raw joins follows here.

### Ordered certificates on the two actual supports

Take any represented slot \(j<L\). For a masked
calculation take one with nonzero weight. Pick any
witness
\[
   a_{u_*}+b_{v_*}=D_0=e+jg,\qquad
   i=\lfloor a_{u_*}/g\rfloor,\quad
   l=\lfloor b_{v_*}/g\rfloor,\quad c=j-i-l .
\]
Grant the two turns, the sign branch of \(u_*\)
(use the nonnegative branch at zero), and **any**
common parameter modulus \(1\le w\le2^{49000000}\).
Keep the two witness classes \(u=u_*,\ v=v_*\bmod w\)
on their respective turns. This allows, for example,
the full odd wheel. Other classes may be removed for
free. Sort both sets of keys \(a_u,e-b_v\bmod g\)
by \(r\mapsto hr+t_0\bmod g\) for **any** unit \(h\)
and translation, even chosen from the data. Allow
free removal of every key repeated on either side.

Consider certificates covering the remaining lists
by intervals empty of one color, individual common
keys and individual paid deletions. Arbitrarily long
predecessor or successor jumps are free within each
interval. This is a restriction on how a merge certifies
the intersection. It does not cover early termination
on one match, other pruning inside the two classes,
or an arithmetic rule for summing two nonempty lists.

Set \(R=2^{13500000}\). Before deleting repeats there
are \(R\) disjoint open arcs containing both colors.
At most \(2^{12773142}\) arcs are contaminated by any
removed key and at most one by the linear cut. Each
remaining mixed arc requires a common key, a paid
deletion or a change of color inside it. These occur
in disjoint interiors, so even allowing one endpoint
run for free gives more than \(2^{13000000}\) charges.
At a single bit of traffic per charge and 320 decimal
GB/s this exceeds \(2^{12999933}\) years.

### Why the two colors share so many arcs

Use \([p,p+B]=[0,e]\) at carry zero and \([e,g]\)
at carry one. In both cases \(B\ge e\), since
\(X/2^{33}<e<g/4,\ g>X/2^{29}\). Restrict degrees on
the two turns to
\[
     ig+[p+B/4,p+3B/4],\qquad
     lg+[p+B/4,p+3B/4].
\]
These lie inside the clip even at the last slot.
Reflection about the sum \(e+cg\) preserves the
chosen remainder interval. The integer polynomials
\(P_1=2a_u,\ P_2=2D_0-2b_v\) traverse the same real
interval of length \(B\) on the corresponding
continuous branches. Both are monotone there with
absolute derivatives below \(32T\). Each progression
therefore has \(N\ge T/(2^{40}w)\) consecutive indices,
using its own \(N\). The circle keys are the fractional
parts of \(\alpha P_s+t_0/g,\ \alpha=h/(2g)\).

If every open grid cell of width \(1/R\) contains
both colors the claim follows. Otherwise put a
triangular tent of height one in a missed cell for
one list. Its Fourier coefficient magnitudes are
\((2R)^{-1}\operatorname{sinc}^2(\pi f/(2R))\),
where \(\operatorname{sinc}(x)=\sin(x)/x\). They
sum to one by evaluating the centered tent at zero.
The sum beyond \(|f|>64R^2\) is at most
\(4R/(\pi^2\,64R^2)<1/(8R)\). The constant term is
\(1/(2R)\), while the observed average vanishes.
Consequently some \(1\le f\le64R^2\) has exponential
sum of modulus at least \(N/(4R)\).

On the consecutive progression index the quadratic
coefficient of this phase is \(\theta=fc'w^2\alpha\)
with \(c'=12\) or \(-1\). Set \(U=2^{64}R^2\) and
\(M=\lfloor N^2/U\rfloor\). Dirichlet approximation
gives a reduced \(a/q,\ q\le M\) with
\[
       |\theta-a/q|\le1/(qM)\le
                   \min(1/q^2,2U/(qN^2)).
\]
If \(q>U\), [quadratic differencing](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryweyl.md)
bounds the squared sum by
\[
 N+2\sum_{s=1}^{N-1}\min(N,1/(2\|2s\theta\|))
   \le 2^{40}(3N+q+2N^2/q)<N^2/(16R^2).
\]
Indeed enlarge the indices \(2s\) to all positive
indices through \(2N\). In blocks of \(\lfloor q/2\rfloor\)
successive indices, distinct multiples of \(\theta\)
have circle spacing at least \(1/(2q)\) by the
approximation. Summing by distance to zero gives
at most \(N+4q(1+\log q)\) per block. Use
\(1+\log q<2^{29},\ N>2^{60}U,\ q\le N^2/U\).
This contradicts the large sum, forcing \(q\le U\).

Keep the **unreduced** denominator
\(d'=|fc'|w^2q\le2^{74}w^2R^4\). Write
\(\alpha=a'/d'+\delta\). Then
\[
               0<d'|\delta|\le 2U/N^2
\]
because \(\alpha\) in lowest terms has denominator
at least \(g>d'\). Restrict both parameters again to
the witness classes modulo \(d'\), a multiple of
\(w\). The rational phases agree modulo one because
\(P_1(u_*)=P_2(v_*)\) over the integers. Thus both
lists sample the same translated real interval of
length \(Y=|\delta|B\) modulo one. Their meshes
including edge gaps are at most \(Z=32Td'|\delta|\).
In the full physical range
\[
    Z/Y < 2^{40}d'/T < 1/(16R),\qquad
    Z < 2^{160}R^2w^2/T < 1/(16R).
\]
The first spacing test has 596,306 bits of slack
relative to \(1/R\). Take an interior subinterval
of length \(\min(Y/2,1/2)\) and divide it into
\(R\) equal open cells. The mesh bounds put both
colors inside every cell, also when the arc crosses
zero. This proves the claimed alternative for all
orders. An independent prime-researcher checked the
turn construction, the Fourier cutoff, the spacing
estimates and the deletion accounting.

### Controls and measured cost

Run [the replay](prime_norm_half_lottery_merge.py)
with the [single-thread command](prime_norm_half_mix.md).
All 5,115 flags in 155 sections agreed with direct
Euler expansion and positive norm counts. Of 731
matched keys, 246 needed a carry, 622 were repeated
and 617 repeated keys contributed inside the cut.
Omitting the carry changed 86 sections, omitting the
last partial turn changed 30 and dropping repeats
changed 123. All 62 register windows agreed, four
with a common stride-period factor. Reversal errors
changed 30. Among 33,200 unit orders the 968 cyclic
minima all agreed with direct cuts. The original and
minimum run counts summed to 66 and 50. Nonunits
produced 628 intersection-count errors.

The first panel lacked a nontrivial period divisor.
The next exposed one-sided rounding failures. After
using adjacent lifts, the added turn test first caught
a shadowed turn variable in the assertion. With that
fixed all 3,456 inverse checks passed, including 72
arc crossings, four carry-one witnesses and two of
those on later turns on both sides. The one-sided
rule still missed 12 cells. Five low-priority runs
including the two assertion stops used **4.90 M4
CPU seconds**, 5.56 summed wall seconds and
53,100,544 bytes peak RSS. The last two runs checked
only the updated arc and physical-bound panels.
No hardware-scale prime test or enrichment result.

