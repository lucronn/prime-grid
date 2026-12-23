# One partly removed Euler factor and a missing lag

## Protocol · 2026-12-20

Use two independent anchors and the same slope on the
[affine TF25 wheel](prime_norm_shared_phase.md). Test
three ways of changing an individual Euler binomial.
A partial removal divides by a specific binary polynomial
factor of that binomial or of its available powers.
The earlier [whole-factor method](prime_norm_deleted_pairs.md)
deleted eight complete binomials for a 98-bit row.
Include ordinary composite, distance and execution
loss, plus .002 per whole row. Assume zero prior
exclusions. Grant no speed credit for a small
polynomial unless the Euler read itself is priced.

1. At \(p=(2^{23}+1)/3\), take a degree-46 factor
   \(F\) of order \(p\). First test \(F^2\) with
   numerator uniform below degree 92 and 44 retained
   lags. Delete endpoint credit at the youngest 43
   ages. Require a rank proof for any difference
   of two supports of size at most two, an explicit
   charge for hash collisions, random input and both
   decodes. Try a no-numerator alternative using
   \(F(1+T)^2\) and all 48 lags. Check full width
   and the optimum integer width. Compare a single
   factor at \(p=2^{21}+1\), with multiplicities
   three and four at one. Account for order three.
2. For the original degree-44 norm-one factor, keep
   **any 43 independent linear coordinates**. In
   particular try consecutive lags with numerator
   one. Test the deterministic worst projection
   via the Fourier fourth moment of the circle,
   and averaging the pair-sum intersection over
   rotations of its shift. Require the loss bound
   for every nonzero missing vector, including
   shifts that are singleton tags. Compare charging
   every possible pair as ambiguous. Check that
   this factor's full binomial is beyond the row.
3. Require .50 for the random scheme and .51 for
   each deterministic design. Check finite orders,
   divisibility, reversed register convention and
   the physical integer pricing constants. Exhaust
   all shifts at half-degrees two and four and all
   singleton and pair masks on short folded circles.
   Check the Jacobian at one against repeated tags,
   omitting the lift information as a control. Test
   every binary numerator and every short support
   difference at a smaller squared factor. Check
   an actual low-age rank failure. Keep all testing
   on one low-priority CPU thread with small words.

## Results

At full width \(n=4194303\) the following are
conditional on Dirichlet GRH and the previous
execution model, including at most .002 additional
failure probability on each whole row. All use the
[fixed shared stride](prime_norm_shared_phase.md),
zero prior exclusions, the same prime supply and
one proposed candidate. Each bit is one coefficient
at \(I-jg,\ g=s/24,\ I=(N_{n-1}-7)/24\).
Let \(T=q^g\) for the Euler series variable \(q\).
The table lists the changed binary factor in the
denominator of \(E(q)^7\). The degrees below are
in \(T\), not in \(q\).

| Denominator | Numerator | Bits per row | Net floor | Hours per bit, 1 to 0 ms |
|---|---|---:|---:|---:|
| \(F_{46}^2\) | Random polynomial | 44 | .51829160 | 51.13–55.93 |
| \(F_{46}(1+T)^2\) | One | 48 | .52461416 | 46.87–51.27 |
| \(F_{42}(1+T)^3\) | One | 45 | .51830231 | 49.99–54.69 |
| \(F_{42}(1+T)^4\) | One | 46 | .54670563 | 48.90–53.50 |
| \(F_{44}\), one omitted coordinate | One | 43 | .51704635 | 52.31–57.23 |
| \(F_{44}\), complete | One | 44 | .57510896 | 51.13–55.93 |

The previous whole-deletion certificate used 98
coefficients per row for .53317527. Here the first
four designs remove a **proper polynomial divisor**
of the seven available copies at one Euler index
inside the row. For the last two, the complete
binomial at the relevant index is beyond the window.
Its proper divisor still acts at the requested
addresses. There is no saving from deleting that
entire binomial. The computational problem is to
obtain the listed coefficients, including the
arithmetic effect of partial division.

### Field and probability conventions

The [replay](prime_norm_one_index.py) chose these
reciprocal irreducible binary polynomials by sparse
search. Bit \(i\) of the hexadecimal integer is the
coefficient at \(T^i\).

| Factor | Hexadecimal | Order \(p\) of \(T\) |
|---|---|---:|
| \(F_{42}\) | 0x60800200083 | \(2^{21}+1=2097153\) |
| \(F_{44}\) | 0x120400400409 | \(2^{22}+1=4194305\) |
| \(F_{46}\) | 0x410004900041 | \((2^{23}+1)/3=2796203\) |

Each passes the Frobenius identity and gcd tests
for all prime divisors of the degree, with exact
order by powering at every prime divisor of \(p\).
Each divides \(1+T^p\). In degree \(2h\) the
elements \(T^j\bmod F_{2h}\) have norm one over
the field of size \(2^h\). Distinct tags \(x,y\)
are determined as an unordered pair by their sum
\(S\ne0\) since \(xy=S/S^{2^h}\). A singleton and
a sum of two distinct tags can coincide only if
the subgroup has a nontrivial cube root. With
\(F_{42}\), parity at one distinguishes them.

Use the [lag basis change](prime_norm_deleted_pairs.md)
for numerator one. With all \(d\) lags of a
degree-\(d\) reciprocal denominator this recovers
the sum of powers of \(T\) at the reversed ages.
Losing one lag of that full vector is a linear
projection with a one-dimensional kernel even at
the first ages. No initial ages are discarded in
the deterministic designs.

Write \(L=2^{21},\ U=.2811038975,\ V=.2811039304,\)
\(C=.0790194197,\ u=nU/L,\ f_*=n(n-1)C/L^2\).
The baseline success is
\[
 (2-u)(u-f_*/2)-.002002-2^{-60}
                -2n\epsilon/L-.004,\qquad
 \epsilon<8.4\cdot10^{-9}.
\]
For deterministic loss of at most \(A\) singleton
positions and \(B\) pairs per row, subtract
\((2-u)(AV/L+BC/L^2)\). This uses the
[conditional first-occupied calculation](prime_norm_deleted_pairs.md).
At fixed slope first multiply the actual nonnegative
credit by \(1+\Pr(\text{blank})\ge2-\mu\), then
insert the single-row lower bound and monotonicity
in \(\mu\). Only then average the factorial moment
and losses. No independent prime flags or uniformity
within the set of pairs are needed. For all designs
use the blank response first and a consistent priority
rule on ambiguous outputs.

### Distinguishing two copies of a residue

Take \(D=F_{2h}(1+T)^m\), \(2\le m\le4\), and
\(p\le n<2p\). There are \(c=n-p\) residues
with two possible ages, \(a,a+p\) for \(0\le a<c\).
Modulo \((1+T)^m\) their difference is
\(\delta_a=T^a(1+T^p)\) and is nonzero since
\(p\) is odd. Thus all singletons are distinct.
Also \(\delta_a=\delta_b\) iff
\(a\equiv b\bmod d_0\), where \(d_0\) is the
smallest power of two at least \(m-1\). Indeed
\(1+T^{|a-b|}\) has multiplicity at one equal to
the two-part of \(|a-b|\).

For two different base residues the field sum
recovers the residues. Ambiguity requires that
both can be lifted and that their differences
\(\delta_a,\delta_b\) agree. In this case four
lift choices give two different outputs, costing
two pairs. A same-residue pair has zero field
sum and its second response is just \(\delta_a\).
These cannot coincide with a blank. If \(c_j\)
counts repeated residues in class \(j\bmod d_0\),
the precise number of lost pairs is therefore
\[
 \sum_{j:c_j>0}\left(2\binom{c_j}2+c_j-1\right)
                     =\sum_{j:c_j>0}(c_j^2-1).
\]
Test all at most four lifts after the field
decoder, or choose the smallest compatible
repeated residue when the field sum vanishes.
At \(m=2,\ p=2796203\) this gives 1,954,683,609,999
missed pairs at full width. The best width in
\([p,2^{22}-1]\) is **3,752,787** per row,
giving **.53301019**. For \(c>0\) the certificate
is cubic in \(n\), its second finite difference
is negative at both ends and linear in between,
and both neighbors were checked. At \(m=3,4\)
with \(p=2097153\) the full-width losses are
2,199,019,061,248 and 1,099,509,530,622 pairs.

### Random numerator, one squared factor

Let \(F=F_{46}\), \(D=F^2\) and choose the 92
binary coefficients of \(H\) below degree 92
uniformly. Use the same numerator on both rows,
independent of the physical draw. The series
\(H(T)/D(T)\) has a uniform initial 92-bit
state by triangular convolution, and satisfies
an invertible recurrence. Let \(P\) be a nonzero
sum of at most four distinct monomials of degrees
less than \(n\). It cannot vanish modulo \(F^2\).
Indeed, reduce the exponents modulo \(p\). There
are no zero sums of one, three or four distinct
residues, by the norm-one rule and \(3\nmid p\).
A vanishing sum modulo \(F\) therefore consists
of one or two paired repeats separated by \(p\).
It is \(1+T^p\) times a monomial or a sum of two
monomials distinct modulo \(p\). Its multiplicity
at \(F\) is exactly one.

On the recurrence state, application of \(P\) in
the shift has image dimension
\(r=\deg D-\deg\gcd(D,P)\ge46\), using the cyclic
companion representation and reciprocity of \(D\).
The image is the full solution space of the reduced
order-\(r\) recurrence, by annihilation and dimension.
Any 44 consecutive output bits are consequently
uniform. For ages at least 43 the 44 requested lags
of any such difference have this form. Younger
ages use the zero-extended series and do not have
this property. Charge every genuine prime there on
both rows by \(86V/L\). The false ordinary mark
debit already covers all positions.

For the \(N=n-43\) remaining positions the collision
probability for any two different supports of size
at most two is \(2^{-44}\). Prioritize blank and
then singletons. Charge singleton conflicts on
both rows at most \(2N^2(V/L)2^{-44}\).
For a true pair, random uniform tie-breaking among
matching pairs loses at most half the number of
other matching pairs, since \(j/(j+1)\le j/2\).
The error probability per pair is at most
\[
       \theta=2^{-44}\left(N+1+\tfrac12
                            \left(\binom N2-1\right)\right)
                  <.249995 .
\]
At fixed slope the extra pair debit in the
single-row credit is at most \(\theta f/2\),
where \(f\) is its actual prime factorial moment.
Use the same monotonicity argument before averaging.
Together the three losses are at most
\(86V/L+2N^2(V/L)2^{-44}+(2-u)\theta f_*/2
<.05681737\). The two ideal first-occupied events
are disjoint. The bound holds with the same
random numerator for both and even if the observed
first response changes the path on a failure.

Generate all responses of singletons by the
recurrence, sort or index them and look up each
complement. Count matching pairs once by their
order. To avoid enumerating a large tied bucket,
keep its ordered index range, count later partners
by binary search and sample a global rank among
these ranges. Two passes suffice. At 16 packed
bytes per age the table itself fits in 64 MiB
before indexing. Charge the 92 random bits, table
building, independent tie draws, all lookups and
working memory to acquisition. The timing model
does not assume a free compressed numerator.

### Any one missing coordinate

Write \(q_0=2^{22}\), \(g_0=q_0+1\),
\(M=q_0^2\). In the degree-44 field use the entire
norm-one circle \(G\) of size \(g_0\) as an upper
bound on the used tags. Write \(B\) for the set of
distinct pair sums, of size \(b=q_0 g_0/2\).
It is disjoint from \(G\) and zero. For any fixed
nonzero missing vector \(z\), projection identifies
\(s\) with \(s+z\). At most one singleton is lost
to another singleton or blank since a nonzero
sum specifies just one pair, and \(G\cap B\) is
empty. Pair against pair loses at most
\(|B\cap(B+z)|/2\), with at most \(g_0+1\) further
pairs lost to higher priority replies.

Use unnormalized additive Fourier coefficients,
indexing characters by the field trace pairing.
The transform of \(1_G\) is real, constant on
nonzero orbits of size \(g_0\), and equal to
\(g_0\) at zero. The number of ordered quadruples
in \(G\) with zero sum is \(3g_0^2-2g_0\), by
uniqueness of distinct pairs. The sums of squares
and fourth powers of the \(q_0-1\) nonzero **orbit
values**, one value per orbit, are therefore
\[
 S_2=q_0^2-q_0-1,\qquad
 S_4=2q_0^3-2q_0^2-3q_0-1.
\]
These follow by subtracting the principal term
from the two Parseval identities and dividing
by orbit size. For each orbit value \(K_0\),
Cauchy on the rest gives
\(K_0^4+(S_2-K_0^2)^2/(q_0-2)\le S_4\).
The left side increases past
\(K_0^2=S_2/(q_0-1)\) and already exceeds the
bound at 92,705. Every orbit value is one modulo
four because the sum of the circle elements is
zero, so each character is negative an even
number of times. Thus \(K_0\le92701\).

The intersection size is constant on \(zG\).
Average the Fourier autocorrelation formula over
that orbit. Every nontrivial character contributes
a multiplier at most \(92701/g_0\), so Parseval
on \(1_B\) yields
\[
 |B\cap(B+z)|\le
       \frac{b^2}{M}+
       \frac{92701}{g_0}\left(b-\frac{b^2}{M}\right)
         \le 4495252628857
\]
after taking the integer part. We can thus charge
one singleton and **2,247,630,508,734 pairs**
including all priority conflicts. The result is
**.51704635** with any fixed rank-43 binary
projection of the full register. This includes
the first 43 lags without a random numerator or
a startup correction. With no pair credit the same
calculation gives only .34788209.

Fill the missing bit in both ways. Undo the basis
change, solve for up to two tags by the
[quadratic decoder](quadratic_line_radius_strip_singular_one_word.py)
and check the field, subgroup and age range. Reject
any inconsistent root. A word outside the supported
sum set need not have a solution of the quadratic.
Use baby steps and giant steps with at most 2,049
small records on either side. Pick the highest
priority valid reply, preferring blank. This needs
only two trials per row. The argument above is
uniform over the omitted direction.

### Controls and costs

The [replay](prime_norm_one_index.py) matched 126
small folded designs including 3,497 missed pairs.
Omitting the repeated-root information lost 711
singletons. All 56 short support differences on
ages three through eight gave uniform four-bit
histograms over the 256 numerators. Age zero
alone has only two responses. At half-degrees
two and four all 15 and 255 shifts obeyed the
projection bounds, with maximum overlaps six
and 78. All physical polynomials passed binary
order, divisibility, register and irreducibility
checks. Two prime-researchers independently
checked the fold count, random-state argument,
orbit estimates and probability accounting.

The common deadline remains 16,196,724–17,719,794
seconds at full width, including actual acquisition,
generation, decoding, retries and overruns. It
already charges a T4 primary and independent signed
replay with 546,863,877 squares and 761,534,917
linear steps each, .0066899224 seconds per square,
zero to .001 seconds per linear step, setup,
handoffs, position and input costs and a 75-day
reserve. No per-coefficient throughput was measured.
The [direct comparison](prime_near_affine_trials.md)
therefore still applies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_one_index.py
~~~

One low-priority M4 run used .30 CPU seconds,
.36 wall seconds and 49,250,304 bytes peak RSS.
No production powers, GPU or cloud.
