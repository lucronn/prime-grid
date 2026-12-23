# Searching by Boolean queries with a color on the witnesses

## Protocol · 2026-12-19

Use the [two-form population](prime_norm_joint.md), six fresh
slopes, 64 anchor proposals per read, zero prior exclusions and
the [existing calendar](prime_norm_saturated_checks.md).
Test a richer Boolean predicate in place of the capped count.
For an interval ask whether any pair of witnesses on the same
slot has a specified binary color. A final location descent
uses plain Boolean interval existence. No question requests
the number of witnesses or the coordinates of a witness.
The color filter is essential to the proposed interface.

Use width 24,106, 87 blocks per row and six independent color
bits per block. Test 1,172 requests and its predecessor. The
target floor is .502 after all debits. These parameters were
selected by provisional arithmetic on the probability bounds,
before the toy checks. They serve as a sufficient schedule.
Require the following for the exact replay.

* Check ordinary and second counts by independent enumeration
  and character sums at \(31+96i,\ 0\le i<2048\), reporting
  the halves separately. Check that each occupied composite
  outside the existing odd-mark debit contains a rectangle of
  two distinct first coordinates of each form. Include prime,
  empty and odd-composite controls. No training or use of
  measured toy frequencies in the large-size probability.
* Check the success and abort inequality on all words over
  empty, composite and prime through length six at every
  block width. Include shortened last blocks. Test bisection
  at both physical widths with synthetic singleton positions,
  and force a false survival with constant colors.
* Enumerate all two-bit coordinate rectangles and all binary
  three-by-three matrices on the augmented vectors. Test a
  color omitting all interaction terms. Check collisions on
  all pairs of two base-four digits evaluated modulo seven.
* Verify the work distribution against direct sums of finite
  color histories at small cutoffs. Use rational arithmetic for
  physical margins and include finite randomness, compressor
  collisions, survival of multiple witnesses and abort on
  exhaustion. Charge the construction of the predicate and
  the ordinary proof and replay within the annual allowance.
  A call bound alone gives no measured search speedup.

## Why four simultaneous colors suffice

For \(N=31\bmod96\), write \(r_3(N),r_6(N)\) for the
positive counts of \(4x^2+3y^2=N\) and \(u^2+6v^2=N\).
Their values are
\[
 r_3(N)=\tfrac12\sum_{d\mid N}\chi_{-3}(d),
 \qquad r_6(N)=\tfrac12\sum_{d\mid N}\chi_{-24}(d).
\]
For clarity, in either maximal quadratic order the corresponding
divisor sum counts integral ideals of norm \(N\). At split
prime exponent \(e\) there are \(e+1\) choices and at inert
primes only even exponents contribute, with one choice each.
All ramified primes are absent. In the Eisenstein order there
is one ideal class. Of the six associates of an odd-norm
generator exactly two are of the shape \(X+Y\sqrt{-3}\).
Indeed the generator reduces to a nonzero element modulo two
in the field with four elements, and the six units reduce
twice each to its three units. The generators of the indicated
shape are the ones reducing to one. Since \(N=7\bmod8\),
\(X\) is even. In the second order the two reduced primitive
positive forms of discriminant \(-24\) are \((1,0,6)\) and
\((2,0,3)\), by the reduction bound on their first coefficient
\(\sqrt{24/3}<3\). The latter class represents only zero or
two modulo three, so every ideal of this norm is principal.
This uses the usual ideal and form correspondence, allowing
imprimitive representations. Principal generators in this
order have two associates. In both cases the two coordinates
are nonzero since \(N\) is a nonsquare prime to six. Dividing
the signed counts by four gives the formulas.

At a slot occupied by both forms, if \(p^e\Vert N\)
and \(e\) is odd then \(p\) splits in **both** orders.
Each factor from an even
exponent in either divisor sum is odd. Hence the counts
have equal parity. They are odd exactly when one exponent
is odd and that exponent is one modulo four. The
[existing ordinary odd composite allowance](prime_norm_saturated.md)
therefore covers every occupied composite with either
count odd. Outside that event, each occupied composite has
at least two distinct \(x\)'s and two distinct \(u\)'s.
The positive second coordinate of each pair is determined
by its first. Thus the same slot supplies a full Cartesian
rectangle of four witness pairs. Every prime supplies
exactly one pair by the [prime argument](prime_norm_joint.md).

## First successful row before an abort

Use \(l=2097151,\ B=24106,\ R=87\) blocks per read.
The last width is 24,035. Write \(Z\) for the number of
prime slots and \(H_B\) for the number of directed pairs
with first slot prime and second slot distinct, occupied,
and in the same block. Define the following events on the
ideal accepted row.

* \(D\) occurs if any block contains at least two primes.
* \(G\) occurs if \(D\) does not occur and some prime has
  no occupied neighbor in its block.

For every row
\[
 1_G-1_D\ \ge\ Z-Z(Z-1)/2-H_B.                              \tag{1}
\]
Indeed \(D\) consumes at least two directed pairs, and the
quadratic expression before subtracting collisions is at most
one. If \(D\) is absent, every prime lacking isolation costs
at least one pair. With the [accepted prime
moments](prime_scalar_bands.md) under Dirichlet GRH and
the [joint collision estimate](prime_norm_joint.md), we get
\[
 g-b\ge a=.26347447784-.06941920653/2
                 -(B-1)(.000004743)=.114434859575,
 \qquad g=\Pr(G),\quad b=\Pr(D).
\]
The event \(D\) is only a debit in the proof. It does not
require any prior knowledge of prime locations.

Scan independent fresh rows, stopping the ideal comparison
at the first \(G\) or \(D\). For the probability of \(G\)
first by row \(j\), \(s_0=0\) and
\(s_j=g+(1-g-b)s_{j-1}\). Then
\[
 s_j\ge s_j^0=1-(1-a)^j,\qquad 1\le j\le6 .
\]
In fact the increment over the benchmark recursion when fed
\(s_{j-1}^0\) is
\((g-a)(1-s_{j-1}^0)-b s_{j-1}^0\ge b(1-2s_{j-1}^0)\ge0\)
since \((1-a)^5>1/2\). For any nonincreasing nonnegative
weights \(w_1,\ldots,w_6\), summation by parts consequently
bounds the weighted success probability below by
\(\sum_{j=1}^6 a(1-a)^{j-1} w_j\). This avoids charging
pure multiple-prime blocks again in the color analysis.

## Color and exact predicates

Let \(k=166096420,\ P=2^{61}-1\). Sample one uniform
\(t\in\mathbb F_P\), independent of all rows. For each
first coordinate write its expansion in 60-bit digits and
evaluate the resulting polynomial at \(t\) modulo \(P\).
Both coordinates are below \(2^k\), so the polynomial
degree is at most \(d=\lfloor(k-1)/60\rfloor\). Encode a
result by its 61 binary digits and append a one, giving
\(A(x),A(u)\in\mathbb F_2^{62}\). In any block containing
an eligible composite, predesignate one rectangle for the
proof independently of the seeds. The probability either
of its two axis pairs collapses is at most \(2d/P<2^{-38}\)
by the polynomial root bound. We need injectivity only on
each designated pair on its own axis. Sharing \(t\) across
all blocks and both axes is allowed by a union bound.

At each of six rounds in each block use a new independent
uniform binary \(62\)-by-\(62\) matrix \(C\). The Boolean
question for color \(v_0\) is whether any index of the block
and any positive witnesses of both forms on that index satisfy
\[
                       A(x)^\top C A(u)=v_0\bmod2 .
\]
After successful compression the two vectors on each axis
are linearly independent because they are distinct and have
final bit one. Their four outer products are independent:
apply a dual functional for each row vector and each column
vector to extract any desired coefficient. Thus the four
colors are uniform on all 16 patterns. Additive colors of
the form \(f(x)+g(u)\bmod2\) would have even rectangle
parity and cannot use this calculation.

Rotate the order of the blocks of each row independently
by a uniform cyclic shift. At the first round ask both
colors. Skip the block if both are absent or both are
present. Otherwise it is known occupied. In later rounds
ask for color one, and only on a positive answer ask also
for color zero. Reject if both occur. If all six rounds
are passed, find an occupied slot by bisecting the block.
Ask plain existence on one half and keep it if present,
otherwise keep the other half. Submit the resulting label
to one deterministic primary, allowing a single independent
replay. Stop even if the primary fails. A pure singleton
prime always survives the color checks and costs at most
\(12+15=27\) calls including location. An occupied composite
block with a designated rectangle survives with probability
at most \(8^{-6}\) after compression. Either possible failure
is charged even if the final choice might be correct.

## Exact work tail

Ignore truncation to six rounds just for an upper bound on
the work at a composite block. Follow the designated rectangle
until its colors first disagree. Once the block is known
nonempty the all-zero pattern costs one query before another
round, the all-one pattern costs two, and a mixed pattern costs
two and stops. Additional witnesses can only cause earlier
detection. In the all-zero case an earlier detection can require
two queries in that round, still covered by one plus the next
round of the rectangle-only process. The probability generating
functions of the cost for a known active block, then a new
block, are therefore
\[
 F(z)=\frac{14z^2}{16-z-z^2},\qquad
 J(z)=\frac{z^2(7+F(z))}{8}
      =\frac78 z^2\frac{16-z+z^2}{16-z-z^2}.
\]
The first round always costs two. Empty blocks are covered
by the same distribution. One can supply unused independent
matrices in this comparison law. Actual execution consumes at
most six matrices per block.

For \(n\) previous blocks define \(T(n,m)\) as an upper
bound on the probability their reference cost exceeds \(m\).
Conditional on the labels, rotation and successful designated
compression, their matrix streams are independent. Use
\(T\le2^{-46}\) for \(n\le430,\ m\ge1144\) by
\(J(1.3)^{430}/1.3^{1144}<2^{-46}\).
For larger \(n\) sum coefficients of \(J^n\) through \(m\)
exactly. For the integer implementation set
\[
 \sum_j r_j t^j=\left(\frac{1-t+16t^2}{1-t-16t^2}\right)^n .
\]
Logarithmic differentiation gives, with \(r_0=1\) and
negative subscripts zero,
\[
 j r_j=2(j-1)r_{j-1}+(64n-j+2)r_{j-2}
       -32n r_{j-3}+256(j-4)r_{j-4}.
\]
The exact cumulative probability is
\((7/8)^n\sum_{j=0}^{m-2n}r_j/16^j\).

On the first \(G\) before any \(D\), fix a singleton prime
block in that row before rotation. Conditional on its row
number \(i\), its position is uniform. There are
\(n=87(i-1)+r,\ 0\le r<87\) predecessors. On the complement
of the ordinary odd-composite event each predecessor before
the first actual singleton is either empty or contains a
rectangle. An earlier pure prime singleton only shortens
the prefix. Pad the comparison with fictitious independent
costs to \(n\). Thus for a total cap \(Q\), use
\[
 w_i=\frac1{87}\sum_{r=0}^{86}
 \left[1-T(n,Q-27)-n(2^{-38}+8^{-6})\right]_+.
\]
The weights decrease with \(i\), and the code checks this
before using (1). Charge any ordinary odd composite in any
of the six rows separately, without conditioning the prime
moments on its absence.

For finite randomness take two 61-bit proposals for \(t\),
discarding the all-one word and aborting on two failures.
For each rotation map an independent 128-bit integer \(x\)
to \(\lfloor87x/2^{128}\rfloor\). Its total variation distance
from the uniform law is at most \(87/2^{128}\). The resulting
net floor is
\[
 \sum_{i=1}^6 a(1-a)^{i-1}w_i
 -6(.000000156412)-.002002-2^{-60}-2^{-122}-522/2^{128}.
\]
The \(2^{-60}\) allowance covers the inherited anchor rejection
and proof-distance losses. The formula assumes the original
execution loss covers the whole schedule.

## Results and limits

The [rational replay](prime_norm_boolean.py) gives the
following values, with floors rounded down.

| Request cap | First row weight | Sixth row weight | Net lower bound |
|---:|---:|---:|---:|
| 1,171 | .99983596 | .78240691 | .501788709755 |
| 1,172 | .99983596 | .78742538 | **.502101484926** |

The comparison at 1,171 tests this sufficient bound alone.
At the larger cap, after the [same proof and
replay](prime_norm_budget.md) the all-in allowance is
**13,731.21–15,052.82 seconds per request**. Include the
75-day reserve, two setup hours, 12–60 input seconds and
an hour of bookkeeping. Each T4 path has 553,315,605
squares at .0066899224 seconds each and 774,438,373
linear steps at zero to .001 seconds each. The six fresh
rows use independent slopes, the same wheel, guard rejection
and conditional supply of more than \(2^{166096794}\)
accepted prime anchors per slot per slope under Dirichlet
GRH. The matrices and other new randomness add 12,040,298
bits, for 8,098,724,986 packed bytes in total. They can
be generated progressively. No model training is involved.

The physical predicate must include the digit evaluations,
the interaction term, both norm equalities, the common slot
and the interval test. The [519-request method](prime_norm_saturated_checks.md)
asks for capped counts. This alternative needs more calls
and can be useful only if Boolean existence with this
filter is substantially cheaper. Explicit expansion of the
same unary inputs still exceeds the annual budget.

The two 1,024-label controls gave respectively 291 and 252
primes, 583 and 622 empty slots, 100 and 105 even composite
rectangles, and 50 and 45 occupied odd composites. All counts
agreed with the character sums. The coupling passed all 6,015
row and width cases including 2,203 aborts, 420 simultaneous
aborts and isolated primes, and 2,295 partial last blocks.
All 18,432 matrix and rectangle combinations gave uniform
pattern frequencies. The additive control omitted eight
patterns on each of the 36 rectangles. The small polynomial
check found 96 colliding evaluation points over 120 digit
pairs, at most one per pair. Thirty singleton searches and
their one-query-short cutoffs behaved as expected. Constant
colors falsely retained the multiple witness control.
All 114 work probabilities agreed with direct finite history
sums.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_boolean.py
~~~

The low-priority single-thread run used .15 M4 CPU seconds,
.16 wall seconds and 27,869,184 bytes peak RSS. No physical
candidate or GPU test was run.
