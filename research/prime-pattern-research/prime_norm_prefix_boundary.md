# Adjacent prefix boundaries after the common-divisor check

## Protocol · 2026-12-19

Fix **any** physical slope of the [unguarded schedules](prime_norm_prefix.md)
on the wheel through \(2^{25}\) or \(2^{24}\). Allow a joint
\(\gcd(A,s)\) check before any separated evaluation. Give
the evaluator arbitrary and free preprocessing at that slope.
Test the claim that on a successful descent one needs only
short active lists for two separated functions of the low
and high anchor parts per prefix. A prefix is a count modulo
two starting at slot zero. Require its formula to give the
correct bit on coprime inputs. Allow arbitrary behavior off
that domain. Test the actual path, including padding, a
skipped final root and reuse of earlier answers.

* Identify which adjacent prefix boundaries have already
  been paid for at the selected slot. Compare bounded signed
  or complex products and binary dot products with a cap
  of 16,000 intersections across the two boundaries on
  specified coprime zero cells. Use a threshold of \(2^{80}\)
  active entries per side and per visited boundary. Bound
  the absolute probability of proposing a prime without
  visiting a longer list. Require a bound below \(10^{-6}\).
* Try a forced zero on just one slot at each of 1,200,000
  inert primes outside the step. Insert the coprime test by
  Möbius inversion in the [signed witness](prime_norm_prefix_rank.md),
  retaining the rounding loss for every divisor of the
  off-wheel radical of the slope. Require the estimate to be
  uniform in the slope, including slopes with many primes.
* At \(m=480,\ A_0=127,\ 0\le a<64\), take slope multipliers
  70, 77, 88 and 119. Check direct norms at every slot of
  length eight, exact prime labels, the coprime domain,
  adjacent differences, forbidden hits at 11, 17, 23 and
  29 when off the step, and a second coprime calculation
  by inclusion and exclusion. Look for examples where a
  whole-row zero fails, using a prime on the step fails to
  give a coprime crossing, or the last boundary is absent.
* Enumerate all bit words of lengths 4, 7, 8 and 16 under
  both descent rules. For a separate exact operator test,
  use alphabets of sizes 3 and 5 and an extra equality
  modulo each divisor of 14. Check complete CRT periods,
  uneven and very short periods and a failure of an
  unrounded estimate. Include signed and binary
  cancellations, missing cross terms and wrong parity
  signs. The miniature cases test identities and scope.
  No physical coefficient computation or training.

### Extension after the prefix run

Replace the queried prefix at a split by the actual left
child. Verify for every mask above that the most recent
odd queried interval, including the tested root, minus all
later rejected left halves leaves exactly the selected
singleton as a set. Test the same sparse-work estimate with
up to 23 such interval formulas instead of two boundaries.
For binary cancellation apply the overlap cap collectively.

## What a successful descent already read

Let \(f_i\) be the ordinary positive norm count at \(N_i\)
modulo two. Write \(P_j=\bigoplus_{i<j} f_i\) with \(P_0=0\).
The lower endpoint of every retained interval has prefix
zero. If a tested root is odd, the upper endpoint has prefix
one. The latter property also holds on the untested row
from the first left move onwards. At each move, a new lower
endpoint was just queried with answer zero or a new upper
endpoint with answer one. Clipping to the true length treats
the padding as zeros. At a real selected slot \(i\), the two
endpoints \(i,i+1\) were therefore already queried, apart
from a known \(P_0\). Only the last row with every split
turning right can lack an upper query. On the physical
schedules this gives its last position.

For a **fixed** \(i\) in a row, the decisions leading to it
are specified by its binary address. Fix all other rows,
the slope and any external coins. Give each reader arbitrary
slope-dependent preprocessing. A formula for a queried prefix
can depend on its position in that decision path. It must
give the corresponding prefix function on every coprime
anchor, including anchors that would take another path.
This is the hypothesis being tested. Thus the two formulas
returning \(P_{i+1},P_i\) on this path satisfy
\[
                 f_i=P_{i+1}\oplus P_i
                    =|P_{i+1}-P_i|^2
\]
on the entire coprime domain. Evaluating the two endpoints
is charged only when they are actually used.

The same observation applies to an interval reader computing
the left child directly. Start with the last left turn or,
if there is no such turn, the tested root. All subsequent
moves turn right. The starting interval with all subsequent
left children removed is the singleton. Its indicator array
is the XOR of the queried interval arrays, an identity of
sets that also holds when the bits on this path change.
Consequently \(f_i\) is the XOR of at most 23 such formulas
on every coprime anchor. A sequence of right turns in the
untested row is again the sole exception.

### A witness that includes the joint gcd check

Use \(Y=2^{24}\) or \(2^{25}\), as appropriate. Write
\(s=m\Delta,\ A=A_0+ma,\ N_i=A+is\). At every allowed
slope, \(\Delta<2^{k+458}\) by the [step bounds](prime_norm_prefix.md)
and \(k=166096420\). The slack from the coefficient
\(255/256\) covers the length \(2^{k+368}\) of the slope
draw even for row capacity one. Thus \(\Delta<A\).
In particular, every prime slot passes the common-divisor
test, even at zero. A common prime would divide
\(\Delta\) and \(N_i\), which is a unit modulo \(m\).

Let \(R\) be the product of the distinct primes above \(Y\)
in \(\Delta\). No factorization of a physical slope is
required to use this argument. The number \(\omega\)
of these primes satisfies
\[
 \omega\le\lfloor(k+458)/24\rfloor=6920703,\qquad
 C(a)=[\gcd(A,s)=1]=\sum_{d\mid R}\mu(d)[d\mid A].
\]
Under Dirichlet GRH the [explicit progression bound](prime_cache_span.md)
gives over 22,491,882 inert primes \(p=2\bmod3\) between
\(2^{27}\) and \(2^{30}\). Use the interval length divided
by \(60\log2\), less \(.11\sqrt t\log t\) at both endpoints.
Discard primes dividing \(\Delta\). Choose any \(h=1200000\)
of those left, and put \(Q=\prod p^2<2^{72000000}\).
These auxiliary primes serve only in the proof.

Split the anchor as \(a=x+M y,\ 0\le x<M,\ 0\le y<N\)
where \(M,N\) are powers of two, \(MN=K\) and
\(M,N\ge 2^{79000000}\). The midpoint qualifies.
For each \(p\) use signatures
\[
       U_p(x)=A_0+mx+is,\qquad V_p(y)=p-mMy\bmod p^2,
\]
both reduced modulo \(p^2\). A match forces
\(N_i=p\bmod p^2\). Inertness forces both coordinates
of any representation to be divisible by \(p\), impossible
at valuation one. The choice \(p\nmid m\Delta\) makes
the match compatible with coprimality. The other slots can
have either parity. Define
\[
          W_i=\prod_p(1-(p^2/2)[U_p=V_p]).
\]
This equals one wherever \(f_i=1\). It can have either
sign on a forced zero.

For any functions \(u(x),v(y)\), writing expectations
and norms on the original uniform anchor halves, we have
\[
 \left|\mathbb E\,W_i C u v\right|
          < 2^{1-h}\|u\|_2\|v\|_2                         \tag{1}
\]
for nonzero functions. For each \(d\mid R\), adjoin to
the signatures the equality of \(A_0+mx\) and \(-mMy\)
modulo \(d\). Its indicator is \([d\mid A]\). Under
uniform CRT residues the normalized matrix of a \(p\)
coordinate is the projection onto constants minus half
the identity, of norm \(1/2\). The equality on \(d\)
has norm \(1/d\). The product norm is \(2^{-h}/d\).
Here \((Q,d)=1\) and both affine maps are invertible
on each respective coordinate.

On actual inputs each residue on the first side has
density at most \(1+Qd/M\) against uniform, and similarly
\(1+Qd/N\) on the second side. Indeed there are at most
\(\lceil M/(Qd)\rceil\) representatives on the first.
Compress a function by taking its conditional mean times
the density, setting the value to zero on vacant classes.
Cauchy bounds its norm by the original norm times the
square root of the maximum density. With \(T=\min(M,N)\)
the coefficient after both compressions is at most
\(2^{-h}(1/d+Q/T)\). Summing all the absolute coefficients
in the Möbius expansion works even when \(Qd>T\), since
\[
 \sum_{d\mid R}(1/d+Q/T)
  \le \exp(\omega/Y)+2^\omega Q/T
  <(1-\omega/Y)^{-1}+2^{-79297}<2 .
\]
For \(\omega=0\) use \(\exp(0)=1\) in this bound.
This proves (1) without paying a separate rejection
probability for any slope or assuming that the formulas
behave well on noncoprime inputs.

## Active work on the path

Give every interval formula a separated sum of products
of functions on the two anchor parts. Let \(B=2^{80}\).
Call a slot cheap if each required formula for that slot's
boundary identity has at most \(B\) nonzero terms on
**each side** when considered separately. This is a
rectangular restriction on the raw anchor halves. It
does not require that this slot actually be selected.
Multiplying the two sides by their respective restriction
indicators keeps (1) valid. Shared work and precomputation
are allowed. A single explicitly generated list longer
than \(B\), even if subsequently reused, is enough for
the price comparison.

**Signed or complex sums.** Bound the modulus of each
individual factor by one. For each product family with
at most \(b\) entries active per side after restriction,
Cauchy gives \(\sum_t\|u_t\|_2\|v_t\|_2\le b\), by
summing the squared norms separately. For the two
endpoints the squared difference has at most \((2B)^2\)
products active per side, including conjugations and
all cross terms. On coprime anchors it is \(f_i\).
Since \(W_i f_i=f_i\), applying (1) termwise bounds
the probability of a cheap, coprime mark at that slot
by \(2^{1-h}(2B)^2\). For \(r\le23\) queried intervals
use the polynomial \((1-\prod_{j=1}^r(1-2b_j))/2\)
for XOR on bits \(b_j\). Counting coefficients with
multiplicity gives at most \((1+2B)^{23}<2^{82\cdot23}\)
instead of \((2B)^2\).

**Binary dot products.** Concatenate the lists of the
chosen formulas, tagging entries by formula. Let \(t\)
be the total intersection size. Require \(t\le16000\)
only on coprime inputs having a match at some chosen
auxiliary prime for this slot. Elsewhere allow arbitrary
intersection sizes. Set \(D=16001\). The [odd binomial
majorant](prime_norm_prefix_rank.md) gives
\[
    P_D(t)=\sum_{j=1}^D(-2)^{j-1}\binom tj\ \ge\ (t\bmod2)
\]
with equality through \(D\). On the matched coprime
inputs this is exactly zero, and it majorizes \(f_i\)
on the other coprime inputs, where \(W_i=1\).
As \(C=0\) on rejected anchors, the cheap coprime mark
probability is bounded by the restricted expectation
of \(W_i C P_D(t)\). Each binomial is the product sum
for common \(j\)-subsets, allowing (1) with
\(\binom{rB}j\) active terms on each side. Thus this
probability is at most
\[
 2^{1-h}\sum_{j=1}^D2^{j-1}\binom{rB}j
 \le 2^{1-h}D(2e r B/D)^D .
\]
The summands increase up to \(D\) in this upper bound.
Use \(e<3\) to bound the base by \(2^{70}\) when \(r=2\)
and \(2^{74}\) when \(r\le23\).

Across at most \(2^{23}\) slot occurrences, the chance
of any such cheap prime on the paths with a paid upper
endpoint is below \(2^{-79800}\) for paired prefixes and
\(2^{-15800}\) for direct intervals, using the weaker of
the two models. Dependence on other rows or shared slopes
causes no loss because each estimate is uniform at every
fixed slope and every setting of the other anchor words.
The exceptional last position has prime probability at
most \(v/L\) by the [single-position estimate](prime_norm_prefix.md).
The unconditional chance of a prime proposal with all
visited lists short is therefore **below \(1.35\cdot10^{-7}\)**.
This estimate is on raw draws with a joint gcd abort. It
also applies if any common-divisor rows are just skipped.

One explicit pass over \(2^{80}\) entries at one bit
each costs over **14,974 years** at 320 decimal GB/s.
The protocol allows 195.71–214.10 hours per answer on
average including setup, inputs and retries, after its
proof and replay reserves. This comparison rules out
the specified explicit lists for attaining the one-year
target. It leaves implicit joint operations, arbitrary
binary cancellations beyond the cap, and formulas only
valid conditional on reaching a branch open. The argument
does not bound the work of an arbitrary primality test.

## Replay

The [checks](prime_norm_prefix_boundary.py) passed
131,872 paths with 94,756 adjacent boundary pairs. The
upper endpoint was absent in 4,132 cases, including 2,066
marked slots. The interval version additionally verified
the retained singleton as a set of positions after the
last left turn or a tested odd root. On 256 anchors,
41 were rejected. Among 2,048 label visits there were
661 primes, 77 extra marks and 16 forced coprime zeros,
of which seven had nonzero full-row parity. All ten
hits from forbidden primes dividing the step fell on
rejected anchors. The independent operator checks used
7,912 active products and 16 operator tests, attaining equality
on four complete periods and failing seven unrounded
estimates. The cancellation controls passed 5,120 binary
comparisons. Dropping signed cross terms changed 1,021
answers and reversing the alternating signs changed 3,124
interpolation values.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_prefix_boundary.py
~~~

The initial and extended checks used .40 M4 CPU seconds,
.47 summed wall seconds and 28,803,072 bytes peak RSS.
No large integers from the physical population were built.


