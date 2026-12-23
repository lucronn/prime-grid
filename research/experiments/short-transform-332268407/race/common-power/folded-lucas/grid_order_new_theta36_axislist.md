# How many bits can a single query omit?

For the [37# sample of 33,554,431 occurrences](grid_order_new_theta36_axisfive.md),
allow at most \(L=2^k\) final proofs, \(1\le k\le9\). Keeping all 25
ordinary XOR bits and projecting the cubic sum takes **exactly \(49-k\)
bits** to reach a 50% chance of certifying a prime, under the linked
estimates and the information restrictions below. A random projection
gives at least **50.7922%**. With one fewer bit even the upper bound is
**48.518%**.

| Proof budget | Bits keeping ordinary sum | Necessary bits with arbitrary XOR tags | Sufficient bits by grouping |
|---:|---:|---:|---:|
| 1 | 49–50 | 48 | 50 |
| 2 | 48 | 46 | 48 |
| 4 | 47 | 44 | 46 |
| 8 | 46 | 42 | 44 |
| 16 | 45 | 40 | 42 |
| 512 | 40 | 30 | 32 |

These are output widths. At eight proofs, even a cost proportional to
the number of returned bits would give at most \(50/42<1.20\) times
the throughput with any tags in this model. The
[coefficient evaluation](grid_order_new_theta36_axisbatch.md) still
dominates. A short output alone gives no timing guarantee.

[Replay with exact rational certificates](grid_order_new_theta36_axislist.py)

## Information model

A list for each possible reply names up to L **occurrence indices**.
Prove those labels until one succeeds. A list can depend on the line,
the chosen tags and independent coins. Tags and lists are fixed before
the random matrix selecting the addresses. This permits unequal tag
multiplicities, nonlinear decoding and stopping after verification. A
ranker using the realized matrix, extra tests to choose the list, or a
second adaptive parity read has additional information.

Write \(r=2^{25}-1\), \(p=P/S,\ x=rp\) for the prime probability
of a uniform survivor on the line and its scaled mean. First use the
[coupled five-wise law](grid_order_new_theta36_axisfive.md#probability-from-five-moments)
and actual prime indicators, with total count J. For either direction of
comparison, allow 0.005372 for all mark errors, coupling, setup, redraws
and the witness at the first true prime on the list. This uses the same
single-witness allowance since one true prime with a successful proof
suffices. The line estimates give
\[
 0.979854<E x<0.979856,\qquad
 E(x-c)^2<0.00702\quad(c=0.98,\ 0.979855).
\]
Indeed \(\mu=0.979855098644\ldots,\ x=\mu U\), with
\(1-2^{-26}\le E U\le1+2^{-52}\) up to \(2^{-600}\), and
\(E(U-1)^2<0.0072979\). These follow from the fixed-slope first moment,
conditioning and variance calculation in the linked note.

## Keeping the ordinary sum

Write \((s,c)\) for the binary sum of \((j,j^3)\) over the marked slots
in \(\mathbf F_{2^{25}}\). A singleton uses the padded pair \(\{0,s\}\).
For fixed \(s\ne0\) the possible c form an affine hyperplane
\[
                 \operatorname{Tr}(1+c/s^3)=0.
\]
Indeed the padded pair is \(\{sy,s(1+y)\}\) with
\(y^2+y=1+c/s^3\). The linear map on the left has kernel of size two
and image equal to the trace-zero space. Each c specifies one distinct
unordered pair, and at fixed s these pairs are disjoint.

Choose a uniform subspace K of dimension \(k+1\) independently of the
line. Query s and the coset of c modulo K. This projects each input tag
linearly and returns \(25+(24-k)\) bits. Enumerate the at most \(2L\)
candidates for c. Use one slot per valid pair, always prioritizing the
singleton when present and uniformly sampling the remaining options up
to the list cap.

The number of possible c for a true one- or two-hit word is L unless K
lies in the parallel linear hyperplane, when it is \(2L\). With
\(d=k+1\) that exception has probability
\[
 \prod_{j=0}^{d-1}\frac{2^{24}-2^j}{2^{25}-2^j}.
\]
Given the exception and a fixed true double, the singleton is also
present with probability \((2L-1)/(2^{24}-1)\), since its difference
is one nonzero vector in the hyperplane. The failure probability for
each fixed double is at most the displayed product times
\(1/2+1/(2(2^{24}-1))\), below \(\alpha=0.126\) for all the stated
budgets. All singletons succeed in this comparison.

For \(a_j=(1,-1-\alpha,3\alpha,2-6\alpha,-5+10\alpha)_j\),
\(\sum_{j=1}^5 a_j\binom Jj\) equals 1 and \(1-\alpha\) at J=1 and 2.
Its factorization is
\[
 -J\big(J-2\alpha(J-1)\big)(J-3)(J-4)(J-5)/24.
\]
It is nonpositive otherwise. Its conditional mean
\(h(x)=\sum a_j\binom rj p^j\) is bounded below on \([0,2]\) by
\(h(m)+h'(m)(x-m)-0.7(x-m)^2,\ m=0.98\). The replay verifies this by
dividing out \((x-m)^2\) and certifying the quotient. Above 2 the
quadratic is negative and decreasing. Taking expectations gives the
stated lower bound after losses.

## Why one more omitted bit fails in this model

Keep the full ordinary sum, with \(2^b L\le 2^{48}\), and use any
projection of the cubic coordinate. At fixed reply, one guessed slot
determines its partner by s, so at most \(2^{48}\) double-mark inputs
can be covered. For \(j=3,4,5\), at most
\(2^{50}L\binom r{j-3}\) j-subsets are covered. Fix the **full**
word, one guess and \(j-3\) more slots. The remaining pair is unique by
the cubic sum identity. This step uses the original tags.

Let \(A_j\) count successful j-subsets of the actual marked set, where
success of a subset means that its own reply leads to a slot in that
subset. Write
\(Q_d(z)=\sum_{i=0}^d(-1)^i\binom zi\).
Terms multiplying empty counts can be omitted. The success indicator
is bounded above by
\[
 J Q_4(J-1)
 +A_2\left(Q_2(J-2)-\tfrac12\binom{J-2}3\right)
 +A_3+A_4+A_5.
\]
Check J through five directly. For J at least six the first term is
\(J\binom{J-2}4\); if the pair multiplier is negative, substituting
\(\binom J2\) for \(A_2\) leaves at least
\(J(J-3)(J-4)(2J+2)/24\).

For a specified j-subset, the conditional mean of its inclusion
indicator times \(\binom{J-j}i\) is exactly
\(p^j\binom{r-j}i p^i\) when \(i+j\le5\). The replay applies this rule
to the bound, checks the resulting pair multiplier is nonnegative on
\([0,2]\), and bounds the resulting polynomial by
\(0.477+0.19(x-0.98)+0.4(x-0.98)^2\). The latter exceeds one above
2. Averaging and adding losses yields 0.48518.

## Arbitrary XOR tags

For the upper bound on required width, group L consecutive occurrences
under each nonzero tag \((v,v^3)\) over \(\mathbf F_{2^{25-k}}\),
using a zero tag on the last \(L-1\) occurrences. Decode one occupied
group from the full group word and try its occupants. This adapts
[earlier grouped sums](grid_affine_norm_read.md) to the single line.
The original one- or two-hit event suffices unless a mark is in the
tail or two marks share a group. These cost at most
\[
 \frac{L-1}{r}E x+\frac{L-1}{2r}E x^2
\]
by pairwise independence. Subtracting from 0.529007 leaves more than
52.898%.

For the converse let \(2^b L^2\le C=2^{47}\). Denote by S the slots
whose singleton reply recovers them, with \(|S|=sr\). Each tag occurs
at most L times in S. Among all slots let \(F_1\) count failed singles,
\(F_2\) failed pairs inside S and \(W_3\) the sum over failed triples
of the fraction of their three pairs counted in \(F_2\). Then
\[
 F_1=r(1-s),\quad F_2\ge\binom{sr}2-C,\quad
 W_3\ge F_2(r-2)/3-C\left(sr/2+(r-sr)/3\right).
\]
For a successful pair in S, fix a reply and one guessed slot. At most L
partners in S have the required tag. For triples start by extending
every failed pair in S in all possible ways. Subtract the weighted
successful triples. At each reply and guessed slot there are at most
\(srL/2\) pairs of remaining slots both in S, each with weight at most
one. Mixed pairs number at most \((r-sr)L\), each of weight at most
one third. Pairs both outside S have weight zero.

Use \(f_1,f_2,w_3\) for the corresponding counts restricted to the
actual marked set. The success indicator is at most
\[
 \sum_{j=1}^5(-1)^{j+1}\binom Jj
 - f_1 Q_3(J-1) - f_2 Q_3(J-2) - \tfrac34 w_3 Q_2(J-3).
\]
At counts one through three only the corresponding failure can
subtract, and at counts four and five all subtractions are nonpositive.
Above five use \(w_3\le f_2(J-2)/3\) and
\((J-2)\binom{J-4}2/4\le\binom{J-3}3\).
The leading alternating sum is \(1+\binom{J-1}5\) for positive J.

Apply the same five-moment rule. On \(0\le x\le1.56\) the three
expected multipliers before subtraction are nonnegative. Use the
displayed lower bounds, taking zero for \(W_3\) when \(s\le0.7724\).
On \([1.56,2]\) use just the alternating sum. The replay certifies
that the result is at most
\[
 0.4923+0.375(x-0.979855)+0.30(x-0.979855)^2.
\]
This exceeds one above 2. The unconditional upper bound including
losses is **0.499778375**. Thus \(b\ge48-2k\) for \(L=2^k\).

## Checks

The rational interval checks used 604 Bernstein certificates. For
the bivariate polynomial, split the two s ranges into 32 equal pieces
each. On each piece the three quadratic Bernstein controls are the
endpoint values and twice the midpoint value minus half the endpoint
sum. Verify each control as a polynomial of degree at most five in x
by interval bisection and exact nonnegative Bernstein coefficients.

The four-bit field test covered all 35 omitted planes and all 120
singleton or pair inputs. Each double had exact recovery probability
31/35. The arbitrary-tag bound passed 6,132 subset checks with
repeated, constant and distinct tags. The 44-bit grouped decoder passed
518 checks including the omitted tail and cancellation within a group.
On 256 reduced lines of seven
selected full-width tags, projecting before the XOR located 31 of 31
single marks and 60 of 64 double marks. Of 91 attempted proofs, 80
certified a prime independently checked by FLINT. Those fixtures
exercise the decoder at reduced sizes, with aliases and cutoff errors
allowed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axislist.py
~~~
