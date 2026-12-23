# All rotations over a single fixed generalized Fermat prime

## Protocol · December 21, 2026

The [cyclotomic threshold](gfn_rotated_signs.md) permits all
rotations and tests a universal square identity. The stronger
question here is whether a parity law can follow from the
arithmetic of **one actual prime** with the small projection,
the retained sides and the order of the witness fixed. Start
at any pure dyadic checkpoint x with order \(An\), where
\(A=2L\) and \(n\ge A\) are powers of two, \(R=x^n\).
Read every quadratic sign of \(1-R^b x^{2^j}\) up to
\(j=J,\ m=n/2^J\ge A\). Allow any product of the signs.
Use a common witness throughout, including proof and replay.

* Test the predicted dimension of the columns modulo
  constants. Put \(m_j=n/2^j\). The index set should be
  the union of \(\{m_j/A,2m_j/A,\ldots,m_j\}\), keeping
  exactly the indices above \(v+1\) for the cyclic
  valuation v of the first orbit. An extra parity should
  exist exactly when every sign on the \(m/A\) lifts of R
  agrees. Test the minimum number of signs via the weight
  of the shift operator. Exclude formal norm identities.
  Prove the claims or record the first failed equality.
* For \(L=4,8\), shift four, take \(B=16d\) with odd d
  coprime to three and d at least 10,001 and 40,001,
  respectively. Use the first 192 primes in each sequence.
  Screen through 257, require a FLINT proof and independently
  check every prime by complete predecessor order witnesses.
  No statistical selection, training or target-sized labels.
  On the first eight per panel, enumerate the complete
  512-element orbit at \(x=3^{(p-1)/(512A)}\). Compare
  the predicted columns and ranks with direct Euler and
  Jacobi signs at every cutoff. Check each minimum
  construction, and challenge the assumption that the
  terminal sign alone specifies the rank.
* Use the literal witness three only on all 192 primes.
  Test two starts, the full root \(3^{d^L}\) and the
  halfway root with \(\lfloor(4L-\log_2 A)/2\rfloor\)
  lift bits. Take all rotations at the first four levels
  or stop at \(m=A\), whichever comes first. Also test
  the 512-element start down to \(m=A\), including cuts
  \(m=4A,2A,A\). Use the known R, with its exponent
  relative to B computed independently by reciprocity.
  Within each panel require the maximum affine rank
  permitted by doubling and the known final product
  at every prefix. Retain any deficiency. This test
  checks identities on actual literal rows. The full
  orbits have a different quantifier.
* On the same prime lists check the least lift size with
  both signs at heights one through six. If absent retain
  the censored observation. Use the fixed-prime obstruction
  only as proved. Reprice a hypothetical gate on the wider
  campaign, allowing its full benefit on every row. Count
  the number of levels of sign uniformity needed to save
  1% of the nominal budget before charging for the signs.
  Keep proof and independent replay. No GPU or cloud run.

### Follow-up before reading mixed signs

The two literal dyadic panels passed every rank check.
The real proof carries odd side information in the plain
suffix. Test **joint** parities on that state and the
pure root, with a single changing witness. A relation
could couple them even when each family alone has none.
Predict that the full menu has maximum affine rank iff
the short projected words, one per family on just \(m/A\)
positions, are independent modulo constants. Test also
a third input obtained by cubing the mixed state. Treat
all extra conversions and Jacobi calls as chargeable.

* Use the same two fixed prime lists, without retuning.
  Let \(W=\operatorname{rad}(d)\), the scaled side
  product. At the 512-element start take the mixed power
  of exponent \((p-1)/(512AW)\), its W-th power and
  its cube. Check the 2- and 3-family criteria by binary
  elimination of the full columns on the first 16 primes
  per list, using every cutoff down to A. Verify the
  literal witness powers and the direct projection to
  each short word. Test the false control that separate
  nonconstant projections suffice.
* Over all 192 primes per list measure the first lift
  height with independent columns modulo constants for
  all three together, censoring after height six.
  Retain any side or order exceptions. With literal
  three test joint affine rank using all rotations
  through the first four levels of the full plain suffix.
  Require agreement with the doubling bound in each
  panel. Check the same prediction after conditioning on
  the passage of all scaled odd side tests whenever there
  are enough rows. This is an extension on known primes,
  with fresh mixed coordinates. No ranking inference.
  Use a small single-thread CPU replay.

## From the paid suffix to a cyclic word

Fix a prime \(p=B^L+1,\ B=2^s d\), d odd, \(3\nmid B\),
\(A=2L=2^a,\ F=2^{sL},\ D=d^L\). Assume \(16\mid B\)
and \(A\ge8\). Then \(p\equiv17\bmod24\), so three is a
nonsquare. Use W and \(W_*\) as in the
[retained order checks](gfn_prefix_common.md#why-the-terminal-constraint-matters).
Both are odd divisors of D, \(W\mid W_*\), and every prime of
d divides \(W_*\). Choose \(n=F/(A2^t)\ge A\). At the start
of the window the [plain suffix](gfn_order_remainders.md#a-deterministic-order-bound)
has reached
\[
 y=3^{2^tD/W},\qquad x=y^W,\qquad R=x^n=3^{(p-1)/A}.
\]
The known [orientation](gfn_rotated_signs.md#prime-orientation-and-operational-checks)
makes R an odd power of B. The state y can still have an
odd part of its order. Its projection x has order An.
A decision on y can use a saved residue. Using x also
requires the W-th power, or its equivalent via a different
mixed exponent and the later proof work.

For all i modulo n use the common witness
\(3^{1+AW_* i}\) for **every** multiplier. The exponent is
coprime to \(p-1\). Thus all powered states have exactly
their original orders, including when a side fails.
All specified small projections and the actual value of
\(3^{(p-1)/(2W)}\) are fixed. For the latter, \(2W\mid AW_*\).
This choice gives the n distinct starting values
\(y_i=y\alpha^i,\ \alpha=y^{AW_*}\) since \(\alpha\)
has order n. It uses a subset of the
[common witnesses](gfn_prefix_common.md#changing-the-same-witness-throughout).
For the pure x these give all n lifts of R. The actual
witness three is row zero.

More generally choose any odd positive powers \(c_l\) and
let \(z_{l,i}=y_i^{c_l}\). A fixed nonzero coefficient can
multiply each starting family if it is squared along with
the family and all observed differences are nonzero.
For the unscaled powers nonvanishing follows from the
dyadic order \(A m_j>A\) at each queried level.
The exponents \(c_l=1,W,3\) cover the actual state, its
pure projection and its cube. For each l put
\[
 f_l(i)=[\chi_p(1-z_{l,i})=-1],\qquad
 m_j=n/2^j,\quad m=m_J,\quad \delta=m/A .
\]
All arithmetic on sign words is binary. Let \(Tf(i)=f(i+1)\)
and \(Y=1+T\). Identify words with the cyclic module
\(\mathbb F_2[T]/(Y^n)\), with a single nonzero bit at
the origin as generator. Reversing the index direction
preserves orders of vanishing at one.

For family l,
\(\alpha^{c_l n/A}=R^{c_l W_*/W}\).
Write \(e_l\) for the inverse of \(c_l W_*/W\) modulo A.
Then the observed column for \(1-R^b z_{l,i}^{2^j}\) is
\[
   T^{e_l b m_j/A}Y^{n-m_j} f_l .
\]
In fact the entries at offset \(e_l b m_j/A\) and its
translates by \(k m_j,\ 0\le k<n/m_j\), run over all
\(2^j\)-th roots of \(R^b z_{l,i}^{2^j}\). The product of
their differences from one is the required difference.
The sum of shifts at multiples of \(m_j\) equals
\(Y^{n-m_j}\) by a geometric series. No independent
randomness of signs is assumed.

## Exact rank and a short test for every parity

At a single level, b runs through all residues modulo A.
The shifts therefore span the same space as
\(Y^{k m_j/A}\) for \(0\le k<A\), by the triangular
change of basis from powers of T to powers of \(1+T\).
All the columns for family l span precisely
\[
      \{Y^{n-r} f_l:r\in I\},\qquad
      I=\bigcup_{j=0}^{J}\{m_j/A,2m_j/A,\ldots,m_j\},
\]
where the displayed set denotes generators. Its formal
operator dimension is \(|I|=A+JA/2\). At each new level
the even indices already occurred at the preceding one.
The \(JA/2\) duplicate columns after the change of basis
are accounted for by the ordinary difference-of-squares
identities. They express each even rotation from a pair
at the preceding level, giving independent relations.
These identities hold on composites as well, since
\(R^{A/2}=-1\) also holds for the predicted rotation.
A zero Jacobi symbol is a separate possible observation.

For one family with \(v=\operatorname{ord}_Y(f)\) and v=n
on the zero word, the exact affine rank is
\[
                  \#\{r\in I:r>v+1\}.
\]
Indeed the nonzero generators have distinct valuations
\(n-r+v\), and the constant word of ones has valuation
\(n-1\). The [minimum query calculation](gfn_parity_distance.md#three-minimum-charges)
gives the precise raw sign costs, including a prescribed
answer. If \(q=2^{\lfloor\log_2(v+1)\rfloor}\), any extra
constant parity is impossible for \(q<\delta\), and
otherwise needs exactly \(\max(1,m/q)\) signs at best.

For any number C of families form just the length-\(\delta\)
words
\[
       h_l(i)=[\chi_p(1-z_{l,i}^{n/\delta})=-1],
       \qquad 0\le i<\delta .
\]
These are the projections of the words \(f_l\) modulo
\(Y^\delta\). In the length-n representation each h
is repeated \(n/\delta\) times by applying
\(Y^{n-\delta}\). Write d' for their rank modulo constants.
Then the full affine rank lies in
\[
                  [d'|I|, C|I|]
\]
and equals the upper endpoint **if and only if \(d'=C\)**.

To prove the lower bound take any independent sublist
of the h modulo constants. In a nonzero formal combination
on that sublist, choose the largest active r. The coefficient
word at r has valuation at most \(\delta-2\) by independence.
After the common shift its valuation is at most
\(n-r+\delta-2\le n-2\). All smaller indices are at
most \(r-\delta\), so they cannot cancel the leading term.
This also works when there is only one independent word.
Conversely, a dependence modulo constants among the h
gives an extra parity at \(r=\delta\). Multiply **all A**
rotations at the last queried level of every selected family.
The identity \(\prod_b(1-R^b Z)=1-Z^A\) is the direct
construction. This also shows how to price a compressed
product using a further a squarings per family and a Jacobi
symbol on the resulting product.

In particular, for a single family, **two opposite signs
anywhere among the \(\delta\) lifts preclude every extra
parity in the menu**. The mixed test must use joint rank.
Independence at a small power-of-two length implies it at
all larger lengths dividing n, because the smaller words
are obtained from the larger ones by folding. A constant
folds to a constant. Thus a single short calculation can
test all earlier cutoffs on that prime. Obtaining these
short words from unknown candidates may cost nearly the
whole power. Predicting a sign specifically at i=0 by using
extra arithmetic of three remains a distinct possibility.

## Measured results on actual prime rows

The [replay](gfn_lift_rotations.py) used the registered
ascending odd d intervals. Excluding multiples of three
left 1,559 and 5,421 inputs through d=14,675 and 56,261.
Trial division through 257 left 809 and 2,192. Each stream
stopped at its 192nd independently proved prime. The two
lists cannot overlap because the predecessors have distinct
dyadic valuations. The original order certificate was used
only to verify these small prime labels. The sign tests
assign no new labels to unresolved candidates.

For the 16 complete 512-element orbits, the two valuation
lists were \(1,6,1,1,2,4,1,2\) and \(2,2,1,2,3,5,2,3\).
The known terminal bit forces \(v\ge1\) here by
[reciprocity](character.md#why-every-supported-character-cancels).
Both lists vary despite that fixed bit. All 194,048
direct Euler values agreed with Jacobi and all 1,216
columns with the cyclic formula. The 104 cutoffs included
37 with extra constant parities, of which 16 minimum
constructions gave a negative sign. The other 67 had two
opposite signs on the projection. All ranks agreed.

The joint replay used \(W=W_*=\operatorname{rad}(d)\) and
1,164,288 direct signs on 32 complete common-witness orbits.
At 208 cutoffs each, 127 two-family and 121 three-family
menus attained full rank. The short test was exact in all
416 cases. Separate tests of individual variation falsely
predicted full rank six and ten times, respectively.

| L | First opposite pure signs at heights 2 / 3 / 4 | First full joint rank at heights 2 / 3 / 4 | Negative first pure lift |
| ---: | ---: | ---: | ---: |
| 4 | 151 / 38 / 3 | 61 / 116 / 15 | 100 of 192 |
| 8 | 142 / 43 / 7 | 58 / 122 / 12 | 89 of 192 |

Here height h means \(2^h\) positions. All 384 prime
orbits had full joint rank by 16 positions. On every one
this certifies maximum rank for all earlier cutoffs with
\(m/A\ge16\), at every compatible longer starting length
using the same side product and families. For the pure
projection the sign at height one is constant inside each
orbit and varied across the primes.

With **literal three** and one row per prime, the maximum
permitted ranks were attained at every tested prefix.

| L | Pure full start | Pure halfway | Pure 512 start down to A | Three families at full start | Same after side passes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 20 | 19 | 31 | 60 | 60 on 177 primes |
| 8 | 40 | 40 | 55 | 120 | 120 on 176 primes |

The pure menus lose one formal dimension at \(m=A\)
because the known terminal product is positive. Before
that point even the height-one constant varies by prime.
A side pass in the scaled experiment needs
\(3^{(p-1)/q}\ne1\) for each prime q dividing d. Failure
leaves a prime requiring a separate proof path. These
finite ranks exclude fixed affine sign rules in the
tested columns on their own panels. Nonlinear rules,
other inputs and transfer to a much larger L require
separate evidence. No distributional confidence interval
is implicit in the rank calculation.

## Work needed for a material saving

On the [shift-four grid](gfn_shift_four.md),
\(a=24,\ 4\le s\le10\). For \(m=A2^h\) the remaining
distance to the Euler exponent on the same plain suffix
is \(2a+h-1=47+h\) squarings. This already grants the
23 steps of the known orientation. If the first full
joint rank occurs at height four, any extra common-witness
parity requires \(h\le3\). Even a free gate rejecting
every row then removes at most 50 primary squares.
Applying the [plain step price](gfn_wave_bisect_price.py)
of .00651993273160819188 s and 31,557,600 seconds per year
gives the following sensitivity. Hold the entire recovery,
proof, independent verification, delivery, screening and
audit budget fixed.

| [Wider price](gfn_skip_weave.md#campaign-sensitivity) | Primary jobs | 50-step saving in T4-years | Percent | Speedup | Steps for 1% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 112,524.879600 | 1,562,424 | .016140168 | .0000143436% | 1.0000001434× | 3,485,865 |
| 113,642.206628 | 1,578,221 | .016303354 | .0000143462% | 1.0000001435× | 3,485,241 |

For a common cutoff and a 1% reduction from primary
squares alone, even a free certain rejection requires
dependence at height **3,485,818** nominal or **3,485,194**
at .99 density on any prime to which the asserted law
applies. For the pure single-family case this means
identical signs across at least \(2^{3485818}\) positions
in the nominal calculation. This is a necessary condition
within the model. We have no proof of a small first full
height at target size. The finite controls do not establish
its distribution there.

For the individual pure last-level construction at h=3
when \(8\le v+1<16\), the minimum direct count is
\(2^{24}\) signs. The 50 steps allow 19.431 ns per sign
even granting free preparation. The compressed route
spends 24 of the steps on the product, leaving .16952 s
per attempted row for extraction, any W-th power, signs,
checks and resumption if every row is rejected. With a
rejection fraction r, compare **50r** step equivalents
to **24 plus** those costs on every input. Extra families
require their own ordered products or shared arithmetic.
A rule derived only after evaluating the late lifts must
pay for that evaluation too. None of the tested literal
menus yielded an extra shared sign law, so the incremental
credited saving is zero, 1×. The wider probability and
conditional supply assumptions are unchanged.

## Reproduction

Run the [script](gfn_lift_rotations.py) from the project
directory with the locally cached packages.

~~~text
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_lift_rotations.py
~~~

The first pure pass used 2.57 M4 CPU seconds, 3.20 elapsed,
peak 71,696,384 bytes. The joint pass repeated those checks
and used 3.29 CPU seconds, 3.63 elapsed, peak 72,056,832
bytes. No GPU or cloud use. The
[independent minimum-cost replay](gfn_parity_distance.md#independent-checks)
uses separate arithmetic.
