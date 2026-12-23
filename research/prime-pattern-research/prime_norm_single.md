# One ordinary divisor sum for the public sieve

## Protocol · 2026-12-19

Retain the [22-answer public survivor schedule](prime_norm_split.md)
with 2,676,000, 1,338,000 and 1,338,000 physical slots,
but use the original [fixed wheel](prime_norm_prefix.md).
Replace the pointwise product of character sums by one
ordinary half-divisor count. Test over the prime fields
of orders 61 and 53 for a zero after subtracting one.
Also try a single quadratic-character sum over the
field of 37 elements. Require a conditional floor over
.502 using only a union debit for any wrong composite,
all overflow and execution losses. Include complete
replay and charge the per-index nonlinear operation.

* Before sampling, for squarefree survivors derive the
  minimum number of distinct prime factors forced by
  the multiplicative order of two. Bound their incidence
  by disjoint complementary subsets of a fixed number of
  prime factors. Test limits 56, 53 and 37 using upper
  harmonic masses 15.72 and 7.90. For one square in the
  53 case require at least 36 other primes. On the
  quadratic case sieve the residual after the square
  by inert primes through \(2^{80000000}\). Charge all
  cubes, larger squares and pairs of squares generally.
  These choices use preliminary inequalities.
* Compare with the [ordered triple marker](quadratic_line_cubes.md)
  and the [two-bit count](prime_norm_ideal_read.md).
  Test the full ternary aggregation after correcting
  perfect cubes, its linearity in the interval, and
  the incorrect operation of testing a pooled divisor
  sum instead of its component counts. Price a direct
  sweep using one bit of traffic per operand. Check
  how much work can be skipped as a consequence of
  the public sieve on these actual widths.
* Verify both ordinary counts and the signed count
  independently by divisor enumeration on all labels
  equal to 31 modulo 96 through \(2^{18}\), including
  exact prime evidence by FLINT. Compare the ternary
  orbit against explicit ordered triples and prime
  exponents. Test the characteristic thresholds on
  synthetic exponent patterns including the first
  collisions, pure powers and repeated-prime cases.
  Enumerate complementary partitions of actual
  small prime sets, checking the odd, even and
  extra-square charges, and compare with a failed
  one-sided shortcut. Exercise arbitrary deleted zero
  positions and modulo-three overflow in the public
  search on all words of length up to eight. Use
  small local controls only.

### Hybrid test after the first replay

Use only the top levels of the decision tree for
triple counts modulo nine. After fixing a narrow
cell by nonzero ternary replies, switch to the existing
binary Euler parity for every remaining query.
Charge every prime pair falling into a common final
cell of the upper tree. The public sieve moves the
boundaries. Bound the raw diameter of every surviving
cell by counting individual strikes in fixed physical
blocks, using a factorial moment over distinct public
sieve primes. Ignore whole-row strikes only on
prime-bearing rows. Try block sizes 512, 1,024 and
2,048, deletion caps 35, 40 and 45 percent, and 5
through 10 upper bisections. Check the shortest depth
certified by this bound for .50 and .502 separately.

For each toy row with deleted zero slots, any number
of true marks and no false marks, verify the lower
bound given by the first two prime moments minus
the number of within-cell pairs. Test the choice of
left child using its physical span even with interior
deletions. Require examples of failure without the
cell debit and of larger physical than survivor distance.
Evaluate the whole 22-answer tree including the two
root tests, rather than treating a three-valued residue
as three separate branches. Charge all formation costs.

### Pair protection after the first hybrid calculation

For a pair in the same final upper cell, use the
[untested-root idea](prime_norm_prefix.md) in each lower
tree. Randomly choose the orientation of the parity half
at each split, keeping the same balanced partition.
Test that the conditional failure for a pair sharing
exactly \(r\) more initial cells is \(1-2^{-r}\).
Sum the diameter bounds at the deeper levels against
the exact geometric weights, charging each block tail
just once. Compare thresholds from four through eight
upper levels. Use all two-position placements and
all orientation sequences at reduced sizes through 16.

## One-sum results

Return to the fixed origin, with all its known residues
and just 124,572,603 packed random bytes. Use \(H=2k\)
with \(k=166096420,\ K=2^{k+400},\ X=2^H,\ L=2^{21}\)
and wheel through \(Y=2^{25}\). Each slot at fixed slope
is a progression of \(K\) terms of step \(m\), a unit
at all primes above \(Y\). Use three independent rows of
lengths 2,676,000, 1,338,000, 1,338,000 and public
survivor capacities \(L,L/2,L/2\) respectively. Query
the first two roots in order until one tests nonzero,
then use that row or the last untested row. Sieve just
the chosen row through \(2^{32}\) and bisect its ordered
survivors using the physical span of one half. A nonzero
reply retains that half. When the sum on a parent is
nonzero at least one child has nonzero sum if deleted
entries contribute zero. One reply is a single yes/no
test. The path takes at most 22 replies.

Under Dirichlet GRH the [refined public bounds](prime_norm_split.md)
give \(u=.2811038975,\ c=.0790194197\) as safe lower
single and upper pair constants after scaling by \(L\)
and \(L^2\). They also give the .000020731 public
overflow charge, uniformly at the fixed wheel residues.
In a prime-only model of characteristic greater than two
every prime contributes one. For the prime count \(Z\),
\[
 [Z\ne0\bmod q]\ \ge\ Z-\binom Z2.
\]
Thus even an exact multiple of the characteristic
causes no further debit. Combining the independent
rows gives the following lower bound before spurious
terms, with the usual execution and proof-distance losses.
\[
 B=1-\prod_n\left(1-\frac{nu}L+\binom n2\frac c{L^2}\right)
        -.000020731-.002002-2^{-60}>.5039414701.
\]
For a zero in the last row, or a zero on every row,
no credit is needed. The supply is over \(2^{k+377}\)
eligible prime anchors per slot at each slope by the
[original count](prime_norm_prefix.md). Assume zero prior
exclusions and charge a deterministic primary and signed
independent replay on the single choice.

Every label is seven modulo eight and one modulo three.
For fields of orders 61 and 53 use
\(A(N)=\tau(N)/2\), the number of divisors below the
square root. Equivalently count the divisors one modulo
four, since complementary divisors are opposite modulo
four. For 37 use
\(A(N)=\frac12\sum_{d\mid N}\chi_{-3}(d)\), also the
[positive norm count](prime_norm_ideal.md).
Complementary divisors have equal character. In all
three cases form
\[
             w_q(N)=1-(A(N)-1)^{q-1}\pmod q .
\]
This is one precisely for \(A(N)=1\bmod q\). The
ordinary version tests a zero of the **proper** smaller
divisor count. All primes give one in every version.

| Field | One count | Multiplications after subtraction | Composite debit below | Net floor above |
|---:|---|---:|---:|---:|
| 61 | Ordinary | 7 | .000014545 | .50392692 |
| 53 | Ordinary | 7 | .000295321 | .50364614 |
| 37 | Signed | 6 | .001205347 | .50273612 |

The [independent 29-element calculation](prime_norm_single_29.md)
reaches .50216019 using six multiplications, sharper
logarithmic intervals and ordered collisions. Every
test here is applied at the individual coefficient.
Two prime labels give two units, whereas testing their
pooled count gives zero.

### How many divisors are forced?

For an upper harmonic mass \(S\) on admissible primes
through \(2^k\), define, with \(j=\lfloor h/2\rfloor\),
\[
 C(h,S)=\frac{S^j/j!+S^{h-j}/(h-j)!}{\binom hj}.
\]
If \(N\) has at least \(h\) such distinct prime factors
in the sense of satisfying the type and lower cutoff,
fix any \(h\) of them. Each partition into \(j,h-j\)
supplies a product at most \(\sqrt N<2^k\) by taking
the smaller side. Thus it uses only primes included in
the harmonic sum. The products are distinct, counting
unordered partitions when \(h=2j\), explaining the
two equal terms then. For odd \(h\) both **sizes**
are required. Each product \(d\) costs at most \(1/d+1/K\)
in divisibility probability. The reciprocal sums are
bounded by the ordered expansions divided by factorials.
At most \(2^k\) different integers occur in the rounding.
Thus \(C(h,S)+2^{-100}\) is an upper bound per slot.
For \(h\) other factors in the presence of \(p^2\),
\(Y<p\le2^{64}\), require divisibility by \(p^2d\)
with \(p\nmid d\). This costs at most \(C(h,S)/Y\)
plus rounding below \(2^{-100}\) since
\(2^{64+k}/K=2^{-336}\).

The [Euler product](quadratic_line_radius_strip_square_budget.md)
bounds the full mass above \(Y\) by
\(\log(k/25)+2\eta/(1-\eta)<15.72\), with
\(\eta=1/(2(25\log2)^2)\). On primes one modulo
three, the [GRH progression estimate](prime_cache_span.md)
gives \(\log(k/25)/2+.11(3\log Y+4)/\sqrt Y<7.90\).
At all three characteristics two has order \(q-1\).
A contributing squarefree composite must therefore have
at least \(q\) distinct factors, all one modulo three
in the signed case. In the ordinary case of one square
and \(a\) other distinct primes the condition is
\(3\cdot2^a=2\bmod q\). The first solutions at 61 and
53 are 55 and 36. Thus use the conservative combined
\(C(56,15.72)\) at 61 and the sum
\(C(53,15.72)+C(36,15.72)/Y\) at 53.

For 37 and one small square \(p^2\), every prime of
the remaining squarefree cofactor must be one modulo
three. Sieve its \(K/p^2+O(1)\) terms of step \(m\)
against primes two modulo three above \(Y\), at level
\(2^{80000000}\). The [harmonic denominator argument](prime_norm_split.md)
now omits the wheel and the split primes, giving cost
at most
\[
 \frac{31\exp(7.90+1/Y)(1+2^{-100})}
      {Y\cdot80000000\log2}
\]
after summing the squares. In all three calculations
add \(2^{-64}+3/(2Y^2)+2^{-100}\) for larger squares,
cubes, double squares and rounding. Multiply the
per-slot result by 5,352,000. This bounds a union
over every visited or unvisited position.

### A linear alternative at the cost of another variable

The [cyclic triple count](quadratic_line_cubes.md) gives
\(\tau_3(N)=\prod_{p^e\Vert N}\binom{e+2}2\). Every
nonconstant ordered triple lies in an orbit of length
three. For each interval just ask if the **sum of the
triple counts is nonzero modulo nine**. At a cube-free
label there is contribution three for a prime and zero
modulo nine for any composite. Indeed each exponent
one or two contributes a multiple of three, and a
single exponent two would give a square. Remove all
labels divisible by any prime cube by coupling, including
any constant triple. Their total cost is at most
\(5352000(1/(2Y^2)+2^{-100})<2.377\cdot10^{-9}\).
The net is above **.50394146**. There is no need for
an individual cube test on the physical input.

The [fourth-divisor count](prime_norm_ideal_read.md)
instead contributes four modulo sixteen at primes and
zero at squarefree composites. Nonzero composite terms
need \(pf^2\), already charged by the [ordinary estimate](prime_norm_prefix.md).
The square of the half-divisor count modulo four has
the same support as ordinary parity. These alternatives
differ in arithmetic cost and false responses.

## Using ternary tests only near the top

Above a chosen depth \(r\) in the selected row use the
triple reader. At that depth switch to the binary Euler
reader, which can take the parity of either half by
subtracting two prefixes. At each lower split choose
which half to ask by an independent fair coin, keep it
on odd and take its complement otherwise. One extra
geometric numerator for an interval must be included
in the reading cost. Use at most 21 orientation bits.

In the prime-only comparison, at one prime the descent
always works. At two, a split into singletons guarantees
eventual success. If the two primes remain together in
the first \(r\) splits, and share exactly \(a\) further
cells before separating, descent succeeds with probability
\(2^{-a}\). At each such split only the orientation asking
the empty half succeeds. For three primes a tested root
continues. At four or more,
\(s+(1-s)(Z-\binom Z2)\le0\) for a continuation lower
\(0\le s\le2/3\), valid even on a failed descent. The
last row uses \(s=0\). The needed continuation lower
bounds can be taken below the sum of the later single
means, less than .36. Thus subtract the full pair
failure debit from the independent-row bound, with
each pair weighted by
\[
  1-2^{-a}=\sum_{j>r}2^{r-j}
                [\text{pair in the same cell at depth }j].
\]
Otherwise its weight is zero. The coarse control charges
one for every pair in the same cell at depth \(r\).

### Public survivor ranks have random boundaries

Partition each physical row into aligned blocks of \(b\)
slots, extending the last for the estimate only. On a
prime-bearing row no public sieve prime dividing the
step can delete any slot. At fixed slope every other
sieve prime \(p\) strikes the block at exactly \(b\)
possible anchor residues modulo \(p\). It hits at most
once. For \(h\) distinct such primes the joint probability
is at most \((1+2^{-100})\prod b/p\) by CRT since
\(32h+100<k+400\). The [public reciprocal mass](prime_norm_public_sieve.md)
is below .251. Put \(t=\lfloor b\delta\rfloor+1\)
and \(h=t-\lfloor.251b\rfloor\). Counting \(h\)-subsets
of strikes bounds the chance of any block with deletion
fraction exceeding \(\delta\) on a prime-bearing row by
\[
 \sum_n\left\lceil\frac nb\right\rceil
       \frac{(1+2^{-100})(.251b)^h}{h!\binom th}.
\]
This counts strikes before coalescing duplicates.
No condition on the primality of the endpoints is needed.

Any physical span of length \(d+1\) is covered by aligned
blocks totaling at most \(d+1+2(b-1)\) slots. If it
lies between survivors in the same cell of capacity
\(m_j=M/2^j\), then outside the bad-block event
\[
 d\le D_j=
 \left\lfloor\frac{m_j+2\delta(b-1)}{1-\delta}\right\rfloor-1.
\]
Use zero when \(m_j\le1\). Thus at most
\(nD_j-D_j(D_j+1)/2\) physical pairs can contribute,
each with probability at most \(c/L^2\). Sum across
rows and use the geometric weights. Charge the block
tail once, the original survivor overflow, the cube
debit and the [ordinary composite parity debit](prime_norm_prefix.md)
over all slots. The fixed physical spans include deleted
gaps, which have zero weight off the charged events.

| Upper bisections | Coarse net | Random orientations net |
|---:|---:|---:|
| 4 | — | .49900060 |
| 5 | .49663682 | .50136439 |
| 6 | .50016781 | **.50256096** |
| 7 | .50195902 | .50318500 |
| 8 | .50286100 | .50351204 |

Each column takes the best of the predeclared block
parameters. At depth six take \(b=1024,\ \delta=.35,\,
h=102\). The block debit is below .000068400 and
the oriented pair debit below .001312084. Thus the
22 replies can use **at most eight** triple-based
nonzero tests including the roots. At full depth
the first row uses seven such tests and 15 parities,
the other two paths eight tests and 14 parities.
At depth five the corresponding ceiling is seven
triple tests for half odds. These are sufficient
budgets among the tested schedules.

## What remains to be computed

The public sieve covers only the selected row. It
can avoid visiting deleted slots in a per-survivor
implementation of the descent. At full capacities it
retains at most 2,097,152 of 2,676,000 or 1,048,576
of 1,338,000. The root queries precede this reduction.
A per-index implementation can reuse those earlier
values. For a series reader the endpoints move, but
the physical intervals can include the holes.

For example, the triple alternative seeks a coefficient
of \(\sum_{a,b\ge1}x^{ab}/(1-x^{ab})\) times the
finite geometric mask of the requested interval, modulo
nine. The simple smaller-divisor versions still examine
over \(2^{166096405}\) potential odd arguments at **one**
label. Even one bit per argument at 320 GB/s exceeds
\(2^{166096338}\) years. The 6–7 field products after
obtaining each divisor count have no bearing on this
dominant cost. The full proof and signed replay plus
reserve and setup leave 16,205,116–17,728,234 seconds
in the [calendar](prime_norm_prefix.md). The public
sieve model takes 27,110–246,710 seconds. At the high
sieve charge this gives 2.98–3.27 seconds per raw slot
if the entire row set is read once. All other work
must fit as well. No acquisition at that price has
been demonstrated.

## Checks

The [replay](prime_norm_single.py) had 704 primes among
2,731 reduced labels and 42,700 ordered triples including
one constant triple. There were zero ordinary extras
in the two larger fields, 69 signed extras at 37 and
21 nonprime nonzero orbit counts modulo three. The
fourth-divisor and squared counts had 114 and 117
extra responses. These arithmetic controls estimate
no large-label enrichment. Of 17,040 complementary
comparisons, 268 odd-size sets needed the other size.
Among 9,840 survivor words there were 2,688 nonempty
zero totals. The hybrid replay checked 118,080 cases,
1,116 failures without the cell debit, 17,576 visits
to cells with gaps and 436 diameter inequalities.
All 10,166 oriented paths across 680 pairs gave the
predicted conditional failure probability.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_single.py
~~~

The three sequential M4 checks used .68 CPU seconds,
.78 wall seconds and 31,539,200 bytes peak RSS.




