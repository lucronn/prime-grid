# Three or more proposed proofs per leaf

## Protocol · 2026-12-20

Use the [guarded linear draw](prime_norm_window_strips.md)
with independent quartets, \(n\le32768\) consecutive ranks
and all four translates. Retain the wheel, guard, input,
proof, execution and replay charges. Allow \(h\) Boolean
replies followed by at most \(k\) individual primaries.
Each test may see a slot only after selection. Count a
hit only if it can pass the deterministic certificate.
Compare \(21+3\) with \(20+5,6,7\), where the second
number counts primaries. Cover exactly \(k2^h\) slots.

* Try a parity descent all the way to \(k\) names.
  For the common 6,291,456-slot pool compare 128 and
  256 independent quartets. Try 64 quartets for seven
  attempts. Check whether five primaries are ruled out
  for an initial parity query and two independent halves,
  even with arbitrary decisions later in the chosen half.
* For one reply per decision take the nonzero test of
  a vector XOR over the left child only. Start each
  local address with a one and add the binary index.
  Preserve the global parity lane and append independent
  random linear functionals per quartet. Require the
  decoder to see just the Boolean response. Check zero,
  one and two random lanes on 48 and 64 quartets for
  the common pool. On 512 quartets with five attempts
  compare eight and nine random lanes. Debit every
  internal coefficient, bit of randomness, preparation
  and proof. Reject any row whose conditional lower
  floor is below .50 or whose fixed costs use the year.
* Check the local first and second moment inequalities,
  the group nonzero formula, disjoint group products,
  and the exact address descent by exhaustive small
  enumerations. Include colliding codes, a shared random
  row, missed translates, multi-hit leaves and a control
  in which a parity-only fallback loses a real hit.
  Verify the scalar coefficient identity on tiny cycles.
  Use rational comparisons for the probability and time
  thresholds, one offline low-priority thread, and no
  physical labels, GPUs or predictive holdouts.

## Results

Under Dirichlet GRH and the execution assumptions below,
**21 Boolean replies and three primaries** suffice for
a conditional floor of .503749421287 using a single
ordinary parity per reply. The same draw works with
20 replies and six primaries. Stopping one level earlier
doubles the size of the final list.

At **20 replies and five primaries**, the one-parity
split considered below has an upper bound .477719259403.
Giving the reader a vector of parity sums to combine
into each Boolean reply yields a conditional floor
of .500046041466. This requires as many as 200 internal
binary coefficients and leaves only 671,104 whole seconds
for reading and all other unpriced work. No implementation
has demonstrated this time.

The rows use independent complete quartets. In the
table \(h\) counts Boolean replies, \(k\) counts primary
attempts, \(b\) counts quartets, \(n\) counts ranks per
translate and \(r\) counts random lanes in addition to
the ordinary parity. The final columns include fresh
randomness and the internal cost of all \(h\) decisions.
The probability column is a lower bound rounded down.

| \(h\) | \(k\) | \(b\) | \(n\) | \(r\) | Net floor | Input bytes | Coefficients | Seconds left |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 21 | 3 | 128 | 12,288 | 0 | .492078323871 | 3,539,676,800 | 21 | 12,777,509 |
| 21 | 3 | 256 | 6,144 | 0 | .503749421287 | 7,079,353,600 | 21 | 10,371,109 |
| 21 | 3 | 64 | 24,576 | 1 | .504256882540 | 1,769,838,544 | 42 | 13,980,709 |
| 21 | 3 | 48 | 32,768 | 1 | .490377468163 | 1,327,378,908 | 42 | 14,281,509 |
| 21 | 3 | 48 | 32,768 | 2 | .510582017964 | 1,327,379,016 | 63 | 14,281,509 |
| 20 | 5 | 512 | 2,560 | 0 | .456532560379 | 14,158,707,200 | 20 | 671,104 |
| 20 | 5 | 512 | 2,560 | 8 | .499962396473 | 14,158,714,880 | 180 | 671,104 |
| 20 | 5 | 512 | 2,560 | 9 | .500046041466 | 14,158,715,840 | 200 | 671,104 |
| 20 | 6 | 128 | 12,288 | 0 | .492078323871 | 3,539,676,800 | 20 | 5,445,128 |
| 20 | 6 | 256 | 6,144 | 0 | .503749421287 | 7,079,353,600 | 20 | 3,038,728 |
| 20 | 6 | 64 | 24,576 | 1 | .504256882540 | 1,769,838,544 | 40 | 6,648,328 |
| 20 | 6 | 48 | 32,768 | 2 | .510582017964 | 1,327,379,016 | 60 | 6,949,128 |
| 20 | 7 | 64 | 28,672 | 0 | .503485832759 | 1,769,838,400 | 20 | 4,203,152 |

The [single-nomination bound](prime_norm_window_collision_price.md)
permits at most \(2^{22}\) different names across its
leaves. Here \(4bn=k2^h\) gives 6,291,456 names in
the common three- and six-primary pool, 5,242,880 with
five primaries and 7,340,032 with seven. Even when the
slot counts agree, changing \(b,n\) changes the
dependence within the draw. Each row uses its own
first and second moments.

## One Boolean decision and its arithmetic

Use the [guarded sampler and mark](prime_norm_window_zero.md)
with the same wheel through \(2^{25}\), 7,284 repeated
guards, independent passing words and no prior exclusions.
Only the rank range and number of quartets change. Order
the slots by quartet and then by local index \(a=4i+d\),
where \(0\le i<n\) and \(0\le d<4\). Define
\[
       v(a)=(1,\operatorname{bits}_{D-1}(a)),\qquad
       D=1+\lceil\log_2(4n)\rceil .
\]
For each quartet independently draw an \(r\times D\)
binary matrix \(R_j\) of fair independent bits. Use one
fixed matrix throughout the tree. The tag at its slot
is \((1,R_j v(a))\). There is no training step.

Start from all \(k2^h\) slots. At every step compute
the XOR of the tags of the **marked** slots in the
left half of the current interval. The reader returns
just one bit, whether that vector is nonzero. Recurse
on the left for a one and on the right for a zero.
After \(h\) replies try all \(k\) remaining names in
fixed order until a proof succeeds or the list ends.
No odd-lane index, parent value or root test is sent.
If the parent vector is nonzero and the left vector
is zero, the right vector is the parent vector. Thus a
nonzero parent leads to a marked leaf even with many
marks. A zero parent can still give a successful child.

For a concrete internal operation take \(P=X/2^{18}\),
\(X=2^{332192808}\), and \(K=2^{110730963}WJ\) as
in the [coefficient identity](prime_norm_window_zero.md).
For each active lane read the constant term modulo
\(q^{4P}-1\) over the binary field of
\[
 L(q)V(q)\sum_{(j,i,d)\in\text{left}}
       w_{j,i,d}\,q^{-t_{0,j}-iK-dP}.
\]
Here \(L,V\) are the two clipped unary series,
\(t_{0,j}\) is the quartet's start and \(w\) is the
chosen tag bit. The guards exclude the other lifts,
and all ranks are within the previously guarded range.
One coefficient accumulates the full mask across the
contributing quartets. There are at most \(h(1+r)\)
binary coefficients and \(h\) zero comparisons.
Across a path the sum of left-half sizes is
\(k(2^h-1)\), including repeated addresses. A direct
mask generator can therefore spend at most
\(rDk(2^h-1)\) bit products and as many XORs for the
linear tags, in addition to constructing the shifts
and evaluating the coefficients. Even in the best
case of no other overhead, the five-primary reader
has about 3,356 seconds per coefficient. Explicit
expansion of the unary series remains infeasible.

## Crediting a successful path

For a lower bound first replace marks by true prime
indicators. Consider only the disjoint left siblings
along the all-right path, followed by its remaining
right subtree. Stop taking siblings when the
remaining number of quartets is odd. For 48 quartets
the group sizes are \(24,12,6,3,3\), and for powers
of two they are \(b/2,b/4,\ldots,1,1\).
Each sibling is tested on this path. The final right
subtree gets no extra question. If any group vector
is nonzero the decoder reaches a nonzero subtree and
therefore a leaf containing a prime. Each group's
event depends on disjoint independent draws and matrix
seeds. Dependencies within each quartet are allowed.

### The pair and parity bounds

Let \(Z\) count primes in one quartet,
\(p=1/(.03240017066179\cdot332192809\log 2)\),
\(\mu=4np\), and \(\epsilon=10^{-6}\). The
[first-prime sieve](prime_norm_window_translates.md)
and [linear gap average](prime_norm_window_strips.md)
give
\[
 (1-\epsilon)\mu\le \mathbb E Z\le(1+\epsilon)\mu,
 \qquad \mathbb E Z(Z-1)\le 12.055\,\mu^2 .
\]
Indeed the off-wheel gap in one translate has no
prime divisor above the wheel after removing its
known factors. Across translates at most one second
rank per translate can hit each such divisor.
For \(2560\le n\le32768\) the earlier log-gap
average is bounded by \(3(.48+n\eta)/(4n-1)\),
where \(\eta=221461829/(40(2^{40}-1))\). This
decreases with \(n\). At 2,560 the earlier pair
formula, including its exponential chord of slope
1.3, is below 12.055. The replay checks this
endpoint with rational upper bounds. The prime
supply stays above \(2^{221229661}\) passing starts
per position under Dirichlet GRH.

For one quartet let \(T_j\) be the XOR of its
**local** vectors \(v(a)\) over the true primes.
This is nonzero for either one or two hits because
the vectors are nonzero and pairwise distinct.
Pointwise, oddness dominates \(Z-Z(Z-1)\), and
\(1_{T_j\ne0}\) dominates \(Z-Z(Z-1)/2\).
Hence the respective probabilities are at least
\[
       o=(1-\epsilon)\mu-12.055\,\mu^2,\qquad
       l=(1-\epsilon)\mu-12.055\,\mu^2/2 .
\]
The odd probability is below one half by the mean
bound. In a group of \(g\) independent quartets,
the probability of odd total parity is at least
\(O_g=(1-(1-2o)^g)/2\), and the probability of
some \(T_j\ne0\) is at least \(G_g=1-(1-l)^g\).

Odd total parity guarantees a nonzero group tag.
Conditional on all prime patterns, if some \(T_j\ne0\)
then \(\bigoplus_j R_j T_j\) is uniform on
\(\mathbb F_2^r\). For one nonzero \(T_j\), each
independent row contains a fresh fair bit with a
nonzero coefficient. This remains true after fixing
the other matrices. Odd total parity also implies
some \(T_j\ne0\). Consequently a group's nonzero
probability is at least
\[
             u_g=2^{-r}O_g+(1-2^{-r})G_g .
\]
This includes \(r=0\). The gross success floor is
\(1-\prod_g(1-u_g)\) over the stated disjoint groups.
The matrix randomness is integrated exactly and
the same argument holds for every tested width.
No fitted seed or multiple-testing discount enters.

### A limitation of one parity at the root

For \(h=20,k=5\), assume the two child subtrees
have fixed disjoint halves of \(5\cdot2^{19}\)
names, each a union of whole independent quartets
of at most 32,768 ranks. Allow any fixed parity
mask at the root and arbitrary decisions and up
to five nominations inside the indicated half
afterward. Fix independent coins and call the
destination of odd parity the left half.

For true-prime parities, if the right half is empty
and the queried left subset has even parity then
the decoder fails. Write
\(s=4\cdot32768(1+\epsilon)p\).
In a quartet with fraction \(x\) of a full
32,768-rank capacity, a hit or queried odd
probability is at most \(sx\). The sum of these
fractions in each half is 20. The chord bound
\(1-cx\ge(1-c)^x\) for \(0\le x\le1\), applied
to independent quartets with \(c=s\) or \(2s\),
gives a failure probability at least
\[
                (1-s)^{20}\frac{1+(1-2s)^{20}}{2}.
\]
Allow every false mark to rescue a failure.
The resulting upper bound is **.477719259403**.
This obstruction uses the fixed partition and a
single linear parity at the root. The nonzero-vector
decision uses a nonlinear test of several parities.

## Proof, time and uncertainty

Subtract the whole-draw false-mark union
\(2^{-23}b\mu\) and the stipulated joint execution
loss .002002. The latter is a condition on the
whole schedule, including all primary attempts and
readers. Use the same [deterministic proof](prime_norm_window_quartets.md)
and [guard and digit caps](prime_norm_window_strips.md).
With \(D_0=2^{110730965}\) the exact two-part of
\(N-1\), skip remainders of \((N-1)/D_0\bmod D_0\)
at most \(2^{110730879}\). The chance at each
slot is \(2^{-86}\). An Euler pass at base 3
above this guard proves primality and base 6
provides independent replay. The sampler and
proof-guard union is at most \((b+4bn)2^{-86}<2^{-60}\).
The earlier digit-tail bound of \(2^{-260}\) at
56 quartets scales by at most \(512/56\), below
\(2^{-256}\). Debit both upper bounds regardless
of the selected path.

Each quartet needs 27,653,725 bytes with the
existing sampler cap. Add \(\lceil brD/8\rceil\)
bytes for the independent matrices. In the 20-reply
five-attempt row with \(r=9\) this is 8,640 fresh
bytes. The cap for every proof is 332,192,807 squares
and 110,890,419 small products. Project 2,444,125.94
T4 seconds per primary and 2,555,016.36 for one
independent replay. Deduct all \(k\) primaries even
if a guard skips a candidate or a proof succeeds
early, one CPU second per attempt, 75 reserve days,
4,700 seconds per real translated start and .0010003
seconds per position. The remaining seconds must cover
acquisition, masks, transfers, comparisons, decoding,
records and preparation overruns. The execution risk
and full-scale timings remain unverified. These
conditional schedules give no reduction in the
[direct search estimate](prime_norm_window_reciprocal.md).

## Replay

Run `nice -n 19 python3 -B prime_norm_window_ternary_leaves.py`.
The [small checks](prime_norm_window_ternary_leaves.py)
tested 4,096 group and row combinations, including
3,040 nonzero replies. Reusing a random row changed
seven conditional probabilities. The Boolean-only
descent covered 5,018 trees, with 4,815 credited
paths and 2,047 multi-hit final lists. In 607 cases
the vector received credit where the parity-only
path had no such group. All 4,096 weighted cyclic
masks matched direct counts. Keeping only the first
translate changed 2,048. A duplicate address erased
the local two-hit signal.

The offline M4 replay used .07 user and .01 system
CPU seconds, .09 wall seconds and 17,367,040 bytes
peak RSS. These finite tests check the identities.
Independent validation of the full estimates remains
open. A decisive follow-up is an exact implementation
of the parity-mask reader within the remaining price,
starting with the 21-coefficient three-primary case.
