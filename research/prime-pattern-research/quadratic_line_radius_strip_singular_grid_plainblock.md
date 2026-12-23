# A raw dyadic query without sign or color channels

## Protocol · 2026-12-19

The [fresh census](quadratic_line_radius_strip_singular_grid_blocksample.md) exceeded
the literal .03 cap at both five-position windows. Its
size-adjusted prime-mean check also missed 1% at height 61.
Explore a less restrictive acquisition target on the same
large height as [wholeblock](quadratic_line_radius_strip_singular_grid_wholeblock.md).
Use a sole physical sign at lag 22, then **no sign or
color** at lags 19–22. Preliminary cost algebra suggests
there may be 28- or 29-answer schedules. A candidate in
the unsigned case is admitted exactly when its normalized
signed representative is coprime to three. Check the entire
progression including both endpoints and every one of the
25 or 26 binary refinements, with whatever empty leaves
arise. Prove the wheel bound for the missing thirds.

Use actual small tree paths at \(k=9,11,13\) and fresh
\(15,16\) with lags 1 through 4, comparing exact
multiplicities and the whole bisection tree to separate
integer labels. Include a negative coefficient, a failed
extra endpoint, removing one of the signs, and treating
all residues as admitted. Check the two sparse proof
paths on a fresh short row. Test the two-progression
variance even when a spacing is shared at many primes.

Measure the baseline conditions and two sensitivity tests.
In the first allow 3% adverse moment error and .036 mean
false count per 21,090,281 labels. In the second use 5%
and .04 respectively. Scale the last figure with raw
admitted count and explicitly test a fixed cap separately.
For 27 through 30 questions compute a full backwards
recursion choosing among all admissible lags, allowing
an unqueried final group. Use unrounded slot counts and
first and second local bounds. Include one proof and
independent replay, .002 total error debit, no ordinary
sieve, no learned ranking and no large powers.

### Follow-up after the separate optimizations

An independent audit suggested allowing both query types.
At 5% tolerance and a **fixed** .04 cap, predict two unsigned
groups at lag 22 followed by three single-sign groups at lag
22 will pass .51 with 28 calls. Reoptimize over the union and
check each schedule's path lengths, retaining the separate
optima. This comparison assumes either type costs one call.

## Full dyadic supports

Use \(k=166096422,\ H=2k+3,\ W=2112,\ d=k-W\).
A new group starts at \(w=1+b2^{d-1},\ b=9+18u\) with
\(0\le u<2^{2040}\) uniform. At lag \(a\) take the square
coordinate of \(w\) through \(s=k-a\) bits. Normalize each
positive position to its signed representative \(x=1\bmod4\).
Since \(x+w=2\bmod4\), the full set is
\[
 x_j=w+cj2^{k-a-1},\qquad |j|\le J=
 \left\lfloor 2^{a+1}\sqrt8/c\right\rfloor,\qquad 3\nmid x_j.
\]
Here \(c=1\) (U) uses the entire [representation tree](quadratic_line_radius_strip_singular_grid_tree.md),
and \(c=3\) (S) selects \(x=1\bmod3\), one physical
sign in the [path convention](quadratic_line_radius_strip_singular_grid_fiber.md).
Both sum all colors. In U the tree itself drops exactly
\(j=(-1)^a\bmod3\) from the possible positions. This
restriction matters when using other formulas for the
parity. In S each index is eligible.

For every row the [interval check](quadratic_line_radius_strip_singular_grid_plainblock.py) proves
\(cJ/2^{a+1}+2^{-60}<\sqrt8<c(J+1)/2^{a+1}-2^{-60}\).
Use \(0<w/2^k<2^{-60}\). The margin below is a lower
bound on \(\log_2(N_j/10^{99999999})\) for every label
\(N_j=2^H-x_j^2\). Replacing \(b\) by
\(b_j=b+cj2^{W-a}\) gives a signed odd coefficient with
\(b_j^2<2^{2W+5}\). All the [same short proofs](quadratic_line_radius_strip_singular_grid_wholeblock.md)
and the deep exclusion of proper lifts apply. Across all
rows equal labels force equal signed representatives,
so \(2^{W-23}\mid u-u'\). Distinct starts give disjoint
supports. Reusing the same start could give nested supports.

| Type and lag | \(J\) | Admitted \(T\) | Splits \(D\) | Pairs at \(D-1\) | Empty at \(D\) | Margin, bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| U19 | 2,965,820 | 3,954,427 | 23 | 579,112 | 4,434,181 | 20.01 |
| U20 | 5,931,641 | 7,908,855 | 24 | 1,158,225 | 8,868,361 | 18.59 |
| U21 | 11,863,283 | 15,817,711 | 25 | 2,316,450 | 17,736,721 | 16.03 |
| U22 | 23,726,566 | 31,635,422 | 26 | 4,632,900 | 35,473,442 | 16.03 |
| S22 | 7,908,855 | 15,817,711 | 24 | 7,429,103 | 959,505 | 17.82 |

The U count is \(J+1+\lfloor J/3\rfloor\) by pairing
indices \(j,-j\). The S count is \(2J+1\).
At split \(r\) use the next dyadic bit, which partitions
positions by \(j\bmod2^r\). The sizes on the full interval
are the quotient of \(2J+1\) by \(2^r\), plus one on the
first remainder-many offsets from \(-J\). Within each of
those two ranges the number omitted depends only on the
offset modulo three. The three cases give exact histograms
through the final level, charging even splits where a
known empty child could be skipped.

## Pair prediction and sensitivity

The translation in \(u\) is invertible at every odd
prime above three, as is the step in \(j\). The local
one-position constant stays in \((3.6999,3.7003)\).
Through \(2^{45}\) let \(P>.0665848\) be the wheel
survival fraction. The joint survival as a function of
index difference is a positive mixture of single
congruence indicators. Locally it is \(1-4/p\) plus
\(1/p\) at each of the four ordered differences of the
two forbidden residues, counting zero twice. Each local
weight sum is one. CRT makes the full weight sum one
and the sum of weights divided by their moduli \(P^2\).
The admitted indices consist of \(r=2\) (U) or \(r=1\)
(S) progressions, each invertible modulo every such modulus.
At fixed index a difference class modulo \(M\) therefore
has at most \(T/M+r\) partners. This gives a joint sum
at most \(T^2P^2+rT\), even counting the diagonal.

For \(0<h\le2J\), above the wheel a collision requires
a prime divisor of \((ch)^2-2^{2a+7}\), nonzero with
absolute value below \(2^{51}\). There can be at most
one such prime. Use the conservative
[inflation bound](quadratic_line_radius_strip_singular_grid_pairscan.md) \(1+3\cdot10^{-12}\).
Neither the full wheel nor a partial sieve is performed
on a proposed group.

For **actual** prime count \(Z\) over the uniform starts
assume separately for each chosen row
\[
 \mathbb E Z\ge (1-\epsilon)T\,\frac{3.6999}{H\log2},
 \quad
 \mathbb E[Z(Z-1)]\le(1+\epsilon)
 \left(\frac{3.7003}{99999999\log10}\right)^2
 (T^2+rT/.0665848^2)(1+3\cdot10^{-12}).
\]
Call their right-side difference \(p\), a lower bound on
the probability of exactly one prime. Assume also the mean
number of composite ordinary marks is at most \(f=F\)
(fixed) or \(f=FT/21090281\) (scaled). These are different
hypotheses. In particular U22 has about 1.5 times the
reference count. Neither bound follows from the wheel.

With \(q\) answers left, the default last group needs only
\(D\le q\) splits and gives floor \(p-f\). If \(D<q\),
asking the root first gives at least
\[
                     p-f+(1-p)V(q-1).
\]
Indeed charge every encountered group with a false mark
as failure, and count at least \(p-f\) clean odd groups
in probability. The maximum failure probability from
impostors is \(f\). On a clean even answer continue from
an independent fresh start sampled with replacement.
The recursion uses the same worst-case argument as
[wholeblock](quadratic_line_radius_strip_singular_grid_wholeblock.md), taking the best eligible
action or carrying \(V(q-1)\), starting at zero. Debit
.002 once for any error on the entire adaptive sequence,
including children at shifted origins outside the initial
sampling window. No independence within a group is used.

| \(\epsilon,F\) | Cap | Calls | U only | S only | Either |
| --- | --- | ---: | ---: | ---: | ---: |
| .01, .03 | Scaled | 27 | .43665678 | .49192809 | .50261567 |
| .01, .03 | Fixed | 27 | .42510230 | .46932104 | .50354541 |
| .01, .03 | Scaled | 28 | .52761579 | .56374120 | .57759924 |
| .01, .03 | Fixed | 28 | .53385985 | .53784726 | .59330380 |
| .03, .036 | Scaled | 28 | .48475710 | .53284034 | .53448362 |
| .03, .036 | Fixed | 28 | .49307345 | .50137656 | .55094712 |
| .05, .04 | Scaled | 28 | .45626688 | .50639101 | .50639101 |
| .05, .04 | Fixed | 28 | .45648467 | .47099064 | .51321166 |
| .05, .04 | Scaled | 29 | .52031761 | .56174012 | .56174012 |
| .05, .04 | Fixed | 29 | .53103208 | .52248568 | .57575954 |

Values are rounded for display. The last fixed-cap
28-call plan takes two U22 groups followed by three
S22 groups, the last by default. Its longest paths use
\(2+26=4+24=28\) answers. With only U the 29-call
5% plans use four U21, U20, two U19 under scaling or
three U22 then two U21 with a fixed cap. The comparison
counts both types at equal cost when mixed. A proof
and replay at 51.45–59.14 projected T4-days plus
75 days reserved leave 8.24–8.52 days per answer
at 28 calls or 7.96–8.23 at 29, for a 365-day budget.
The query cost, prime moments and false-mark bounds
are open at target scale.

## Reproduction and adverse checks

The [replay](quadratic_line_radius_strip_singular_grid_plainblock.py) compared exact tree
multiplicities with the separate norm-ideal count and
divisor mark on 3,394 label visits across overlapping
supports, 1,673 negative positions and 80 composite marks.
All 11,920 child and parent bins matched. Admitting the
missing third in U changed 21 root answers and dropping
one sign changed 14. Both short proof paths agreed with
proved primality on 482 further positions including 23
primes and 240 opposite signs. All 27 complete tiny
wheel checks passed the two-progression bound and all
27 disagreed with independent-position variance.
An independent derivation checked the endpoint counts,
wheel inequality and separate floors, then proposed
the mixed 28-call plan before the second run.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_plainblock.py
~~~

The separate and mixed runs used .24 and .25 M4 CPU
seconds, .26 and .28 wall seconds, peak RSS 40,550,400
bytes. No production powers, accelerator or cloud.
