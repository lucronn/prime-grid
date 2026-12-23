# Fixed-sign parity costs on one oriented prime

## Protocol · December 21, 2026

For one prime orbit of n lifts and A rotations per depth, test
the minimum number of individual rotated Jacobi signs in a
product constant across the orbit. Exclude every product that
is already the zero formal operator over the binary field.
Separate a prescribed positive answer, a prescribed negative
answer and either answer. The hypothesis is that the averaging
threshold depends only on the dyadic part of the available
precision rounded down to a power of two, while a negative
answer requires an exact valuation at a compatible spacing.

* Exhaust all binary orbit words at n = 2, 4 and 8. For n = 16
  use one word of each valuation, including zero. Try every
  power of two A from 2 through n and every contiguous range
  of levels starting at zero with final period at least A.
  Exhaust all subsets of raw signs. Compare all three minima
  with the prediction below, including impossibility. At n = 32
  use every valuation with A = 2, 4 as a larger check.
* For n = 2, 4, 8, 16 and A through min(n,8), take the first
  four primes congruent to one modulo An and the least positive
  element of order An. Enumerate primes by trial division.
  Compute each column directly by Euler signs and compare with
  the binary shifts before checking all three minima at every
  cutoff. Include a control charging the cheaper answer even
  when a particular sign is required. Seek at least one case
  with distinct finite charges and a case where a negative
  answer requires an earlier level.
* Reject the formulas on any mismatch. These are finite word
  and exact prime controls for a proof, without training,
  probabilistic inference or a target-sized power. Run one
  priority-19 CPU thread. No speed credit from a lower bound.

## Three minimum charges

Let A and n be powers of two, \(2\le A\le n\). At a prime p
choose x of order An and let \(R=x^n,\ x_i=x^{1+Ai}\)
for i modulo n. Encode the quadratic signs of \(1-x_i\) by f,
one for a negative sign. The available signs at a remaining
period \(r=n/2^j\) are those of
\(1-R^b x_i^{2^j},\ 0\le b<A\). Use every dyadic period
from n down through \(m\ge A\). These signs never vanish
because the powered root has order Ar greater than A.

Over \(\mathbb F_2\) write T for cyclic shift, \(Y=1+T\)
and \(v=\operatorname{ord}_Y f\) in the length-n cyclic ring
\(\mathbb F_2[T]/(Y^n)\), giving the zero word valuation n.
One sign at period r acts on f by
\[
 P_{r,b}=T^{br/A}\sum_{k=0}^{n/r-1}T^{kr}
        =T^{br/A}Y^{n-r}.
\]
Indeed the roots with indices \(i+br/A+kr\) run through
every preimage under the \(2^j\)-power map of the rotated
element. Multiplying their differences from one gives the
claimed symbol. The choice of forward or backward shift
in identifying words with polynomials has no effect on
valuation. Write P for the sum of the selected operators
and require P nonzero. Its valuation w determines the answer.
The constant positive word requires \(v+w\ge n\).
The constant negative word requires \(v+w=n-1\), since
\(Y^{n-1}\) is the all-ones word.

**Either constant or a positive constant.** Take \(u=v+1\)
for either and \(u=v\) for positive. The minimum is impossible
when \(u<m/A\). Otherwise with q the largest power of two
at most u, the minimum is
\[
                     \max(1,m/q).
\]
Every operator uses positions divisible by \(m/A\).
Consequently a nonzero P has \(w\le n-m/A\). Indeed as a
polynomial in \(T^{m/A}\) its degree is at most \(nA/m-1\).
The required inequality \(w\ge n-u\) proves impossibility.
If \(q\ge m\) any single last-period sign works. Otherwise
\(w>n-2q\) forces P to consist of repetitions of one
length-\(2q\) word having even weight. To see this, extract
\(Y^{n-2q}=\sum_k T^{2qk}\) with \(0\le k<n/(2q)\), leaving
a polynomial of degree below \(2q\) divisible by Y.
Every nonempty block therefore has weight at least two.
The total weight is at least \(n/q\), and each query has
weight at most \(n/m\). Equality follows by using m/q
last-period rotations with offsets \(0,q,\ldots,m-q\).
Their operator \(Y^{n-q}\) has the required valuation.

**A negative constant.** Set \(u=v+1\). When \(u>n\)
this is impossible. Otherwise take M to be the smallest
available period at least u and put \(D=M/A\). The answer
is impossible unless \(D\mid u\). When that holds the
exact minimum is
\[
                 2^{\operatorname{popcount}(M-u)}.
\]
In fact \(w=n-u\) is prescribed. All periods smaller than
M have strictly higher valuation, hence can be discarded.
The other signs are supported on multiples of D, requiring
D to divide w and thus u. A binary polynomial of degree
below n and exact valuation w has weight at least
\(2^{\operatorname{popcount}(w)}\). To prove this, write
the polynomial as \(U+T^{n/2}V=(U+V)+Y^{n/2}V\) with
halves U and V. For \(w<n/2\) use induction on \(U+V\)
and the triangle inequality for weight. For \(w\ge n/2\)
one has \(U=V\) and twice the weight at valuation \(w-n/2\).
The length-one case starts the induction. Equality holds
for \(Y^w\) by expanding the powers in the binary digits of w.

The bits of \(w=(n-M)+(M-u)\) are disjoint between these
summands. Each remaining sign has weight at most \(n/M\),
so the minimum follows by division. It is attained by using
the terms of \(Y^{M-u}\) as the shifts of \(Y^{n-M}\) at
period M. Each offset is a multiple of D strictly below M.
This also proves that the earlier periods cannot be omitted
arbitrarily when the sign is prescribed.

## Independent checks

Running [the enumeration](gfn_parity_distance.py) with
~~~text
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_parity_distance.py
~~~
gave all three minima at each of 2,055 binary cutoffs using
4,819,665 nonempty subsets. At 541 of these cutoffs no
constant was possible. The 36 prime orbits gave 3,152 direct
Euler entries, 76 cutoffs and 284,532 subsets. Of these
cutoffs 20 had no constant, 18 had two unequal finite
charges and three required a period above m for the negative
answer. The one-thread M4 run took .86 CPU seconds, .98
elapsed and 17,776,640 bytes maximum resident memory.

## Protocol for a common answer

After the first enumeration, consider primes with differing
lift counts and different odd orientations. Choose a common
menu of periods starting at H and ending at m, with H dividing
both lift counts. Represent each rotation by the same power
of a marked generator B of order A in each field. Test the
prediction that one fixed product gives a positive sign on
both orbits precisely at the positive minimum for the lower
valuation, and that a negative product requires equal
valuations below H with the prescribed spacing. Use pairs
of sizes \((H,2H)\) for H = 8 and 16, A = 2 and 4, plus
H = 8, A = 8. Cross the first four primes of each size
with all four of the other, taking \(B=R\) on the first
and every odd power of R on the second. Compare against
direct Euler symbols and exhaust all raw subsets at every
common cutoff. Reject on any mismatch. Count cases where
the cheaper individual sign formulas would give a false
common cost. No target inputs or new discovery estimate.

## A common answer across different primes

Take any collection of orbits with the same A and the same
period menu \(H,H/2,\ldots,m\). Orbit i has length \(n_i\)
divisible by H and valuation \(v_i\) at that full length.
Allow \(B_i=R_i^{e_i}\) for arbitrary odd \(e_i\) in the
queries. A product independent of i has a formal operator
\(P_0\) on length H when written with unit orientation.
Its length-\(n_i\) operator is
\[
            Y^{n_i-H}P_0(T^{e_i}).
\]
Indeed the substitutions permute each set of repetitions
at stride r and shift the offset by the desired factor.
The substitution preserves valuation since \(1+T^{e_i}\)
has a simple zero at one. A nonzero product thus has the
same \(u=H-\operatorname{ord}_Y P_0\) on every orbit, in
the sense that \(w_i=n_i-u\). All responses are positive
exactly when \(u\le\min_i v_i\). All are negative exactly
when \(u=v_i+1\) for every i. The positive minimum therefore
uses the smallest v, clipped at H. The negative formula
uses \(n=H\) and requires every valuation to agree below H.
The same argument works with any number of orbits.

The extended run of the same command repeated the earlier
counts and examined 160 oriented pairs, 45,312 Euler entries,
336 common cutoffs and 171,312 nonempty subsets. The formulas
held throughout. There were 104 cutoffs with a common
negative answer and 204 without any common answer. At 108
cutoffs both individual minima were finite but their maximum
underpriced the common requirement, including impossible cases.
This run took .95 CPU seconds, 1.04 elapsed, peak 18,219,008
bytes. Across both passes the one-thread M4 used 1.81 CPU
seconds and 2.02 elapsed.

For the [shift-four grid](gfn_shift_four.md) the known terminal
sign implies \(v_i\ge1\). At \(m=2A\) one orbit with \(v_i=1\)
and another with \(v_i>1\) suffice to preclude **every** common
constant on their complete lift sets, even allowing all earlier
periods shared by the two orbits. Establishing such valuations
at target primes and inferring a rule for one specific base
per input are separate questions. The valuations themselves
require sign information. These results supply no computable
new rejection at the [priced workload](gfn_skip_weave.md#campaign-sensitivity),
so the incremental saving is zero, 1× at the same odds.
