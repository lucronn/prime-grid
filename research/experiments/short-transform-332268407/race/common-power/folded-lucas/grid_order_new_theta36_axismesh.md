# Six random coefficients for all 512 rows

One degree-five polynomial generates the high digits of every start in
the [two-round grid](grid_order_new_theta36_axisrounds.md). Its quotient
digits also pick the screened offset in each block of \(2^{32}\)
positions. The 512-row schedule still gives **more than 51.4982%**
success with one pilot bit, one 22-bit word and one final proof,
conditional on exact replies. The common stride and the certified
product are sampled separately.

On a reduced grid with all 8,371,200 positions, the proposal
1,758,593,461 was composite. The reader and FLINT took 15.072 ms.
Direct testing found 7,784,461 on the second label in about 1 µs.
The row formula reduces random input and gives an exact recurrence
for the block numbers. The inner coordinate sweep still has the
[full-size cost](grid_order_new_theta36_axisrounds.md#one-pilot-bit-and-a-position-word).
[Interval checks and reduced tests](grid_order_new_theta36_axismesh.py)

| Total rows | Width per row | Wheel through | Before sampling and other losses | Sampling loss below | Success above |
|---:|---:|---:|---:|---:|---:|
| 96 | 87,200 | \(2^{24}\) | 50.27638% | 0.164920% | 50.1114% |
| 512 | 16,350 | \(2^{26}\) | 52.41370% | 0.915492% | 51.4982% |

## Drawing the starts

Use \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+S/2\),
\(K=\lceil X/S\rceil\) and the [fresh certified q](grid_radial_seed.md#distribution-of-the-product).
Let \(L=\prod_{19<p\le Y}p\) over primes and draw B uniformly among
the multiples of L in \([2K,3K)\). A row with start A contains
\(r+S(A+jB)\) for \(0\le j<w\). The two groups each have m rows,
with \(mw=4185600\). The pilot asks for the first group's mark
parity. An odd answer selects that group and an even answer selects
the second. The position word and the order proof are those of the
[original selector](grid_order_new_theta36_axisrounds.md#one-pilot-bit-and-a-position-word).

Set \(J=2^{32}\) and \(D=\prod_{p\le2m}p<2^{800}\).
Take M and R to be the largest integers congruent to one modulo D
that are at most \(\lfloor K/J\rfloor\) and \(J^{512}\) respectively.
Sample six independent uniform integers \(a_0,\ldots,a_5\) in
\([0,MR)\). For \(0\le i<2m\), compute
\[
 v_i=\left(\sum_{j=0}^5 a_j {i\choose j}\right)\bmod MR,\qquad
 v_i=M t_i+b_i,\qquad 0\le b_i<M .
\]
Read the 512 base-J digits of \(t_i\), low digit first and retaining
leading zeroes. Choose the first digit \(\delta_i\) for which
\[
 A_i=K+J b_i+\delta_i,\qquad \gcd(r+S A_i,L)=1 .
\]
Abort on exhaustion. Every label on a retained row passes the screen
since \(L\mid B\). Equal starts count separately.

For fixed q, \(K<2^{221460645}\) by the [product size](grid_radial_order_tree.md#certificate).
The six draws have total entropy \(6\log_2(MR)<1,328,861,982\) bits.
At least \(K/8\) starts pass the screen, so 512 independent accepted
starts would have more than 113,276,885,504 bits of entropy. This
reduces the randomness for the starts by a factor above 85.

At any six distinct nodes the determinant of evaluation in the
binomial basis is the product of the pairwise differences divided by
\(\prod_{j=0}^5 j!\). Both are units modulo MR by construction.
The six values are therefore independent uniforms. This also gives
independence on smaller subsets. At each node the quotient and
remainder are independent uniforms on their respective ranges.
Applying the same local rule to each value preserves this six-wise
independence, including a special outcome for exhaustion.

The six initial forward differences are exactly the coefficients.
For each new node, add the next difference to each of the first
five registers in increasing order modulo MR. In particular
\(\Delta^6 b_i=0\bmod M\). In the weighted row sum put
\(x=t^{-S/24}\) and \(z=x^J\). Within each group the varying part of
the mask, up to a common monomial, is
\[
 \sum_i (u^w)^i z^{b_i}x^{\delta_i}.
\]
The high exponents follow the recurrence, while the exact low offsets
and wrap information still enter coefficient extraction.

## Six-wise independence suffices

First analyze any six-wise independent starts, individually uniform
among all screened A in \([K,2K)\), given good q and B. Write
\(p_B\) for a row's probability of at least one prime and \(s_B\)
for its singleton probability. The [screened row estimates](grid_order_new_theta36_axisrounds.md#bounds-for-the-screened-rows)
give \(p_B\le h\) uniformly and \(E_B s_B\ge l-D_2>0\), where
\(D_2\) bounds the average second factorial moment of a row count.
For odd k let
\[
 F(n,k)=\sum_{j=0}^k(-h)^j{n\choose j}.
\]
Fix a set of r singleton rows and require n specified other rows
to be empty. Inclusion–exclusion through odd order k gives a lower
bound whenever \(r+k\le6\). Each intersection has probability
\(s_B^r p_B^j\). Replacing \(p_B\) by h in the resulting sum is
valid because its derivative is minus n times an even-order
Bonferroni upper bound on an empty-set probability. Thus the bound
is \(s_B^r F(n,k)\).

Credit three disjoint outcomes before charging composite marks.

* The first group contains a single prime. The second is unrestricted.
* The first group is empty and the second contains a single prime.
* Exactly two distinct rows in the first group each contain one prime
  and every other row there is empty. The second group contains one
  prime. The even pilot sends the reader to the second group.

Writing \(s=l-D_2\), their combined probability is at least
\[
 ms F(m-1,5)+ms F(2m-1,5)
     +m{m\choose2}s^3 F(2m-3,3).
\]
All three F values are positive in both schedules. The last term
uses \(E_B s_B^3\ge(E_B s_B)^3\) by convexity. This gives
0.50276385 and 0.52413704 before losses. The earlier composite-mark
bounds use only single-row marginals. Subtract those bounds and
\(2^{-40}\) for q and the independent final witness.

## Cost of the short offsets

Write \(H=\prod_{19<p\le Y}(1-1/p)\) and \(\mu=JH\).
Let \(s_b\) count legal starts in block b. Over one complete period
of the block index, the starting residues are uniform since
\(\gcd(J,L)=1\). Thus \(E s_b=\mu\), and
\(\operatorname{Var}s_b\le\mu\) by the
[gap expansion](grid_affine_sanity.md#survivor-count-at-fixed-b).
Explicitly, the pair probability at difference d is
\[
 H^2\prod_{p\mid L}\frac{p(p-2)}{(p-1)^2}
                   \left(1+\frac{[p\mid d]}{p-2}\right).
\]
After expanding over squarefree divisors e of L, at most \(J^2/e\)
ordered distinct pairs have difference divisible by e. Substitution
leaves the pair sum at most \(J^2H^2\).

Under ideal independent digits, conditional on finding a legal digit
in a nonempty block, its location is uniform among that block's legal
starts. The desired law weights blocks proportionally to \(s_b\).
Uniform block choice costs at most
\(E|s_b/\mu-1|/2\le1/(2\sqrt\mu)\) in total variation, treating an
empty block as an extra outcome. The probability of \(s_b<\mu/2\)
is at most \(4/\mu\). In every remaining block all 512 trials fail
with probability at most \((1-H/2)^{512}\).

For the finite ranges, the incomplete period costs at most \(L/M\)
in the distribution of block residues. In comparing the uniform
and size-weighted block laws one may replace \(\mu\) by the actual
mean, which differs by at most \(JL/M\). The incomplete coverage
of \([K,2K)\) removes fewer than \(JD\) addresses, and truncating
the digit source to R values costs at most \(D/J^{512}\).
With \(H>0.18,\ K>2^{221243920}\) and L of at most 96,805,547 bits,
even after division by the survival fraction these corrections sum
to less than \(2^{-900}\).

Couple each generated row to an ideal uniform screened row by a
maximal coupling, with independent auxiliary random choices across
rows for this proof. The ideal rows inherit six-wise independence
because each replacement uses only its own generated value and its
own coins. A union bound charges at most
\[
 2m\left(\frac1{2\sqrt\mu}+\frac4\mu+
              (1-H/2)^{512}+2^{-900}\right)
\]
for any mismatch, including aborts. This proves the table for the
actual six-coefficient draw.

## Reduced checks

With \(W=6,\ q=257,\ X=2^{17},\ L=5,\ m=4,\ w=3\), use blocks
of two and 24 digit attempts. On tiny ranges below D the replay uses
the greatest available modulus coprime to D. The six-register sequence
matched direct polynomial evaluation. Over 1,024 draws, exact Euler
coefficients and independent prime-times-square marks matched the
native pilot and word. All 207 selected singletons decoded correctly.
The order proof certified 188. FLINT and the base-order check agreed
on every proposal.

For the full slot count the replay used \(W=6,\ q=5,\ X=2^{21}\),
\(L=77,\ J=16,\ m=256,\ w=16350\) and \(d=192500\).
Independent divisor counts found 866,136 and 866,417 marks. The
pilot was zero and the second word 0x3bdfa decoded to slot 3,450,230.
Both register sums agreed with the divisor counts. At this smaller q
the replay checks primality directly in FLINT. Timings include the
final check, with medians of three grid runs and 101 direct searches.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axismesh.py
~~~
