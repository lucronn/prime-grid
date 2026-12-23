# Binary sections after summing the entire draw

## Protocol · 2026-12-18

Use the first six-block [parity schedule](quadratic_line_fourth.md)
on the [original line](quadratic_line_cubes.md).
Test whether the \(3\mid x\) condition, the long common
dyadic suffix and adding **all** the positions before
extracting a bit allow a low-dimensional linear binary
section computation. Keep both odd-square coordinates.
A section with step \(2^b\) and offset \(r\) retains
the terms \(r+2^b j\) and takes their indices to \(j\).
The cost question is about the resulting series after
every cancellation over \(\mathbb F_2\).

1. Compare \(\Delta(q)^9\) with
   \(\Delta(q^9)\Delta(q^8)\) and the additional
   restriction \(y=\pm4\bmod9\). Test all wrapped
   queries from the six [positive lines](quadratic_line_fourth.py).
   Count the complete products at every small exponent
   through \(2^{16}\), actual binary section dimensions
   on truncated series and disagreement away from the
   stipulated residue. Separately test a dissection
   by triangular numbers or Euler products. Reject any
   extra congruence restriction that changes a query.
2. For the 2,182,988-position first scan consider the
   coefficient at variable \(n\equiv A^2\bmod 9\cdot
   2^{2u+4}\) close to \(A^2\). This keeps the low
   bits of every shifted argument and the entire
   modulo-nine filter. Test for a binary rank obstruction
   on the **joint** series by constructing an identity
   minor at one low/high cut. Require all summands to
   be in range, with the same \(d_i\) at every entry.
   Distinguish this from a result for a single scalar
   or for the additional section modulo \(L^2\).
3. On the diagonal isolate one shifted argument
   \(17w^2,\ (w,34)=1,\ 17w^2=2\bmod9\).
   Prove its projected parity and test every allowed
   \(w\le255\) by direct enumeration. Include odd
   multiples of 17 and cases where a noncentral
   representation changes the parity of its second
   coordinate. Suppress other summands by inert primes
   at valuation one. Use five if there are slopes both
   divisible and indivisible by five, and distinct
   primes in \((2^{26},2^{28}]\) for the remaining
   shifts. Count these primes with a residue-class
   quotient sieve, checking all endpoints through
   4,096 against trial division. Try to obtain at
   least five million. Use a 24th moment with the
   actual affine pair law to bound failures of
   simultaneous assignment. Include rounding in
   the distribution modulo every required product.
4. Off the diagonal try a product \(P\mid L\) of
   primes \(7\bmod8\) just above one million bits.
   Make the row words zero modulo \(P\) and distinct
   modulo \(P^2\), and require \(P\mid w\) on the
   diagonal. Check all powers and bit costs, including
   the narrow width of the candidate window, CRT
   lifting with no additional square modulus for the
   assigned primes, and the odd part of the section.
   A rank above \(2^{67}\) rules out writing even one
   bit for each basis element in a year at 320 GB/s.
5. Test actual complete minors at \(P=7\) on small
   toy draws using exact representation counts or
   independent ideal allocations on the larger toy
   numbers. Include several offsets on each entry,
   all off-diagonal zeros, direct complete products
   on small ranges, and negative controls dropping
   the valuation-one condition and the divisibility
   by \(P\). Compare the affine pair law on small
   powers of two and the centered-moment estimate
   with exact miniature distributions. No rank
   inferred only from the unsummed factors will count.

One low-priority CPU thread. Use no target-size powers,
GPU, Colab, predictor training or new holdouts. Charge
setup and decoding in any proposed improvement.

### Additional controls before the final replay

Test the adaptive choice at five on every distribution
of four slopes modulo 25 up to sign, with both types
present. Include every possible anchor. Check assignment
to distinct larger primes and simultaneous lifting on
the miniature shifts at ranks 0 through 8 for \(Z=14\),
\(t_0=5\), allowing every anchor. Use the first eligible
inert prime above 101 for each remaining shift. Count
bad lifts and compare omitting the lift test directly.
On the \(7\times7\) example try **all** low words beyond
the chosen seven, seeking an actual odd off-diagonal
sum when the divisibility by seven is removed.

### Refinement after the assignment counterexample

The toy anchor 77 paired with 59 has
\(77^2-59^2=17\cdot12^2\). No inert prime permits
the prescribed simple root. This illustrates why the
random-pair event is needed in that proof. Retain the
counterexample. For this pair only set \(w=2\bmod17\)
and use the unavoidable factor 17 together with a
nonsquare cofactor. Prove cancellation on the positive
projection and check it at all odd \(w<1024\) in that
class. Check every other assignment including those
for anchor 77, and rerun the full replay.

## Reducing the coefficient before any extraction

All projections here are over \(\mathbb F_2\). Let
\(\Delta(q)=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\).
At \(N=2\bmod9\), reduction of \(x^2+8y^2=N\) forces
\(3\mid x,\ y=\pm4\bmod9\). Hence the coefficient
of \(\Delta^9\) equals that of
\(\Delta(q^9)\Delta(q^8)\), by Frobenius. For odd
positive \(x,y\), write \(x=3(2a+1),\ a\ge0\) and
choose the unique sign of \(y\) congruent to \(-5\bmod18\).
Then \(y\) with that sign is \(18b-5\) for \(b\in\mathbb Z\).
This gives the smaller series
\[
 \frac{N-209}{72}=\frac{a(a+1)}2+36b^2-20b,\qquad
 C(z)=\sum_{a\ge0}z^{a(a+1)/2}\sum_{b\in\mathbb Z}z^{36b^2-20b}.
\]
Jacobi's triangular identity and triple product give
\[
 C(z)=\prod_{j\ge1}(1+z^j)(1+z^{2j})
   (1+z^{72j})(1+z^{72j-56})(1+z^{72j-16}).
\]
For the first sum reduce the integer identity for the
cube of Euler's product modulo two. For the second take
base \(z^{72}\) and argument \(z^{16}\). All
\(2d_i^2\) have one residue modulo 72, so subtract
their common residue and scale their differences by
72 to convolve the entire draw with \(C\). This is
an exact compression of the range of indices by 72.

## Finite rank after all shifted coefficients are added

For the first scan of length \(J=2182988\) take its
fixed draw \(I\) and form
\[
 H(q)=\Delta(q^9)\Delta(q^8)\sum_{i\in I}q^{2d_i^2}.
\]
Use \(M=9\cdot2^{2u+4}\), \(r=A^2\bmod M\).
At all \(n=r+Mz\), the shifted arguments agree with
the actual ones modulo \(M\), so the two equivalent
series above and the original \(\Delta^9\) give the
same joint answer. For \(b=2000050\) consider rows
\(0\le v<2^b\), columns \(h\ge0\) and entries
\[
              [q^{r+M(v+2^b h)}]H(q).
\]
The finite submatrix near \(A^2\) has binary rank
**above \(2^{1000000}\)** except on a set of draws
of probability below .0000019. All shifted arguments
on the minor are positive. This result is independent
of the prime density assumption.

### Isolating one shift

Choose an anchor \(d_*\) among the sampled slopes.
On the diagonal construct indices
\[
 n=2d_*^2+17w^2,\quad (w,34)=1,\quad w=4\bmod9.
\]
The anchor gives one. Indeed \(17w^2=2\bmod9\).
In \(\mathbb Z[\sqrt{-2}]\) choose the orientation
where the sole factor above 17 is \(3+2\sqrt{-2}\).
Up to sign the remaining element \(\alpha\) has norm
\(w^2\). Its second coordinate is even by reduction
modulo eight. Conjugating just \(\alpha\) pairs all
noncentral allocations while preserving the parity
of the second coordinate divided by two in the
product. In detail, for \(\alpha=a+2c\sqrt{-2}\)
these coordinates are \(a+3c,\ a-3c\). A purely
imaginary remainder is impossible and the real one
gives the point \((3w,w)\). The choice of orientation
counts each positive pair once. The same argument
gives zero if \(w^2\) is replaced by a nonsquare
coprime to 17 and congruent to one modulo eight.

Every other shift will be killed by an inert prime
for minus two to valuation one in
\(17w^2-2(d_i^2-d_*^2)\). Start at five. Write \(C_0\)
for the number of slopes divisible by five. Except
with probability below \(4.1/J\) both types occur.
In fact the fraction on the whole line is
\(\rho=1/5+O(1/R)\) with rounding below \(1/R\),
and the [pair law](quadratic_line_stride.md) gives
\(\operatorname{Var}(C_0)\le J\rho(1-\rho)\).
Either endpoint differs from the mean by at least
\(J\rho\). There are two choices.

* At a nonzero anchor modulo five impose
  \(w^2=-d_*^2\bmod5\). Of the five lifts of one
  such root modulo 25 just one gives divisibility
  by 25 at the \(C_0\) zero slopes. Choose another.
* At a zero anchor choose a unit \(w\bmod25\)
  uniformly. Every nonzero slope is killed with
  probability \(2/5\) by the two matching residues
  modulo five and four of their five lifts each.
  Some choice kills at least \(2(J-C_0)/5\).

Taking the better of these eliminates at least
\(2J/7\), leaving at most 1,559,278 assignments.
For each remaining \(d_i\ne d_*\) choose a distinct
prime \(\ell\in(2^{26},2^{28}]\) in classes 5 or 7
modulo eight for which \(2(d_i^2-d_*^2)/17\) is a
nonzero square. Fix one root for \(w\bmod\ell\).
The simultaneous lifts to valuation one are accounted
for below.

### Sufficient primes for every pair with high probability

There are 5,336,702 eligible inert primes before the
square test. Use a fixed list of \(m=5000000\).
The [quotient sieve](quadratic_line_cartier.py)
tracks all four odd classes through \(2^{28}\).
In decreasing floor-quotient order, at each detected
prime \(p\) subtract the surviving counts on
\([p,\lfloor x/p\rfloor]\) from the class multiplied
by \(p\). Each composite is removed at its least prime.
Each odd class is its own inverse modulo eight.

Fix a pair of distinct ranks before sampling. Under
independent uniform residues \(d_i,d_*\) modulo \(\ell\),
their difference and sum are independently uniform, so
the usable probability is exactly
\((1-1/\ell)^2/2>.49\). In the independent CRT model
let \(S\) be the sum of the centered indicators.
Integrating the two-sided Hoeffding bound gives
\[
 \mathbb E S^{24}\le2\cdot12!(m/2)^{12}.
\]
In the actual draw the first index is uniform, and the
second conditional on the first is uniform on a coset
of step \(2^{1+v_2(j-k)}\) modulo \(R\), for ranks
\(j,k\). Each monomial of the centered moment uses an
odd product \(D<2^{672}\) of at most 24 primes.
The maps from indices to slopes are invertible there.
Reducing both progressions modulo \(D\) instead of
sampling independent residues changes the expectation
of a bounded monomial by at most \(2^{24}D/R\), from
the counts in each residue class. Thus even the sum
over \(m^{24}\) monomials costs less than one.

By a union bound the probability that any ordered
rank pair has fewer than 1,600,000 choices is at most
\[
 J^2\frac{2\cdot12!(m/2)^{12}+1}{900000^{24}}
 <1.345\cdot10^{-44}.
\]
This permits greedy distinct assignments for either
choice of anchor after seeing the draw. Together with
the five-adic exception the loss is below .0000019.
It is a failure probability of the **rank construction**,
separate from any risk of false marks in the search.

### An identity minor within the finite window

Choose \(P\mid L\) as a product of \(7\bmod8\)
primes above \(2^{20}\), stopping at
\(2^{1000000}<P<2^{1000025}\). There are 495,463
such primes through \(2^{25}\). Since \(P^2<2^b\),
among \(0\le v<2^b\) choose \(P\) rows such that
\(r+Mv\) runs over the multiples of \(P\) modulo
\(P^2\) exactly once. For each chosen row require
\[
 2d_*^2+17w^2=r+Mv\bmod M2^b,\qquad P\mid w.
\]
The dyadic right side after subtraction and division
by 17 is one modulo eight. An odd square root exists
at every precision. The residue \(w=4\bmod9\)
already satisfies the odd part. Fix \(w=2\bmod17\),
the selected residue modulo 25 and one root per
assigned prime. These coprime conditions fix a
progression for \(w\) with modulus \(D_0\) satisfying
\[
 \log_2 D_0<2u+4+b+1000025+28\cdot1559278+12
           =162756291 .
\]

Take \(Y=(ZR)^2\). Require
\(A^2-Y/2<n<A^2-Y/4\). This leaves an interval for
\(w>0\) of length at least \(Y/(8\sqrt{17}A)\),
greater than \(2^{165175634}\) from the
[wheel width](quadratic_line_square_tail.md).
All slopes are below \(18ZR\) and \(ZR/A<2^{-460000}\).
Thus the lower endpoint is positive, all shifts are
active and even a whole low-word change of size
\(M2^b\) stays inside \((A^2-Y,A^2)\).
For each assigned prime \(\ell\) exactly one in
\(\ell\) consecutive lifts along the progression
has valuation at least two, since the root is simple
and \(\ell\) divides \(D_0\) exactly once. In any
\(2^{1000000}\) consecutive choices the lost fraction
is at most \(1559278/2^{26}+2^{-20}<1\), including
rounding. Some \(w\) works simultaneously.

Use the high word \(h\) of the resulting diagonal
index as its column. Both the diagonal index and
every \(2d_i^2\) are zero modulo \(P^2\). Replacing
its low word by a different selected word changes
the index by a multiple of \(P\) that is nonzero
modulo \(P^2\). At some \(q\mid P\) the change has
valuation one. Every shifted argument then has that
valuation and every contribution is zero. Thus the
columns are distinct and the submatrix is an identity.

A linear representation of the complete section after
these low bits needs at least this rank in dimension.
One bit per dimension takes over \(2^{999933}\) years
at 320 decimal GB/s. The constructed indices vary
modulo \(L^2\), whereas the requested coefficient is
one particular \(A^2\). The [start-array argument](quadratic_line_start_sections.md)
addresses the fixed coefficient with all wheel constraints
by varying the scan start.

## Checks and decision

The [one-thread replay](quadratic_line_cartier.py)
used the [standard command](quadratic_line_supply.md).
All 65,537 coefficients through \(2^{16}\) agreed on
the stipulated projection, with 262 ones. Dropping
the \(x\) or \(y\) congruence gave 1,634 or 851
differences across the unrestricted ranges of the
successive products. The direct triangular and Euler
computations agreed. The compressed truncation gave
binary section ranks 2, 4, 8, 16, 29, 15, 8, 4, 2
after one through nine low bits. At 300 position
occurrences in 48 wrapped queries, 12 answers were
odd and all formulas agreed. The six small dense
tables already used 1,987,314 entries.

The 128 odd diagonal checks included 68 with mixed
second-coordinate parity and eight failures allowing
multiples of 17. A \(7\times7\) joint minor with three
active shifts on each entry gave the exact identity
by independent prime-ideal allocation. The largest
\(w\) was 269,087. Removing divisibility by seven
gave 142 odd answers in 378 other low words. There
were 1,090 residue profiles at five, 47 distinct-prime
assignments over nine simultaneous lift tests, 32,864
pair-frequency checks, six local laws, 72 moment
controls and 127 quotient endpoints at the small limit.

The exceptional pair \(77,59\) gives the shifted
argument \(17(w^2+2\cdot168^2)\). Its cofactor is
12 modulo 17 at \(w=2\bmod17\), hence nonsquare
and coprime to 17. The conjugation argument gives
zero, verified for 30 odd inputs. The target proof
still charges every draw outside the assignment event.
The prime-researcher independently checked the diagonal,
moment argument, size budget and obstruction at \(17\mid L\)
to imposing the full \(L^2\) section on this diagonal.

The final single-thread M4 run took .91 CPU seconds,
.97 wall seconds and 70,270,976 bytes peak RSS.
Earlier passes used .42, .42, 1.10 and .46 CPU
seconds including two corrected toy congruences and
the assignment counterexample. No GPU, Colab,
predictive holdout or target powers. The tested
table fails the [8.914–10.369 day allowance](quadratic_line_fourth.md)
per answer, with proof, independent replay and reserves
already charged. No practical speedup is credited.
