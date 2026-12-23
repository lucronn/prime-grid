# One common power and a 52-bit result for 16,777,216 candidates

The [37-bit screen](#checking-the-viewers-diagonals-at-37-bits) found and
rechecked divisors for **8,692,711** distinct candidates with more than
100 million digits. **8,084,505 remain unresolved**. One modular power followed by a gcd would extract the
product of all primes in any selected subset. A 52-bit reading of the
gcd distinguishes zero, one, two or more hits and identifies both
positions in the two-hit case.

The full calculation worked on 36 smaller batches. It took about
8.1 times as long as separate tests. Reducing the operands before
the gcd gave 22 wrong readings. On the large grid, 171 confirmed
composites suffice to prove that this early reduction loses essential
information if the grid contains a prime. The full-size prime product
remains unknown.

[Construction, decoder and small batches](grid_affine_word_paircode.py) ·
[Native screen](grid_affine_word_paircode.cpp) ·
[Extended screen and input comparison](grid_affine_word_paircode_window.py) ·
[Two-bit blocks](grid_affine_word_paircode_early.md) ·
[Root checks](grid_affine_word_paircode_root.md) ·
[Equal inputs and a bound on shared storage](grid_affine_word_paircode_family.md) ·
[Additive test with a degree-360 relation](grid_affine_word_paircode_additive.md) ·
[Earlier five-residue locator](grid_affine_word_decode.md)

## A grid with one exact prime test

Set \(p=33554467,\ g=123456794,\ D=2^{17},\ k=1453,\ F=2^{kD}\).
For bit positions \(0\le i<24\) construct odd integers coprime to
\(3p\) in pairs satisfying
\[
 2^{45}\le a_i<b_i<2^{45}+2^{41},\qquad
 b_i/a_i=(1+pg)^{2^i}\pmod {p^3}.
\]
For \(v_i=((1+pg)^{2^i}-1)/p\bmod p^2\), try positive even t in order.
Set \(b_i=a_i+pt\) with \(a_i=t/v_i\bmod p^2\) in the interval.
Use the first admissible pair. All 24 searches succeed.

Take the product \(u_j\) of the 24 choices, using \(b_i\) for a set
bit of j and \(a_i\) otherwise. Write
\[
 N_j=1+F u_j^D,\qquad
 H=\prod_i\operatorname{lcm}(a_i,b_i),\qquad E=F H^D/2 .
\]
The prime p and the arithmetic checks below use FLINT and 192-bit
intervals for the logarithms. The extreme N have **100,003,241 and
100,007,982 decimal digits**, or 332,203,576 and 332,219,325 bits.
All \(u_j<2^k\), so \(N_j<F^2\). The indexing rule below proves
distinctness without expanding the candidates.

For any set I of positions, put \(M=\prod_{j\in I} N_j\). Then
\[
 G=\gcd(M,3^E+1)=\prod_{j\in I,\ N_j\ {\rm prime}}N_j .
\]
Indeed \(N_j=5\bmod12\). At a prime, three is a quadratic nonresidue
and \(E/((N_j-1)/2)=(H/u_j)^D\) is odd. Conversely a common prime
divisor q of \(N_j\) and \(3^E+1\) sees an order of three with two-part
F. Thus q and its cofactor are both one modulo F. Two nontrivial
factors would force \(N_j\ge(F+1)^2\). Consequently the common prime
is the entire label, and it cannot divide a different label. This
also handles repeated factors among composites. An individual
winner can use the ordinary Proth proof \(3^{(N_j-1)/2}=-1\bmod N_j\).

## Recovering one or two positions

Throughout this section reduce modulo \(p^3\). Write
\(A=Fu_0^D,\ c=1+A,\ R=(1+pg)^D=1+pt\). Then
\(N_j=1+A R^j\). As \(At\ne0\bmod p\), the first-order term
\(pAtj\) distinguishes every j modulo \(p^2\).

Let h be the number of primes in I. The low digit of G is
\(c^h\bmod p\). The replay verifies that c has order \(p-1>2^{24}\)
by checking the prime divisors of \(p-1\). Thus the low digits
1, 11,565,224 and 26,022,847 occur precisely at h equal to 0, 1
and 2. They occupy different thirds of the interval \([0,p)\).
Return
\[
 W=\left\lfloor3(G\bmod p^3)/p\right\rfloor
\]
for those digits and the reserved value \(3p^2\) otherwise.
The maximum word is 3,377,706,766,962,267, below \(2^{52}\).
For a regular word, its remainder modulo three selects the exact
low digit. Its quotient by three supplies the other two digits.
Dropping the low digit outright would confuse the empty product
with the synthetic pair at positions 270,757 and 10,384,216.

For one or two hits let S be their index sum. Then
\[
 G c^{-h}=1+pAtc^{-1}S\pmod {p^2}.
\]
This gives S modulo p, which is exact since \(2\cdot2^{24}<p\).
In the two-hit case use
\[
 N_iN_j-cN_{i+j}=-A(R^i-1)(R^j-1)=-Ap^2t^2ij\pmod {p^3}.
\]
Here \(N_{i+j}\) denotes evaluation of the residue formula even
beyond the grid. Divide by \(p^2\) to get \(ij\bmod p\).
The two roots of \(X^2-SX+ij\) modulo p give the indices. The
decoder rechecks their range, sum and product residue.

On overflow query the lower half. If empty, the upper half still
overflows. If the lower half overflows, continue there. Otherwise
return its hit or hits. Including the initial reading, at most
24 readings locate a prime whenever one exists. The last possible
split takes a set of at most four to a set of at most two.
Reading each requires obtaining the corresponding gcd or equivalent
information. Synthetic tests covered 2,077 full-parameter empty,
single and pair readings. Three planted overflow examples needed
24, 24 and 7 readings.

## Measured sieve and reduced decisions

Every prime divisor q has \(2^k u_j\) of exact order \(2D\bmod q\),
so \(q=1\bmod 2D\). FLINT and a progression sieve agree on all
21,901 eligible primes below \(2^{36}\). The next 512 eligible
primes end at 70,351,323,137. All these primes are coprime to H.

The native implementation builds the 4,096 products of the lower
twelve ratio powers for each q and matches them against 4,096
inverse products for the upper twelve. It includes the common
base power on the left and the minus sign on the right. Every
rejection has a recorded divisor checked separately by multiplying
the chosen factors and repeatedly squaring with ordinary remainders.
The second set of 7,955 exclusions also passed direct Python powers.

| Trial limit | Eligible primes | Remaining |
|---:|---:|---:|
| \(2^{24}\) | 10 | 12,441,010 |
| \(2^{28}\) | 121 | 10,654,430 |
| \(2^{32}\) | 1,573 | 9,339,121 |
| \(2^{34}\) | 5,787 | 8,798,183 |
| \(2^{36}\) | 21,901 | 8,309,307 |
| 70,351,323,137 | 22,413 | 8,301,352 |
| \(2^{37}\) | 42,526 | 8,084,505 |

The first native pass used 0.82 CPU seconds and its direct checks
used 3.18 seconds in one run. These timings measure trial division.

For end-to-end controls take \(p=41,\ g=2\), four pairs with
lower endpoint 1 and span \(10p^2\), \(D=2,4\) and 120 consecutive
k values starting at the bit length of the largest multiplier.
Keep parameters with unit slope, full order and distinct thirds.
All 576 primality decisions agreed between the common gcd, FLINT
and individual base-three powers. Of 36 batches, 26 contained
no primes, seven had one, two had two, and one had three.
The three-hit batch at \(D=4,k=90\) contained indices 8, 12 and 14.
The actual gcd comparisons used 38 reads, including two extra
reads in this batch. A further 4,932 synthetic checks exhausted
the zero-, one- and two-hit possibilities for every kept parameter set.

The first reads took 0.1364 CPU seconds including product formation
and decoding. Separate Euler decisions took 0.01675 seconds in the
same run. The common exponent was supplied to the shared calculation.
The comparison excludes FLINT cross-checks and the two extra reads.

## Why reducing the inputs first fails

The [projection replay](grid_affine_word_paircode_window.py) uses the
fixed 8,309,307 survivors at \(2^{36}\). Modulo \(p^3\) their product
is 9,972,999,201,867,042,021,884 and \(3^E+1\) is
20,854,144,612,303,326,844,843. The gcd of those two residues is one.
This computation gave the wrong output word on 22 of 36 smaller
batches. The actual large gcd is unknown.

There is a stronger obstruction for **any** function of the two
reduced inputs that claims to detect prime existence on all subsets.
For every remaining candidate after the extra 512 trials, the replay
constructs a way to add 85 certified composites that makes its
86-label product agree modulo \(p^3\) with the **same fixed product
of 86 certified composites**. The second input \(3^E+1\) is fixed.
If even one remaining label is prime, these identical inputs require
different answers.

To see the equality, the product of any n labels with index sum S
and sum of squares Q satisfies, for \(v=A/c,\ x=R-1\),
\[
 M=c^n\left(1+vxS+
 \frac{x^2}{2}\left(v(Q-S)+v^2(S^2-Q)\right)\right)\pmod {p^3}.
\]
All terms of degree at least three in x vanish. The integer S
and \(Q\bmod p\) thus suffice at fixed n. Two samples at strides
2,310 and 32,766 agreed with direct multiplication.

The construction uses **171 distinct** members of the 7,955 extra
exclusions. The smallest is the baseline index. The others supply
two sets of choices.

* In 25 disjoint pairs choose one position each. The positive
  differences, taken in generation order, are at most one plus the
  sum of earlier differences. Their sum is 33,547,149. By induction,
  all integers from zero through this sum occur as subset sums.
  For input i, use differences totaling \(2^{24}-1-i\).
  This makes the index sum independent of i, including at the baseline.
* In each of 30 disjoint quadruples with \(b-a=d-c\), choose
  \((a,d)\) or \((b,c)\). This preserves the index sum. The two
  choices differ in Q by \(w=b^2+c^2-a^2-d^2\bmod p\).
  Starting with just bit zero, take the union of the current
  length-p bit vector with its cyclic shift by w at each step.
  All **33,554,467** residues become reachable. Hence the sum of
  squares can match the baseline for every i.

For unresolved index 3, an independent direct product of the
86 chosen labels modulo \(p^3\) matched the baseline at
25,242,672,894,021,964,810,910. The argument above supplies the
remaining positions without enumerating millions of fillings.

Even subsets of **three** obstruct recovering the exact word from
these inputs. The triples \((0,4,5)\) and \((1,2,6)\) both have
sum 9 and sum of squares 41. Translation and scaling preserve
the equalities. For disjoint such triples, equal output words
would force all six labels composite or all six prime. One or two
hits would identify the same positions in disjoint sets, and
overflow requires all three positions on each side.

Among the first 8,192 indices, 4,037 survive the 36-bit screen.
Connecting the six positions whenever all survive gives one
component on this prefix using steps through 96. Every later
survivor ends such a six-position pattern with five earlier
survivors at a step through 650. The reverse scan needed steps
through 584. Thus the entire set would have uniform primality
status. The extra trials prove some are composite. If the grid
contains any prime, the exact output cannot be a function of these
two reduced operands on every triple. Algorithms using further
information about the labels lie outside both arguments.

## Cost at the earlier limit of 70,351,323,137

Assume independent prime hits at the generic rate
\(e^\gamma\log_2(70351323137)/\operatorname{bitlength}(N)\)
after the extended screen. Using the shortest or longest size
throughout gives about 1.604 expected primes, 58.12% for exactly
one or two and 79.89% for at least one in the pool. The modeled
50% threshold is 3,587,876 to 3,588,046 separate tests.
These rates have no validation at prize size.

For the smaller threshold, the ordinary product implementation of
the common power requires over **6,981 device-years** even when
charging only one packed output write per square at 320 GB/s.
For all 8,301,352 labels the product occupies at least 344.717 TB.
The shared exponent takes 473,239,351 binary squares after initialization,
giving over 16,154 device-years for those writes. A 365.25-day
year is used throughout. Reads, arithmetic, extra products,
the gcd and independent verification would add costs.

A least common multiple can replace the product. Every prime
label is coprime to all others by the divisor argument. Even granting
all common-factor compression, on this chain a one-year write
budget allows at most 513 labels coprime to the rest. Given both
product M and lcm L those isolated entries are exactly the labels
coprime to \(M/L\). Thus the overlap needed for that saving would itself
permit rejecting all except at most 513 labels. The calculation
does not establish such overlap. [Related analysis for the Gaussian grid](grid_affine_word_twist_quartet.md)

## Checking the viewer's diagonals at 37 bits

The [installed viewer](<../../../../../../Explore Prime Grid.html>)
reproduced **63,650** overlaps in 9,818,625 placements with source
30,760 fixed, width 150 and destination 33,070. The [six disjoint
ranges](grid_diagonal_holdout.md) gave 255,372 matches against 255,553.82
expected after screening both endpoints through 251.

On this grid each \(N_j\equiv1\bmod4\), so a difference of 2,310 is
impossible between candidates. We can still test whether the two
bands select candidates that survive further screening. Extend the
diagonals using \(N_j-1\bmod32766\), counting both signs once per
candidate. Fix the two bands and compare the old survivors with the
same labels after testing all 20,113 additional eligible primes below
\(2^{37}\). The final trial prime was 137,438,691,329.

| Band | Raw | Old survivors | New survivors | Retained |
|---|---:|---:|---:|---:|
| Source, ±1858 through ±2007 | 440,834 | 217,612 | 211,928 | 97.3880% |
| Destination, ±303 through ±452 | 437,189 | 216,091 | 210,402 | 97.3673% |
| Whole grid | 16,777,216 | 8,301,352 | 8,084,505 | 97.3878% |

The destination fell 0.0205 percentage points below the overall rate.
This comparison measures survival against further trial division.
Primality of the remaining candidates is unknown.

The strongest concentration has a direct explanation. Bit 21 clear
or bit 23 set forces \(43\mid u_j\). This happens on three quarters
of the grid. Since \(32766=2\cdot3\cdot43\cdot127\), the power fixes
the residues at 2 and 3, and maps units to squares at 43 and 127.
The multiples of 43 occupy 63 classes, the remainder 1,323. The former
therefore average 63 times as many candidates per occupied class.
Just two residues, 430 and −344, account for 399,118 of the 437,189
raw destination labels. All four signed band counts agreed with a
separate recurrence that adds the two possible products at each bit.

**Cross-check.** The [replay](grid_affine_word_paircode_diagonal.py)
verified the prime list with FLINT and checked each recorded divisor
by direct modular squaring. Another run grouped even bits against odd
bits, reversed each pair and tried the primes in descending order.
The new primes alone struck 437,383 labels, including 220,536 already
excluded. Restoring the original index order reproduced the entire
survivor mask. A second band count formed the multipliers in groups
of 14 and 10 bits, used \(D\bmod126\) modulo 16,383, then restored
the even representative. It reproduced both band totals and the
minimum of 1,433 survivors per occupied residue. The two checks used
5.73 and 5.80 CPU seconds respectively, excluding compilation.

### Cost and limits of selection by diagonal

With the same generic density model at 37 bits, the 50% crossing
under independence is **3,494,190 to 3,494,355 tests**. The smaller
count would require about **6,800 device-years** in packed writes
alone for this particular direct product with the original fixed H.
The full product needs at least 335.71 TB. One 365.25-day year at
320 GB/s allows at most 513 labels on that chain, before any reads,
arithmetic, proof or replay. These estimates apply to that implementation.

Keep only the model's expected total prime count, at most
\(\mu=8{,}084{,}505\,e^\gamma\,37/332{,}203{,}576<1.603735\).
Even placing every prime in the destination, 513 uniform draws
without replacement have chance at most \(513\mu/210402<0.392\%\)
by the expected number of hits. This is conditional on the density
assumption. The sieve results alone give no such cap on prime counts.

More generally, permit an oracle to reveal all residue hit counts.
Allow adaptive choices of residues with uniform sampling within each.
Given h primes overall, after t misses the next hit probability is at
most \(\min(1,h/(1433-t))\). Thus the chance of a hit is bounded by
\[
 f(h)=1-\binom{1433-h}{513}/\binom{1433}{513}
\]
for \(h\le920\), and by one thereafter. The first differences decrease
as \(\binom{1432-h}{512}/\binom{1433}{513}\) until zero. The line
through \(f(1),f(2)\) therefore bounds all integer cases above. Averaging
gives at most \(f(1)+(\mu-1)(f(2)-f(1))<49.685\%\). This optimistic
ceiling is sensitive to the assumptions. It reaches 50% at a mean of
1.61745 or with 517 draws at the original mean. A method that ranks
within a residue or changes the cost of the common power needs its own
analysis.

## Reproduction

Run in this directory with RTK, Clang and the cached packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_window.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_diagonal.py
~~~
