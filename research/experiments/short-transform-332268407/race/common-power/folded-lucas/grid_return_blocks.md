# Checking the spacing rule and the cost of reading the prime count

Trial division through 262,144 leaves **10,188,143** unresolved numbers
on the [Proth grid](grid_return_supply.md). A residue modulo \(3^{80}\)
would give the exact prime count and, for one to four primes, their
positions. The prize-size residue is unknown. The fastest implementation
tested here still evaluates one long modular power per candidate.

## Was the group of 187 unusual?

The [previous screen](grid_return_mixed.md#extending-the-product-grid)
through 65,536 and 25 extra exclusions left 11,459,326 positions.
The [nearby-coefficient experiment](grid_return_derivative.md) singled
out the 187 positions with \(3^{11}\mid 2n-1\). I applied the same
16,458 additional primes between 65,536 and 262,144 to the whole grid.

| Selection | Entered | Removed | Removed fraction |
|---|---:|---:|---:|
| Selected 187 | 187 | 20 | 10.6952% |
| All others | 11,459,139 | 1,271,163 | 11.0930% |
| Combined | 11,459,326 | 1,271,183 | 11.0930% |

The original 20 are included once. A uniform draw of 187 positions
without replacement from this population would lose 20.74 on average,
with standard deviation 4.29. The observed difference is −0.17 of
that standard deviation. This checks survival of trial division. It
provides little evidence for prioritizing the 187 by primality.

Two passes independently inverted opposite axes and matched on every
bit. In one run the sieve loops took 1.30 and 1.34 CPU seconds, excluding
compilation, prime generation, checks and file handling. The replay
compares 1,024 samples with a direct gcd against the product of the
new primes. A separate check after sorting verified 512 removals and
512 survivors, and checked that every survivor was in the old file.
The [saved mask](grid_return_control.bits) uses 1,024 bytes per sorted
row with bit 0 first. Its SHA-256 is
e3a3b2d0eb8c50e3f4f1650796f900426b6a5c5dba287dcc024401455604906f.
[Control replay](grid_return_control.py) · [Earlier mask](grid_return_rows.bits)

For a sensitivity calculation use the same rough-integer heuristic as
the previous screen. With \(m=332192810\) it assigns each survivor
\(u=(m\log 2\prod_{q\le262144}(1-1/q))^{-1}\) over primes q.
This gives about one chance in 10,360,650. Under independence a 50%
chance would require 7,181,456 tests, allowing 4.39 seconds per test
over a 365-day year. The distribution and independence assumptions
are unverified for these structured numbers. The [Mersenne timing
projection](grid_census.md) concerns a different candidate population.

## The sign test

Write \(H=2^{360}-1,\ n=1+2^m d,\ E=H2^{m-1}\) with odd
\(d\mid H,\ d=1\bmod 3\) from the grid. In particular \(d<2^m\)
and \(n=17\bmod 24\), so the Jacobi symbol \((3/n)=-1\).
For a prime, Euler's criterion gives \(3^E=-1\bmod n\) since
\(H/d\) is odd.

Conversely suppose \(3^e=-1\bmod n\) for any positive integer e.
For each prime factor q of n, \(v_2(\operatorname{ord}_q3)=s=1+v_2(e)\).
Thus \(q=1\bmod 2^s\). Euler's criterion gives \((3/q)=-1\)
precisely when \(v_2(q-1)=s\). Counting multiplicities, the Jacobi
symbol forces an odd number of these factors. Multiplying gives
\(n=1+2^s\bmod 2^{s+1}\), hence \(s=m\). Two factors of size
at least \(2^m+1\) would exceed n. This proves primality and also
explains the zero controls at \(E/2\) and \(2E\).

## Encoding the positions

Number the set bits of the new mask in increasing row and then column
order from 0 to 10,188,142. Use \(r=80,\ L=3^{15}=14348907\), prime
\(p=11459311\), \(A=4p\), and the least nonnegative residue notation
\([x]_b\). Give ordinal i the weight
\[
 w_i=1+L\sum_{j=1}^4[i^j]_p A^{j-1}.
\]
The sum of the prime weights modulo \(3^r\) fits in 127 bits.
Reducing it modulo L gives the exact count k since \(k<L\).
For \(k\le4\) the sum fits without wrap since \(L A^4<3^{80}\).
Each base-A digit after removing k and dividing by L is a sum of at
most four residues below p. The first k power sums modulo p give
the elementary symmetric coefficients by Newton's identities.
The monic polynomial of degree k with those coefficients has the
prime ordinals as its roots. For larger k the count lets us split the
set and request additional reads. [Different address construction](grid_return_cyclo.md)

## One pair of neighboring coefficients

Set
\[
 C=105\cdot2^{21}=220200960,\quad J=209590712,\quad
 R=3^{2r-2},\quad D=3^C-1,\quad z=3^{C-J},\quad\gamma=-z/D.
\]
Here \(C\mid E\) and \(C>J+4r\). Choose a scale a for each n
such that \(a\mid D,\ 5\nmid a,\ \gcd(a,n)=1,\ a>4R\) and
\(3^J<Q=an<2.5\cdot3^J\).

To construct a, retain the leading three binary digits of d and
replace the rest by zeros to obtain l. The screen excludes \(d=1\)
and the next possible d is at least 7. We have
\(l2^m<n<5l2^m/4\). Compute \(V=\lfloor3^J/2^m\rfloor\) by
interval arithmetic. Starting with 1, multiply greedily by distinct
primes from 65,536 down to 7 dividing D while staying within
\(\lfloor V/l\rfloor\). Multiply by the smallest power of two that
puts the result strictly above this threshold. The replay checks
\(V<al\le2V\), the divisibility and size conditions on all 1,404
buckets. There are 744 distinct scales of 258–608 bits. All their
prime factors were screened out of n.

Define
\[
 b=n[2n^{-1}]_a-1,\quad \beta=b/Q,\quad o_i=[w_i-\beta]_{3^r}.
\]
Then \(0<b<Q,\ b=-1\bmod n,\ b=1\bmod a\).
The offset uses only n modulo \(a3^r\). With \(W=1+X\), form
\[
 G=(W^\gamma-1)\sum_i W^{\beta_i+o_i},\qquad K=3^{E-r+1}.
\]
In the 3-adic binomial expansion, \([X^K]G\) modulo \(3^r\) gives
the number of prime entries. The next coefficient \([X^{K+1}]G\)
gives the sum of their weights modulo \(3^r\). Both statements hold
for any subset with the original ordinals.

### Verification of the carry

Let e be a positive multiple of C, \(B=3^e,\ M'=B/R\).
The low base-B blocks of \(\beta,\gamma\) are
\[
 h=[-b/B]_Q,\quad U=(Bh+b)/Q,\qquad y=z(B-1)/D
\]
with U the block for \(\beta\) and y the block for \(\gamma\).
Since \(h=-1\bmod a,\ h=B^{-1}\bmod n\), the condition \(h=Q-1\)
is equivalent to the sign test. The size bounds imply
\(o_i<(B-b)/Q<B/Q\le y\) and \(o_i+y<3B/Q<M'\).
In fact \(y/(B/Q)=(Q/3^J)(1-1/B)/(1-3^{-C})\) and
\(B/Q>3^{4r}/2.5\).

For each cut \(jM'>U,\ 1\le j\le R\),
\[
 jM'-U=\frac{M'(jQ-Rh)-b}{Q}.
\]
The positive integer \(jQ-Rh\) equals R modulo a. Equality to R forces
\(R\mid j\), hence \(j=R,\ h=Q-1\). The distance there is
\((B-b)/Q\), so adding the offset alone stays below the cut and adding
y crosses it. Every other possibility is at least \(a+R\) and puts the
cut more than \(3B/Q\) away.

The [factorial reduction](proth_interval_fastcarry.md#reduction-to-the-short-tops)
takes the binomial at \(3^{e-r+1}\) to one at \(3^{r-1}\), with top
\(u(\alpha)=(\alpha-[\alpha]_{M'})/M'\) needed modulo \(3R\).
Since \((\gamma-y)/M'\) vanishes modulo \(3R\), the two reduced
tops agree on a miss. On a hit the first top is \(-1+R/Q\) and the
second increases by one modulo \(3R\). Pascal's identity gives the
difference \(\binom{-1+R/Q}{3^{r-1}-1}=1\bmod3^r\).
At e equal to E use
\(\binom\alpha{K+1}=\binom\alpha K(\alpha-K)/(K+1)\).
Both K and \(\gamma\) vanish modulo \(3^r\), so the difference at
the next index gains exactly the weight \(w_i\).

The implementation also evaluates the cut directly. It uses
\(x=[3^{-e}]_n,\ h=x+n[-(1+x)n^{-1}]_a\) and the bit
\(\lfloor[Rh]_Q/Q+R/3^J\rfloor\). The same separation between R and
\(a+R\) proves the bit equals the cut indicator. Computing x still
takes a long modular power for each n.

## Can a short linear recurrence supply the coefficient?

Over \(\mathbb F_3\), a zero section retains coefficients at multiples
of three and divides the indices by three. After s such sections
\(W^\alpha\) becomes \(W^{(\alpha-[\alpha]_{3^s})/3^s}\).
Eventually all exponents are in \((-1,0)\). Distinct fractions modulo
one give independent functions over \(\mathbb F_3(X)\). For a common
denominator g prime to three, use Eisenstein at \(1+X\) on
\(T^g-(1+X)\).

The uncorrected exponents have distinct reduced denominators \(an\),
since the factors through 65,536 recover a and the rest recover n.
Every corrected denominator retains a factor of 5 from D. Each block
of C zero sections has uncorrected period
\(v_n=\operatorname{ord}_n(3^C)\) because \(a\mid D\). The corrected
denominator divides \(\operatorname{lcm}(an,D)=\operatorname{lcm}(n,D)\),
which divides \(3^{Cv_n}-1\). Projection onto each independent
uncorrected orbit now gives the exact eventual rank of the sequence
of series under zero blocks,
\[
 \deg\operatorname{lcm}_n(T^{v_n}-1).
\]
The degree agrees in characteristics zero and three by inclusion and
exclusion using \(\gcd(T^u-1,T^v-1)=T^{\gcd(u,v)}-1\).

For \(N=10188143\), there are at most
\(F=((5\cdot3^{25}-3^{22})/2-1)/2=1051265496901\) reduced multiplier
ratios above one. The 5 block has five possible differences of exponents,
the other 25 have three. Filtering on residue 1 modulo three uses the
four blocks 5, 11, 17 and 41 of residue 2. Remove the unit ratio and
pair reciprocals. Each numerator and denominator is below \(2^{356}\).
For a prime power dividing t labels, their multiplier ratios to the
smallest of them give \(t-1\) distinct ratios whose numerator minus
denominator is divisible by that prime power. Thus
\(\prod n/\operatorname{lcm}(n)\) divides the product of these positive
differences over all ratios. Consequently
\[
 \log_2\operatorname{lcm}(n)>Nm-356F=3010177334955074 .
\]
This lcm divides the lcm of \(3^{Cv_n}-1\). Each distinct cyclotomic
polynomial in the latter product has
\(\Phi_j(3^C)\le(3^C+1)^{\varphi(j)}\), giving a zero-block rank of
at least **8,624,897**. If even one candidate is prime, \(2^m\)
divides its order of 3 and the rank is at least \(2^{332192789}\).

Allowing all ternary sections gives a larger space. At sufficient depth
all \(2N\) exponents have distinct low ternary residues. The Pascal
matrix on the residues is triangular with diagonal ones, so linear
combinations of sections isolate every term. The uncorrected orbits
alone then give rank at least
\(\sum_n\operatorname{ord}_n3\ge N\cdot209590328=2135336233080904\).
These bounds cover linear representations of all the indicated
sections. Computing a single endpoint could take less work.

## Replay results

- For \(n=4097,\ C=24,\ J=15\), changing the scale from 4096 to 6481
  lowered the orbit rank from 640 to 10. For 449, 833 and 2369 the
  periods 56, 14 and 187 gave rank 242 by sparse elimination and
  polynomial lcm.
- For \(m=110,\ H=2^{36}-1,\ C=1680,\ J=251\), 11 candidates survived.
  The residue 5795657873783110070705421626967094 gave ordinals
  1, 2, 3 and 8, with multipliers 37, 73, 949 and 6,973,057.
  FLINT and separate Proth checks agreed. The reads at half and twice
  the exponent gave zero. A separate reduced-factorial evaluation
  also agreed on this grid.
- The initial timing excluding decoding was 0.262 ms versus 0.151 ms
  for 11 individual tests. Including summation and decoding, the
  median across eight groups of 20 batches was **0.583 ms versus
  0.250 ms** for direct tests in the replay. Execution order alternated.
  Both timings exclude generating candidates and setting up scales.
  These are small-input Python CPU measurements.
- The replay checks the first block \(e=C=840\) on 17 and 65, where
  the numerator can exceed the block used for reduction. It checks
  750 synthetic sets of up to four positions and examples with zero
  through five positions on the actual mask. Direct subgroup enumeration
  agreed with FLINT on 45 primes and 101 composites. The positions used
  to test decoding on the large grid are synthetic.

[Coefficient replay](grid_return_blocks.py) · [Earlier count formula](grid_return_binom.md)

Run in this directory with cached packages. The control replay requires
a C++17 compiler. The optional --factorials flag on the second command
evaluates the reduced factorials separately.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_control.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_blocks.py
~~~
