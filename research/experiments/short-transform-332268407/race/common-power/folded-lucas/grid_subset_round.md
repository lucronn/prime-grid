# A deterministic 82-bit count and locator on a redesigned divisor grid

A single rounded Bernoulli expression would count every prime among
**33,554,431** Proth numbers and recover the addresses directly when
there are one or two hits. With more hits, at most 25 additional
expressions suffice to identify a prime. Each input has between
100,000,383 and 100,009,378 decimal digits. A division screen through
16,381 left **22,300,222** candidates. [Offline replay](grid_subset_round.py)

The construction replaces the [reciprocal series](grid_subset_signal.md)
with a single Bernoulli index. Its initial reduced denominator needs
fewer than \(2^{115}\) bits, compared with more than \(2^{4412}\) bits
for the earlier reciprocal coefficient. The numerator remains enormous.
Computing the rounded residue at prize size is open.

## Choosing which exponents can be prime

Let \(m=332099460,\ Q=134217773,\ K=Q^3\). Construct 25 distinct
1,246-bit primes \(f_i\), indexed from zero, and put
\[
 R=\prod_i f_i,\qquad S=2^mR^4,\qquad n_v=1+2^mR^3v
   \quad(1<v\mid R).
\]
The labels have the same form as the [quarter-order search](grid_reuse_subset.md).
We choose new factors to guarantee a property of every \(d\mid R^4\)
before any individual full-size prime test.

Assign each i three distinct small primes \(p_{i,0},p_{i,1},p_{i,2}\).
At each such prime require all \(f_j\) with \(j\ne i\) to equal 1.
Choose the residue of \(f_i\) so that, for \(0\le e\le4\),
\[
 1+2^m f_i^e\equiv0\bmod p_{i,h}
       \quad\Longleftrightarrow\quad e=h .
\]

* For exponent zero use the first 25 primes \(p>13\) with
  \(2^m=-1\bmod p\), ending at 117,361. Take \(f_i=2\bmod p\).
* For exponent two use the first 25 other primes \(p>13\) through
  601 with \(p=1\bmod4\) and \(u=-2^{-m}\ne1\bmod p\).
  Set \(f_i=\sqrt u\bmod p\).
* For exponent one use the first 25 remaining primes \(p>13\) through
  601 with \(u^2,u^3\ne1\bmod p\). Set \(f_i=u\bmod p\).

The replay verifies all five exponent cases at each of the 75 primes.
At every unassigned prime through 601 choose every factor to equal 1.
The zero-exponent list includes all primes through 601 for which
\(2^m=-1\bmod p\).

Any exponent below three now certifies compositeness of \(1+2^m d\).
This removes \(5^{25}-2^{25}=298023223843398693\) assignments at once.
Every remaining d has the form \(R^3v\) with \(v\mid R\), and
every such number survives division through 601. The value \(v=1\)
gives a sum of cubes since \(3\mid m\), leaving the advertised grid.

Each factor also satisfies
\[
 f_i=(1+Q)^{2^i}\bmod K.
\]
This uses the address encoding of the [order filter](proth_divisor_order.md).
The CRT stride has 1,196 bits. Starting at \(2^{1245}\), the replay
uses the first probable prime in each prescribed class, then proves
each with a witness and the known part of \(f_i-1\) from the wheel.
That known part exceeds \(\sqrt{f_i}\). The ordered 156-byte
big-endian encodings have SHA-256

~~~text
4479b4e133f960c6dac0048a933c960dec62ee1a692a3cfd889f2d9eeb1f038e
~~~

The product R has 31,126 bits and \(R^4<2^m\). Each candidate is
17 modulo 24. For an individual hit, \(3^{(n_v-1)/2}=-1\bmod n_v\)
is necessary by Euler's criterion and sufficient by Proth's theorem.
The known factor computations certify the grid parameters only.

## A real rounding whose residue has a simple weight

Let \(B_S\) denote the ordinary Bernoulli number. Use
\[
 U=\frac{3(1-3^{S/2})}{2},\qquad
 b=S\bmod K,\qquad T=(S-b)U B_S,\qquad J=\lfloor T+1/2\rfloor .
\]
Here \(b=241334979668569310478321\). The only desired readout is
\(J\bmod K\), which fits in 82 bits.

By von Staudt–Clausen the fractional part of \(B_S\) is that of
\(-\sum_{p-1\mid S}1/p\) over primes p. The factor U kills the terms
at 2 and 3, as well as every other term with \(p-1\mid S/2\).
All remaining primes have \(p=1+2^m d,\ d\mid R^4\).
The construction above leaves only true prime labels \(p=n_v\).
For each such label let \(a=R/v\). Since \(S=(p-1)a\) and a is odd,
Euler's criterion gives \(3^{S/2}=-1\bmod p\), so \(U=3\bmod p\).
Consequently
\[
 T-\sum_{p=n_v\ {\rm prime}}\frac{3(a+b)}p\in\mathbb Z .
\]
The positive correction is smaller than
\(3\cdot2^{25}(R+K)/(2^mR^3)<1/2\). The integer on the left equals J.
The reduced denominator of T is exactly the product of the prime hits,
since every individual numerator is positive and smaller than p.

The denominator of \(UB_S\) is coprime to Q since only these large
prime labels remain. As \(K\mid S-b\), T itself is zero modulo K.
For each hit \(pa=S+a\equiv b+a\bmod K\). Thus ordinary rounding gives
\[
 \boxed{J\equiv-3\sum_{\text{hits}}a\pmod K.}
\]
Direct Q-adic evaluation before rounding loses the whole answer.

One may also replace \(UB_S\) by
\(B_S-B_{S/2}\) and divide the readout weight by three. The same
derivation cancels lower indices by subtraction. This costs a second
Bernoulli value while avoiding the explicit power in U.

## Recovering locations

If the bits of mask x select the factors in v, the complementary
mask \(j=2^{25}-1-x\) satisfies
\(a=(1+Q)^j\bmod K\). Hence \(J/(-3)\bmod K\) equals
\[
 t+Q\sum j+Q^2\sum\binom j2\pmod {Q^3},
\]
where t is the number of hits. The first digit always gives t. For
\(t\le2\) the first moment is smaller than Q, so no carry enters the
last digit. From the last two digits recover \(u=\sum j\) and
\(w=\sum j^2\bmod Q\). At two hits the masks j are
\((u\pm\sqrt{2w-u^2})/2\bmod Q\). Complement to recover the input masks.

For more than two hits replace S by \(S/f_i\), updating U and b.
This forces exponent three at i and restricts the answer to masks
with bit i zero. Retain the new index only when its count is positive.
A zero count implies every remaining hit has bit i one. Iterate until
there are at most two hits or until all 25 bits are fixed. For a set
of retained divisions remove the corresponding forced bits after
complementing the decoded tags. Every step above holds since the
discarded exponents still have their assigned divisors, and the new
complementary factors are the old ones divided by the retained product.

## More locations at the same Bernoulli index

One new base-Q digit per moment suffices to recover up to 10,000
locations without changing the index. Take \(1\le k\le10000\) and
write
\[
 b_k=S\bmod Q^{k+1},\qquad
 T_k=(S-b_k)(S+1)^k U B_S,\qquad J_k=\lfloor T_k+1/2\rfloor .
\]
The correction from a hit is now \(3(a+b_k)(1-a)^k/p\).
The sum of its absolute values over the entire grid is below \(1/2\):
use \(a<2^{31126},\ b_k<2^{28(k+1)},\ p>2^m\) and
\(4+25+28\cdot10001+31126\cdot10000<m\).
Thus the weights yield
\[
 J_k=-3\sum a(1-a)^k\bmod Q^{k+1}.
\]
Since \(a=1+Qj\bmod Q^2\), every \(J_k\) is divisible by \(Q^k\)
and
\[
 \left\lfloor T_k/Q^k+1/2\right\rfloor
 \equiv J_k/Q^k
 \equiv 3(-1)^{k+1}\sum j^k\bmod Q .
\]
Accordingly the desired new window fits in 28 bits. Given the first
t moments for t hits, Newton's identities recover the monic polynomial
with the complementary masks as roots modulo Q. These masks are distinct
and below Q, and all required divisions by integers up to t are units.
The 10,000 bound concerns the formula. Computing these windows at
prize size remains open.

## Verification and cost

* Exact FLINT Bernoulli rationals and direct primality tests agreed
  on 19 small instances with 40 labels and 16 hits, including counts
  from zero to three. The general test uses odd multipliers with all
  prime factors 1 modulo three, and checks the small-correction bound.
  The exact calculations also checked 51 additional scaled windows.
* Three two-factor grids with the full exponent restrictions used
  \(m=12,\ Q=7\). Enumerating every divisor of S determined the
  Bernoulli principal parts by von Staudt–Clausen. Reducing the
  numerator modulo its denominator suffices because the multiplier
  includes K. The rounded residues modulo 343 were 0, 319 and 127.
  They decoded to no masks, mask 2, and masks 1 and 2, respectively.
  Four further moments per grid agreed with the true address sums.
* Eighty planted production examples checked recovery from the actual
  modular weights, including the adaptive restriction and polynomial
  reconstruction through seven hits.
* A bit-set join over the 12 low and 13 high factors checked the actual
  sieve. It gave 33,554,431 survivors through 601, 25,971,715 through
  4,093 and 22,300,222 through 16,381. Direct gcds against the
  primorial agreed on 512 sampled masks. The packed mask in increasing
  bit order, least significant bit first, has SHA-256
  3e898d01492dbba006d1c93f9782e03c6dd0ed5ea13b1524983e718f86cfe5b2.
  A second calculation split the masks into 13 low bits and 12 high
  bits, sorted the first group's residues and located the second
  group's matching intervals. It reproduced all three counts and
  the entire packed-mask SHA-256 with a separately generated prime list.
  The final low-priority run including the extended moments used
  13.77 CPU seconds.

At the deepest screen, assigning each survivor probability
\(\prod_{p\le16381}(1-1/p)^{-1}/((m+4\cdot31126)\log2)\) and assuming
independence gives 1.6753 expected primes and an 81.27% chance for the
whole grid. This extrapolates a density beyond the sieve. The actual
prime count and the time for the aggregate computation remain unknown.

There are at most \((m+1)5^{25}\) primes with predecessor dividing S,
each having at most \(m+4\cdot31126\) bits. Thus the reduced Bernoulli
denominator has fewer than \(2^{115}\) bits. The reduced denominator
of T has fewer than \(2^{54}\). Explicit expansion still fails because
\(S\ge 2^{332223960}\), making even \(3^{S/2}\) longer than
\(2^{332223959}\) bits. The conventional Bernoulli value grows as
\(2S!\zeta(S)/(2\pi)^S\) in absolute value. The toy principal-part
calculation enumerates prime labels to form the denominator, so that
algorithm already spends the primality tests one hopes to save.

## Cost of a shared power after removing every repeated factor

Under the independent-survivor model above, the chance per survivor is
\(7.5124522\cdot10^{-8}\). The modeled 50% point is **9,226,644 tests**.
For any selection of that size, a dense residue modulo the least common
multiple of the selected labels requires at least **30.835 TB**. For
all 22,300,222 survivors the lower bound rises to **293.092 TB**.
Here TB means \(10^{12}\) bytes. These storage bounds depend only on the
selection size. The probability model determines which size to try.
[Budget replay](grid_subset_budget.py)

For a selection with lcm L, the [shared power](proth_denominator.md)
\(\gcd(L,3^{S/2}+1)\) gives the product of its prime labels.
Indeed a common prime divisor has order of 3 divisible by \(2^m\),
so both it and the complementary factor in its label equal 1 modulo
\(2^m\). The label is below \(2^{2m}\), forcing that factor to be 1.
Conversely every prime label divides the power plus one. A prime
label cannot divide a second one, since it would divide the nonzero
difference of the corresponding v values. For the whole screened
grid this product also equals the ratio of the reduced denominators
of \(B_S\) and \(B_{S/2}\).

Fix any \(25-d\) mask bits to partition n selected labels into
\(2^{25-d}\) classes. Some class has at least
\(c=\lceil n/2^{25-d}\rceil\) labels. Write P for its product and H
for its lcm. Put C equal to Q times the product of the 56 unassigned
wheel primes. Every \(f_i\) equals 1 modulo C. All labels are coprime
to C because their residue modulo Q is 34968694 and the wheel
excludes the other factors. Also \(C>2^{456}\).

For each prime power dividing t labels in the class, with \(t>1\),
divide the t multipliers by the smallest one. The resulting \(t-1\)
nontrivial reduced fractions \(a/b>1\) are distinct. Their numerators
and denominators use disjoint subsets of the d free factors. The prime
power divides each \(a-b\), since the common multiplier of v in
\(n_v-1\) and the smallest v are units. It also divides \((a-b)/C\).
Summing these valuations over powers shows that \(P/H\) divides the
product of \((a-b)/C\) over all these possible ratios, counted once.

With \(i,j\) factors on the two sides, the log loss is at most
\[
 E_d=\frac{1}{2}\sum_{\substack{i+j\le d\\i+j>0}}
  \binom di\binom{d-i}j\left(1246\max(i,j)-456\right).
\]
Thus \(\log_2 L\ge\log_2 H>332194080 c-E_d\), using \(v>1\).
For the 50% size, \(d=23\) gives \(c=2306661\) and
\(E_d=519573196735458\). For the full screen \(d=25\) gives
\(E_d=5063258009999874\). A separate dynamic count of the assignments
reproduced both bounds. Direct checks on 20 small grids and all their
two-label subsets included 182 cases with duplicated factors.

The product of batch moduli must also be a multiple of L. Assuming one
dense read and write per residue per squaring, \(m-1\) squarings and
320 GB/s sustained bandwidth, the two sizes require more than 2,029 and
19,290 device-years of transfers respectively. This estimate concerns
the explicit shared power. An algorithm that obtains the 82 bits directly
could have different costs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_subset_budget.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_subset_round.py
~~~
