# A ternary prime indicator on the sparse quartic

## Protocol · 2026-12-18

For the [target quartic](quadratic_line_power.md)
use the logarithm of the rational norm at three.
The [previous scalar and ideal tests](quadratic_log.md)
used a different quadratic family. Here try to
normalize the leading digit **before aggregating**
with no large logarithm of a label, no per-label
lookup and no primitive input assumption. Require
all raw positions at both signs, including zero
logarithms to low precision, or charge the missed
mass over the actual scan.

1. Use \(v=v_3(N+1)\). Classify the raw positions
   by \(v\) and \((N+1)/3^v\bmod3\). Starting
   at 9 lift the two simple exceptional roots
   one digit at a time. Count the exact positions
   per class all the way to a modulus exceeding
   \(2^{252}\). Stop when both classes are empty,
   extending through 192 if necessary. Check the
   lifts independently with the pair of quadratic
   square roots. Compare exact coverage with
   truncation after 18, 21 and 24 levels in one
   \(2^{26}\)-position scan. For any omission
   bound count even omitted composites as losses.
2. Validate the scalar log by two implementations,
   power stabilization and a finite series. Use
   precisions 1 through 8 at all units through
   128, higher precisions at the target lift
   residues, and nonzero high-digit products.
   Compare the character on the real quartic
   ring with directions that can descend to
   ideals. Check the prime-researcher rank claim
   modulo 9 using independently multiplied units.
3. On all 2,720 previously labeled raw positions
   from [the same small lines](quadratic_line_masks.md),
   compare the Möbius derivative, the primitive
   triple count, and an ordinary triple control
   against deterministic primality. Use the 63
   wheel and both gcds in a separate breakdown.
   Test the loss from ignoring raised valuations
   and from cutting the Möbius input at the
   square root. Include synthetic proper powers.
4. For supplied squarefree divisors with one
   supplied raw root, intersect with the lifted
   classes by CRT and evaluate [wrapped rank
   counts](quadratic_line_ideal.md). Compare to
   full direct enumeration on the tiny lines
   \(k=12,14\) and each sign, and to the old
   controls on independent synthetic residues.
   Time complete target-coefficient setup and
   a small set of supplied roots, including an
   empty progression. Price row count and the
   divisor supply separately from decoding. Reject
   the procedure as a speedup if acquiring all
   incidences remains unaffordable.

One low-priority thread, small modular arithmetic
only. Use the existing miniature evidence without
training, tuning or opening a prediction holdout.

### Refinement before the replay

Use the first nonzero digit of \(\log_3(N^2)/3\).
At each raw residue store the weight scaled to the
highest attained precision, so every supplied divisor
needs only one value of the logarithm. For consecutive
query ranks test a single raw progression by two
floor sums before splitting by the ternary classes.
At target height use queries with start \(\lfloor R/3\rfloor\),
step \(\lfloor R/7\rfloor\) made odd, length
22,213,033, plus the empty prefix. Check every
actual small root at 7, 17, 31, 47, 79, 97 and
compare both signs. Test wrapped counts for arbitrary
synthetic residues at 5, 17 and 35 on the 64-slot
lines. In the miniature sum signed supplied rows
on every prefix at two rotations per sign.
Use all factorizations only as miniature controls.
On a proper power explicitly exhibit a false hit.

### Table obstruction before measuring the bounds

A single prime divisor can already require a
distinct row. Take primes \(q=31\bmod144\)
between \(2^{116}\) and \(2^{117}\). Use the
explicit class estimate and discard every prime
of \(AD\) or of the packed-product modulus.
Fix also \(c=0\bmod9\) so the logarithm of the
label has its lowest valuation. Test the two-group
lower profile \(9,8,5,2\) at length \(2^{131}\)
with the [new prime mass bounds](quadratic_line_cells.md).
Charge all gcd and sieve restrictions, both signs
and every endpoint. Compare the number of
nonzero rows having such a lift with even one
bit per row at 320 GB/s. Verify the pointwise
polynomial and the exceptional-prime removal
budget without enumerating any of those primes.
This test only addresses a table prior to the
specific query. A method using direct scalar
cancellation is outside the proposed bound.

## Exact normalization on the finite line

For either sign, use \(R=2^{252}\) raw indices,
\(K=2^{83048208}\), \(X=K/2^{256}\),
\(c=\sigma-K-(2^{253}+1+2i)X\),
\(A=2K^2-1,\ D=2(K+1)^2-1,\ B=K^2+(K+1)^2\).
Then \(N=A^2-2(B-c^2)^2\), and \(K=1\bmod9\).
In particular \(N=-1\bmod3\) on all inputs.
Put \(v=v_3(N+1)\) and \(u=(N+1)/3^v\bmod3\).
If \(3\mid c\) then \(v=1\). The two roots
of \(N+1\bmod9\) are \(c=\pm2\). They are
simple modulo three, as the derivative is
\(8c(B-c^2)\). Independently take the roots
\[
 \delta=\sqrt{(A^2+1)/2},\qquad
 \eta=\sqrt{B-\delta}
\]
congruent to one modulo three. For unit \(c\),
\(B-c^2+\delta\) is a unit, giving
\(v=v_3(c-\eta)+v_3(c+\eta)\). Invert the
affine map in \(i\) to test every lifted digit.

For any \(q\) prime to three define
\[
 \lambda_H(q)=\frac{\log_3(q^2)}3
 =\frac{q^{2\cdot3^{H-1}}-1}{3^H}\pmod{3^H}.
\]
Here the log is the three-adic series. The power
formula follows by taking the exponential of
\(3^H\lambda_H\) modulo \(3^{2H}\). Alternatively
the cross term in the product of two stabilized
powers vanishes at that precision, and cubing
preserves the previous digits. In the series in
\((q^2-1)/3\), term \(j\) has valuation at least
\(j-1-v_3(j)\). The finite check uses \(2H+1\)
terms. Since \(N=-1+3^vu\bmod3^{v+1}\) and
\(-2=1\bmod3\), the leading digit of
\(\lambda_H(N)\) is \(3^{v-1}u\bmod3^v\).

Use \(H=\max v\) on the finite line and
\(w=3^{H-v}u\). Then
\[
 -w\sum_{q\mid N}\mu(q)\lambda_H(q)
       =3^{H-1}[N\text{ prime}]\pmod{3^H}.
\]
Each prime's log cancels by the alternating sum
over subsets of all other prime factors. With
one prime factor the only remaining log is the
base prime's. The [exclusion of proper powers](quadratic_line_middle.md)
makes this exact on the entire raw line. For a
counterexample off the line, the trit is nonzero
at \(5^5\). An independent identity counts ordered
triples of product \(N\) with no prime common to
all three. The local number at exponent \(e>0\)
is \(\binom{e+2}2-\binom{e-1}2=3e\).
Thus the count is \(3^{\omega(N)}\prod e\),
congruent to three times the prime flag modulo
nine on nonpowers.

Each cell is a residue of \(i\bmod3^{v+1}\).
For each supplied squarefree \(q\) and raw root
intersect its progression with the cells by CRT.
A zero count before splitting skips the whole row.
Otherwise two [Euclidean floor sums](quadratic_line_ideal.md)
per intersection give the weighted answer on a
wrapped prefix. Once supplied, the same log of
\(q\) works at every root and on every interval.

| Sign | Largest \(v\) | Precision in bits | Nonempty cells | Setup CPU seconds |
|---|---:|---:|---:|---:|
| Negative | 162 | 257 | 637 | .002127 |
| Positive | 161 | 256 | 637 | .002206 |

The independent roots agree through the first
empty level. Every raw slot occurs exactly once.
At truncation levels 18, 21 and 24, the mean
numbers of uncovered **raw** slots per \(2^{26}\)
draw are 0.11547981, 0.00427703 and 0.00015841
for each sign. Exact coverage costs little setup.

### Obstruction at conductor nine

In the integral basis \(1,\theta,t,\theta'\) of
the [real quartic](quadratic_line_power.md), the
rational prime three is inert, since its order
modulo 16 up to sign is four. The residue units
have order 80. The map \(z\mapsto(z^{80}-1)/3\)
modulo three identifies the additive part of the
unit group modulo nine. The three global units
\(1+\theta,1+\theta',1+t\) give respectively
\[
 (0,1,2,2),\quad(0,1,1,1),\quad(0,0,1,0).
\]
Their rank is three. A trit invariant under
associates must use the scalar projection, which
is proportional to the log of the norm by the
trace. The other basis elements have trace zero.
Of 81 linear functionals, two are nonzero at
every \(1+c\theta+K\theta^2\bmod9\). Both
change on multiplication by a global unit.
The [two-prime ideal character](quadratic_line_character.md)
uses a different conductor.

## Size of a table after deleting globally empty rows

Let \(y=2^{116},\ z=2^{117}\). In the class
\(31\bmod144\), the number of primes in \((y,z]\)
is greater than
\[
 \frac{(z-y)/48-(z/\log z+y/\log y)/160}{\log z}.
\]
Use the two endpoint errors for the Chebyshev
theta function. The modulus is below 10,000
and both endpoints exceed \(8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Remove at most \(\lfloor(4k+4+41963)/116\rfloor
=2864093\) primes of \(AD\) and **one chosen**
[product modulus](quadratic_line_packed.md) of
at most 41,963 bits. Every other such \(q\)
is fully split, with four distinct roots,
and \(q=4\bmod9\) gives \(\lambda_1(q)\ne0\).
At \(c=0\bmod9\) we have \(v=1\), so the row
coefficient is nonzero even after scaling.
For a product modulus larger than \(q\) the
tag is the distinct unit \(q\). It suffices
that one screen survivor exists for each root
at this fixed residue of \(c\).

Each of the four classes modulo \(9q\) has length
at least \(2^{131}\). The remaining wheel and gcd
restrictions are coprime to the fixed modulus.
Use the [two-group estimate](quadratic_line_cells.md).
Let \(P_0,s_-,s_+\) be the prefix survival product
and reciprocal mass bounds through 65,536, with
6,526 classes. Put \(x=2.352727-s_-\) and
\(\epsilon=2^{-14}\). With \(d=(9,8,5,2)\),
the surviving fraction is at least
\[
 P_0\left(1-x+\frac{x^2-\epsilon x}2-\frac{x^3}6\right)
 -\sum_{j=0}^3\frac{x^j s_+^{d_j+1}}{j!(d_j+1)!}
 -2^{-131}\sum_{j=0}^3\binom{2^{33}}j
                 \sum_{i=0}^{d_j}\binom{6526}i .
\]
The odd inner orders at even outer indices give
a lower bound. The subtraction in the quadratic
term charges repeated primes in the outer group.
The endpoint numerator has 123 bits. The fraction
exceeds **0.02101257**, with 1,089 pointwise checks
and 30 failures after deleting the last term.

Thus there are at least
**84,416,303,331,740,771,223,800,757,401,652**
distinct nonempty prime/root rows per sign. Even
one bit per row at 320 decimal GB/s costs over
\(1.0456\cdot10^{12}\) years to stream once.
This rejects a universal table of these rows.
Conditioning on one scan can discard most of the
table. An implicit sum has a different cost.

## Replay

Use [quadratic_line_three.py](quadratic_line_three.py)
with the [one-core command](quadratic_line_supply.md).
All 688 low-precision log checks passed, as did
the high-precision lift checks and product tests.
On 42 supplied small root progressions a nonempty
query cost 2.98 to 2.99 ms per row by sign,
including CRT and counts. Acquisition of divisors,
their signs and roots is additional. These small
roots would already be removed by the deep wheel.

The 30,208 nonunit squarefree terms on 2,720
raw labels gave agreement on all 222 primes
and all composites. Among 1,406 survivors of
the 63 wheel and gcds, all 222 primes remained.
Using the first digit alone missed 62 primes,
with 774 high valuations raw and 420 surviving.
Uncorrected ordinary triples failed on one raw
composite and zero survivors. Cutting the log
sum at the square root gave 1,316 raw and 902
screened errors. All 328 prefixes using 1,127
supplied progressions and 780 synthetic counts
passed. These are deterministic controls on
existing data. The M4 replay used 2.26 CPU
seconds, 2.29 wall seconds and 60,620,800 bytes
peak RSS, plus 2.40 CPU seconds on the initial
replay. No target powers, prediction holdout,
GPU or cloud work.
