# Two reads on one cyclic prime grid

A random cyclic progression of **81,264,640 positions** admits a
selection rule with two adaptive aggregate answers, five bits and
26 bits, followed by one [exact weighted circle check](grid_circle_tracks.md).
Given all three exact computations, the probability of selecting and
verifying a **100,000,009-digit prime** exceeds **50.18648%**. The
individual prime indicators are pairwise independent over the random
draw, even though every position uses the same two random integers.

The outstanding cost is evaluating the prime signal. A fixed
prize-size test evaluated a periodic screen as well as **1,024 terms**
of the exact expansion. For those terms the shared calculation took
0.0174 CPU seconds. An independent 8,192-column grid computation took
0.492 seconds and gave the same five hits. These times measure partial
screening. The full expansion still has exponentially many terms.

[Decoder and kernel](grid_circle_cyclic.py) ·
[Periodic terms and independent grid check](grid_circle_step.py) ·
[Direct C++ replay](grid_circle_cyclic_check.cpp) ·
[Limits on angular pruning](grid_circle_cover.md)

The [3×3 lattice](grid_circle_nine.md) suggests choosing the step so
every candidate has known prime divisors of its predecessor. With
that [order certificate and a wider wheel](grid_circle_certified.md),
the same decoder takes 44,695,552 positions for a conditional success
bound above 50.4%. A [seven-column obstruction](grid_circle_spectrum.md)
rules out sparse exact Fourier evaluation for the original family here.

## Sampling

Set
\[
 p=332192831,\quad M=2^p-1,\quad Q=120,\quad C=5\cdot 2^{19},
 \quad L=31C .
\]
Draw A and B independently and uniformly from \(0,\ldots,M-1\).
For \(0\le i<L\) take
\[
 r_i=(A+iB)\bmod M,\qquad n_i=17+Q(M+r_i).
\]
The replay verifies p by trial division. Every prime divisor of M
has order p for the base two, hence is at least \(2p+1>L\). In
particular every nonzero index difference is a unit modulo M.
For two distinct indices the map from \((A,B)\) to \((r_i,r_j)\)
is a bijection, since its determinant is their difference. This
proves exact pairwise independence. The case \(B=0\) is permitted in
the probability calculation. For every nonzero B the labels are distinct.
The method requires no primality assumption on M.

## Two answers

Call i marked if the number of positive pairs \(x^2+y^2=n_i\) with
x odd is odd. The [circle calculation](grid_circle_single.md) shows
that every prime is marked and every marked composite is a prime
times a nontrivial square. Write \(i=(g-1)C+j\), with \(1\le g\le31\)
and \(0\le j<C\). View g as a five-bit vector.

1. Return the XOR s of g over all marked positions. If s is nonzero,
   draw a uniformly random five-bit u with \(u\cdot s=1\) over
   \(\mathbf F_2\). Select the 16 groups with \(u\cdot g=1\).
   If s is zero, draw u uniformly among the 31 nonzero vectors and
   select the 15 groups with \(u\cdot g=0\).
2. Rank selected groups from zero in increasing order. With r the
   rank and \(\alpha\) the fixed field generator below, return the
   sum of \(\alpha^{rC+j+1}\) over the selected marks. This is one
   word in \(\mathbf F_{2^{26}}\). Since \(16C<2^{26}-1\), a sole
   mark determines its position uniquely.

Use the [existing field table](proth_eta.py) to read the exponent.
Reject zero and out-of-range answers. Check a decoded candidate by
the exact positive sum of x from the same circle. Several marks can
produce a false address. Only the final check certifies a prime.

The generator is the residue of X modulo
\(X^{26}+X^{14}+X^{10}+X^8+X^7+X^6+X^4+X+1\).
The replay verifies its order by the prime divisors of \(2^{26}-1\).

## Why the two reads suffice

Fix a marked configuration with H marks including P primes.
For a particular prime i, let \(c_i\) count the other marks in its
group. The conditional probability of isolating i is at least
\[
                     (4-H-2c_i)/4 .
\]
For \(H\ge4\) the bound is nonpositive. For \(H\le3\) and \(c_i>0\)
it is also nonpositive. A sole mark always passes. For two distinct
groups the linear functional separates them with certainty, and
each has probability one half of being selected.

For three distinct groups with nonzero XOR, their three labels are
linearly independent since they are distinct and nonzero. The four
odd binary patterns are equiprobable, giving each label probability
one quarter of being the only selected one. If the XOR vanishes the
three labels have rank two. The pattern 011 isolates the first
label in the zero bin and has probability \(8/31\), with the
same probability for each permutation. If the other two share
a group but i is unique, s equals its label and it is isolated with
probability one half. The replay checked every allowed u for all
5,983 group multisets of size one through three.

Use \(a,b\) for lower and upper marginal prime probabilities and f
for an upper bound on a composite mark. The isolation events for
different primes are disjoint. Summing the bound and using exact
pairwise independence for prime/mark pairs gives
\[
 \Pr(\text{verified prime})\ge
 \frac{3La-L\big((L-1)+2(C-1)\big)b(b+f)}4
 >0.50186486 .
\]

For the marginal estimates set \(\ell=(p-1)\log 2,\ w=\ell-192\log2\),
\(D=p\log 2+\log(2Q),\ \varphi(Q)=32\).
Use the [explicit progression estimate](grid_circle_single.md#bounds-on-one-position)
with endpoints \(17+Q(M-1)\) and \(17+Q(2M-1)\), of difference QM
and sum below \(3QM\). Dividing by \(h^2\) for \(h\le2^{96}\)
leaves endpoint logs above w. Bound all larger square contributions
by \(2Q\sum_{h>2^{96}}h^{-2}\). This gives
\[
 \begin{aligned}
 a &= \frac{Q}{32D}\left(1-\frac{96}{840\ell}\right),\\
 b &= \frac{Q}{32w}\left(1+\frac{96}{840w}\right),\\
 f &= b\left(\frac{\pi^2}{6}\prod_{s=2,3,5}(1-s^{-2})-1\right)
        +2Q/2^{96}.
 \end{aligned}
\]
The replay uses 160-bit interval arithmetic. The bound concerns
uniform draws. The fixed test below deliberately uses a reproducible
pair of prefixes.

## Forming the cyclic queries

Take the two binary series for \(x^2=1\bmod120\) and
\(y^2=16\bmod120\) from the [single row](grid_circle_single.md).
Truncate each to exponents below \(2M\) and multiply in
\(\mathbf F_{2^{26}}[z]/(z^{4M}-1)\) to obtain G. No wrap can
contaminate the required entries because the ordinary product has
degree below \(4M\). The mark at i is \([z^{M+r_i}]G\).
For either read multiply G by
\[
                   \sum_i w_i z^{-M-r_i}
\]
and extract the constant coefficient. The first weights are the
five-bit g embedded additively into the field. The second are zero
or the selected field powers above.

The shifts in a group have two possible increments, \(-B\) and
\(M-B\). Their binary choice is the difference of consecutive floors
\(\lfloor(a j+b)/m\rfloor\) for \(a=B,\ b=r_{(g-1)C},\ m=M\).
With \(0\le a,b<m\) the n-letter word has \(K=\lfloor(an+b)/m\rfloor\)
ones. When \(K>0\) they occur at positions
\(c_j=\lceil(jm-b)/a\rceil\), counting from one.
Between successive ones the full gaps have lengths
\(\lfloor m/a\rfloor\) or one more. Their extra bits are the same
type of word with parameters
\[
 (n',a',b',m')=(K-1,m\bmod a,(m-b+a-1)\bmod a,a).
\]
This gives a division-free concatenation circuit after determining
the integer gaps. A block of length n with total shift d and weighted
polynomial F stores \((n,d,F)\). Concatenating a block with
\((k,e,H)\) gives \((n+k,d+e,F+\beta^n z^d H)\), using
\(\beta=1\) or \(\alpha\) for the appropriate read. The group origin
and first weight are applied once outside this calculation.

For the fixed test, all 81,264,640 choices of shift are represented
by just **593 concatenations** shared across the 31 groups. Evaluating
the circuit on the full G is still the open operation. The replay
compares the words with 14,763 literal step sequences. It then
checks 1,643 group summaries on 53 smaller draws against a separate
binary product, direct square rows and 511 viewer flags. Five
deliberately sparse controls exercise isolation. The check accepted
104,537 and rejected four composite proposals.

## Fixed full-size control

Set \(T=2^{p-96}\), \(A=aT,\ B=bT\), where the two leading
96-bit integers are
\[
 a=27316578716724837514014821603,\qquad
 b=40554129064354329600526300431.
\]
They come from the first 24 bytes of SHA-256 of the ASCII text
“Prime Grid 9699690 + 2141”. The integers reference the
[straight](grid_straight_runs.md) and [curved](grid_quadratic_paths.md)
paths. The wrap count \(k_i=\lfloor(A+iB)/M\rfloor\) equals
\(\lfloor(a+ib)/2^{96}\rfloor\). Indeed if \(a+ib=k2^{96}+r\),
then \(A+iB=kM+rT+k\), where \(0\le rT+k<M\) since \(k\le L\).
Even allowing arbitrary low bits of A and B, the floor is bounded
above by \(\lfloor(a+1+i(b+1))/2^{96}\rfloor\). The two floor sums
for \(0\le i\le L\) both equal 1,690,163,556,835,531. Since every
difference is nonnegative, the wrap word is fixed by the prefixes.

The first periodic control used the predicate \(\gcd(n_i,1001)=1\).
The block calculation and a direct C++ traversal agreed on all 31
counts and all 31 weighted words. A third method below reproduced
them via inclusion-exclusion. The three primes 7, 11, 13 excluded
**22,812,414** positions, leaving 58,452,226. Their periodic control
word has no primality interpretation.

## A complete expansion with cheap individual terms

For these nonsquare n, the mark is \(\tau(n)/2\bmod2\). To see it,
this bit is set precisely when one prime has exponent 1 modulo 4
and all others have even exponents. The exceptional prime must be
1 modulo 4 since n is. This is exactly the odd circle count.
In each positive divisor pair exactly one member is 1 modulo 3
since \(n=2\bmod3\). Thus the binary mark is the XOR of
\([d\mid n]\) over \(d=1\bmod3,\ (d,Q)=1\) up to the maximum n.
There are still exponentially many d. The next formula computes
a term over all positions at once.

For \(d\) coprime to QM, choose residues
\[
 x=(17+Q(M+A))(QM)^{-1},\quad y=QB(QM)^{-1}\pmod d.
\]
With \(V_i=A-Mx+i(B-My)\), the required indicator equals
\[
 [d\mid n_i]=
 \left\lfloor\frac{V_i}{Md}\right\rfloor
 -\left\lfloor\frac{V_i-M}{Md}\right\rfloor .
\]
This uses \(\lfloor V_i/M\rfloor=k_i-x-iy\).
The fixed control replaces the floor parameters \(A,B,M\) for
\(k_i\) by \(a,b,2^{96}\) after computing x and y. For
\(g=\gcd(d,M)>1\), first solve the single linear condition
\(17+Q(M+A)+iQB=0\bmod g\). On the resulting progression divide
the affine part and QM by g and apply the same formula modulo d/g.
All 2,048 direct comparisons agreed, including 258 cases with
a common factor.

For a binary indicator \(F_i\), its weighted word satisfies
\[
 (1-X)\sum_{i=0}^{n-1}F_i X^i
 = F_0+\sum_{i=1}^{n-1}(F_i-F_{i-1})X^i-F_{n-1}X^n .
\]
The middle differences use two floor words and the same concatenation
rule. At \(X=1\) use the ordinary floor sums for the count. Four
complete small expansions matched the circle sums, including a
repeated-label example. Combining many d efficiently is the unresolved
step.

## Actual large-period contributions

The test took the next 1,024 primes equal to 1 modulo 6 after
17,873,999,521. This lower endpoint comes from the [previous
Proth sieve](grid_straight_runs.md), which uses a different family.
Only the specified primes were tested in this band.
The final modulus is 17,874,047,743. The field word across all 1,024
terms with weights \(\alpha^i\) was **30,079,540**. Each nonempty
term had one hit. At this width an exponent can have two possible
indices, so the replay verifies both possibilities by direct
modular arithmetic.

| Prime divisor | Zero-based position | Already excluded by 7, 11 or 13 |
|---:|---:|:---|
| 17,874,000,817 | 63,545,575 | No |
| 17,874,004,693 | 67,481,771 | Yes, by 7 |
| 17,874,023,749 | 24,024,612 | No |
| 17,874,031,729 | 13,038,729 | No |
| 17,874,043,003 | 69,341,584 | No |

An independent check used 9,920 rows of 8,192 columns. Split
\(i=8192j+k\) and form the integer and fractional parts of
\((a+8192jb)/2^{96}\) and \(kb/2^{96}\) separately. The wrap count
is the two integer parts plus a single carry. For every tested
prime, sort the column residues, search for each complementary row
residue under both carry choices, and test the carry from the two
fractional parts. This found exactly the same five pairs. On one
low-priority CPU thread the shared calculation took 0.01736 seconds
including selecting the primes, versus 0.49247 seconds for the
independent grid join. The comparison concerns only this divisibility
step. After both screens **58,452,222** labels remain unclassified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_cyclic.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_step.py
~~~
