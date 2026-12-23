# A single 79-bit calculation for 67,108,864 positions

One shared sum can locate a prime on a fresh progression with probability
**above 54.727% given the exact sum and a completed proof**. The
calculation works on reduced inputs. On an eight-position 41-bit line
with two primes, the shared sum, decoding and first proof took 3.287 ms.
Direct testing through the first prime and the same proof took 0.005 ms.
The explicit full-size loop would visit at least \(2^{166096404}\)
odd x coordinates.

A [full-size partial calculation](#a-pattern-at-100000001-digits)
found a triangular pattern. Of 11,094 primitive matches on one
restricted slice, **8,412 must cancel** after the [extended
screen](grid_affine_triangle_check.md). One
narrower slice gave a unique answer that is divisible by 109. A
[rank bound](grid_affine_rank.md) also rules out exact linear
separation at one split of the input digits.

[Locator and checks](grid_affine_parity.py) ·
[Shared kernel](grid_affine_parity.cpp) ·
[Full-size slice](grid_affine_slice.py) ·
[Rank replay](grid_affine_rank.py)

## Prime signal

Use the [affine sampler](grid_affine_depth.md#drawing-the-line) with
\(N=332192810,\ X=2^N,\ W=9699690,\ M=2^{26}\) and the same
[certified q](grid_radial_seed.md). Set \(S=4Wq,\ K=\lceil X/S\rceil\),
\(D=\lfloor K/(2^{18}M)\rfloor\). Draw A uniformly in \([K,2K)\)
and B independently in \([1,D]\). The positions are
\[
 n_i=1+2Wq+S(A+iB),\qquad 0\le i<M .
\]
As before, reject if a prime through 4,096 divides both \(n_0\)
and B, with at most ten attempts. These integers are 5 modulo 8
since \(W/2\) and q are odd. They lie between X and \(3X<q^3\)
and have exactly 100,000,001 digits.

Let \(f_i\) be the parity of the number of positive, odd, coprime
pairs with \(x^2+4y^2=n_i\). The [ordinary parity](grid_radial_theta_batch.md#the-coefficient)
permits products of a prime and a square. Coprimality removes the
extra square when it introduces another prime. To see this, an
inert prime forces both coordinates to be divisible by it. For
split primes, unique factorization in the Gaussian integers forces
all copies of each prime to go to just one of two conjugate factors.
The rotations fix the odd coordinate first and positive. Conjugation
then fixes the sign of the even coordinate, giving
\(2^{\omega(n_i)-1}\) primitive pairs if all primes split.
The even coordinate is 2 modulo 4 up to sign. Thus \(f_i=1\)
precisely for prime powers on this line. The exponent is odd, so
a composite mark has exponent at least three. For instance 125
marks and 45 does not.

## Computing and decoding the sum

Identify the 26 bits of i with the polynomial-basis element \(v_i\)
of \(\mathbf F_{2^{26}}\). For each eligible pair add
\[
                    (1,v_i,v_i^3,v_i^5)
\]
in characteristic two. This gives 79 bits in total. The kernel
groups positive odd y by \(4y^2\bmod SB\). For each positive odd x
it looks up the complementary residue, checks the norm range and
coprimality, and accumulates the four values directly. This shares
the traversal across all positions. Both coordinate limits still grow
as the square root of the largest label. The 62-bit control kernel
also uses a table of this order in memory.

Write \(s_j=\sum_{f_i=1}v_i^j\) with \(s_0\) the count modulo two.
Get \(s_2=s_1^2,\ s_4=s_2^2\). With k distinct marks and \(1\le k\le3\),
the matrix \(H_{a,b}=s_{a+b}\), \(0\le a,b<k\), is the product of
a Vandermonde matrix and its transpose. It is invertible even with
label zero. Solve
\[
                 \sum_{b<k} H_{a,b}c_b=s_{a+k}.
\]
The roots of \(z^k+\sum_{b<k}c_bz^b\) give the positions. Try k
in descending order compatible with the parity, checking distinct
roots, range and readback. Larger sets can imitate smaller ones.
For the first decoded label apply the [order and discriminant
certificate](grid_radial_order_tree.md#certificate) with an independent
uniform base. A successful proof establishes primality.

## Probability before selecting a line

The [prime-count estimates](grid_affine_depth.md#prime-count-on-one-attempt)
apply with \(4W\) replacing W. The totient ratio is identical,
\(4WM<2^{52}\), \(K>2^{221243920}\), \(D>2^{221243875}\),
and the residue class is reduced. The earlier uniform estimates
for short intervals still apply. The possible exceptional conductor
now requires gaps divisible by an integer at least
\(\lfloor25878772920/(4W)\rfloor+1=668\). The same gap average G
and bound 1.234 apply. For prime count P on one attempt, put
\(a=(W/\varphi(W))/\log X\). The resulting estimates are
\[
 \begin{aligned}
 E P&\ge Ma(1-2^{-26})>1.70414708,\\
 E[P(P-1)]&\le (Ma)^2(1+2^{-58})^2(1+2^{-18})
       (G+2.003\cdot1.234/668)<2.945774 .
 \end{aligned}
\]
For each position and fixed B, the K choices of A are distinct.
There are at most \((N+2)2^{(N+2)/3}\) integers below \(3X\)
that are powers of exponent at least three. The probability of
even one composite mark is therefore below \(2^{-110512928}\).

For integer P, \(P(4-P)/4\le[1\le P\le3]\). Every prime forces
acceptance. Subtract the composite allowance, then divide by
the acceptance probability \(J=0.98975876642\ldots\).
The same global loss below \(2^{-53}\) covers q, retry failure
and witness selection. The interval replay gives a lower bound
above **0.54727154**. The bound concerns a fresh draw and requires
the full calculation. It supplies no runtime guarantee.

## Scaled experiments

For 384 small lines, separate enumeration agreed with every sum.
There were 1,178 primes in 7,168 positions. All 244 lines with
at most three marks decoded exactly. A fixed base of two certified
193 first answers. Controls also checked zero and the two highest
indices and included the composite 125.

These five-run medians are single-thread CPU milliseconds.
The middle columns measure producing the sum versus testing all labels.
The last two columns stop at the first verified answer and include
the same base-two order proof when there is a proposal.

| Bits | Width | Primes | Sum | All FLINT checks | Sum, decode and proof | Direct search and proof |
|---:|---:|---:|---:|---:|---:|---:|
| 27 | 8 | 1 | 0.011 | 0.001 | 0.033 | 0.002 |
| 41 | 8 | 0 | 3.180 | 0.001 | 3.188 | 0.002 |
| 41 | 8 | 2 | 3.297 | 0.002 | 3.287 | 0.005 |
| 41 | 1,024 | 75 | 3.956 | 0.131 | — | — |
| 41 | 131,072 | 9,346 | 29.492 | 16.688 | — | — |

The wider lines exceed the decoding guarantee. Independent sums
over the FLINT prime list and all possible odd powers reproduced
the four words there. The two-prime run certified 1,100,163,761,461.

## A pattern at 100,000,001 digits

For a deliberately structured test take \(Q=qW/2\) using the saved
q. Let \(k\) be the smallest integer above \(\sqrt X/Q\) congruent
to Q modulo 4, and put \(Y=1+Qk\). For h equal to one or one of
the odd primes in the table, take
\[
       n_i=Y^2+Q^2(1+8hi).
\]
This fits the progression with \(A=(Q(1+k^2)+2k-4)/8,\ B=hQ\).
The program checks the bounds on A and B and the full-size
endpoint identities. No prime through 4,096 divides both B and
the initial label.

Restrict the even coordinate \(2y\) to \(\pm1\bmod Q\). Since
\(n_i=1\bmod Q\) and Q is squarefree, \(Q\mid x\). Hence
\((2y)^2=Y^2\bmod Q^2\). The chosen common sign and the oddness of Q
force \(2y=\pm Y\bmod Q^2\), by subtracting the squares.
Here \(Q^2-Y>2\sqrt X\), so the only possible positive value is Y.
Writing \(x=Q(2j+1)\) now gives the complete restricted set
\[
          i=\frac{j(j+1)}{2h},\quad i<M,\qquad (2j+1,Y)=1.
\]
For prime h, visit just \(j=0,-1\bmod h\). These are **partial**
contributions. Other even coordinates can cancel them.

| h | Pairs | Primitive pairs | Primitive positions clearing primes through \(2^{20}\) |
|---:|---:|---:|---:|
| 1 | 11,585 | 11,094 | 2,944 |
| 16,777,259 | 5 | 5 | 1 |
| 33,554,467 | 3 | 3 | 1 |
| 67,108,879 | 3 | 3 | 1 |
| 134,217,757 | 1 | 1 | 0 |

At h equal to one, all 67,108,864 positions were screened by the
affine congruence. Of them 15,895,594 survived. A separate calculation
using the roots of \((2j+1)^2=-Y^2/Q^2\bmod p\) agreed at all 11,585
triangle positions. For each screening prime p above 19 the largest
power of p below \(2^{62}\) divides no label on that line. Therefore
every rejected position has complete primitive parity zero. This
proves cancellation of the 8,150 restricted primitive hits that
failed the screen. For the other lines the same power check was
made on the rejected restricted hits. In particular, for the final h,
the sole primitive pair gives the 79-bit answer \((1,0,0,0)\) at
index zero, yet **109 divides that label**. The first label is
common to all five controls.

This alignment is extremely rare under the original random draw.
Even allowing every even coordinate whenever \(Q\mid x\), there
are at most \(2^{216704}\) choices for \(2y\bmod Q\) since it
squares to one modulo Q. There are at most \(2\sqrt X/Q\) choices
of x and \(3\sqrt X/Q\) lifts per root. For each i and B a pair
determines at most one A. Since \(K\ge X/(8Q)\),
\(Q>2^{110732189}\) and \(J>0.98\), the probability of even one
such pair on a fresh accepted line is at most
\(48M 2^{216704}/(QJ)<2^{-110515453}\).
A [follow-up check](grid_affine_triangle_check.md) excludes every
perfect power on the five saved lines. Extending the screen through
\(2^{22}\) leaves 2,682 triangular positions at h equal to one.
On a fresh draw of k in the specified aligned family, the probability
of any prime in the full triangular slice is below 0.3761%.

## Replay

Run this command here. Substitute grid_affine_rank.py or
grid_affine_slice.py for the rank and full-size checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_parity.py
~~~
