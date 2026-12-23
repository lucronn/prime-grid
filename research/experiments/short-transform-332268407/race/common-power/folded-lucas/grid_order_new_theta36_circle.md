# Two coefficients for 45 million prime candidates

With two independent starts and one shared random stride, **two
coefficients of the same series** give a 52-bit answer. The answer
recovers up to two marked positions, even when both are on the same
line. Given exact coefficients, the success lower bound is **52.8103%**
including one final order proof under the affine prime estimates below.
The calculation also tolerates 1.4% average error per whole coefficient.

The [native calculation](grid_order_new_theta36_circle.cpp) took
87.2 ms to sum over 45 million reduced labels. An independent sieve
obtained the same answer in 690.5 ms. Directly certifying the first
small prime took 0.059 ms. The sum uses a table that grows exponentially
with digit length. At prize size even testing for a partner modulo the
entire spacing leaves over \(2^{152825482}\) possible first coordinates
on almost every line containing a prime, in the sense proved below.
Efficient extraction of the two coefficients remains open.
[Replay and interval bounds](grid_order_new_theta36_circle.py)

The [single sweep](grid_order_new_theta36_symmetry.md) now reads
both lines together. Two measured speedups on the reduced 45-million
case were 2.19× and 2.29×. At full digit length a [cyclic shortcut](grid_order_new_theta36_fold.md)
returned the same false singleton at 1,952 different periods.

On the same reduced progression, [adaptive reads of a binary series](grid_order_new_theta36_axisprefix.md)
isolated a prime despite the large number of marks. The search took
26 reads and one proof. A sequential walk proved another prime sooner.

## One series and two starts

Use the [fresh certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 512-bit primes with duplicate abort. Set
\[
 N=332192810,\quad X=2^N,\quad W=9699690,\quad S=4Wq,\quad
 r=1+2Wq,\quad K=\lceil X/S\rceil,\quad L=22500000.
\]
Choose B uniformly from the integers in \([2K,3K)\). Independently
choose \(A_0,A_1\) uniformly from \([K,2K)\) with replacement. Write
\[
 n_{j,i}=r+S(A_j+iB),\quad k_j=(r+SA_j-13)/24,\quad d=SB/24,
 \qquad j=0,1,\quad 0\le i<L.
\]
Every label is 13 modulo 24 and lies between X and \(2^{27}X<q^3\).
They have 100,000,001 through 100,000,009 decimal digits. Since
\(0\le k_j<d\), each line begins at its first possible nonnegative
coefficient address. This removes both lower endpoint evaluations.

Take \(P(t)=\prod_{h\ge1}(1-t^h)^{13}\) over the binary field.
The [mark](grid_order_new_theta36_line.md#which-coefficient-to-read)
\(b_{j,i}=[t^{k_j+id}]P(t)\) is one for primes and some primes times
squares. It counts positive solutions of \(x^2+12y^2=n_{j,i}\) modulo
two. Necessarily x is coprime to six and y odd.

Let \(u\) be the residue of x in the binary polynomial quotient
specified by the bit mask 0x1421C215087085, bit i denoting degree i.
The replay checks irreducibility, degree 52 and the exact order
\(M=2^{26}+1=5\cdot53\cdot157\cdot1613\) of u. Define
\[
 F(t)=P(t)/(1+u^{-1}t^d),\qquad T_j=k_j+(L-1)d.
\]
The only required value is
\[
 Y=u^{L-1}\left([t^{T_0}]F+u^L[t^{T_1}]F\right)
   =\sum_{j,i} b_{j,i}u^{jL+i}.
\]
Expanding the geometric series gives the second expression even when
the lines coincide. Equivalently read a single coefficient at
\(T=\max T_j\) using numerator \(u^{L-1}(t^{T-T_0}+u^Lt^{T-T_1})P\).

Conjugation \(\bar a=a^{2^{26}}\) inverts every address tag \(u^i\).
Two distinct tags a,b with sum Y therefore satisfy \(ab=Y/\bar Y\).
Recover them as the roots of \(Z^2+YZ+Y/\bar Y\). A singleton has
\(Y\bar Y=1\). Two tags cannot give this value, since a/Y and b/Y
would have sum and product one, requiring order three in a group
of order M coprime to three. Zero represents the empty set.

Reject invalid roots or tags absent from the fixed address list.
If a valid nonempty set remains, verify the least index with the
[order and discriminant proof](grid_radial_order_tree.md#certificate)
and an independent base. Three or more marks can imitate a smaller
set. The probability calculation gives them no success credit.

## The moment bound with a common stride

The larger stride needs a new application of the
[affine bounds](grid_affine_depth.md#prime-count-on-one-attempt).
Condition on good q. For every fixed B, let J be the prime count
over one random start and \(m=E[J\mid B]\). Write
\(a=(W/\varphi(W))/\log X\). We use
\[
 m_-=La(1-2^{-59})N/(N+28)\le m\le La(1+2^{-58})<1,
 \qquad E_B E[J(J-1)\mid B]\le U.
\]
Here U is the [original random-stride formula](grid_order_new_theta36_line.md#numerical-bounds)
at width L, with \(4W\) in the small modulus.

For the first moment each position covers K consecutive addresses at
fixed B. For a pair \(i<h\), partition the K possible B values into
\(2^{44}\) consecutive bins of floor or ceiling size. In a bin of
size t, the variable \(k=A+iB\) covers at most
\(K+i(t-1)\le K(1+2^{-18})\) consecutive values. Enlarge the domain
to this rectangle. For each k with \(r+Sk\) prime, the second label
is \(r+Sk+S(h-i)B\) in a reduced class. Both label intervals inside
the rectangle still lie between X and \(2^{27}X\), with length at
least \(X/2^{45}\) since \(t\ge K/2^{45}\).

The [small-modulus estimate](grid_radial_smooth_pnt.md) and the good-q
discrepancy at \(H=2^{N+44}\) give relative interval error at most
\(2\cdot2^{27+45-143}+2\cdot2^{44+45-160}<2^{-59}\) outside the
exceptional gaps. On those gaps Brun–Titchmarsh still gives a multiplier
at most \(2N(1+2^{-492})/(221243920-45)<3.003\) before the gap
totient ratio. Averaging the gap factors therefore gives the same U.
No conditional pair bound at a particular B is assumed.

For composite marks divide the label by \(s^2\) for \(1<s\le2^{47}\),
coprime to S. The fixed-wheel error is below \(2^{-128}\) down to
\(2^{N-94}\) by the [wheel calculation](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts).
The good-q bound at H still applies. After division, the interval
length is at least \(X/2^{94}\), and the total relative error is below
\(2\cdot2^{27-128}+2\cdot2^{44+94-160}<2^{-20}\). The larger squares
each cost at most \(1/s^2+1/K\) and \(s<2^{166096419}\).
A conservative per-position bound in terms of the
[old composite allowance](grid_order_new_theta36_line.md#composite-marks)
f is \(f'=(1+2^{-20})f+2^{-47}+2^{166096419-221243920}\).

### Allowing two primes on either line

Fix B and write \(p_s=\Pr(J=s\mid B)\). Define
\[
 v=m-p_1-p_2,\quad z=\tfrac13\sum_{s\ge3}s p_s,\quad V=U/2.
\]
Then \(0\le v\le m,\ E_Bv\le V\) by
\(s-[s=1\ \text{or}\ 2]\le s(s-1)/2\).
Also \(p_1=m-2v+3z\) and \(p_0\ge1-m+v-z\). Independence of the
starts at fixed stride gives
\[
 \Pr(1\le J_0+J_1\le2\mid B)
 =2p_0(p_1+p_2)+p_1^2
 \ge2m-m^2-2v+2v^2+(4m-10v)z+9z^2.
\]
The last two terms cost at most \((10v-4m)_+^2/36\) by completing the
square. This loss is at most \(2(v-V)^2\). Indeed
\(V\le(1-1/\sqrt2)m_-\), and for \(v>0.4m\) the inequality after
taking square roots is linear with its worst endpoint at \(v=m\).
Subtracting \(2(v-V)^2\) leaves the tangent in v of slope \(4V-2<0\).
Average over B and use \(m\ge m_-\) to obtain
\[
 2m_--m_-^2-2V+2V^2>0.53995797 .
\]
Subtract \(2Lf'\) and the original global q and witness allowance
below \(2^{-52}\). The resulting lower bound is **0.52810336**.
The union bound allows a further loss of 0.028 for incorrect answers,
including correlated errors. This means 1.4% average error on the
two whole field elements under the actual sampling law.

## Computing the answer and checking it independently

Euler and Jacobi write each degree as \(a+b\), with
\(a=(x^2-1)/24,\ b=(y^2-1)/2\) for the positive coordinates above.
For a given T, walk x down and increase y until all \(b\le T-a\)
have entered a table. At key \(b\bmod d\) XOR in \(u^{\lfloor b/d\rfloor}\).
For each x read the key \((T-a)\bmod d\). Multiply that entry by u
if \(a\bmod d>T\bmod d\), accounting for a carry, then weight by
\(u^{\lfloor a/d\rfloor}\) using Horner's rule. This adds all matching
partners at once. The result is \(u^{L-1}[t^T]F\) at either endpoint.

For comparison the independent segmented sieve computed the divisor
count modulo four at every label, retaining exactly those with
\(\tau(n)=2\bmod4\). It tracked the prime count separately. With
\(W=6,\ X=2^{23},\ q=131071,\ K=3,\ B=7,\ A_0=3,\ A_1=4\)
the two implementations agreed at every width below. These are
three-run medians in single-thread CPU milliseconds.

| Total labels | Prime labels | Marks | Weighted sweep | Independent sieve |
|---:|---:|---:|---:|---:|
| 16 | 2 | 3 | 0.161 | 0.206 |
| 131,072 | 16,941 | 18,491 | 2.839 | 17.607 |
| 2,097,152 | 247,057 | 268,786 | 11.810 | 80.087 |
| 45,000,000 | 4,802,078 | 5,220,936 | 87.212 | 690.489 |

The [decoder replay](grid_order_new_theta36_spacing.py) returned **no
candidate** from the measured word 0x1976583454a55. The 45 million
labels have 8 to 15 digits and 5,220,936 marks, outside the two-mark
guarantee. This test verifies the sum. A direct base-two order proof
returned 737,667,589 at
index 33 in 0.0588 ms. The 45-million-address lookup on four planted
sets took 45 to 47 ms each. Exhaustive smaller field checks covered
every pair for circle sizes 5, 17, 65 and 257.

At \(W=6,\ X=2^{15},\ q=127\), 512 two-line draws of widths 2 through 6
included 41 empty groups, 87 singletons, 133 pairs and 251 larger
groups. Dense Euler coefficients, direct prime-times-square enumeration,
the native sweep and the independent sieve agreed. All 261 groups with
at most two marks decoded exactly. Of 220 proposals, 147 passed the
base-two proof and FLINT classified the other 73 as composite.

## Does the visual spacing transfer?

The [viewer](grid_diagonal_holdout.md) found a gap of 2,310. Labels
on both lines are 13 modulo 24, so two labels cannot differ by 2,310.
Instead I shifted by **2,310 positions** within each line. On the
reduced benchmark the step is \(24\cdot131071\cdot7\).
The shift makes both endpoints share their residues at 5 and 11.
On 22,499,400 disjoint pairs the raw overlap exceeded the local
expectation by 34.26%. After screening both ends through 251 there
were 344,317 hits against 344,090.86 expected, a difference of 0.56
reference standard deviations. [Replay](grid_order_new_theta36_spacing.py)

With the full \(W=9699690\), all primes through 19 already divide
the step \(D=SB\). For a fixed line \(n_i=n_0+iD\), a prime
\(p\mid D\) either excludes the line or excludes nothing. For
\(p\nmid D\), the number of residues of i modulo p on which both
\(n_i,n_{i+h}\) survive is \(p-1\) if \(p\mid h\) and \(p-2\)
otherwise. Thus shifts 1 and 2,310 have identical pair survival
over complete periods for any finite set of sieving primes.

The ratio to shift 1, for screens with positive survival, is the
product of \((p-1)/(p-2)\) over screened primes dividing h and
coprime to D. It is at most **704/609**, or 1.1560, for any
\(0<h<22500000\). Each factor decreases with p, and the product
of the first five primes above 19 is 31,367,009. The first four
give \(h=23\cdot29\cdot31\cdot37=765049\), attaining the bound
when all four are screened and coprime to D. This bounds the
divisibility effect over complete periods. Finite samples and the
probability of primality require separate checks.

I tested the three shifts on 4,590,294 labels
\(1+6W+8Wi\), retaining the full wheel and omitting the large q.
At width 765,049 each column repeats the four divisibility tests.
Exactly **99,769 columns** are ruled out, covering **598,614**
labels over six rows. A separate gcd check reproduced the column mask.
An ordinary sieve through 37 already removes every one of these labels.

| Position shift | Disjoint pairs | Raw hits / expected | Both prime | Expected after screening | Difference in reference SDs |
|---:|---:|---:|---:|---:|---:|
| 1 | 2,295,147 | 0.9873 | 73,594 | 73,609.43 | −0.08 |
| 2,310 | 2,293,830 | 0.9866 | 73,531 | 73,755.46 | −1.20 |
| 765,049 | 2,295,147 | 1.1418 | 85,080 | 85,234.75 | −0.77 |

At each shift h, pair consecutive runs of h positions, dropping
the incomplete final pair of runs. Within each line collect pairs
in order into blocks of 256, including the last partial block.
Use the [same re-pairing comparison](grid_diagonal_holdout.md#checking-the-shift-outside-the-picture)
before screening and after requiring both endpoints to avoid primes
through 251. Shifts reuse labels, so their scores are dependent.
FLINT and gcd checks sampled every 1,009th label in all three lines.
The larger raw overlap gave no measurable advantage over screening.

## Can a modular filter remove the huge table?

At prize size \(d>X/12\) and both endpoint degrees exceed \(2^{N+20}\).
Even the positive odd y with \(b<d\) occupy over \(2^{166096402}\)
different keys before later entries. Consider skipping x unless some
odd integer y satisfies
\[
                  x^2+12y^2\equiv n_{j,0}\pmod{SB}.
\]
Grant this test for free at the entire modulus. For every allowed q,
with probability greater than **0.99998855** over the joint draw,
each line either has a common divisor with B or has at least
**\(2^{152825482}\)** passing x below \(\sqrt X\) and coprime to six.
A common divisor makes every label composite since \(B<X<n_{j,0}\).

On a reduced test with \(W=6,\ X=2^{40},\ q=65537,\ B=1398083\)
and 16 positions per line, there were 349,525 such x before filtering.
At starts 699,041 and 699,042 the full congruence left 87,455 and 87,168.
Only two and one respectively had a partner within the correct size
range. Separate enumeration over y and exact square checks agreed.

### Counting modular partners

Fix B, excluding \(v_2(B)\ge64\) or \(v_3(B)\ge41\) at a cost of
\(2^{-64}+3^{-41}+2/K\). For analysis first take A uniform modulo B.
Returning to its actual interval inflates any single-line failure
probability by at most \(B/K<3\). Write \(Y_0=2^{20}\).
Fix A at the prime powers of B supported on primes through \(Y_0\)
or dividing q. Discard the case of a known common divisor there.

Construct classes of x modulo
\[
 T=S\,2^{v_2(B)}3^{v_3(B)}\prod_{19<p\le Y_0}p
\]
over primes p. At two and three solve \(x^2=n_{j,0}-12\) modulo their
full powers in SB. This works since the right side is one modulo
eight and one modulo three. At every other prime in SB already fixed,
choose x allowing a nonzero y modulo p. The smooth lifting criterion
in y then handles the full prime power. Indeed the conic at a nonzero
right side has \(p-\left(\frac{-12}{p}\right)\) points by the
quadratic character sum, at most two with y zero and at most two
per x. Every prime of q thus offers at least \(p/4\) choices of x.
At extra primes in T absent from SB take any fixed class.

This gives at least \(C=2^{509\cdot216697}\) distinct classes.
The bit lengths in the displayed product sum to 1,547,581 and
\(2^{63}3^{40}<2^{128}\). Thus \(T<2^{110948890+1547581+128}\).
Take \(R=2^{53599805}\) consecutive positive representatives per
class below \(\sqrt X\).

The remaining distinct primes p of B are greater than \(Y_0\), coprime
to S, and number \(h\le11073032\) since \(3K<2^{221460645}\).
Their start residues are independent and uniform. Require a nonzero
square for \((n_{j,0}-x^2)/12\bmod p\) at each. This suffices for
lifting again. The individual probabilities are
\(\rho_p=(p-1)/(2p)\). For two x values the joint probability divided
by \(\rho_p^2\) is at most \(p/(p-1)\) if their squares differ and
twice that otherwise. For the first claim upper-bound each square
indicator by \((1+\chi)/2\). The sum of
\(\chi(t)\chi(t+c)\) is −1 for nonzero c by substituting \(1+c/t\).

Let Z count successes and \(\sigma=\sum_p1/p\) over these h primes.
The mean is \(CR\prod_p\rho_p\) and
\[
 \frac{E Z^2}{(E Z)^2}\le e^{4\sigma}(1+3^h/R).
\]
Indeed the extra factor of two per collision expands into a sum
over squarefree divisors l of their product. For fixed x and another
class, \(x'^2=x^2\bmod l\) allows at most \(2^{\omega(l)}(R/l+1)\)
representatives since T is invertible there. Summing gives
\(\prod_p(1+2/p)+3^h/R\) after division by R. The other factors
\(\prod_p p/(p-1)\) cost at most \(e^{2\sigma}\).

Since \(\sigma\le h/Y_0\), \(E Z>CR\,2^{-h-32}\). Paley–Zygmund
at fraction \(2^{-32}\) bounds the failure probability by
\(2^{-31}+4\sigma+3^h/R\). For the actual uniform B,
\[
 E_B\sigma\le 1/(2Y_0)+(1+\log(3K))/K
\]
by \(\Pr(p\mid B)\le1/p+1/K\) and telescoping \(1/(p^2-1)\)
over all odd integers above \(Y_0\). Multiply by three for the change
of A law and two for the two lines, then add the excluded valuations.
This gives the stated unconditional exception probability.

Each genuine prime label has exactly one positive representation.
Even counting every representation of composite labels, the two
lines together have fewer than \(2^{21025000}\) positive pairs by
the [divisor bound](grid_order_new_theta36_mask.md#finding-a-term-private-to-one-row)
\(\tau(n)\le2^{262144}n^{1/16}\). Outside the exceptional event a
uniform draw of a passing x below \(\sqrt X\) on an eligible line
therefore has probability below \(2^{-131800000}\) of producing
any in-range pair. This addresses enumeration and uniform sampling.
Computing the combined contribution without visiting these x values
would require another method.

## Other routes tested

* [Geometric filters](grid_order_new_theta36_regions.md) require over
  4.004% coverage for a 50% chance of retaining any prime's pair under
  the stated restrictions. On four reduced tests a learned selection
  retained 13,166 primes against a random mean of 13,265.5.
* [Shifting the first coordinate](grid_order_new_theta36_liftpair.md)
  amortizes the starting draw over 4,096 labels. Including primality
  checks and proofs, the reduced run matched the time of an ordinary
  progression to within 1%.
* A [different family with a known coordinate](grid_order_new_theta36_thinpair.md)
  supplies a shared arithmetic test and a 56-bit locator for up to two
  prime hits. The common residue still grows with the batch size.
  This family has a different prime distribution.
* The [shared cube-root calculation](grid_order_new_theta36_altsum.md)
  matched all 512 reduced batches. Its exact loop limit at full size is
  at least \(2^{110730945}\). Truncating at \(2^{24}\) costs an estimated
  8,972,518 primality decisions per full batch. Testing ordinary survivors
  directly costs 8,880,396 decisions for the same batch.
* Starting from [known coprime coordinates](grid_order_new_theta36_knownpair.md)
  reduces the estimated 50% threshold from 5,386,642 to 5,386,595
  independent accepted draws at that screen. These counts exclude
  sampling costs.
* [Odd sliding windows](grid_order_new_theta36_certfamily.md) lower
  the modular product bound for one final order witness by 5.43% with
  the original 512-bit factors and by 5.68% with the 4,096-bit variant.
  The witness comes after candidate selection.
* [Choosing the stride](grid_order_new_theta36_stridechoice.md)
  permits early exclusion by another 9,303 primes. The filtered
  coordinate generator still emits over \(2^{165870402}\) entries.
* [Splitting by low bits](grid_order_new_theta36_section.md) requires
  \(2^{s-2}\) products at s bits for the entire translated series
  in the stated rational-linear model. The single word may cost less.
* [Short recurrences](grid_order_new_theta36_recur.md) matched at
  best 244 of 1,936 reduced words across seven truncations. Answering
  zero matched 504. The progression bound in that report gives more
  than 39.978% word error for its class of periodic approximations.
* A [weighted prime-power series](grid_order_new_theta36_weighted.md)
  removes almost all composite marks. Its direct dilation solver
  loses to individual small tests. On the earlier quartic grid the
  same work excludes all composite prime powers. With only the
  [specified residues and corrections](grid_order_new_theta36_dilate.md)
  through dilation \(2^{32}\), the single-proposal success bound
  is at most 31.569%.
* For [translated ordinary prefixes](grid_order_new_theta36_telesc.md),
  even nonlinear processing of preselected terms needs over three
  million general terms for the six-line 90% mask target.
* [Irregular slot patterns](grid_order_new_theta36_admissible.md)
  increased the number of fully screened windows on small examples.
  First-slot prime rates were 29.28% versus 29.03% for screening
  that slot alone.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_circle.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_spacing.py
~~~
