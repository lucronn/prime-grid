# Two affine blocks with the same raw density and no gap model

## Protocol · 2026-12-19

Replace the [one contiguous row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
by two independent blocks of \(2^{25}\) and \(2^{25}-1\)
positions. Each block has one random intercept and stride
modulo \(2^{2065}\). Discard the low 25 bits of each
affine value. Count occurrences, including all collisions.
Use the same two geometric field sums across both blocks,
including the offset in the second, and one final proof.

Require a lower bound above .5 after losses throughout
the raw density bracket implied by the same product
model, conditional **only on the global prime fraction**
for the original \(2^{2040}\) inputs and the stated
execution allowances. Include a wider density sensitivity
test. Use the first two factorial moments in each block.
Reject replacing these by a binomial law. Compare equal
and unequal block sizes, state exactly what is gained
over one block and charge the change in the acquisition
problem. A formula that still needs the full list of
coordinates earns no speed credit.

Before running, specify the controls. On high-bit domains
of size four and eight use four slots with two extra
low bits. Enumerate all seeds and prime masks, all
single and paired addresses, actual support histograms,
independent block pairs via the histograms and all
extreme feasible moment laws for a range of small block
lengths. Check that failing to discard enough low bits,
reusing a seed and assuming binomial counts can change
the results. Check the truncated-affine identity for
the physical 2040-bit domain at a few fixed slots and
with a scaled quadratic on the toys. Verify the worst
density endpoint, one-block bound, optimum split,
communication and direct generation costs without
constructing target labels. No training or timed
production search.

### Extension before execution

Check 3, 4, 8, 16, 32 and 64 independent blocks as
well. For the physical density bracket every block
then has mean below .36, and the distribution of
the remaining blocks admits a simple ratio bound.
Use the quadratic interpolant at counts 0, 1 and 2
to identify the worst case. Compute the first
balanced total slot count passing .502002 before
the execution debit on each menu. Include the
exact binary coefficient for the address mask and
the Jacobi product on the small models. Compare to
direct exponents and the binomial price at matched
global density. An optimized threshold is a sensitivity
calculation under this model.

## Exact independence of pairs

Take \(U=2^{2040},\ R=2^{25},\ M=RU\). In each
block of \(n\le R\) slots pick independent uniform
integers \(a,c\) modulo \(M\) with fresh seeds between
blocks. Use
\[
 u_i=\left\lfloor \frac{(a+ic)\bmod M}{R}\right\rfloor,
 \quad b_i=b_*+6u_i,\quad L_i=1+2^{166094356} b_i .
\]
All physical labels use the same unsieved input range.
For distinct slots \(i,j\), condition on the complete
first residue \(a+ic\bmod M\). The stride stays
uniform. The second residue is uniform in a class
modulo \(\gcd(i-j,M)\), a divisor of \(R\). Every
aligned block of \(R\) consecutive residues has the
same number of elements in that class. Thus \(u_i,u_j\)
are exactly independent and uniform. This holds for
**any fixed subset of the input domain**, including
the true primes, regardless of how they cluster.
No prime-gap or higher correlation assumption is needed.

Let \(p\) be the fraction of the \(U\) inputs giving
a prime. The [singular product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
motivates the hypothesis
\[
   p_-=\frac{3.6999}{332192808\log2}\le p\le
   \frac{3.7003}{332192807\log2}=p_+ .                     \tag{1}
\]
These endpoints are approximately \(1.60684616\) and
\(1.60701988\) times \(10^{-8}\). **The hypothesis
itself is unverified.** Distinct slots may coincide
in label. Counting occurrences keeps the exact moments.
Even two occurrences of the same prime have distinct
field tags and permit one proof. Previous discoveries
cost at most \(nw_0/U\) on \(n\) total slots by the
union bound, for \(w_0\) prior labels.

## Sharp support guarantee from two moments per block

Let \(Z_j\) be the prime occurrence count in block
\(j\), of size \(n_j\). Its first two factorial moments
are \(\lambda_j=n_jp,\ \eta_j=n_j(n_j-1)p^2\).
Give credit precisely when \(1\le\sum Z_j\le2\),
since the same two field moments recover both cases.
Fix the distribution of all other blocks, with
combined masses \(q_0,q_1,q_2\) at zero, one and two.
The conditional reward at \(Z_j=0,1,2\) is
\(q_1+q_2,q_0+q_1,q_0\), respectively. At larger
counts it vanishes.

The quadratic interpolant through these three values
has second difference \(q_2-q_1-q_0\), last first
difference \(-q_1\) and value \(q_2-2q_1\) at three.
Whenever the second difference and the value at three
are nonpositive, it is a pointwise minorant. Its
expectation depends only on the moments and is
attained for the law supported at zero through two
with masses
\[
      A_j=1-\lambda_j+\eta_j/2,\qquad
      B_j=\lambda_j-\eta_j,\qquad C_j=\eta_j/2 .           \tag{2}
\]
These are nonnegative for \(\lambda_j\le1\).

* With two blocks of mean at most .8 each,
  \(q_0\ge q_2\) by the other mean being at most one.
  Also \(q_1\ge\lambda-\eta,\ q_2\le\eta/2\) implies
  \(q_2\le2q_1\).
* With at least three balanced blocks under (1) the
  total mean is at most 1.0785 and the largest block
  mean \(m<.36\). For any other block write
  \(s_i=P_i(1)/P_i(0),\ t_i=P_i(2)/P_i(0)\).
  Then \(s_i\le\lambda_i/(1-m)\) and
  \(t_i\le s_i\lambda_i/(2(1-m))\). Independence gives
  \(q_1/q_0=\sum s_i\) and
  \(q_2/q_0=\sum t_i+\sum_{i<l}s_i s_l\).
  Bounding \(s_l\) in the pair sum and combining with
  the **same-index** term \(t_i\) gives
  \(q_2\le q_1(\sum_{i\ne j}\lambda_i)/(2(1-m))<q_1\)
  for positive means and at least two other nonempty
  blocks. Zero means follow directly.

Replace each block in succession by (2), preserving
its moments and independence between blocks. Thus
the sharp lower bound from these constraints is the
sum of the coefficients of \(t,t^2\) in
\[
                       \prod_j(A_j+B_jt+C_jt^2).           \tag{3}
\]
An abstract adversary attains it by choosing the
count from (2) and then a uniform subset of that size
in each block. This proves sharpness for the moment
information. The explicit high-bit sampler can have
additional restrictions.

With two blocks and \(\Lambda=(n_1+n_2)p\) this becomes
\[
       \Lambda-\Lambda^2/2+\Lambda p/2+\eta_1\eta_2/2 .    \tag{4}
\]
Balance maximizes the product for fixed total among
splits in the stated range. At the lower density the
balanced, 60:40 and 70:30 values before losses are
.53918562, .53587292 and .52674608. A single block
with only pairwise independence admits the adversary
\(P(2)=\Lambda-\eta/2,\ P(3)=(\eta-\Lambda)/3\)
and the remainder at zero. At the same total and
lower rate its credit is only .49693173.

At \(n=2^{26}-1\) and balanced halves, (4) differs
from \(f(\Lambda)=\Lambda-\Lambda^2/2+\Lambda^4/32\)
by less than \(10^{-6}\) over \([.84,1.59]\) by
expanding the four factors in \(\eta_1\eta_2\).
The derivative of \(f\) is
\((\Lambda-2)(\Lambda^2+2\Lambda-4)/8\), so its
minimum on this interval occurs at an endpoint.
Even the wide interval gives over **.50075** after
.002002 losses. Under (1), \(1.0783<\Lambda<1.0785\),
and the exact expression gives more than .53718
after losses since the derivative stays positive
(the finite-size derivative correction is below
\(10^{-6}\)). A prime-researcher independently
derived (4) by replacing individual atoms above two.

## Physical menus

Use the first \(n\) distinct nonzero powers of the
same degree-26 generator, without restarting the
geometric weights at block boundaries. The [proof
and decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md) apply unchanged.
Full-size columns below use the conservative product
of componentwise minima of (2) over (1) for each
nonnegative summand in (3). The setup, acquisition
and execution provision deducts .002002 once. There
is no physical trial sieve or sieve shortfall debit.

| Blocks | Full \(2^{26}-1\) slots, net floor rounded down | First balanced total above .5 net |
| ---: | ---: | ---: |
| 2 | .5371546 | 52,076,213 |
| 3 | .5499383 | 50,652,668 |
| 4 | .5552996 | 50,157,257 |
| 8 | .5607180 | 49,687,921 |
| 16 | .5620713 | 49,572,455 |
| 32 | .5624036 | 49,543,754 |
| 64 | .5624851 | 49,536,594 |

Near each first crossing the total mean is below
.86 even at the upper rate. Adding a slot to one
block changes (3) by
\(p((1-\lambda_j)(q_0-q_2)-\lambda_j q_1)\),
at least \(p(1-\sum_i\lambda_i)>0\) using
\(q_0-q_2\ge1-\sum_{i\ne j}\lambda_i\).
Differentiating in \(p\) gives a sum of the same
brackets with \((n_j-1)p\) in place of \(\lambda_j\)
and prefactor \(n_j\). Hence the lower rate is worst
there, and first crossings can be located by bisection.
The 64-block values just before and at the crossing
are .50200199598077 and .50200200093275 before the
debit. The fully independent comparator crosses at
49,534,210, only 2,384 slots earlier. These thresholds
assume zero prior exclusions. They have very little
numerical margin for any additional failure source.

A block uses 4,130 random bits. At 64 blocks this is
33,040 bytes. The full address vector if materialized
has 17,112,760,065 bytes before tagging. Streaming uses
one 2,065-bit addition and truncation per advance.
For 64 blocks at the crossing, all work for both
moments must fit 19,939,617–20,604,029 seconds, or
.402523–.415936 seconds per slot on average. This
includes address generation, recovering any needed
coordinates, every gcd or equivalent primitive filter,
validation, retries and setup overrun. Reserve 75 days,
two hours and the same 51.444–59.134 T4-days for
proof and independent replay. The raw contiguous
law is simpler to describe. Its previous rate used a
different assumption about prime arrivals.

## The actual mask as one binary coefficient

For \(G_n(T)=\sum_{0\le i<n}T^i\) put
\(F(w,x)=\sum_i w^i x^{u_i}\). A second researcher
derived the following expression in characteristic two.
\[
 F(w,x)=[Y^{M-R}](1+Y)^a G_n\big(w(1+Y)^c\big)
                           (1+x+Y^R)^{U-1}.                \tag{5}
\]
Indeed the last factor contributes
\((1+x)^jY^{M-R-Rj}\) for each \(0\le j<U\).
Lucas gives \(\binom{a+ic}{Rj}=\binom{u_i}j\bmod2\),
so summing over \(j\) gives \(x^{u_i}\).
For a power-of-two block \(G_n(T)=(1+T)^{n-1}\).
Equation (5) has a circuit of \(O(\log M)\) operations
**before coefficient extraction**. With block offset
\(o\), use \(w=z^s,\ s=1,3\), and multiply by \(w^o\).

For the quadratic label put
\(P=2^{166094356},\ \lambda=1-P,\ \beta=\lambda/3\)
and \(h_0=(b_*+1)/6\). Then
\[
    N(u)=\lambda^2-2+36P J(h_0+u),\qquad J(h)=Ph^2+\beta h.
\]
Jacobi's triple product gives
\[
 \begin{aligned}
 \Theta(x,T)&=\sum_{h\in\mathbb Z}x^{h_0-h}T^{J(h)}\\
 &=x^{h_0}\prod_{j\ge1}(1-T^{2jP})
    (1+x^{-1}T^{(2j-1)P+\beta})(1+xT^{(2j-1)P-\beta}).
 \end{aligned}
\]
The required address factor after sectioning the
primitive marker at \(\lambda^2-2\bmod36P\) is
\(\operatorname{CT}_x F(w,x)\Theta(x,T^{-1})\).
Take the \(x\) constant term first, leaving a finite
Laurent polynomial, then pair it with the marker
series in \(T\). The formula includes the entire
high-bit carry. Even enumerating the triple-product
factors up to the largest requested degree has order
\(2^{4090}\) terms. Direct sparse pairing still requests
one prime marker per physical occurrence.

## Reproduction

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.py
~~~

The [exact checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.py) covered
672 pairs of extreme marginal laws on 20 menus,
all seeds and 272 masks on domains of four and eight,
and 5,120 mask coefficients. The low-bit alternative
missed 8 and 32 ordered address pairs and changed
4,352 coefficients. The distributions differed from
binomial on 252 masks. Reusing a seed changed 268
success probabilities. All 16 Jacobi terms through
degree 984 and all eight label exponents agreed.
Fourteen physical addresses used seed 20261219.
No production primality, density or kernel timing
was obtained.
