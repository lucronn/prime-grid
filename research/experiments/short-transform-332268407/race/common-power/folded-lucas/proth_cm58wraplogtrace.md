# Binary search for a prime using a logarithm of multiplicative convolution

A prime in the [contiguous Proth list](proth_eta.md) would let us
find a prize-size prime in **27 comparisons** using the formula below.
The prime found can lie outside the original list. Each comparison
needs a particular weighted sum of logarithms of Dirichlet L-values.
The number of terms in the first comparison alone is \(2^{332192807}\).
Finding an affordable way to compute its sign is the open step.

The [replay](proth_cm58wraplogtrace.py) implemented the full transform
on smaller inputs and found a prime on each of six searches. The
median CPU times in five runs were **11.821 ms** for the searches
together and **0.026 ms** for sequential Proth testing. Sampling
512 terms instead gave the correct sign in 1,055 of 2,048 trials.
The large-scale calculations in this note certify margins and
limits on two approximation methods.

## Moving the prime signal to a progression

The [log GCD window](proth_cm58wraplogwindow.md) recovered
\(\Lambda(n)\) one modulus at a time before pooling. Here use
\(\Lambda(n)/\log n\) on a whole infinite progression. Logs are natural.
Fix \(M=332192807,\ Q=2^M\). Write \(p^a=1+kQ\) for prime p and
integer \(a\ge1\). Start at \(r=2\bmod3\). At depth b use
\(L=3\cdot 2^b,\ 0<r<L,\ r=2\bmod3\). For real \(s>1\) put
\[
 X_s(b,r;\chi)=
 \sum_{\substack{p^a=1+kQ\\ k>0,\ k=r\bmod L}}
         \frac{\chi(p^a)}{a}\left(\frac Q{p^a}\right)^s .
\]
The ordinary case uses \(\chi=1\). At a split the two new
residues are r and \(r+L\) modulo \(2L\). Every child has a
positive real weight in the ordinary case.

One formula uses no prime list or supplied divisors. Set \(D=LQ\)
and \(u=1+rQ\), a unit modulo D. Character orthogonality gives
\[
 X_s(b,r;\chi)=
 \frac{Q^s}{\varphi(D)}\sum_{\psi\bmod D}
          \overline{\psi(u)}\log L(s,\chi\psi).
\]
Here the log is the branch given by the absolutely convergent
Euler series. Equivalently take the logarithm under multiplication
of residue classes of the vector with entries
\(\sum_{n\equiv v\bmod D}\chi(n)n^{-s}\) on the units and read
entry u, scaled by \(Q^s\). In the untwisted case the entries
are \(D^{-s}\zeta(s,v/D)\). For \(s\ge2\) the mass off the
identity atom is at most \(\pi^2/9-1<0.1\), so the usual
logarithm series converges. In the twisted case use continuation
from large s or keep the Euler branch explicitly.

At a split use just the difference of the two X values. With
the parent D, the child u values differ by D modulo 2D and
their ratio is \(1+D\). Only the characters modulo 2D with
\(\psi(1+D)=-1\) contribute. There are \(\varphi(D)\) such
characters. The difference is \(Q^s\) times their **mean**
of \(\overline{\psi(u)}\log L(s,\chi\psi)\).

## Deterministic error guarantee

Suppose some \(1+kQ\) is prime with \(k=2\bmod3\) and
\(k<3\cdot2^{26}\). This includes the full contiguous list.
Use the untwisted case. The initial mass exceeds
\((3\cdot2^{26})^{-s}\). With an absolute error of at most
\(\delta\) on a comparison, the chosen child has at least
half the parent mass minus \(\delta/2\), even if its
estimated lead is spurious. After b comparisons it has more than
\[
 F=(3\cdot2^{26})^{-s}2^{-b}-\delta .
\]
All multipliers beyond the first in that residue class have
total mass at most
\[
 \frac{\zeta(s)}{(3\cdot2^b)^s}
 \le \frac{1+2^{-s}+2^{1-s}/(s-1)}{(3\cdot2^b)^s}.
\]
If F exceeds this upper bound, \(1+rQ\) is a prime power.

| s | Comparisons b | Absolute error \(\delta\) | F divided by tail upper bound |
|---:|---:|---:|---:|
| 2 | 53 | \(2^{-114}\) | 1.1227 |
| 3 | 40 | \(2^{-127}\) | 3.0312 |
| 4 | 35 | \(2^{-150}\) | 1.7396 |
| 8 | 30 | \(2^{-255}\) | 3.7807 |
| 28 | 27 | \(2^{-804}\) | 1.9187 |

The entries in the last column are rounded down. Checking the
bounds uses integer fractions. At all these depths, including
144 below, \(r<Q^2\). Since \(1+rQ=2\bmod3\), a proper power
must have odd exponent at least three. Its base is 1 modulo Q
because the geometric sum for that exponent is odd. Then its
cube is at least \((Q+1)^3\), too large. The output is prime.
The cases \(k=2,5\) have divisors 97 and 7 respectively.
For \(k\ge8\), \(1+kQ>10^{100000000}\). Each output is 17
modulo 24 and its multiplier is smaller than Q, so a base-three
Proth computation can prove primality independently.

The [existing probability estimate](proth_eta.md) uses a heuristic
on the specific 67,108,864 contiguous inputs. Its replay checked
the saved mask of 5,827,164 survivors, and gave 0.505017637 as
the lower estimate for an event implying a prime among them.
This differs from the [quadratic list](proth_cm58wrapkernel.md)
with 11,186,716 survivors. The argument here requires only the
existence of a prime in the stated interval and puts no upper
bound on the number of primes. The existence estimate remains
conditional on the earlier model. The large comparisons have yet
to be computed.

## Two limits on cheap evaluation

**Subgroups.** Replace the complete average in an ordinary
positive X by a uniform average over a subgroup of at most
\(2^{511}\) characters. Its order divides \(2^{511}\).
Every such character takes the same value on u and the actual
prime
\[
                         p_*=1+101\cdot2^{513}.
\]
Indeed both are 2 modulo 3 and their ratio is 1 modulo
\(2^{513}\). The group of units 1 modulo 4 in the dyadic
component is cyclic generated by 5. Those 1 modulo \(2^{513}\)
are its \(2^{511}\)-th powers, by
\(v_2(5^{2^j}-1)=j+2\). The ratio is such a power with
component 1 modulo 3. Subgroup orthogonality therefore includes
\(p_*\) with its entire positive weight. The resulting value
is at least \((Q/p_*)^s\) whereas the true mass is below one
for \(s\ge2\). Proth and FLINT independently check this 520-bit
prime. The conclusion concerns averaging over a subgroup.

**Independent samples of a signed comparison.** At \(s=2\)
sample uniformly from the characters that contribute, with
replacement. Let \(Y=\Re(\overline{\psi(u)}\log L(2,\psi))\).
Then \(|Y|\le\log(\pi^2/9)<0.1\) and
\(|\mathbb E Y|<1/Q^2\). To bound the standard deviation from
below, keep just prime powers up to 256. For this restricted
average of characters, products of frequencies vanish in
expectation unless the argument is 1 modulo the parent D.
The retained terms have zero mean and distinct real parts
orthogonal in the mean-square inner product. In fact their
indices \(n,m\) are distinct modulo Q, and \(nm\) cannot be
1 modulo Q, including the diagonal. Each cosine has variance
\(1/2\). The term at 5 alone gives standard deviation
\(1/(25\sqrt2)\). The discarded terms have absolute sum below
\(1/256\), leaving standard deviation \(\sigma>0.024\).

For any nonzero true split the Berry–Esseen inequality for t
independent samples gives the following upper bound on choosing
the correct sign by the sample mean, including a favorable tie:
\[
 \frac12+\frac{0.56\cdot0.2}{0.024\sqrt t}
          +\frac{0.4\sqrt t}{0.024 Q^2}.
\]
Use \(\mathbb E|Y-\mathbb E Y|^3\le0.2\sigma^2\) and bound
the standard normal density by 0.4. For every
\(2^{20}\le t\le 2^{4M-24}\) this is below 0.509.
The bound applies to the raw sample mean and leaves structured
cancellation and direct computation of the convolution entry open.

## A second way to handle the tail with less cancellation

With \(s=2\) the signed mean has to be read to absolute precision
\(2^{-2M-114}\). Instead use \(s=1+1/M\) and \(Q^s=2Q\).
The following construction needs unnormalized X readings to
absolute error \(2^{-162}\), corresponding to mean errors
\(2^{-M-163}\). It needs many more readings. The twists are
outside the complete sum over \(\psi\), so the negative
sampling result above does not apply to these random choices.

Use a uniform Dirichlet character \(\chi\) modulo
\(R=3^{1024}\). All eligible n are units modulo R. Separate
indices \(k\le T=2^{380}\) for the analysis. Call the sum of
squared untwisted weights on these indices the energy A of
a node. The first prime gives \(A>2^{-58}\) at the root.

For this M, the multiples \(n_i n_j\bmod R\), \(n_i=1+Qi\)
with \(1\le i,j\le T\), determine the unordered pair.
Indeed a collision with \(n_h n_\ell\) would give
\(u+Qv=0\bmod R\), where
\(u=i+j-h-\ell,\ v=ij-h\ell\).
Exact two-dimensional Gauss reduction of the lattice with
basis \((R,0),(-[Q]_R,1)\) gives shortest length
\(2^{807.74844\ldots}\), larger than
\(\sqrt{(2T)^2+T^4}\). Therefore both differences are zero.
The replay verifies the determinant, lattice membership and
reduced-basis inequalities using integers.

By orthogonality over \(\chi\), the truncated reading Z has
\(\mathbb E |Z|^2=A\) and \(\mathbb E |Z|^4\le2A^2\).
Squared readings on disjoint children have zero covariance.
For either child the omitted sum V satisfies
\[
 \mathbb E|V|^2
 \le 1/T + 2M(1+M)/R <2^{-379}.
\]
The diagonal is bounded by the sum of \(k^{-2}\) beyond T.
The other pairs have indices \(k,k+jR\). For each k use
\(\sum_{j\ge1}(k+jR)^{-s}\le k^{1-s}/(R(s-1))\)
and \(\sum_{k\ge1} k^{-s}\le1+M\).

At every split take 45 independent blocks of 64 fresh twists.
In a block use the same twist on the two children in each pair.
Vote for the larger empirical mean square, then take the
majority across blocks. If both children have energy at least
\(A/3\), either choice works. Otherwise the true difference in
favor of the larger child exceeds \(A/3\).

* The truncated block difference has variance at most
  \(A^2/64\). Cantelli bounds its chance of falling below
  \(A/40\) by \(1/(1+64(1/3-1/40)^2)\).
* The chance that the sum of the two empirical truncated mean
  squares exceeds \(256A\) is at most \(1/256\). The chance of
  any tail exceeding \(2^{-162}\) is at most \(128\cdot2^{-55}\).
* Outside those events the entry errors including measurement
  are at most \(2^{-161}\). By Cauchy–Schwarz the change in
  the block difference is at most
  \(32\sqrt{2A}\,2^{-161}+2\cdot2^{-322}<A/40\)
  whenever \(A>2^{-287}\).

The block failure probability is below 1/6. The binomial upper
tail for a majority times 144 is below 0.00001659. Conditional
on successful steps the energy stays above
\(2^{-58}3^{-144}>2^{-287}\). At depth 144 all terms beyond
the first have total squared weight below
\(2/(3\cdot2^{144})^2<2^{-290}\). This proves the first
term is a prime with the stated conditional success probability.

The full method needs 829,440 X evaluations. With two
2,300,000-second tests and 1,000 seconds of setup reserved in
a T4 year, this allows 32.47 seconds per evaluation. Summing
the characters individually would already require more than
\(2^M\) terms per X. Using the old supply model gives a
conditional joint estimate above 0.5050 if all these evaluations
can be done within budget and accuracy.

## Measurements

The fast Fourier transform (FFT) used the axes of powers of 2
modulo \(3^d\), the sign modulo 4 and powers of 5 modulo the
dyadic conductor. For the ordinary computation \(d=1\). Each
entry used 16 terms of the Hurwitz sum and an Euler–Maclaurin
tail with six Bernoulli corrections. Subtract the identity atom
before the FFT and use the logarithm of one plus the result.
The numerical runs used double precision. The high-precision
comparisons used FLINT ball arithmetic.

| Reduced exponent | Multiplier selected | Splits used | First prime multiplier by Proth |
|---:|---:|---:|---:|
| 3 | 2 | 1 | 2 |
| 5 | 8 | 2 | 8 |
| 7 | 2 | 1 | 2 |
| 9 | 26 | 4 | 23 |
| 11 | 20 | 4 | 20 |
| 13 | 5 | 2 | 5 |

The ordinary search stopped early when the estimated mass
exceeded \(2/L^2+10^{-8}\). Both Proth and FLINT confirmed
all outputs. Sixteen independent character calculations agreed
with FFT entries within \(2.55\cdot10^{-14}\). At s=28 and
reduced exponent 5, directly summing the contributing characters
with 300-bit working precision gave signed contrasts
\(4.63459722581\cdot10^{-26}\) and
\(-4.63523618715\cdot10^{-26}\). These choose k=8 and give 257.

The small twisted search used conductor 27 and five splits,
keeping the full 45-by-64 voting rule. It selected
\(k=2,8,2,26\) at exponents 3, 5, 7, 9 respectively. All
four were prime. The combined CPU time was 113.061 ms.
Twelve separate high-precision twisted measurements with
conductor 9 agreed within \(6.41\cdot10^{-16}\). For these
small exponents \(\log\zeta(s)<\pi\) so the principal log
suffices. The small conductor tests exercise the calculation.
The lattice guarantee is specific to the actual large parameters.

| Reduced exponent | First signed contrast | SD per term | Correct signs in 512 trials of 512 draws |
|---:|---:|---:|---:|
| 9 | 0.00000227 | 0.0327679 | 261 |
| 11 | 0.00210331 | 0.0327726 | 268 |
| 13 | −0.01950732 | 0.0327730 | 267 |
| 15 | 0.20596331 | 0.0327731 | 259 |

The exact lattice calculation was independently reproduced.
At the actual exponent the replay also checked all 6,400 ordered
products on 80 indices and the predicted fourth moment of 12,720
using unit weights. These checks use no full-size primality labels.
The recorded run used one low-priority CPU thread, 1.296 internal
CPU seconds, 2.07 seconds elapsed and 96,976,896 peak resident bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogtrace.py
~~~
