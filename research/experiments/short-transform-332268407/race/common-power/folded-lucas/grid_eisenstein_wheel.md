# A 75-million cutoff built into one base-two grid

Each of the **21,235,644** candidate integers has **100,000,001 to
100,000,011 digits**. Every prime divisor exceeds 75,000,000. Constructing
the common multiplier, verifying the bounds and estimating the counts
used 0.89 CPU seconds. Two implementations verified the parameters.
The initial pass through 76 million ruled out 15,436 candidates.
Two independent scans [through 150 million](grid_eisenstein_150m.md)
have since excluded 780,641 in total, leaving **20,455,003 unresolved**.

[Construction and verification](grid_eisenstein_wheel.py) · [Base-two proof](grid_eisenstein_monomial.md) · [Eight-byte decoder](grid_eisenstein_fold.py) · [Divisibility lines](grid_eisenstein_slopes.py) · [Integer enumeration](grid_eisenstein_slopes.cpp) · [Independent angle check](grid_eisenstein_angles.py)

## Construction and proof

Keep \(B=65536\) and let A be the least common multiple of the integers
up to \(2B\) coprime to 6. For each pair of different primes \(r,s\le B\)
congruent to 1 modulo 3, take all four positive odd pairs with
\(a^2+3b^2=4d,\ d=rs\). The [norm argument](grid_eisenstein_monomial.md#four-positions-per-split-prime-pair)
establishes the count and distinctness. In particular \(a,d\mid A\).
Use
\[
 F=\prod_{\substack{2B<q\le75\,000\,000\\q\ {\rm prime},\ q\equiv1\bmod3}}q,
 \qquad K=A^2 F,\quad U=3^{70490349},\quad Z=UK,
 \qquad N=1+Z(Z+1)a^2/d.
\]
These are new integers at the same coordinates as the earlier grid.
F contains 2,190,730 primes and K has 54,371,861 bits. A segmented
odd sieve and an independent enumeration of primes congruent to
1 modulo 6 agreed on the count, the size, and
\(K\bmod1000000007=249542350\). Directed interval logarithms give
\[
 100000000.03986 < \log_{10}(Z^2/B^2)
 < \log_{10} N < \log_{10}(9Z^2)<100000010.62707 .
\]
The choice of m makes even the lower bound exceed 100 million digits.

* N is odd and equals 1 modulo \(UAF\). This excludes every prime
  through \(2B\) and every prime of F.
* A larger prime divisor q satisfies
  \(4dN=a^2(1+2Z)^2+3b^2\) with \(0<a,b<q\). Therefore \(-3\)
  is a square mod q and \(q\equiv1\bmod3\). This accounts for all
  remaining primes through 75 million.

The common exponent is \(E=A^2 Z(Z+1)/3\), as in the original family.
For any subset with product L, set \(X=2^E\bmod L\). The gcd of L
and \(X^2+X+1\) is exactly the product of prime labels. At a prime the
cubic reciprocity argument is unchanged because \(Za/d\) is odd,
\(3\mid Z/d\) and \(E/((N-1)/3)=d(A/a)^2\equiv1\bmod3\).
A contributing divisor q has \(U\mid q-1\). A proper split would give
\[
 N=(1+Uu)(1+Uv),\qquad
 u+v+Uuv=K a^2/d+U K^2a^2/d.
\]
Here \(U>4K^2+1\) with over 2,980,835 bits of margin. Thus
\(uv\le K^2a^2/d\) and \(u+v\le uv+1<U\). Equating coefficients
would give discriminant \(K^2(a^2/d)(a^2/d-4)<0\). The primality
certificate therefore works on this larger multiplier.

## An eight-byte result for up to two primes

Take \(h^2=-3\), \(R=5000000063\) prime with \(R=11\bmod12\).
In the field with coefficients modulo R and basis \(1,h\) put
\(\kappa=2Z+1\bmod R=998183422\). This is a square different from
0 and \(\pm1\). The original family also works, with \(\kappa=3478188542\).

Choose the sign of each b so \(t=a/b\bmod R\) is a square. Exactly
one sign works since \(-1\) is a nonsquare. Define
\[
 \pi=1+2Za/(a+bh),\qquad
 D=\gcd_{\mathbb Z[(1+h)/2]}\left(\prod\pi,\ X^2+X+1\right).
\]
Normalize D to 1 modulo 3. Every prime label contributes its chosen
factor and all other labels contribute units by the proof above.
The quadratic polynomial accommodates either orientation. Write the
residue of D as \(u+vh\) with least nonnegative coefficients.
Store \(u+R\min(v,R-v)\). This is below
\(R(R+1)/2=12500000317500002016<2^{64}\).

For zero, one or two hits, pad with \(t=0\) until there are two.
Each factor is \((\kappa t+h)/(t+h)\), including the padding factor 1.
Writing \(w=t_1t_2,\ s=t_1+t_2\), compute
\[
 x+yh=\frac{\kappa-1}{D-\kappa}
     =\frac{w-3+sh}{\kappa w+3},\qquad
 w=\frac{3(x+1)}{1-\kappa x},\quad s=y(\kappa w+3).
\]
Here \(-3/\kappa\) is a nonsquare, so \(\kappa w+3\ne0\).
Also \(1-\kappa x=3(1+\kappa)/(\kappa w+3)\).
Solve \(t^2-st+w=0\) and discard zero roots. Conjugating D negates
both roots, giving the same absolute coordinates.

If two coordinates gave the same t up to sign, R would divide
\(a_1 b_2\pm a_2 b_1\). This even integer has magnitude at most
\(4B^2/\sqrt3<2R\) by the norm bounds. It must vanish, which forces
identical coordinates because a and b are coprime. The decoder tries
at most 37,837 possible positive odd b values per root and verifies d.

The replay calculated the actual normalized gcd on small batches and
checked each result using independent FLINT primality decisions.
The extra-factor controls used products of split primes above twice
the larger prime of the pair. Both parameter choices also passed 713
planted cases apiece at full grid coordinates.

| Reduced controls | Zero hits | One hit | Two hits | Three hits |
|---|---:|---:|---:|---:|
| Original multiplier | 164 | 20 | 1 | 1 |
| Extra factor | 180 | 12 | 1 | 0 |

All 378 batches within the two-hit guarantee decoded correctly. The
one three-hit batch was rejected. Other larger batches may alias a
smaller answer, so every reported prime would require a direct check.
Computing D cheaply remains open.

## Independent sieve experiment

For \(q>2B,\ q=1\bmod3\), choose \(h_q^2=-3\bmod q\).
The norm equation gives a line
\(b=(1+2Z)h_q a/3\bmod q\) allowing both signs of b. A zero slope
has no solutions in the label range. The integer enumeration starts
with a basis of determinant q, shortens it using the norm
\(a^2+3b^2\), and visits odd points inside \(a^2+3b^2\le4B^2\).
For basis vectors u,v and point \(\ell u+kv\), set
\(f=u\cdot u,\ g=u\cdot v\) with weight 3 on the second coordinate.
Then the exact scan interval is
\[
 (f\ell+gk)^2\le4B^2 f-3q^2k^2 .
\]
The determinant is odd, so the two odd-coordinate conditions fix
both coefficient parities. One point of each opposite pair suffices.
A bit table of the 5,308,911 allowed norms d filters the results.

To validate the enumerator I first used the original grid for
\(131072<q\le262144\). The independent calculation represented
each small prime as \(x^2+3y^2\), combined pairs via the ratios
\((x-yh_q)/(x+yh_q)\) and matched the two orientations of
\(-(Z+1)/Z\). Both methods found 1,207,265 divisibilities at the
same 1,173,744 distinct coordinates. The sorted coordinate hashes
agreed. This leaves 20,061,900 candidates on the original grid.

On the new grid I held out \(75\,000\,000<q\le76\,000\,000\).
The scan used 27,715 lines, giving 15,441 divisibilities at
15,436 distinct coordinates. An independent calculation raised 3
once modulo the product of the observed trial primes and checked
each original \(1+Z(Z+1)a^2/d\) modulo its reported divisor.
The generic model predicted 15,550.48 exclusions. This comparison
checks a short interval of small divisors. The true prime count
remains unknown.

## Costs and uncertainty

For comparison, use the independent heuristic
\(p=1/(\log N\prod_{q\le T}(1-1/q))\) at the built-in cutoff T.
The 75-million construction gives a nominal rate of
\(1.4026144\cdot10^{-7}\) per candidate. The corresponding figures
use the initial grid before the holdout.

| Quantity | Original grid | New grid |
|---|---:|---:|
| Built-in cutoff | 131,072 | 75,000,000 |
| Individual tests for 50% discovery odds | 7,603,006 | 4,941,823 |
| Seconds per individual test in one year | 4.15 | 6.38 |
| Model probability of at least one hit on all labels | 85.57% | 94.91% |

The count of modeled tests drops by 35.0%. This model assumes the
unexamined prime divisors behave generically and outcomes are
independent despite a common Z. The estimates have no calibration at
prize size. The 94.91% figure prices testing the entire grid.

For the eight-byte locator the favorable event is exactly one or
two hits. The [independent-model bound](grid_eisenstein_bias.md#what-changes-in-the-odds-model)
first reaches 50% at 5,628,696 candidates. It is 58.69% at
10,082,697 and 37.71% for the full grid because three or more hits
fall outside the guarantee.

The [shared-factor bound](grid_eisenstein_monomial.md) depends on
the coordinate ellipse and smallest divisor and still applies.
For the 5,628,696-label calculation the smallest common multiple needs
over **233 TB** per dense residue. Even writing one residue per
multiplication in an ordinary chain for E at 320 GB/s would require
over **7,689 years**. A full shared test using this method exceeds
the one-year budget even with all arithmetic free. This bound applies
to explicit dense residues. Direct individual tests would follow a
different execution plan.

## Reproduction

Use Python 3.12 with the cached packages below and a C++17 compiler.
The scripts build the enumerator in a temporary directory. Run each
from this lab directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_wheel.py
~~~

Use the same command with `grid_eisenstein_fold.py` for the reduced
proof checks and the original decoder, `grid_eisenstein_slopes.py`
for the original sieve, and `grid_eisenstein_angles.py` for its
independent check.
