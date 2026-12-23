# Substituting the center of the diffusion walk

The unreduced checks at the true center require an expensive
power. The following shortcut evaluates mirror checks at a
substitute on all \(2^{26}\) labels with small integers. One
choice of substitute makes **every label fail** by radius 18.
Another choice makes **every label pass** through radius 18.
A known composite passed through radius 34. The
[neural ranking test](proth_cm58wrapdenoise.md) measures whether
the individual discrepancies still predict primes.

Direct trial division found **20,848 further composites**.
There are now **12,775,884 unresolved** and **54,332,980 verified
composites**. Only direct factors contributed to these totals.
[Replay and updated mask](proth_cm58wrapcenter.py) ·
[Noisy index experiment](proth_cm58wraphint.md)

## The two centers

Write \(M=332192807,\ u=(M-1)/2,\ s=3073+6i,\ S=2^u s\),
\(n=1+58S^2=1+29s^2 2^M\). Let \(T=\lfloor n/3\rfloor\).
The [walk overlap](proth_cm58wrapenergy.md) is
\[
 U(a)=\#\{x:1\le x\le T,\ \operatorname{dist}(ax,n\mathbb Z)\le T\}.
\]
For units modulo \(n\) the value is invariant under sign and inversion.
For the true center \(a=3^{(n-1)/4}\bmod n\), the condition
\(a^2=-1\bmod n\) is equivalent to primality by the base-three Proth
test on this family. Every square root of minus one satisfies both
\[
             U(a)\equiv0\pmod 2,\qquad U(a3^j)=U(a3^{-j}).
\]
Indeed multiplication by the root pairs the nonzero classes modulo
sign in a fixed-point-free involution. Both checks can therefore
pass on a composite with such a root. The true power matters.
An independent [sparse representation bound](proth_cm58wrapsparse.md)
rules out constructing a root from a ratio using at most 17
shift positions and signed 64-bit coefficients per position.

Take any split \(n=1+XY\), \(X,Y>0\), \(X\equiv Y\ne0\bmod3\).
Use the substitute \(a=X\). Since \(XY=-1\bmod n\), switching
the sign of \(j\) exchanges \(X,Y\). Define
\(W_j(X,Y)=9U(X3^j)-2n\), and let \(\chi\) be the nontrivial
character modulo three. At zero,
\[
                  W_0=\chi(X)(X+Y)-6 .
\]
For \(X=3b+\delta,\ Y=3c+\delta,\ \delta=1,2\), count
\(|Yx-qn|\le T\) with \(1\le x\le T\). The possible \(q\) range
from 0 to \(c\). For positive \(q\) write \(x=qX+z\), obtaining
\(-b\le z\le b\). At zero use \(1\le z\le b\). Thus \(U(X)=
b+c(2b+1)\), even when both \(X,Y\) are even.

## Computing signed lags without forming the candidate

For \(j>0\), put \(A=3^j\). Then \(W_j\) depends **only** on
\(X,Y\bmod 3A\). To prove this, subtract from the \(T\) possible
starts those mapping to the middle third. The excluded intervals
have endpoints \(n\ell/(3XA)\) at successive \(\ell\) congruent
to 1 and 2 modulo three. None of these endpoints is integral
because \(n\) is coprime to \(3XA\). This gives
\[
 U(XA)=T+\sum_{1\le\ell<XA}\chi(\ell)
                         \left\lfloor\frac{n\ell}{3XA}\right\rfloor .
\]
For each nonzero weight let \(r_\ell=[-Y\ell]_{3A}\) be the
positive remainder. The floor is
\[
 \frac{Y\ell}{3A}-1+\frac{r_\ell}{3A}+[\ell\ge Xr_\ell].
\]
Using \(\sum\chi(\ell)=0,\ \sum\chi(\ell)\ell=-XA/3\) gives
\[
 \frac{W_j+5}{9}=\sum_\ell \chi(\ell)
                 \left(\frac{r_\ell}{3A}+[\ell\ge Xr_\ell]\right).
\]
This expression is periodic in \(Y\). Increasing \(X\) by \(3A\)
adds \(A\) occurrences of each admissible remainder \(r\), and
changes its count satisfying the inequality by \(\max(A-r,0)\).
The weight is \(-\chi(Y)\chi(r)\). The total change vanishes since
\(\sum_{r=1}^{3A-1}\chi(r)(r/3+\max(A-r,0))=-A/3+A/3=0\).

Thus one can replace both factors by their small remainders
and evaluate the two Euclidean floor sums on that small modulus.
This is exact for the centered quantity \(W_j\) at nonzero lags.
The experiment checked 7,200 direct small comparisons. A second
calculation checked 3,168 literal overlaps and 2,432 signed
floor sums on larger lifts of the same remainders.

## Opposite outcomes on identical integers

For \(X=58S,Y=S\), start at \(S\equiv2\bmod3\), extend each
passing residue by one ternary digit and retain it if the next
pair agrees. Each residue at depth \(j\) gives one progression
of indices modulo \(3^j\). The real pool has these counts.

| Radius | Passing classes | All passing labels | Passing unresolved |
|---:|---:|---:|---:|
| 1 | 2 | 44,739,243 | 8,518,138 |
| 4 | 4 | 3,314,018 | 630,563 |
| 8 | 4 | 40,913 | 7,862 |
| 12 | 4 | 507 | 102 |
| 16 | 4 | 5 | 2 |
| 17 | 4 | 2 | 2 |
| 18 | 4 | 0 | 0 |

At lag 18 the last two indices 16,048,647 and 24,259,949 have
discrepancy pairs \((-25,20)\) and \((-28,17)\).

Now use \(X=58s2^{u+t},Y=s2^{u-t}\). The condition
\(58\cdot4^t=1\bmod3^{r+1}\) makes \(X,Y\) equal modulo
\(3^{r+1}\), forcing all pairs through \(r\) to agree. The order
of 4 is \(3^r\) by lifting the exponent. At \(r=18\) the
least absolute solution is \(t=126913211\), which leaves both
factors even. At 19 it is \(514333700>u\). For the admissible
split the parity condition also passes. Yet \(X^2+1=X(X-Y)\bmod n\)
is nonzero since \(X\ne Y\) and both lie strictly between 0 and \(n\).
A literal replay checked 30 such false passes on smaller cases.

An even deeper false pass occurs at index 44,999,296,
\(s=269998849\). Take \(t=-1715272,\ X=58s^2 2^{u+t},\
Y=2^{u-t}\). Then \(v_3(X-Y)=34\). Lag 34 still gives
\((-13,-13)\) and lag 35 gives \((14,95)\).
The verified prime divisor \(13923083\) of \(n\) sees the
substitute as 885419 and the true power as 1307122, distinct
even up to sign. The factor already belonged to the earlier sieve.

## Reduced controls

Each row uses 4,096 indices and a sieve through 257. The second
block starts at 72,233. The direct Proth and FLINT classifications
agreed. Complete factorizations were supplied to the root checks.

| \(u\) | Primes | Composites | Prime passes at raw radius 4 | Composite passes | Composites with a root of −1 |
|---:|---:|---:|---:|---:|---:|
| 18 | 537 | 2,037 | 22 | 107 | 735 |
| 23 | 377 | 2,205 | 18 | 116 | 748 |

The first index at \(u=18\) gives prime 37638556396501860353
which already fails the raw check at lag one. All 914 primes and
1,483 composites with roots passed at their supplied roots.
For a prime, Gaussian reduction from the root yields
\(n=A^2+B^2\) with \(A\) odd and \(B\) even. Quartic reciprocity
orients the root as \(\epsilon A/B\bmod n\), where
\(\epsilon=\pm1\equiv AB\bmod3\). Indeed choose the primary
associate with odd real part. The quartic symbols of 3 and −3
agree since \(n\equiv1\bmod8\). Reciprocity gives
\((3/(A+iB))_4=((A+iB)/(-3))_4=(A+iB)^2=-\epsilon i\bmod3\),
and \(i=-A/B\bmod(A+iB)\). The oriented values matched the true
power on the reduced primes.

For each prime divisor \(q\), the successive requirements were
\(q\equiv1\bmod4\), 58 a fourth power, \(q\equiv1\bmod8\),
and every prime divisor of \(s\) a square modulo \(q\).
Given a root \(i\) of minus one modulo \(q\), \(i/S\) is a
square root of 58. Its quadratic character is
\((2/q)^{u+1}(s/q)\), since \((i/q)=(2/q)\).
A prime label satisfies every condition by reciprocity, as it is
one modulo 8 and every prime divisor of \(s\). Composite counts
after successive conditions were 735, 335, 163, 88 at \(u=18\),
and 748, 328, 136, 71 at \(u=23\). The diagnostic needs the local
divisors.

## Sieve and estimate

Extend the [previous interval](proth_cm58wrapcollision.md) with
\(2^{26}+2^{21}<q<2^{26}+2^{22}\). Of 116,108 primes,
58,096 admitted the required square roots. There were 111,095
raw incidences, 20,863 incidences on previously unresolved labels
and 20,848 distinct fresh exclusions. Recheck every fresh pair
using \(1+29s^2 2^M=0\bmod q\). The four local counts on those
pairs were 10,392, 5,273, 2,652 and 1,211. An independent sieve
using the inverse coefficient matched the byte-mask SHA-256.

~~~text
f65fc82332cd8e0c6711c31e85eb819912f49bcb0e1e65bb908afdfa2555d084
~~~

Under the equal independent probability model with
\(p=1.78825/12775884\), the direct-test count for 50% is
\(\lceil\log(1/2)/\log(1-p)\rceil=4,952,086\), down 8,081
from 4,960,167. The assumed 2,300,000 seconds per T4 test,
one verification and 1,000 setup seconds give 361,168 T4-years.
At mean 1.5 the estimate is 5,903,712 trials and 430,573
T4-years. This family has a separate baseline from Mersenne
search. The first [smooth cutoffs](proth_cm58wraplcm.md) at
the two means are 71,363 and 169,733.

The final replay used 10.07 internal CPU seconds and 279.1 MB
peak resident memory on one low-priority thread. Independent runs
and pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcenter.py
~~~
