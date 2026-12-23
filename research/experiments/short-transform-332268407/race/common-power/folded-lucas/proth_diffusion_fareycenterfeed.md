# Supplying centers from reciprocal and Fermat estimates

For the [large-divisor window search](proth_diffusion_fareyjump.md)
the whole quadratic interval admits a single test of centers near
rational multiples of the square root. One certified real quadratic
approximation excludes every large endpoint for all 67,108,864
labels at the radii below. This includes the lattice radius
\(2^{55\,365\,470}\) with a wide margin.

| Maximum numerator and denominator | Window radius \(X\) | Witness denominator bits |
|---:|---:|---:|
| \(1\) | \(2^{83\,048\,169}\) | 56 |
| \(2^{64}\) | \(2^{83\,048\,041}\) | 188 |
| \(2^{1024}\) | \(2^{83\,046\,121}\) | 2,108 |
| \(2^{16\,384}\) | \(2^{83\,015\,401}\) | 32,827 |

A separate way to generate centers directly from upper convergents
gave five factors on exploratory small inputs and zero on 2,292
disjoint screened Proth inputs. An exact calculation on the
prize-size pool rejected the first upper integer row, even with
the window radius restriction removed. [Replay](proth_diffusion_fareycenterfeed.py)

## An integer close to a shared irrational

Set
\[
 \alpha=2^u\sqrt{58},\qquad s_i=3073+6i,\quad 0\le i<2^{26},
 \qquad n_i=1+\alpha^2s_i^2 .
\]
Use \(u=166\,096\,403\) at prize size. Write \(s=s_i,\ n=n_i\).
In any row of the table take \(1\le a,b\le2^H\) for the stated
height exponent \(H\), with \(X=2^{83\,048\,169-2H}\).
Allow **any** integer center \(C\) satisfying
\[
          |C-(a/b)\sqrt n|\le X .
\]
A shift by a multiple of \(n\) or sign reversal preserves the
large-gcd search. The center and the rational multiplier may
be chosen separately for each label. The claim is that no
endpoint \(E\in C+[-X,X]\) has a divisor \(g\mid n\) with
\(g\ge\sqrt n\) and \(g\mid E\).

Suppose such an endpoint exists. Put \(q=n/g,\ t=E/g,\ Y=2X\).
The endpoint is positive since \(\sqrt n>2^{166\,096\,417}\).
Also \(bt\le a+bY/\sqrt n<a+1\), so \(bt\le a\).
The integer \(D=(bt)^2g+a^2 q\) satisfies the exact identity
\[
 D-2abt\sqrt n=\frac{(bE-a\sqrt n)^2}{g}.
\]
There is no requirement that \(E\) divide \(a^2n\).
With \(h=2abts\) this gives
\[
 1\le h<2^{2H+31},\qquad
 0<D-h\alpha
 \le \frac{b^2Y^2+2abt}{\sqrt n}
 <2^{-2H-76}.
\]
The second term uses
\(\sqrt n-\alpha s=1/(\sqrt n+\alpha s)\).
The bounds also cover any choice of \(a,b\) sharing factors with
\(n\).

**Reciprocal centers.** For example, for any two labels \(i,j\)
take \(1\le a,b\le2^h,\ |c|\le2^h\), where \(h+29\le H\).
Rounding \(a n_i/(b\sqrt{n_j}+c)\) to an integer gives a
center within \(X\) of \((a s_i)/(b s_j)\cdot\sqrt{n_i}\).
Indeed
\[
 |\sqrt{n_j}-(s_j/s_i)\sqrt{n_i}|<
 (1+2^{29})/\min_k\sqrt{n_k}.
\]
The unperturbed denominator \(b(s_j/s_i)\sqrt{n_i}\)
is at least \(b\sqrt{n_i}/2^{29}\). Its perturbation has
magnitude below \(2^{h+1}\), less than half the denominator.
Thus the change of the reciprocal expression is below
\(2^{2h+60}\), negligible at the displayed radii even after
rounding. This covers using a nearby label's square root or a
slightly shifted integer approximation to it. The reciprocals
here use real division.

## The prize-size certificate

Let \(G=65\,800,\ B=2^G\). Compute the single integer square
root \(\lfloor 2^{u+G}\sqrt{58}\rfloor\) with remainder, retaining
its low \(G\) bits \(f\). Thus the fractional part of \(\alpha\)
is in \([f/B,(f+1)/B)\).
For each height put \(K=2^{2H+31},\ Q=2^{2H+60}\).
Find a rational \(p/v\) approximating \(f/B\) with denominator
at most \(Q\). The replay checks
\[
 \gcd(p,v)=1,\qquad K<v\le Q,\qquad
       2K\big(|vf-Bp|+v\big)<B.
\]
For every \(1\le h\le K\), the distance from \(hp/v\) to
the nearest integer is at least \(1/v\). The error in replacing
\(h\{\alpha\}\) by that rational is less than \(1/(2v)\).
Thus \(\|h\alpha\|_{\mathbf R/\mathbf Z}>1/(2Q)=2^{-2H-61}\),
contradicting the endpoint inequality. Only these checked
integer inequalities are needed from the approximation routine.

SHA-256 of \(f\) in 8,225 big-endian bytes

~~~text
3da83ac9e2f40ac3a346e9d271487e40ee2aa8f89b6b1d05a59cdf5ad32abcc2
~~~

## Recovering a factor when the approximation exists

The identity also gives a constructive search on other inputs.
Whenever \(0<D-h\alpha<1/(2h)\), the reduced fraction
\(l/r=D/h\) must be an upper continued-fraction convergent
of \(\alpha\), by Legendre's criterion. At such a row seek
\[
  e^2=\delta s^2-r^2,\qquad \delta=l^2-58\cdot4^u r^2.
\]
Indeed, with \(m=\gcd(D,h)\),
\[
 (ls)^2-nr^2=\left(\frac{s((bt)^2g-a^2q)}{m}\right)^2.
\]
A rational square that is an integer has an integer square root.
The two endpoints of this new window satisfy
\((ls-e)(ls+e)=nr^2\), so check both gcds directly.

If \(g=\gcd(n,E)\) and \(a,b\) are units modulo \(n\), the
original \(g\) is one of the gcds. We have \(\gcd(t,q)=1\),
and \(\gcd(m,n)=1\) since a common prime would divide \(t\)
and hence could not divide \(D\equiv a^2q\) at that prime.
The two new endpoints are \(2s(bt)^2g/m\) and \(2sa^2q/m\).
The first has gcd \(g\) with \(n\). The algebraic recovery
from \(D/h\) holds even when the convergent condition fails.
The algorithm can also try upper rows without reference to an
input \(a,b,t\), permitting endpoints outside the small windows.

## How many labels a row can reach

For every upper rational \(l/r>\alpha\) with
\(r\le2^{32\,799}\), the largest certificate gives
\(l-r\alpha>2^{-32\,829}\). Consequently
\(\delta=(l-r\alpha)(l+r\alpha)>2^{166\,063\,574}\).
An exact square would require
\[
 0<\sqrt\delta-e/s
      =\frac{r^2}{s^2(\sqrt\delta+e/s)}
       <2^{-82\,966\,189}.
\]
Two different labels would give different rational numbers
since \(e/s=\sqrt{\delta-r^2/s^2}\) is strictly increasing.
Their spacing exceeds \(2^{-58}\), so each row can reach at
most one label. In particular the row can be tested using a
single rational approximation to \(\sqrt\delta\) through
denominator \(2^{29}-1\). If a reduced candidate is \(p/v=e/s\),
then \((s/v)^2(\delta v^2-p^2)=r^2\) determines the multiplier.

Upper continued-fraction denominators increase by at least a
factor of two from each upper row to the next. Through the
stated bound there are therefore at most 32,800 such rows,
covering at most 0.237% of the [13,894,041 unresolved labels](proth_diffusion_fareyjumprows.md)
even if every row factors a different survivor. This is a
bound on the shared upper-convergent test. Arbitrary upper
rationals need their own generation and coverage analysis.

**Actual first upper integer.** Put \(l=\lceil\alpha\rceil,\ r=1\).
Reuse the first square root and remainder to form \(\delta\).
The first 160 fractional bits of \(\sqrt\delta\), as an integer,
are \(774522586626675197945214862879324593492659222727\).
The closest approximation to this truncated fraction with
denominator below \(2^{29}\) is \(51\,298\,627/96\,799\,020\).
The difference is about \(4.56105\cdot10^{-18}\) and exceeds
\(2^{-100}\) by exact comparison. The truncation error is
less than \(2^{-160}\), so no label can give a square.
This calculation crosses the entire raw pool in one row.

## Reduced checks and cost

The first check evaluated \(a,b\le8,\ b\le a\) coprime to each
other and both units, using \(u=2,\ldots,7\) and
\(s=1,7,\ldots,181\). For 4,092 rounded-down centers it scanned
1,138,808 offsets through \(\lfloor n^{1/4}\rfloor\). All
13 large-gcd hits recovered their gcd via the new endpoints.
None met either the smaller comparison radius
\(2^{\max(0,\lfloor(\operatorname{bitlength}(n)-10)/6\rfloor)}\)
or the stated sufficient Legendre inequality.

For \(u=1,\ldots,25,\ s=1,7,\ldots,19999\), upper convergents
through \(r=2^{24}\) gave 191 rows and 636,794 square tests.
Five supplied proper factors. For example at \(u=7,\ s=3793\),
\(l=975,\ r=1\), the square root is \(71\,264\), giving
factor \(3\,769\,439\) of \(13\,671\,419\,772\,929\).
These exploratory inputs include exponents outside the Proth
regime. Running the feed including row generation took
0.080705 CPU seconds.

A separate test used the first 1,024 labels at each of
\(u=26,28,30,32\), after trial division through 512. On exactly
those labels compare the same upper-convergent cap with trial
division through 4,096 and an independent base-three Proth
test. The 17,170 square checks gave zero factors.

| \(u\) | Screened | Upper rows | Sieve hits | Primes | Feed ms | Sieve ms | Proth ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 571 | 8 | 153 | 113 | 0.707 | 1.397 | 3.548 |
| 28 | 583 | 6 | 151 | 91 | 0.436 | 1.398 | 3.925 |
| 30 | 564 | 8 | 146 | 94 | 0.616 | 1.494 | 5.695 |
| 32 | 574 | 8 | 141 | 106 | 0.639 | 1.530 | 5.250 |

The common initial label construction and screen used 3.635 ms
in total, excluding prime-list setup. Timings include row generation
for each exponent. The full-size radical used 2.421133 CPU seconds,
the upper integer row 1.139242 and the four certificates 0.292298.
The complete single-thread low-priority M4 replay took 4.073181
internal CPU seconds, 4.53 elapsed, 4.14 user, 0.13 system and
554,254,336 peak resident bytes. The initial radical-only experiment
took 2.268965 CPU seconds plus 0.250079 for the certificates.
Other exploratory and development checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycenterfeed.py
~~~
