# A lower approximation for an exact blank record

For a fixed [early record](prime_norm_window_sampler_forecast.md)
through \(2^{32}\), let \(U\) be a normalized upper square for
all the required misses. Then \(U\) times one minus the number
of violated exclusions gives a lower bound. At 500,000 extra
bits the mean gap between the two bounds, divided by the blank
probability, is below \(2^{-48.92}\) with a sharp spectral
cutoff. Tapering near the cutoff reduces it below \(2^{-58.81}\).
The same cutoff controls both bounds on the actual interval.
The lower bound requires a correction to the endpoint term.

## Identity on the independent reference law

Fix the forced hit residues. On the remaining primes let \(X_p\)
indicate a violation of the prescribed misses, with probability
\(r_p=d_p/p<1\) for \(d_p\) excluded residues. Write
\[
 H=\prod_p(1-X_p),\quad \alpha=\prod_p(1-r_p),\quad
 t_p=\log_2p,\quad t_0\le t_p\le z.
\]
Use independent Bernoulli variables \(B_p\) of rates \(r_p\)
for indexing the **squared coefficient weights**. Put
\(Z=\sum t_p B_p,\ h=EZ,\ Z_{-p}=Z-t_pB_p\). For a real
profile \(a(w)\) vanishing above \(L\) and \(A=E a(Z)>0\) take
\[
 R=\sum_S a\left(\sum_{p\in S}t_p\right)
              \prod_{p\in S}\frac{r_p-X_p}{1-r_p},\qquad
 U=(\alpha R/A)^2,\qquad U_-=(1-\sum_p X_p)U .
\]
On a blank, \(R=A/\alpha\). Elsewhere \(U_-\le0\), so
\(U_-\le H\le U\) pointwise. By orthogonality,
\[
 g=\frac{EU}{\alpha}=\frac{E a(Z)^2}{A^2}.
\]
When \(X_p=1\), the centered factor at \(p\) is exactly \(-1\).
Pairing subsets with and without \(p\) leaves the same expansion
on all other coordinates with coefficient \(a(w)-a(w+t_p)\).
Thus the exact relative gap is
\[
 b=\frac{E(U-U_-)}{\alpha}
   =\frac{\sum_p r_p(1-r_p)
      E[(a(Z_{-p})-a(Z_{-p}+t_p))^2]}{A^2}.                 \tag{1}
\]
The relative \(L^1\) errors of the upper and lower sides are
\(g-1\) and \(b-g+1\), respectively. Both lie in \([0,b]\).
The reference law here tests the **fixed exclusions**. Its
independence follows from the product model before conditioning
on those misses.

## Sharp cutoff and a taper

Let \(L\ge h+e\) with \(e>0\), and \(V\ge\sum r_p t_p^2>0\).
Use
\[
 s=\frac{\ln(1+ez/V)}z,\qquad
 \delta=\exp\{(V/z^2)(e^{sz}-1-sz)-se\}.
\]
Indeed \(E\exp(s(Z-h))\le\exp\{(V/z^2)(e^{sz}-1-sz)\}\)
by expanding the exponential at each coordinate. In particular
\(E\exp(s(Z-L))\le\delta\).

For the sharp cutoff \(a(w)=[w\le L]\), the sum in (1) equals
\[
 \sum_p r_p(1-r_p)\Pr(L-t_p<Z_{-p}\le L)
       =\operatorname{Cov}\left(\sum B_p,[Z>L]\right).
\]
Every summand is nonnegative. Multiplying each by \(t_p\)
gives the corresponding covariance with \(Z\), which bounds
the sum from above after division by \(t_0\). For \(se\ge1\)
the function \(u e^{-su}\) decreases above \(e\). Consequently
\(E[(Z-h)[Z>L]]\le e\delta\), and
\[
                 b\le (e/t_0)\delta/(1-\delta)^2 .
\]

For a smaller gap at the same support take
\[
             a(w)=[1-\exp(s(w-L)/2)]_+ .
\]
Then \(E(1-a(Z))^2\le\delta\), so \(A\ge1-\sqrt\delta\)
and \(g-1\le\delta/(1-\sqrt\delta)^2\). The squared
difference in (1) is bounded by
\(e^{s(Z_{-p}-L)}(e^{s t_p/2}-1)^2\) pointwise. Apply
the exponential moment bound, then the chord of
\(e^{s t/2}-1\) from zero to \(z\), to get
\[
 b\le \frac{Q\delta}{(1-\sqrt\delta)^2},\qquad
 Q=\frac{V}{z^2}(e^{s z/2}-1)^2\le\frac{e^2}{4V}.          \tag{2}
\]
For a particular record, replacing the moment bound by its
exact product in (1) can improve these estimates.

## Actual progression and additional denominator cost

Use one wrap and window cell of \(J\) points before the forced
assignments of product \(D\), with the step a unit on the
remaining primes. Include any later squared amplitude \(T\)
of coefficient norm squared one on disjoint prime support
coprime to the forced step, with denominators up to \(2^R\).
For the unweighted case, take \(T=1\), \(R=0\).
Set \(E_*=2^{2(L+R)}(1+2(L+R)\ln2)\). The following bound is
on the unnormalized sum over the actual forced progression.
\[
 \left|\sum_{\rm forced} H T-\frac{J\alpha}D\right|
 \le \frac{J\alpha}D\, b+
            \alpha(1+E_*)\left(g+2^z b\right).              \tag{3}
\]
For \(UT\), the [two-sided spacing estimate](prime_norm_window_sampler.md)
uses all frequencies through \(2^{L+R}\) and squared norm
\(\alpha g\). Rounding the length \(J/D\) adds at most one.
For each \(X_p UT\) restrict to its \(d_p\) excluded residues
separately. Each gives a progression of length \(J/(Dp)\)
within one. Its amplitude is the difference expansion used
in (1), with no \(p\)-coordinate left. The reduced frequencies
therefore still fit through \(2^{L+R}\) and remain separated.
Putting \(b_p=E[X_pU]/\alpha\), the restricted squared norm
on each of the \(d_p\) classes is \(\alpha b_p/r_p\) for
\(r_p>0\). The main terms sum to \(J\alpha b_p/D\) and the
endpoint costs to at most \(p\alpha b_p(1+E_*)\). Sum over
\(p\), then use \(0\le g-1\le b\) to obtain (3).

Thus each additional violation contributes in proportion to
its actual spectral difference. At \(b\le2^{-z}\) the endpoint
multiplier \(g+2^z b\) is at most \(2+b\). To combine disjoint
retained records, factor \(\alpha/D\) from (3) and sum with
those record weights as in the [rank comparison](prime_norm_window_sampler_rankproxy.md).
For a given record the endpoint allowance relative to the main
term is \(D(1+E_*)(g+2^z b)/J\). Short intervals can make this
large. A conditional ratio on a single rare record requires
an adequate denominator lower bound. Discarded records need
their own probability charge.

## Bounds and checks

Use \(t_0=24\) and the [third-band variance
bound](prime_norm_window_sampler_thirdshare.md)
\(V=2845000000\) through \(2^{32}\). If a further 100,000
distinct roots per prime can be excluded through \(2^{40}\),
add \(40\cdot8.11\cdot100000\) to \(V\) and set \(z=40\).
Entries are lower bounds on \(-\log_2 b\). The
[interval replay](prime_norm_window_sampler_blankside.py)
charges the actual relative normalization.

| Last exponent | Extra \(e\) | Sharp cutoff | Taper |
| ---: | ---: | ---: | ---: |
| 32 | 300,000 | 9.18 | 19.81 |
| 32 | 400,000 | 26.48 | 36.69 |
| 32 | 500,000 | 48.92 | 58.81 |
| 32 | 700,000 | 109.08 | 118.49 |
| 32 | 900,000 | 189.49 | 198.53 |
| 32 | 1,200,000 | 347.86 | 356.50 |
| 40 | 500,000 | 48.18 | 58.09 |
| 40 | 700,000 | 107.60 | 117.03 |
| 40 | 900,000 | 187.02 | 196.08 |

The exact controls used independent symbol sizes 5, 7 and 11,
a forced progression modulo 3 and a disjoint late square
modulo 13. They checked 208 pointwise inequalities for sharp
and rationally tapered profiles and 156 interval comparisons.
The upper square alone was positive away from the desired
event in 154 controls. One low-priority run used .14 CPU
seconds, .18 elapsed and 27,885,568 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_sampler_blankside.py
~~~
