# Local factors on affine paths through the shifted grid

Set \(p=110564921,\ s=111062969,\ j=p+(s-1)/2\),
\(P=2^p-1,\ J=2^j\). For
\[
              N(a,v)=2^s P^2 a^2-(1+Jv)^2
\]
use the trial cutoff \(Z=1073676289\) of the
[extended screen](grid_record_extension.md). The [fixed strip](grid_record_strip.py)
has \(a=A=26442399\) and \(|v|\le37395199\).

* On this strip every arithmetic progression in \(v\) with at least
  two positions has exactly the same root count at each prime above
  \(Z\) as the whole strip.
* Relative to the original path varying \(a\) at \(v=0\), the
  remaining local factor multiplier for this strip is between
  \(1-7.5\cdot10^{-8}\) and \(1\), inclusive.
* Even allowing both coordinates to vary affinely anywhere in the
  grid bounds the remaining local multiplier by **1.0098**.

These are bounds on ratios of local factors. Actual prime counts on
the finite paths remain open. [Replay](grid_record_affine.py)

## What is being compared

For a polynomial path let \(\rho(q)\) be the number of parameter
residues modulo \(q\) making \(N=0\bmod q\). Its local survival
fraction is \(1-\rho(q)/q\). The comparison after trial division
uses the product over \(q>Z\) of these fractions divided by the
corresponding fractions on the baseline \(v=0\), varying \(a\).
Restricting the baseline to \(a=3\bmod6\) leaves the same counts
at these primes. For any path with surviving residues, conditioning
on passed residues at smaller primes preserves each larger-prime
fraction over a full joint period by the Chinese remainder theorem.
In each comparison only finitely many factors differ from one.

On the fixed strip, \(v=v_0+h\ell\) has \(0<|h|\le74790398<Z\).
Thus \(\ell\mapsto v\) permutes the entire residue field for every
\(q>Z\). For \(q\nmid P\) above \(Z\), both the strip and the
baseline have two roots when \(q=\pm1\bmod8\) and zero otherwise,
since \(s\) is odd and \(A<Z\). At \(q\mid P\) the strip has
one root and the baseline has none. The ratio is therefore
\[
                   \prod_{q\mid P,\ q>Z}(1-1/q).
\]
The exponent \(p\) is prime, so every prime divisor of \(P\) is
\(1\bmod 2p\) by the order of two. There are fewer than \(2^{22}\)
such primes above \(Z\) since their product is below \(2^p\).
The reciprocal sum is at most \((1+22\log 2)/(2p)<7.5\cdot10^{-8}\)
by ordering the primes. This also bounds the deficit of the product
from one.

Before screening, the complete fixed strip has two additional
losses relative to \(a=3\bmod6,\ v=0\). Both factors of
\(A=3\cdot8814133\) are nonsplit and neither divides \(P\).
They each give one root in \(v\) and none on that baseline.
Thus the full ratio is
\((5876088/8814133)\prod_{q\mid P}(1-1/q)\).

## Allowing both coordinates to move

Consider integer \(a=a_0+u\ell,\ v=v_0+w\ell\), with at least
two distinct positions satisfying
\(1\le a\le536838145,\ |v|\le\lfloor\sqrt2\,a\rfloor\).
Choose one such position as the origin. Then
\(|u|<2^{29}\) and \(|w|<2^{31}\). Put
\[
 T=u(1+Jv_0)-a_0Jw,\qquad F=u^2P^2-2^{2p-1}w^2 .
\]
The leading coefficient is \(2^sF\), and the discriminant is
\(4\cdot2^sP^2T^2\). We have \(T\ne0\), since \(J\mid u\)
would force \(u=0\), then \(w=0\) if \(T=0\). Also \(F\ne0\)
because \(2^{2p-1}\) is nonsquare. Direct size bounds give
\[
                  |TF|<2^{j+2p+125}.
\]

Only split primes \(q=\pm1\bmod8\) with \(q\nmid P\) can improve
on the baseline. At such a prime the polynomial is a product
of two affine linear factors modulo \(q\). Outside \(q\mid TF\)
the roots are distinct. Losing both roots requires both factors
to be nonzero constants, hence \(q\mid u,w\) and \(q^2\mid F\).
This can happen at most once above \(Z\), because \(|u|<Z\)
and \(|w|<Z^2\). A path having a fixed prime divisor above \(Z\)
already has zero multiplier.

Each lost root raises the natural logarithm of the multiplier
by at most \(1/(q-2)\), using \(\log(1+x)\le x\).
There are fewer than \(12,910,000\) losses counted with multiplicity,
since their primes divide \(TF\) with at least these multiplicities
and \(\log_2 Z>29.999\). For \(C=\lfloor3Z/2\rfloor\), charging
each loss at \(1/(C-2)\) and allowing the excess for smaller primes
gives the upper bound
\[
 \frac{12910000}{C-2}+\frac1{Z-2}
 +\sum_{\substack{Z<q\le C\\q\ {\rm prime},\ q=\pm1\bmod8}}
         \left(\frac1{q-2}-\frac1{C-2}\right).
\]
The middle term covers the possible double loss. There are
12,776,424 primes in this sum. The replay uses a segmented sieve
in the two residue classes and rounds every reciprocal up using
the first possible integer in its block of \(2^{18}\) positions.
The resulting rational upper bound is below
\(0.009747<0.0098-0.0098^2/2\le\log(1.0098)\).
It also independently enumerates all parameter residues for 276
combinations of small prime and path with the grid's actual exponents.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_affine.py
~~~
