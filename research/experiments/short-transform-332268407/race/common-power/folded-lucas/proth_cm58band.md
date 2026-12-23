# How much noise can the missing large primes contribute?

Take the [diffusion sum](proth_cm58squareheat.md) at a fixed
prize-size \(T=\sqrt{3n}\), assuming \(n=1+58S^2\) is prime.
There is a set of \(2^{150}\) primes in \([T,2T]\) with the
following property. Preserve the exact character \(\chi\) at
**every other prime**, assign independent fair signs on this
set, and extend completely multiplicatively to \(f\). One can
also condition on any 256 compatible prescribed products of
the randomized signs, including their true values.

For every interval \(I\) on the circle of circumference one,
\[
 \left|\Pr\left(\frac14\sum_{j\ge1}f(j)W(j/T)\bmod1\in I\right)
                  -|I|\right|<2^{-128}.                         \tag{1}
\]
In particular the computable small-prime contribution can be
held fixed while the model gives almost equal probabilities to
rounding the sum to either even residue modulo four.

This tests a noise assumption. The actual character at its own
conductor has an exact even class number. Randomization discards
that global constraint. A denoiser needs information about the
dependence of the omitted terms on the conductor to exploit it.
The argument leaves algorithms that use this dependence open.

## Reduction to independent signs

Write \(\mathcal Q\) for the chosen set. Up to absolute error
below \(2^{-260}\), the sum before division by four has form
\[
 C+\sum_{p\in\mathcal Q} f(p) A(p/T),\qquad
 A(x)=\sum_{1\le m<T}\chi(m)W(mx).
\]
Indeed keep every term not divisible by a selected prime in
\(C\). Among other terms keep those with \(j=mp,\ m<T\).
Each is unique, including terms with \(mp\ge T^2\).
All discarded indices are at least \(T^2\), so the Gaussian
bound gives total at most
\(e^{-\pi T^2}/(1-e^{-2\pi})\), summing in unit steps
starting at \(T^2\).

For \(1\le x\le2\), \(|A(x)|<1\) by summing the Gaussian
bound. Also \(A'(x)<-10^{-5}\). Indeed
\[
 W'(x)=-(4+1/(\pi x^2))e^{-\pi x^2}.
\]
The other derivatives together have magnitude at most
\(\sum_{m\ge2}m e^{-3\pi(m-1)}<0.000162\) times the
first. Use \(4e^{-4\pi}\) as a lower bound on the first.

## One subset works for all low frequencies

Put \(K=2^{264}\) and \(\delta=2^{-70}\).
For \(1\le k\le K\) call \(p\) bad if \(kA(p/T)/2\)
lies within \(\delta\) of a half-integer, including integers.
The range intersects at most \(2k+3\) such neighborhoods.
Each preimage has length at most \(4\delta/(k\,10^{-5})\)
in the scaled variable. Counting all integers in the intervals
costs at most
\[
            (2k+3)(1+4\delta T/(k\,10^{-5}))<2^{-46}T .
\]

At least \(2^{-30}T\) primes are available. To see this
put \(m=\lfloor T\rfloor\) and bound \(\binom{2m}m\)
below by \(4^m/(2m+1)\). The primes up to \(\sqrt{2m}\)
contribute at most \((2m)^{\sqrt{2m}}\) by the factorial
valuation formula. Larger primes through \(2m/3\) contribute
at most \(4^{2m/3}\), using the elementary primorial bound
\(\prod_{p\le y}p\le4^y\). For that bound induct at \(2a+1\)
using \(\binom{2a+1}a\le4^a\) for the primes above \(a+1\)
and at even integers above two by compositeness. Primes from
\(2m/3\) exclusive to \(m\) inclusive contribute nothing.
Thus the primes in \((m,2m]\) have total log above \(0.3T\)
at this scale. Use \(2^{166\,096\,418}<T<2^{166\,096\,436}\).

At each frequency the bad fraction is below \(2^{-16}\).
Draw \(L=2^{150}\) primes uniformly without replacement.
The probability that at least half are bad at some frequency
is at most \(K 2^L(2^{-16})^{L/2}<1\), by a union bound
over positions and frequencies. Fix a set that avoids this.

## Conditional Fourier estimate

The magnitude of a Fourier coefficient at \(k\) of the divided
linear sum is a product of \(|\cos(\pi k A(p/T)/2)|\).
Multiplying by a product of signs replaces the corresponding
cosines by sines in absolute value. At every good prime either
factor is at most \(e^{-2\delta^2}\). Expanding the indicator
of \(r\le256\) independent parity constraints and dividing
by its probability gives the common bound
\[
         2^r e^{-L\delta^2}\le 2^{256}e^{-1024}.
\]
Redundant compatible constraints can be dropped.

Enlarge or shrink \(I\) by \(\eta+2^{-260}\) at both ends,
with \(\eta=2^{-130}\), then convolve with uniform measure
on \([-\eta,\eta]\). This supplies upper and lower bounds
on the original event, using the whole or empty circle for
degenerate cases. The absolute Fourier coefficients of the
smoothed indicator for \(k\ne0\) are at most
\(1/(2\pi^2\eta k^2)\). The discrepancy is at most
\[
  2(\eta+2^{-260})+2K\,2^{256}e^{-1024}
                      +1/(\pi^2\eta K) < 2^{-128}.
\]

## Realizing finite signs by other quadratic characters

Every assignment in this experiment through \(T^2=3n\)
can be realized at another squarefree polynomial value
\(N=1+58\cdot4^u(s+6b)^2\). Require \(b=0\bmod n^2\)
and \(b=0\bmod p\) at other unchanged primes through \(3n\).
At a changed prime \(p\), both nonzero signs occur as \(b\)
varies, since the quadratic character sum for this polynomial
is \(-(58/p)\), and it has at most two zeros. Select an
appropriate class and combine by CRT. Then \(n\parallel N\)
and no other prime up to \(3n\) divides \(N\).

On the resulting progression \(b=b_0+Ct\), every prime
\(p>3n\) excludes at most two classes modulo \(p^2\) by
simple lifting. For \(1\le t\le X\), one has \(N\le(C'X)^2\)
with \(C'\) fixed. At most
\(2X\sum_{p>3n}p^{-2}+2\pi(C'X)<X\) values have a large
square divisor for all sufficiently large \(X\), by
\(\pi(x)=o(x)\). Infinitely many choices are squarefree.
The resulting primitive quadratic character agrees through
\(3n\), so at the original \(T\) its heat sum differs by
less than twice the Gaussian tail. Its own scale is
\(\sqrt{3N}\). This construction changes both multiplier
range and conductor and gives no attack on fixed-pool labels.

## Finite check

With every prime in the band independently resampled and
no constraints, compute the Fourier product from the first
five multiples of each prime. Later individual coefficient
terms together are below \(10^{-48}\) per prime. On the
smallest example enumerating all 4,096 assignments for the
first twelve primes reproduced both product calculations.

| \(u,s\) | Band primes | First harmonic magnitude | Fourth harmonic magnitude |
|---|---:|---:|---:|
| 5, 1 | 64 | 0.996353 | 0.943111 |
| 13, 1 | 9,016 | 0.600384 | 0.0002801 |
| 11, 37 | 70,405 | 0.018771 | \(2.07\cdot10^{-28}\) |
| 14, 19 | 262,939 | \(3.91\cdot10^{-7}\) | \(1.80\cdot10^{-103}\) |

The [replay](proth_cm58band.py) used 1.481 internal CPU seconds,
2.83 elapsed and 58,474,496 peak resident bytes on one
nice-19 M4 thread. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58band.py
~~~
