# All prime positions from one root average

Rounding the mean below recovers the whole 8,388,608-bit prime bitmap,
including cases with more than two hits. The rounding margin exceeds
0.46. Computing the mean efficiently is the remaining problem.
Independent uniform samples have less than a 46% chance of rounding
correctly for any practical sample count. Pairing adjacent half-steps
instead gives nearly zero even on a known prime.

[Replay](proth_interval_mean.py) · [Candidate construction and proof](proth_binary_interval.md)

## Exact mean

Keep \(K=2^{23},\ N=6K-1,\ A_j=6j+5,\ d_j=Y+A_j=A_j n_j\)
for \(0\le j<K\). Write \(B=3^{Y/2},\ \rho=2^{-1/B}\),
\(D=Y+N\), and \(w_j=2^{7j+5}\). For \(z=\rho e^{i\theta}\), set
\[
 H(\theta)=z^Y\sum_j\frac{w_j}{1-z^{d_j}},\qquad
 M_b=\frac1b\sum_{u=0}^{b-1} H(2\pi u/b).
\]
All grids use the same radius. The inner sum has geometric weights
and arguments \(z^{Y+5}(z^6)^j\), so geometric-grid blocks can share
work within a single point. The bounds below concern the outer average.

Expand each denominator. A term survives averaging on the \(B\)-grid
exactly when \(Y+k d_j=B s\) for an integer \(s>0\). Since \(3\nmid d_j\),
the smallest such \(s\) is \(A_j v_j\), where
\(v_j=[-B^{-1}]_{n_j}\) is the least nonnegative residue. It is positive,
and \(B>Y\) ensures \(k\ge0\). Successive solutions increase \(s\)
by \(d_j\). Thus
\[
 M_B=\sum_j \frac{2^{7j+5-A_j v_j}}{1-2^{-d_j}}.
\]
The [Proth equivalence](proth_binary_interval.md) gives
\(v_j=1\) exactly at a prime. Its leading term is \(2^j\).
Every composite contributes a leading term at most \(2^{-5j-5}\).
All the geometric tails together contribute less than \(2^{K+1-Y}\).
For \(I=\sum_{j:\ n_j\ {\rm prime}}2^j\) this yields
\[
 0\le M_B-I<1/31+2^{K+1-Y}<1/30.
\]
Computing \(v_j\) directly still takes a separate modular power per label.

Since all \(d_j\) are odd, the same expansion on the \(2B\)-grid gives
\(0<M_{2B}<1/30\). Its leading exponents are at most \(7j+5-2A_j\)
because \(\rho^{2B}=1/4\). Define
\[
 \Delta(\theta)=\tfrac12\Re\!\left(H(\theta)-H(\theta+\pi/B)\right).
\]
Its average on the \(B\)-grid equals \(M_B-M_{2B}\) and also rounds to \(I\).

## Sampling the paired difference

Let \(\delta_j\) denote \(d_j\theta\) reduced into \([-\pi,\pi)\),
and \(W=\sum_j w_j<2^{58720255}\). Put \(\epsilon=B^{-1/4}\).
For a point uniform on the \(B\)-grid each \(\delta_j\) is uniform on
the same angular grid, since \(d_j\) is coprime to \(B\).
The probability of any \(|\delta_j|<\epsilon\) is bounded by
\(K(\epsilon/\pi+1/B)\).

Outside those arcs, all angular distances remain at least \(\epsilon/2\)
over the half-step since \(\pi D/B\le\epsilon/2\). Using
\[
 |1-r e^{i\delta}|^2=(1-r)^2+4r\sin^2(\delta/2),
 \qquad r=\rho^{d_j}>0.999,
\]
the denominators have magnitude at least \(\epsilon/4\).
The product rule gives \(|H'|\le20WD/\epsilon^2\), so
\[
 |\Delta|\le 10\pi WD/\sqrt B<1/4 .
\]
These size inequalities follow from \(2^{332192841}<Y<2^{332192842}\)
and \(B>2^{Y/2}\). Any average of \(s\) such pairs with uniform
marginals rounds to zero with probability at least
\(1-sK(\epsilon/\pi+1/B)\), even with dependence among samples.
This fails whenever the batch contains a prime.

There is also a finite-observation limit. Compare a hidden \(B\)-grid
with the \(2B\)-grid using independent uniform point observations,
each reporting a bin of \(\Re H\) among at most \(L\) intervals.
For any threshold, clearing \(\prod_j|1-z^{d_j}|^2\) gives a real
trigonometric polynomial of degree at most \(\sum_j d_j\). A nonzero
one has at most \(2\sum_j d_j\) boundary points. A constant comparison
introduces none. Couple the coarse sample with either itself or the
adjacent fine point with equal probability. Only coarse arcs touching
a boundary can change the observation, costing at most
\(4L\sum_j d_j/B\) per sample, counting both sides of a boundary.
Until observations differ, both strategies can use identical adaptive
thresholds. Hence the total variation distance after \(s\) samples
is at most \(4sL\sum_j d_j/B\). This comparison assumes the observer
sees the bins alone. It leaves exact arithmetic on the grid index
and deliberate sampling near poles open.

## Sampling the ordinary real part

For the full-size constants let \(V=w_{K-1}=2^{58720254}\).
For any interval of length 0.001,
\[
       \Pr(\Re H/V \text{ lies in the interval})<0.46 .
\]
Consequently an ordinary mean of \(s\le0.001V\) independent uniform
samples rounds to any specified integer with probability below 0.46.
Indeed, after fixing all but one sample, its required normalized
interval has length \(s/V\).

To check the bound, exclude
\(|\delta_{K-1-l}|<3/11^l\) for \(1\le l<K\), at cost
at most \(3/(10\pi)+K/B\). Else each of those denominators has
magnitude at least \(0.99\cdot3/11^l\), by the sine formula above
at the threshold and monotonicity up to \(\pi\). Their total effect
after normalization is at most
\(\sum_{l\ge1}(11/128)^l/(3\cdot0.99)<0.032\).

Write \(\delta=\delta_{K-1}\). Exclude
\(|\sin(N\theta)|<0.38\) or \(|\delta|<0.001\), at cost under
0.251 by arc length and grid rounding, since \(N,D\) are units modulo
\(B\). In each complete rotation of \(D\theta\), freeze \(N\theta\)
at its initial value \(\phi\). On retained points the real part of
the top term divided by \(V\) differs from
\[
                 (-\cos\phi+\sin\phi\cot(\delta/2))/2
\]
by less than 0.0001. Indeed, replacing the radius by one and freezing
the phase costs at most
\(2000(Y/B+2\pi N/D)+4\cdot10^6 D/B\), using denominator bounds
of 0.0005. On a rotation containing any retained point,
\(|\sin\phi|>0.379\). The displayed function is monotone over
\(0<D\theta\bmod 2\pi<2\pi\) with derivative magnitude at least
\(0.379/4\) in this angular variable. The enlarged interval has
length at most \(0.001+0.064+0.0002\). Counting the \(B\) points
over \(D\) rotations costs at most
\(0.0652\cdot4/(0.379\cdot 2\pi)+D/B<0.110\).
Adding the excluded arcs gives the stated bound.

## Moving the mean to the poles

For one label drop the subscript and allow \(z^B=x\), \(0<x<1\).
Since \(Y<d\), the geometric expansion gives
\[
 \frac{z^Y}{1-z^d}=\frac1d\sum_{\xi^d=1}\frac{\xi^Y}{1-z/\xi}.
\]
Averaging over \(z\), then grouping \(\xi\) by \(\eta=\xi^A\),
gives
\[
 \frac1d\sum_{\xi^d=1}\frac{\xi^Y}{1-x\xi^{-B}}
   =\frac1n\sum_{\eta^n=1}\frac{\eta^{-1}}{1-x^A\eta^{-B}} .
\]
Indeed \(\xi^Y=\eta^{n-1}\), and the average over the \(A\) lifts
retains powers divisible by \(A\) since \(B\) is coprime to \(A\).
At \(x=1/2\), poles of order at most \(N\) have exactly \(\eta=1\)
because \(n\) passes every prime through \(N\). Their contribution
including the weight is \(w/[n(1-2^{-A})]\). The sum over labels is
below \(2^{-273472550}\) by \(n>2^{332192815}\).

Subtract the zero average of \(\eta^{-1}\) and divide by \(s=x^A\).
The result is
\[
 \frac1n\sum_{\eta^n=1}\frac{\eta^{-(B+1)}}{1-s\eta^{-B}}
   =\frac{s^{v-1}}{1-s^n}.
\]
At \(s=0\) this is the exact prime indicator with unit-size terms.
In fact every nonidentity \(\eta\) gives one at a prime and a value
different from one at a composite, since each prime factor of \(B+1\)
is \(1\bmod 2^m\) and the Proth size bound forces any common prime
factor with \(n\) to equal \(n\). At a prime each nonidentity
\(\eta\) has order \(n\), so ordinary phase evaluation again needs
\(B\bmod n\).

## Experimental checks

For \(Y=80,320,1280\) and one label, the replay replaces \(B\)
by \(d+(B\bmod d)\), preserving the mean and doubled-grid control
exactly. Direct complex interval arithmetic over every point of the
101, 601 and 1,541 point grids and their doubled grids contained
the exact rationals with real and imaginary radii below \(2^{-120}\).

At \(Y=7040\) both 1,409 and 641 are prime. The common residue
\(B\bmod(1409\cdot641)=903168\) exceeds \(Y\), is coprime to both
denominators, and preserves both means. Floating-point quadrature on
903,168 points gave 3.0000000021. Three other grid lengths 8,192,
8,453 and 7,691 tested synthetic masks 0, 1 and 2. All ordinary and
paired averages rounded correctly. Five direct pole sums checked
the alternative formula. Clipped dyadic bounds and independent FLINT
tests agreed on 131 positions across ten batches, including two triples.

For the actual \(B=3^{40}\) at \(Y=80\), the exact paired mean rounds
to one. A deterministic replay of 4,096 uniform paired samples with
160-bit ball arithmetic gave approximately \(-1.52\cdot10^{-13}\).
The full-size mean is unevaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_mean.py
~~~
