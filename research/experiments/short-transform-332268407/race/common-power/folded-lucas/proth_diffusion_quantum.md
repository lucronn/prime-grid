# Keeping every outcome of the quadratic heat sampler

At \(n=1009\cdot1013\) the chance of finding a factor in one
[heat experiment](proth_diffusion_heat.md) rose from
\(1.6930\cdot10^{-7}\) to **0.00214712** when both registers were
used. One ordinary heat-frequency gcd and one independent uniform
gcd give exactly the same chance. A coherent reflection also
increased the frequency hit rate. Six ordinary frequency draws
dominate that particular reflection on the screened family.

The [CPU simulation](proth_diffusion_quantum.py) also tests a
one-sided interference measurement and three rounds of coherent
amplification. The bounds below concern changes from a specified
control on the same integer.

## A classical simulation of the entire measured pair

For odd \(n>1\) let \(\pi_k\) be the normalized heat weights
\(\exp(-\pi k^2/R^2)\) on positive \(k\) excluding multiples of \(n\),
with \(R=\sqrt n\). A finite upper cutoff is allowed. Put
\(g=\gcd(k,n),\ m=n/g,\ a=k/g\) and \(e_m(x)=\exp(2\pi i x/m)\).
After applying the quadratic phase to a uniform \(u\bmod n\)
and Fourier transforming that register, its amplitude at \(j\) is
\[
 A_k(j)=\frac1n\sum_u e_n(ku^2+ju).
\]
Summing over lifts modulo \(m\) forces \(g\mid j\). Completing
the square and using the odd quadratic Gauss sum gives
\[
 A_k(gb)=\frac{\epsilon_m}{\sqrt m}
            \left(\frac a m\right)e_m(-(4a)^{-1}b^2),
 \qquad
 \epsilon_m=\begin{cases}1&m=1\bmod4,\\i&m=3\bmod4.\end{cases}
\]
Thus one can draw \(k\) by its original law, then take \(j=gb\)
with \(b\) uniform modulo \(m\). This reproduces every classical
filter of the two outputs. For example, the probability of
\(0\le j<L\) conditional on \(k\) is \(g\lceil L/g\rceil/n\).

Set \(\delta=\Pr(g>1)\) and \(\alpha=(n-1-\varphi(n))/n\).
Keeping \(j=0\) and finding a factor from \(k\) succeeds with
probability \(\mathbb E[g[g>1]]/n\). Keeping every outcome and
testing both gcds gives \(\delta+(1-\delta)\alpha\), since a unit
\(k\) gives a uniform \(j\). The zero residue alone has gcd \(n\)
and is excluded from the uniform success rate.

## Keeping the phases coherent

Remove the displayed Gauss phases by a controlled diagonal
operation. This uses gcd, Jacobi and modular inverse arithmetic.
The resulting state and a flat control are
\[
 |\Psi\rangle=\sum_k\sqrt{\pi_k}|k\rangle|J_g\rangle,\qquad
 |B\rangle=\sum_k\sqrt{\pi_k}|k\rangle|J_1\rangle,\qquad
 |J_g\rangle=\frac1{\sqrt{n/g}}\sum_{b<n/g}|gb\rangle .
\]
Here \(B\) is exactly the output for the unit rule at every \(k\).
At a prime the two states agree. Their overlap is
\(c=\mathbb E[g^{-1/2}]\ge1-\delta\). Omitting phase correction
instead gives overlap \(1/\sqrt n\) with the flat control even at
a prime, by summing \(A_k(j)\) over \(j\).

For \(t\) independent copies any joint measurement flagging the
control with probability zero succeeds on the true state with
probability at most
\[
                     1-c^{2t}\le1-(1-\delta)^{2t}.
\]
The first bound is attained by projecting off \(B^{\otimes t}\).
Every positive measurement effect vanishing on that vector
annihilates it, so only the orthogonal component can contribute.
The right side is the success rate of \(2t\) independent ordinary
mode gcds.

One can also reflect about \(B\) once and then test the measured
frequency. On unit modes the vector \(2cB-\Psi\) has amplitudes
scaled by \(2c-1\). Its factor probability is therefore exactly
\[
             1-(1-\delta)(2c-1)^2\le1-(1-\delta)^6
                   \quad(\delta\le1/4).
\]
Indeed \((1-\delta)^{5/2}\le1-5\delta/2+15\delta^2/8
\le1-2\delta\le2c-1\). For balanced semiprimes with both factors
growing, \(1-c\sim\delta\) and this probability is asymptotic to
\(5\delta\). A frequency gcd can succeed even on the control,
explaining the difference from the one-sided bound.

For decreasing weights the prior probability of any prime
multiple is at most its reciprocal, by grouping successive blocks
of that length before removing multiples of \(n\). Removing those
multiples can only reduce the nonunit probability. Thus
\(\delta\le\sum_{p\mid n}1/p\). This is below 0.00057 on the
[screened family](proth_eta_pair_moduli.md).

## Repeated reflections

Write \(\theta=\arccos c\). Given one starting copy and \(r\)
queries reflecting about the supplied state, the largest one-sided
flag probability before the first maximum is
\(\sin^2((2r+1)\theta)\). To see this, compare the experiment
with starting state and reflection both replaced by the control.
Their initial projective angle is \(\theta\). The product of the
two possible reflections rotates their span by \(2\theta\) and
fixes its orthogonal complement. For \(\theta\le\pi/4\) this can
increase the angle by at most \(2\theta\) per query, also with
ancillas or controlled queries. Intervening common unitaries
preserve angles. Alternating the control reflection with the
supplied one, then projecting off \(B\), attains the bound.

The same scale applies when choosing any flat-amplitude phase
extension agreeing with the actual output on unit \(k\). On a
nonunit branch the true state has support \(n/g\), so the absolute
branch overlap with a flat state is at most \(1/\sqrt g\).
Consequently the full absolute overlap is at least
\(1-(1+1/\sqrt{p_{\min}})\delta\).

For a screened semiprime \(n=pq,\ p\le q\le2p\), we have
\(\delta\le3/(\sqrt2R)\). Either overlap bound gives
\(\sin^2\theta<5/R\). Since \(R>2^{166096404}\) for the prize
family, 50% one-sided success needs more than
\(R/8>2^{166096401}\) independent copies, using
\(-\log(1-x)\le x/(1-x)\). Alternatively
\(\theta<3/\sqrt R\) forces more than \(2^{83048199}\) queries in
the reflection model. This comparison isolates the change in the
Gauss amplitudes. Other algorithms using arithmetic in the unit
phases or different state-preparation oracles have separate costs.

## Numerical checks

Positive frequencies through \(6R\) were used. Across every odd
modulus from 3 through 257, direct Fourier simulation checked 8,201
rows, four postselection widths, both gcds, phase correction, and
the reflections. Maximum absolute error was below \(3.53\cdot10^{-13}\).
The larger examples use the verified formulas. All probabilities
below are unconditional per initial preparation or per set of six draws.

| \(n\) | Zero outcome and factor | Mode gcd | Either gcd | One-sided flag | Reflected mode gcd | Six mode gcds |
|---:|---:|---:|---:|---:|---:|---:|
| 77 | 0.003439 | 0.036774 | 0.236925 | 0.045502 | 0.123411 | 0.201327 |
| 9,797 | 0.00001788 | 0.001774 | 0.021745 | 0.003188 | 0.008135 | 0.010597 |
| 1,022,117 | 1.6930e−7 | 0.0001712 | 0.002147 | 0.0003315 | 0.0008341 | 0.001027 |
| 100,160,063 | 1.7261e−9 | 0.00001727 | 0.0002171 | 0.00003420 | 0.00008568 | 0.0001036 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy --with python-flint --python 3.12 python -B proth_diffusion_quantum.py
~~~
