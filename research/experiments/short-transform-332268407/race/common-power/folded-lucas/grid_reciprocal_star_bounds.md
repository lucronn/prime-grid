# One shared denominator for the reciprocal grid

The [screen and shared-power experiment](grid_reciprocal_star.md) applies this sampler to the full grid and measures its costs.

A single 64-bit prime v and a single starting integer z can serve all
1,100 translated rows. Each proposed translation uses one fresh offset
smaller than v. The probability bounds include a **joint cap of 50,000
proposals**, the step sampler and the order witnesses.

| Event | Accepted rows needed | Positions | Probability greater than |
|---|---:|---:|---:|
| At least one prime with a passing witness | 959 | 4,795,000 | 50.01858584% |
| One or two prime positions with passing witnesses | 1,100 | 5,500,000 | 50.00747429% |

The second event supports the template's complex locator given its
required numerical accuracy. The bounds describe a fresh random draw.
The remaining computational problem is evaluating the locator or
otherwise identifying a prime. [Template and decoder](grid_reciprocal_template.md) ·
[Arithmetic and small-grid replay](grid_reciprocal_star_bounds.py)

## Sampling

Use the template's certified step distribution for q. Put
\(X=2^{332192810}\), \(Y=150000000\), \(T=5000\) and
\[
 W_0=\left(\prod_{p\le Y}p\right)\operatorname{lcm}(1,\ldots,T),
 \qquad W=2^sW_0,
\]
with the least nonnegative s giving \(qW\ge2^{23}X\).
Here \(W<2^{222000000}\) and \(C=W/\varphi(W)<33.55\).
Draw v uniformly among primes in \([2^{63},2^{64})\) and independently
draw z uniformly modulo W. Every v is a unit modulo W.

For each proposal draw t independently and uniformly in \([0,v)\).
Use the representative
\[
 c=(z+t)v^{-1}\bmod W,\qquad 0\le c<W.
\]
Accept exactly when \(\gcd(1+qc,W)=1\). Equivalently test
\(\gcd(v+q(z+t),W)=1\). Keep accepted shifts in order, including
repetitions. A row consists of
\(n_d=1+q(c+W/d)\), \(1\le d\le T\). Stop after m accepted rows
or 50,000 total proposals. A shortfall counts as failure. The 959-row
event uses the prefix and only requires that many acceptances.

Fix a good q as in the independent-row proof. For a uniformly drawn
admissible shift let D be the number of prime positions in the row.
The single-position upper bound gives
\(\Pr(D>0)\le\mathbb E D<u=0.000729\).
The independent probabilities after step and witness losses exceed
0.5001882777 for the prefix and 0.50008258255 for one or two prime
positions. We compare the hit distributions conditional on good q.
The same sampler and uniform witness losses apply once to the resulting
bounds. [Independent probability proof](grid_reciprocal_template.md#counting-one-or-two-hits)

## Averaging over the common choices

For any function f on the residues modulo W define
\[
 T_v f(z)=\frac1v\sum_{0\le t<v} f((z+t)v^{-1}\bmod W).
\]
Write \(\bar f\) and \(\operatorname{Var} f\) for its uniform mean
and mean squared distance from that mean. We use
\[
 \mathbb E_{v,z}|T_v f(z)-\bar f|^2
 \le\lambda\operatorname{Var} f,\qquad \lambda=5.937\cdot10^{-11}.
\]

For a nonzero frequency h represented with \(|h|\le W/2\), take
\(j=hv^{-1}\bmod W\) with \(|j|\le W/2\). Then \(vj=h+\ell W\),
\(|\ell|\le2^{63}\). The output frequency j has multiplier of magnitude
\[
 \left|\frac{1-e^{2\pi i h/W}}{v(1-e^{2\pi i j/W})}\right|
 \le \min(1,W/(2v|j|)).
\]
At nonzero wrap \(\ell\) this is at most \(1/(2|\ell|-1)\).
For each fixed wrap only the prime divisors of \(h+\ell W\ne0\)
can occur. There are fewer than \(222000064/63\) of the required
size. The dyadic prime bound gives at least
\(P=0.99\cdot2^{63}/(64\log 2)\) choices for v.
[Geometric sum and wrap count](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit) ·
[Dyadic prime bound](grid_circle_vaughan.md)

At fixed v the map from h to j permutes the frequencies. Apply
Parseval, then average the **squared** multiplier of each input
frequency over v. Its upper bound is
\[
 \frac{222000064}{63P}
 \left(1+2\sum_{\ell\ge1}\frac1{(2\ell-1)^2}\right)
 =\frac{222000064}{63P}(1+\pi^2/4)<\lambda .
\]

## Conditioning on acceptance

Let U be the admissibility indicator, \(a=\bar U=1/C\),
\(b=T_vU(z)\), \(\tau=0.9\), and \(G=\{b\ge\tau a\}\).
With \(r=33.55\lambda\) the variance estimate gives
\[
 \mathbb E[(b-a)^2/a^2]\le r,\qquad
 \Pr(G^c)\le r/(1-\tau)^2<1.992\cdot10^{-7}.
\]
On G the number of acceptances in 50,000 proposals is binomial given
v and z, with mean at least \(L=50000\tau/33.55>1341\).
The lower-tail Chernoff bound gives probability at most
\(\exp(-(L-m)^2/(2L))\) of a shortfall, below \(3.759\cdot10^{-10}\)
even for 1,100 rows. Given v and z, the accepted proposals have
independent, identical conditional laws, including after specifying
the proposal indices that were accepted.

Group the row outcomes into empty and k nonempty categories. Use
\(k=1\) for any hit and \(k=3\) for exactly one, exactly two, and
three or more hits. Let p be the category distribution for a uniform
admissible shift. On G write \(p+\delta\) for the accepted law given
v and z. For each nonempty category j use
\(g_j=U(1_{\{D\text{ in category }j\}}-p_j)\). Then
\[
 \bar g_j=0,\qquad \mathbb E_{v,z}T_vg_j=0,\qquad
 \mathbb E|T_vg_j/a|^2\le r p_j,\qquad
 b\delta_j=T_vg_j\ \text{on }G.
\]
In particular \(\mathbb E[1_G\delta_j^2]\le r p_j/\tau^2\).
To control the mean shift, use
\(a\delta_j=T_vg_j-(b-a)\delta_j\) on G. The expectation of the
first term restricted to G is the negative of its expectation on
\(G^c\). Cauchy–Schwarz on each term gives
\[
 |\mathbb E[1_G\delta_j]|\le
 r\sqrt{p_j}\left(\frac1{1-\tau}+\frac1\tau\right).
\]
For a signed vector h of total mass zero set
\(\operatorname{TV}(h)=\frac12\sum_j|h_j|\). This is at most the sum
of absolute values on the nonempty categories. Since their probabilities
sum to at most u, the last two estimates imply
\[
 \operatorname{TV}(\mathbb E[1_G\delta])
 \le\frac{r\sqrt{ku}}{\tau(1-\tau)},\qquad
 \mathbb E[1_G\operatorname{TV}(\delta)^2]\le\frac{kru}{\tau^2}.
\]

## Sharing the choices across all rows

For the desired event, let F(x) be its probability under m independent
rows of law x. Expand \(F(p+h\delta)\) from \(h=0\) to 1 on G.
The linear term replaces one probability factor by \(\delta\) in each
of m summands. After averaging on G its magnitude is at most
\(m\operatorname{TV}(\mathbb E[1_G\delta])\). In the second derivative
there are \(m(m-1)\) terms with two signed factors. Each has total
mass zero and absolute mass at most \(4\operatorname{TV}(\delta)^2\),
so its sum over an event is bounded by half that amount. Taylor's
remainder supplies another factor \(1/2\).

Thus the total loss relative to the independent probability is at most
\[
 \frac r{(1-\tau)^2}
 +\frac{mr\sqrt{ku}}{\tau(1-\tau)}
 +\frac{m(m-1)kru}{\tau^2}
 +\exp\!\left(-\frac{(L-m)^2}{2L}\right).
\]
It is below \(2.420\cdot10^{-6}\) for the prefix and
\(7.840\cdot10^{-6}\) for the locator. The table uses the unrounded
losses. The probability is averaged over the common v and z.

## Replay

The reduced grid uses \(q=101,\ W=360,\ T=4\). Its 96 admissible
translations have counts 18, 41, 30 and 7 in the four categories.
For each of five primes from 17 through 31 and every z, the replay
checks a cap of eight proposals for three accepted rows. Exact counting
of raw sequences agrees with the binomial acceptance probability times
the conditional event probability in all 1,800 cases. Direct averaging
and the squared Fourier multipliers agreed within \(2\cdot10^{-17}\)
for the four tested functions on this run. The large-parameter bounds
use Arb intervals.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_star_bounds.py
~~~
