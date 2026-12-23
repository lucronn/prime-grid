# A longer denominator sum for a single no-hit bit

With \(2^{26}\) slots per draw, the four-draw calculation crosses
50% at a cutoff of \(2^{30613116}\). The test at each slot asks
whether any prime through the cutoff divides the label. The proof
uses denominators through \(2^{109499900}\) composed entirely of
primes within the cutoff. Each such denominator gives the same
response at every surviving slot. This lets the proof use a
longer sum with the same input bit.

These are conditional probability floors under Dirichlet GRH
for the prime counts. They require acquisition of the bits within
the time left after primary proofs and independent replay.

## A pointwise majorant for a surviving position

Use the [unwrapped line](prime_norm_window_sampler_bulk.md) with
\(K=2^{219000000}\), wheel \(m\) through \(2^{20}\),
\(V=\varphi(m)/m\), and \(N\le2^{26}\) slots. Choose \(x,y\)
independently and uniformly in \([0,K)\) and use
\(n_i=o+m(x+iy)\). The [wheel calculation](prime_norm_window_sampler_log.py)
bounds \(V\) above by .04049846092782. Write
\[
 L=109499900,\quad R=2^L,\quad z=2^\ell,\quad
 L/4\le\ell\le L,\quad a=\log z,\quad b=\log R,\quad r=b/a.
\]
Let \(S(R,z)\) be the sum of \(1/t\) over integers \(t\le R\)
whose prime divisors are all at most \(z\). Include one.

Condition on primality at \(i\) and freeze \(x+iy\). For another
slot \(j\), put \(M=m|j-i|\) and \(V'=\varphi(M)/M\).
The admissible slopes are consecutive and \(n_j\) advances by
\(\pm M\). Use the set \(\mathcal D\) of \(z\)-smooth integers
\(d\le R\) coprime to \(M\) and the Ramanujan sum \(c_d\). Put
\[
 f(t)=\sum_{d\in\mathcal D}\frac{\mu(d)c_d(t)}{\varphi(d)},\qquad
 G=\sum_{d\in\mathcal D}\frac{\mu(d)^2}{\varphi(d)} .
\]
When \(t\) has no prime divisor through \(z\), \(c_d(t)=\mu(d)\)
for every \(d\in\mathcal D\). Thus \(f(t)^2/G^2\) majorizes
the no-hit indicator. Also \(G\ge V'S(R,z)\). To see this,
remove every prime power supported on \(M\) from each term of
\(S\). Restoring that part costs at most \(1/V'\). For the
remaining terms with a fixed squarefree radical \(d\), extending
the positive exponents to infinity gives a reciprocal sum
\(\prod_{p\mid d}1/(p-1)=1/\varphi(d)\).

The coefficient vector of the primitive frequencies has squared
norm \(G\). Substitution of the progression leaves the frequencies
distinct with spacing at least \(1/R^2\). Use the
[separated-frequency estimate](prime_norm_window_sampler.md) on
each slope interval. Summing the endpoint error over at most
\(NK\) frozen lines costs a relative factor at most
\[
 1+\frac{NR^2(1+2b)}{K\rho(V)}<1+2^{-122},
 \qquad \rho(V)=\frac{1}{V\cdot332192840\log2}-2^{-180}.
\]
Here \(\rho(V)>2^{-24}\) bounds the prime fraction from below.
At most one prime above \(2^{20}\) divides the gap, so
\[
 V\,\Pr(j\text{ survives}\mid i\text{ prime})
 \le \frac{(1+2^{-20})(1+2^{-122})}{S(R,z)} .
\]
The argument includes zero slope, repeated labels and short
intervals. It uses no independence between the slots.

## Inclusion-exclusion with finite error bounds

At most three distinct primes above \(z\) divide an integer
through \(R\). With \(H_x=\sum_{t\le x}1/t\), inclusion-exclusion
therefore gives the exact identity
\[
 S(R,z)=H_R+\sum_{j=1}^3\frac{(-1)^j}{j!}
 \sum_{\substack{p_1,\ldots,p_j>z\ {\rm distinct}\\P=\prod p_i\le R}}
                    \frac{H_{R/P}}P .
\]
Stopping after the first subtraction gives a lower bound.
For the integrals below use the simplex \(u_i\ge1,\ \sum u_i\le r\)
and measure \(\prod_i du_i/u_i\). Let \(J_j(r)\) be the integral
of one divided by \(j!\), and \(I_j(r)\) the integral of
\(r-\sum u_i\) divided by \(j!\). Empty simplices contribute zero.
For either \(s=1\) or \(s=3\), the lower bound used is
\[
 S(R,z)\ \ge\ b+\gamma+
   \sum_{j=1}^s(-1)^j\big[aI_j(r)+\gamma J_j(r)\big]-10^{-5}.
 \tag{1}
\]

Here are the errors behind (1). Put \(\eta=2/a^2\).
The measure \(\nu\) placing mass \(1/p\) at \(\log(p)/a\)
for \(z<p\le R\) satisfies
\[
 \left|\nu([1,t])-\log t\right|\le\eta,\qquad 1\le t\le r .
\]
Indeed, divide the [Rosser–Schoenfeld product estimates](quadratic_line_radius_strip_square_budget.md)
at \(z^t\) and \(z\) and take logarithms. The two logarithmic
endpoint errors sum to at most \(1/(a^2-1/2)\).
The difference between the log product and reciprocal prime
sum is bounded by \(\sum_{n>z}1/[n(n-1)]=1/z\).
Both measures have mass below two. With \(a\ge b/4\) we get
the following uniform bounds.

* Dropping the distinctness condition costs at most
  \(2(b+1)/z\) across orders two and three, by summing over
  repeated pairs and using \(\sum_{p>z}p^{-2}\le1/z\).
* For \(X\ge1\), \(|H_X-\log X-\gamma|\le1/X\) by the
  adjacent integer harmonic bounds. Freeze all but the last
  prime. If its scaled upper endpoint is \(v\), the remainder
  is bounded by integrating \(e^{-a(v-u)}\) on \(1\le u\le v\).
  The integral against \(du/u\) is at most \(1/a\). Integrating
  the increasing kernel against the measure discrepancy adds
  at most \(2\eta\), by partial summation. Summing
  \(2^{j-1}/j!\) through order three gives an error at most
  \(8(1/a+2\eta)/3\). The leading \(H_R\) is at least
  \(b+\gamma\) since \(R\) is an integer.
* Replace the \(j\) prime measures one at a time by \(du/u\).
  The remaining kernel \([a(r-\sum u_i)+\gamma]\) on the
  simplex, zero outside, decreases in each variable. Each
  replacement costs at most \((b+1)\eta\,2^{j-1}\).
  The combined bound is \(5(b+1)\eta\).

The three errors are below \(2^{-100}\), \(1.406\cdot10^{-7}\)
and \(2.109\cdot10^{-6}\), respectively.

## Evaluating the integrals

Take \(J_0=1,\ I_0(r)=r\) for \(r\ge0\). Differentiating the
simplex and summing its equal coordinate contributions gives
\[
  rJ'_j(r)=J_{j-1}(r-1),\qquad
  I_j(r)=rJ_j(r)-I_{j-1}(r-1)
  \quad (r\ge j).
\]
The second identity follows by integrating \(I'_j=J_j\).
In particular \(J_1(r)=\log r\).
For \(J_2\) set \(y=(r-2)/r\). Integrate
\(\log((1+y)/(1-y))/(1-y)\) from zero to obtain
\[
 J_2(r)=\sum_{n\ge1}c_n y^{n+1},\qquad
 c_n=\frac{2}{n+1}\sum_{\substack{1\le k\le n\\k\ {\rm odd}}}\frac1k .
\]
For \(J_3\) set \(y=(r-3)/(r-1)\). Now \(J_2(r-1)\) uses
this same \(y\), and \(dr/r=[1/(1-y)-1/(3-y)]dy\).
Hence the coefficient of \(y^{n+2}\) is
\(\sum_{k=1}^n c_k(1-3^{-(n-k+1)})/(n+2)\).
Both series have coefficients at most two. The replay uses
96 terms, includes the geometric tails below \(2^{-94}\)
and uses 180-bit Arb intervals.

For monotonicity put \(J=1-J_1+J_2-J_3\). Its values at
2, 3 and 4 exceed .3068, .0486 and .0049. The delay relation
\(rJ'(r)=-J(r-1)\) proves positivity and decrease successively
on each unit interval from 1 through 4. The main term in (1)
is \(b\) times the average of \(J\) over \([0,r]\) plus
\(\gamma J(r)\), with \(J=1\) through 1. Thus it increases
with \(\ell\). The same monotonicity follows directly for
the first-order approximation.

## Selection, calendar and replay

Let \(c=(1+2^{-20})(1+2^{-122})/(V S_{\rm lower})\), where
\(S_{\rm lower}\) is (1). Given a prime slot, the mean number
of other marks is at most \(u=(N-1)c\). Uniform choice among
marked positions has single-draw floor
\[
      N\rho(V)\frac{2k-u}{k(k+1)},\qquad k=1+\lfloor u\rfloor,
\]
by the [integer occupancy inequality](prime_norm_window_sampler.md).
It increases with \(1/V\) on every piece, so use the common upper
endpoint .04049846092782 for \(V\). For integer \(N\) the floor
is nondecreasing. Within a piece the forward difference divided
by \(\rho(V)\) is \(2(k-Nc)/(k(k+1))\). At a crossing put
\(\alpha=Nc-k\in[0,c)\). The difference divided by \(\rho(V)\)
is \(2\alpha[k(1-c)-c+\alpha]/[c k(k+1)(k+2)]\ge0\).

For \(d\) independent draws use the [rank replay and debits](prime_norm_window_sampler_log.py).
Subtract \(.002102+2^{-60}+d\,2^{-102}\) from the probability
of at least one success. This includes .0001 for the arithmetic
errors across the full run. The level crossings below are for
these bounds and \(N=2^{26}\). The replay checks the integer
immediately below each crossing too.

| Draws | Original level | First subtraction | Through triples | Net floor at preceding level | Net floor at crossing |
|---:|---:|---:|---:|---:|---:|
| 4 | 54,355,071 | 32,867,181 | 30,613,116 | .499999988215 | .500000000257 |
| 3 | 70,933,196 | 41,301,510 | 40,818,244 | .499999992128 | .500000000194 |
| 2 | 101,918,292 | 73,641,981 | 73,641,981 | .499999999077 | .500000000973 |

At three nearby cutoffs, round the minimum panel size up to a
multiple of \(2^{20}\). The remaining time includes all costs
of obtaining the no-hit bits. The [proof calendar](prime_norm_window_sampler_bulk.md)
already charges input, positions, primary proofs, independent
replay, setup and 75 reserve days.

| Draws | Cutoff exponent | Minimum slots | Rounded slots per draw | Net floor | Seconds per bit left |
|---:|---:|---:|---:|---:|---:|
| 4 | 32,000,000 | 23,208,214 | 24,117,248 | .500703 | .03154 |
| 3 | 41,000,000 | 59,438,517 | 59,768,832 | .500025 | .04085 |
| 2 | 74,000,000 | 64,483,118 | 65,011,712 | .500118 | .09029 |

The [replay](prime_norm_window_sampler_smooth.py) matches exact
inclusion-exclusion against direct smooth harmonic sums on three
small populations, including two with nonzero triple terms.
It checks the majorant and the full-period second moments at 55
residues across ten denominator entries. A second implementation
directly integrated the simplex sections with 180-bit complex
intervals. Instead of the two series it uses
\[
 J_2(v)=\tfrac12\log^2 v+\operatorname{Li}_2(1/v)-\pi^2/12
 \qquad(v\ge2).
\]
The value at two is zero and its derivative is
\(\log(v-1)/v\). Integrate
\([a(r-t)+\gamma]J_{j-1}(t-1)/t\) from \(j\) to \(r\)
for each nonempty section. All nine effective-level intervals
overlapped the series calculation, including both neighbors of
each 50% crossing. Two low-priority offline runs used 1.01 CPU
seconds, 1.40 summed wall seconds and 76,627,968 bytes peak RSS.
The single-bit evaluator still needs an affordable implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_smooth.py
~~~
