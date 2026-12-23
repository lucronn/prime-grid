# Occupancy of a wide rank by a two-character contour

## Protocol · 2026-12-20

Take the [widest start distribution](prime_norm_window_wheel_extension.md)
with no historic exclusions. For one rank count
labels with at least one signed representation,
including every multiplicity. Predict an occupancy
rate within \(10^{-10}\) of
\(2\sqrt{3B m_0/(\pi\log X)}\), where \(m_0\)
is the [annular site mean](prime_norm_window_wheel_sitecost.md)
without endpoint rounding and \(B=W/\varphi(W)\).
Assume Dirichlet GRH. Adapt the
[earlier occupied-position cut](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
to two characters and the full wheel. Test both
singular characters, the exact local Euler series
through degree 16, removal of the inert correction,
and both axes including zero. Bound the nonprincipal
mean square directly by subtracting one reference
term in each length-\(q\) block. Check the finite
orthogonality identity on tiny complete unit groups.
Check the interval smoothing constants, orientation,
occupancy, singleton implication and two-site cap.

Use the one-rank bound to price the two-site rule
on the same fixed 35 starts and the 256-start
stopped plan. Preserve the original false, proof,
seed, execution and acquisition allowances. Compare
at .50 net after overflow and at one second of
all-in work per output. Test how an even factorial
moment of occupied rank count can use a two-rank
sieve normalizer without assuming independence.
Use exact finite controls and outward ball arithmetic
on one low-priority thread. No production draws,
training, GPU or cloud.

### Tail refinement before the first replay

Use the exact-one inert-prime obstruction at the
rank count \(k=2,4,\ldots,128\) and common sieve
level \(2^{55350000}\). Bound the endpoint sum
by a \(k\)-fold divisor average. Build all even
normalizers from the pair normalizer by grouping
least common multiples. Try an exponential bound
at \(x=1+j/n_{\max}\), \(1\le j\le320\), for
the number \(K\) of occupied ranks. Interpolate
odd factorial moments using Cauchy and charge the
entire exponential tail beyond degree 128 with the
last even moment. Test both the full product
and the recursion stopping on the first prime
start, with arbitrary dependence on the output
count of the successful start. Validate the
normalizer inequality and stopped recursion on
small complete finite laws. Retain an occupied
rank only up to its second distinct representation.

Before evaluating the factorial tail, use the parent's
expansion \(1_{p\parallel N}=1_{p\mid N}-1_{p^2\mid N}\)
at each selected prime. This admits a level
\(2^{110720000}\) with at most \(2k\) local signed
choices in the endpoint charge. Keep the original
level as a numerical comparison.

The first amplified 35-start replay reached the grid
endpoint \(j=320\), certifying 5,774 occupied ranks
in the full case and 4,678 stopped. Extend the grid
through 512 at the same degree and verify the
previous controls. Report the grid minimum.

## One-rank result

Under Dirichlet GRH the probability that a given
rank has any exact signed representation satisfies
\[
 \boxed{.00042652324029 < p_{\rm occ}
                      < .00042652328181.}
\]
This holds at every position of the widest sampler.
All primes have one site. A second distinct site
certifies compositeness. Counting at most two
returns per rank therefore gives mean below
**.000852903681720**. Establishing that a rank is
empty or has only one site still requires complete
coverage by the reader.

### Population and support

Take \(r=166096404,\ X=2^{2r},\ D=2^{110730965}\),
\(q=18D,\ Y=105250000\). The [widest odd step](prime_norm_window_wheel_extension.md)
has \(2^{221461820}\le M<(1+2^{-22})2^{221461820}\)
and radical \(W=\prod_{5\le p\le Y}p\).
Write \(B=M/\varphi(M)<11\). For each rank
\(0\le i<2^{18}\) the labels
\[
 N_i(u)=X+1+3D+q(u+iM),\qquad 0\le u<M,
\]
fill the class \(c=X+1+3D\bmod q\) on the
half-open interval \([aX,bX)\) from \(N_i(0)\)
to \(N_i(M)\). Here \(1<a<b<2\), and
\(\ell=b-a=qM/X>2^{-19}\). Use the uniform
law on the \(M/B\) labels prime to \(W\).

Put \(\chi=\chi_{-8}\), equal to \(1\) on
1 and 3 modulo 8, \(-1\) on 5 and 7, and zero
on even inputs. The [norm correspondence](prime_norm_window_thinning.md)
gives \((1*\chi)(N)/2\) signed sites on these
labels, by unique factorization in the Euclidean
ring \(\mathbb Z[\sqrt{-2}]\) and the canonical
signs. The exact indicator \(g(N)\) of occupancy
is one when every prime with \(\chi(p)=-1\)
has even valuation. This includes any composite
with that property. A singleton gives an ordinary
odd mark, so the earlier false-mark debit applies
to a singleton search. If \(C\) is the site count,
\[
       \min(C,2)\le 2g(N)-1_{\{N\ {\rm prime}\}} .
\]
Use \(p_{\rm occ}<.000426523282\) and the
[wide prime-rate lower bound](prime_norm_window_free_period.md)
\((1-10^{-6})\,1.4288242377\cdot10^{-7}\).

### Two equal cuts

For a character \(\xi\bmod q\) put
\[
 F_\xi(s)=\sum_{(n,W)=1}g(n)\xi(n)n^{-s}.
\]
Regard \(\chi\) as lifted to the units of \(q\).
For \(\Re s>1\) the Euler factors give
\[
\begin{split}
 F_\xi(s)^2={}& L_q(s,\xi)L_q(s,\xi\chi)\\
 &{}\cdot\prod_{p\mid W}(1-z_p)(1-\chi(p)z_p)
       \prod_{\substack{p>Y\\\chi(p)=-1}}(1-z_p^2)^{-1},
       \qquad z_p=\xi(p)p^{-s}.
\end{split}
\]
Indeed the occupied series has local factor
\((1-z)^{-1}\) at a split prime and
\((1-z^2)^{-1}\) at an inert prime. The extra
product is absolutely convergent on \(\Re s>1/2\).
The finite factors there do not vanish. Dirichlet
GRH continues the branch from the right throughout
that half-plane, cutting leftward from 1 for just
the principal character and \(\chi\). These two
series agree since \(\chi(n)=1\) on odd occupied
integers. Both character weights at \(c\) are one.

Let \(A(s)=\sqrt{s-1}\,F_1(s)\) continued from
the right, positive on the real cut. With
\(J(s)=\prod_{p>Y,\ \chi(p)=-1}(1-p^{-2s})^{-1}\)
and \(\Gamma=\prod_{p\mid W}(1-\chi(p)/p)\),
\[
 A(1)^2=\frac{2}{9}\frac{\pi}{2\sqrt2}
                 \frac{\Gamma}{B}J(1)
        =\frac{m_0}{3B}J(1),\qquad
 m_0=\pi\Gamma/\sqrt{18}.
\]
Here \(L(1,\chi)=\pi/(2\sqrt2)\) by pairing the
four odd residue classes in the partial fraction
formula for cotangent. The principal omissions at
2 and 3 contribute \(1/3\), and the omission
of 3 from \(L(s,\chi)\) adds \(2/3\).
The tail satisfies \(1\le J(1)\le\exp(1/Y)\)
since \(\sum_{n>Y}(n^2-1)^{-1}<1/Y\).

### Uniform contour error

Set \(\epsilon=2^{-100}\). Convolve the two
indicators of \([a\mp\epsilon,b\pm\epsilon]\)
with two independent uniform densities on
\([-\epsilon/2,\epsilon/2]\) to get \(w_\pm\).
They bracket the desired indicator even at
endpoints, with integrals \(\ell\pm2\epsilon\)
and support in \([1-2\epsilon,2]\). At the upper
endpoint use \(b<1.57\) from the wide label bound.
For \(33/64\le\sigma\le2\) their Mellin transforms
satisfy
\[
         |\widehat w_\pm(\sigma+it)|
                  \le 2^{212}(1+|t|)^{-3}.
\]
For \(|t|\ge1\), integrate by parts three times,
using total variation \(8/\epsilon^2\) for the
third derivative measure and the factor
\(1/|s(s+1)(s+2)|\). For \(|t|<1\) use the support.

An elementary mean square suffices on this contour.
For a nonprincipal character subtract the same
reference term in each full period after the first:
\[
 L_q(s,\xi)=\sum_{a'=1}^q \xi(a')\left[
    (a')^{-s}+\sum_{k\ge1}
       ((kq+a')^{-s}-(kq)^{-s})\right].
\]
The inner tail is bounded by \(3|s|q^{-\sigma}\)
by integration along each difference. Parseval
over all characters on the resulting finite vector
gives the mean square bound
\(2\zeta(2\sigma)+18|s|^2q^{1-2\sigma}\)
for the nonprincipal contribution. Bound the
principal \(L_q\) separately by \(20|s|\) on
the line \(33/64\) and the horizontal edges
\(|t|\ge1\), using
\[
 \zeta(s)=\frac{s}{s-1}
        -s\int_1^\infty\{x\}x^{-s-1}\,dx
\]
and its two omitted factors. The mean absolute
geometric mean of the two \(L_q\)'s is thus
at most \(100(1+|t|)\) by Cauchy.
The square root of the finite correction costs
at most \(2^{6046252}\), and the infinite one
at most \(\sqrt{\zeta(33/32)}<6\).

Start Mellin inversion at 2, express the progression
by character orthogonality, then move to \(33/64\).
The horizontal integrals tend to zero by the above
bounds and the small circle at 1 vanishes. After
division by \(M/B\) the absolute vertical cost is
below \(2^{6046252+230-221461820}X^{33/64}
<2^{-44000000}\). The boundary jump of the inverse
square root gives the two bracketing probabilities,
up to that error, as
\[
   \frac{2BX}{\pi M\varphi(q)}
   \int_0^{31/64}
        e^{-u\log X} A(1-u)\widehat w_\pm(1-u)
                                  \frac{du}{\sqrt u}.
\]
This treats the actual short interval without
assuming equidistribution of a single fixed
wheel class.

### Explicit cut bounds

For \(0\le u\le.01,\ s=1-u\), the regularized
zeta factor is between \(s\) and 1 by the
fractional-part formula. The derivative of
\(L(s,\chi)\) has magnitude at most
\((\log 3)/3^s<.38\): from 3 onward the partial
sums of \(\chi\) have magnitude at most one and
\((\log n)n^{-s}\) decreases. Thus its logarithmic
derivative has magnitude below .35. The two
omissions give a positive logarithmic derivative
between 1 and 2 for \((1-2^{-s})(1-3^{-s})^2\).
The tail \(J\) costs less than .001 by the
integral bound \(4(\log Y+2)/(.98Y^{.98})\).

The finite factors at a wheel prime are
\((1-p^{-s})^2\) or \(1-p^{-2s}\), increasing
in real \(s\). For their square root the total
logarithmic derivative lies between zero and
\[
 \sum_{p\mid W}\frac{\log p}{p^s-1}
   \le \frac{1}{.63}\sum_{p\le Y}\frac{\log p}{p}
   <18.5/.63.
\]
Indeed \(Y^{-.01}-1/5>.63\) and
\(\sum_{p\le Y}\lfloor Y/p\rfloor\log p\le\log(Y!)\).
Use \(\log(Y!)\le Y\log Y-Y+1+\log Y\) and
\(\log(6W)<\log6+151846106\log2\).
In the upper direction the omission derivative
alone more than pays for the \(L\) and \(J\)
uncertainties and the small extension of the
support below 1. In the lower direction use
\(s\ge e^{-1.1u}\) and \(2^{-u}\ge e^{-u}\).
Consequently
\[
 \begin{aligned}
 A(1-u)\widehat w_+(1-u)&\le A(1)(\ell+2\epsilon),\\
 A(1-u)\widehat w_-(1-u)&\ge A(1)(\ell-2\epsilon)e^{-34u}.
 \end{aligned}
\]
On the rest of the cut, \(A(s)<9\) by the
nonnegative partial sums of \(\chi\) bounded
by two, the regularized zeta bound, and
\(J(s)<33\). Here \(\widehat w_\pm(s)<4\ell\).
The factor \(X^{-.01}\) makes this piece and
the extended Gaussian tails smaller than
\(2^{-1000}\) after normalization.

Use \(\int_0^\infty e^{-vu}du/\sqrt u=\sqrt{\pi/v}\)
and \(q/\varphi(q)=3\). The support extension
costs less than \(2^{-90}\) absolutely including
both previous remainders, using
\(2\epsilon/\ell<2^{-80}\) and a main bound
below .0005. The resulting enclosure is
\[
  2\sqrt{\frac{3Bm_0}{\pi(\log X+34)}}-2^{-90}
       \le p_{\rm occ}\le
  2\sqrt{\frac{3Bm_0 e^{1/Y}}{\pi\log X}}+2^{-90}.
\]
The [ball replay](prime_norm_window_wheel_density.py)
uses the two wheel intervals in the
[site study](prime_norm_window_wheel_sitecost.md),
enlarging the annular mean by \(2^{-410}\)
at both ends. The unrounded lower expression
exceeds .00042652324029512 and the upper
is below .00042652328180667.

## Tail of the two-return list

The 35-start schedule, shortest first, can charge
**4,629 occupied ranks and 9,258 returned sites**
at .50 net. This calculation allows complete
dependence between occupancy and the presence of
a prime within the successful start. It uses the
same success and proof model as the whole-site
comparison. A generator must be able to skip the
rest of a rank after two distinct sites.

### Even factorial moments

Let \(K\) count occupied ranks of one start of
length \(n\). Fix \(k\le128\) distinct ranks.
At an inert prime \(p>Y\) the event that any label
has valuation exactly one has local mass
\[
               g_k(p)=k(p-1)/p^2 .
\]
The root classes are disjoint modulo \(p\), since
rank differences have prime support in \(6W\).
Occupancy of all \(k\) ranks excludes these events.
For squarefree products of such primes put
\(h_k(p)=g_k(p)/(1-g_k(p))\) multiplicatively
and \(G_k(Z)=\sum_{d\le Z}h_k(d)\). Use the
[Selberg square](prime_norm_window_thinning.md)
on the events, with coefficient
\[
 \lambda_d=\frac{\mu(d)}{g_k(d)G_k(Z)}
                    \sum_{d\mid l,\ l\le Z}h_k(l).
\]
Then \(\lambda_1=1,\ |\lambda_d|\le1\) by adjoining
all divisors of \(d\) to each cofactor of \(l/d\).
The quadratic main form is \(1/G_k(Z)\) by the
same divisor inversion as in the reference.

Count over the original \(M\) consecutive starts.
Before expanding the nonnegative square, upper-bound
the passing indicator by even Bonferroni through
128 wheel primes. Each term prescribes one class
per prime. The wheel main factor normalized by
the passing probability is at most
\(1+12(2.5)^{128}/128!<1+2^{-500}\), and there
are fewer than \(2^{2944}\) terms. For \(l=[d,e]\),
expand each valuation-one indicator as the difference
of the multiple-of-\(p\) and multiple-of-\(p^2\)
indicators. There are at most \((2k)^{\omega(l)}\)
signed classes. Each has a counting error at most
one, and the local main densities still give \(g_k(l)\).
Since \(b^{\omega(d)}\) on squarefree \(d\) equals
the \(b\)-fold divisor count,
\(\sum_{d\le Z}b^{\omega(d)}\le Z(1+\log Z)^{b-1}\)
by summing the first \(b-1\) divisors reciprocally
over the ordered product tuples. Thus at
\(Z=2^{110720000}\) the normalized error is at most
\[
       \frac{12\cdot2^{2944}Z^2(1+\log Z)^{4k-2}}M
                <2^{-4500}.
\]
The control directly lists up to
\(k^{\omega(l)}l\) residue classes at \(l^2\),
so \(Z^4(1+\log Z)^{2k-2}\) replaces the two
\(Z\)-dependent factors and \(Z=2^{55350000}\)
still gives this bound.

For the pair normalizer put
\(f=1*(\mu\chi)\) using Dirichlet convolution
and let \(c_*=L(1,\chi)=\pi/(2\sqrt2)\).
Then \(f*\chi=1\) and \(f(p^a)=1-\chi(p)\)
for \(a\ge1\). The partial sum of \(\chi\) is
nonnegative and equals one on \([1,3)\). Hence
\(\sum_{t/3<l\le t} f(l)\le t\) by summing
\(f*\chi\) up to \(t\). Iterating gives
\(\sum_{l\le t} f(l)\le3t/2\). The tail of the
character harmonic sum has magnitude at most
\(2/t\) by the partial sums in \([0,2]\).
Consequently
\[
 \log t\le\sum_{m\le t}\frac1m
     \le c_*\sum_{l\le t}\frac{f(l)}l+3.
\]
Stripping the factors through \(Y\) costs
\(2B\Gamma\). At a larger inert prime the total
positive-power weight \(2/(p-1)\) equals
\(h_2(p)(1+1/(p-1)^2)\). Grouping by radical,
\[
 G_2(t)\ge\frac{\log t-3}{2c_*B\Gamma}
                        \exp(-1/(Y-1)).
\]

For \(k=2j\) use the independent inequality
\(1+h_{2j}(p)\ge(1+h_2(p))^j\), from
\(1-jg_2(p)\le(1-g_2(p))^j\). Group \(j\) indices
of size at most \(Z^{1/j}\) by their least common
multiple, allowing repeated prime factors across
indices. Its local weight is bounded by \(h_{2j}\)
and its size by \(Z\). Therefore
\(G_{2j}(Z)\ge G_2(Z^{1/j})^j\). Using
\(2c_*\Gamma=3m_0\), the two error charges and
outward rounding, the falling factorial moments
obey
\[
 E(K)_{2j}\le n^{2j}(\theta j)^j,\qquad
 1\le j\le64,\quad
 \theta=\begin{cases}
  8.6\cdot10^{-7}&\text{listed residue classes},\\
  4.3\cdot10^{-7}&\text{signed differences}.
 \end{cases}
\]
The replay checks that each \(\theta\) exceeds
\(3Bm_0\exp(1/(Y-1))/(\log Z-192)\) by the
needed margin. The unrounded ratio exceeds
\(2^{-22}\), so even its 64th power absorbs
the absolute endpoint error with the stated
small relative cushion.

### An exponential bound allowing early stopping

Take \(m_0'=1,\ m_1'=n\cdot.000426523282\) and
the preceding bounds for \(m_{2j}'\). For odd
\(k=3,5,\ldots,127\) use
\[
 m_k'=m_{k-1}'+\sqrt{m_{k-1}'m_{k+1}'}.
\]
This follows from \(y\le1+\sqrt{y(y-1)}\) at
nonnegative integers \(y=K-k+1\) when
\((K)_{k-1}>0\), then Cauchy. For \(x>1\),
\[
 E x^K\le U_n=\sum_{k=0}^{127}\frac{m_k'}{k!}(x-1)^k
      +\frac{m_{128}'}{128!}(x-1)^{128}x^{n-128}.
\]
Indeed each term of degree at least 128 is
covered by first designating 128 of its factors.

For each start let \(S\) mean that at least one
prime is present. Use the [same rate bounds](prime_norm_window_wheel_sitecost.md)
\[
 l_n=n(1-10^{-6})p_--12.000099\,n(n-1)p_+^2/2,\qquad
 u_n=n(1+10^{-6})p_+ .
\]
The ideal cost stops after the first successful
start including *all* its occupied ranks. On
the complement of the charged failures the
singleton search costs at most this much.
Let \(V\) upper-bound the expected exponential of
the stopped cost times the indicator of eventual
success on the remaining starts. Start from zero
at the end. Independence across starts gives
the preceding value as at most
\[
 U_n+
 \begin{cases}
   (1-u_n)(V-1),&V<1,\\
   (U_n-xl_n)(V-1),&V\ge1 .
 \end{cases}
\]
In fact the recursion uses \(E x^K\) plus
\((V-1)E[x^K1_{S^c}]\). This latter expectation
lies between \(1-u_n\) and \(U_n-xl_n\) since
success implies \(K\ge1\). No independence
between the work and success of one start is used.

With \(L=1-\prod_n(1-l_n)\) over the scheduled
starts, overflow on a success at cap \(C\) has
probability at most \((V-L)/(x^{C+1}-1)\).
For a complete run instead use
\((\prod_n U_n-1)/(x^{C+1}-1)\). Require this
at most
\[
      L-.502002-Np_+/2^{23}-2^{-59}-2^{-259}
\]
for \(N\) total positions. These are the previous
execution, false, proof, seed and digit charges.
Each cap pays for \(2C\) returned sites, including
the successful start. The replay tests
\(x=1+j/n_{\max}\) through \(j=512\).

| Starts | Method | Full occupied cap | Stopped occupied cap | Stopped returns |
|---:|---|---:|---:|---:|
| 35 | Listed classes | 6,375 | 5,283 | 10,566 |
| 35 | Signed differences | 5,545 | 4,629 | 9,258 |
| 256 | Listed classes | 8,358 | 5,358 | 10,716 |
| 256 | Signed differences | 7,891 | 5,294 | 10,588 |

The 35-start order has two lengths 65,536, one
131,072 and 32 lengths 262,144. All 256 starts
in the other plan have length 65,536. The stopped
signed-difference minima occur at grid indices
392 and 25. The pre-overflow net floors are
.621745254467 and .894947936661, respectively.

### Matched cost comparison

Use 75 reserve days, one CPU second, 4,999,094.86
projected T4 seconds for the deterministic primary
and independent replay, 4,700 seconds per start
and .0010003 per position. Charge all inputs,
up to 968,895,865 or 7,086,781,184 seed bytes,
even on early exit. At .50 net in a 365.25-day
budget this permits 2,150.07 and 1,781.12 seconds
per returned site respectively. Those prices
must include locating occupied ranks, proving
exhaustion at singletons and empty runs, skipping
extra sites, setup overruns, decoding, transfers
and records. No measured reader achieves these
prices.

At one assumed second per output, compare to
the [stopped full-site calendar](prime_norm_window_wheel_sitecost.md)
on the identical draws, charging all the same
fixed costs and using .50 net in both cases.

| Starts | Prior output cap | Prior years | Two-return years | Time saved | Speedup |
|---:|---:|---:|---:|---:|---:|
| 35 | 45,865,100 | 1.82261 | .36953 | 79.73% | 4.932× |
| 256 | 16,840,657 | .93606 | .40275 | 56.97% | 2.324× |

Both the stronger tail calculation and changed
output contract enter this comparison. The time
to generate a certified rank remains the decisive
unmeasured cost.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_wheel_density.py
~~~

The three timed runs used .68 CPU seconds and
.98 summed wall seconds, with peak RSS 29,523,968
bytes. The [replay](prime_norm_window_wheel_density.py)
checked 474 occupied and 436 empty labels, with
31 sites beyond the second. Omitting the inert
correction changed eight coefficients. The two
orthogonality checks, 20 normalizer bounds and
60 stopped expectations passed. The physical
arithmetic uses 180-bit real balls. The marginal
proof and the full calendar need independent review.
