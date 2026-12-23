# How much can a model learn from the actual remainders?

Even with free screening through \(2^{84}\), one broad class of
remainder models needs **at least 512,086 candidate tests** for a 50%
chance of finding a prime in the full grid. The upper bound in 14 tests
is **0.001895%**. This includes models that exploit every possible
nonzero remainder. The proof uses the actual primes in the interval
and holds for every allowed certified step.

Take any sum of decision trees. A path in any one tree may ask up
to 1,024 adaptive questions of the form "what is the remainder of
this label modulo u?" for any integers \(1\le u\le2^{84}\). Give
leaves arbitrary real or complex values. Sample a surviving position
in proportion to the squared magnitude of the sum. The tree count,
training data and coefficient sizes are unrestricted. Each path is
periodic in the grid index with period dividing the product of its
moduli, so its rational Fourier denominators are at most
\(2^{86016}\), with every prime factor at most \(2^{84}\).
Every nonnegative sum of such squared scores is also covered by mixing.
Every draw uses a distribution normalized over the stated interval.
An extra stage selecting just the highest score, arbitrary nonlinear
functions of the total, or new information from a primality test on
each position would require separate analysis.

[Arithmetic and reduced checks](grid_select_extension.py) ·
[Held-out fitting](grid_select_learn.md) ·
[Exact classical sampler](grid_select_recursive.md) ·
[Random supports and periodic covers](grid_select_sparse.md)

## Results for arbitrary rational waves

Use the [full interval](grid_select_fourier.md#full-interval) with
\(M\ge2^{221243944}\) labels \(n_k=L+mk\), \(m=2q\), where q is a
product of 216,697 distinct certified 512-bit primes. Every label has
100,000,001 digits. We require only \(q/\varphi(q)<1+2^{-492}\)
and the given sizes. We can dispense with the distribution assumption
on q for these upper bounds.

Write \(e(x)=\exp(2\pi i x)\). Let
\(f(k)=\sum c_{a,d}e(ak/d)\) on \(0\le k<M\). Use distinct reduced
frequencies of denominator \(d\le D=2^b\), merging any aliases in k.
The coefficients can differ for every numerator. Include prime powers
and factors of m. Let R count the different denominators. The first
table applies to selection proportional to \(|f|^2\) on the full grid.
It also allows the stated small loss of the original projected sampler
when its spacing and erasure assumptions hold and each randomly
selected block uses the restriction of the same global wave.

| Maximum b | Denominator count allowed | Upper chance in 14 draws | Necessary draws for 50% |
|---:|---:|---:|---:|
| 64 | All | 0.001083% | 896,155 |
| 1,024 | All | 0.013232% | 73,335 |
| 5,000,000 | All | 47.668% | 15 |
| 16,146,276 | \(2^{128}\) | 0.004847% | 200,205 |
| 110,600,000 | \(2^{128}\) | 18.975% | 47 |
| 110,600,000 | \(2^{30}\) | 13.674% | 66 |

At \(b=5343384\) even the unrestricted count has a ceiling below
49.999995%. Increasing b by one crosses this particular upper bound.
This is a necessary size in this model. It does not assert that this
size is sufficient. The signed construction gives a separate
[conditional sufficient size](grid_select_fourier.md#trials-and-costs).

## Results after a divisibility screen

Use exact real-space weights on positions surviving all primes through
\(Z=2^{84}\). Allow every frequency whose denominator is at most
\(2^b\) and has prime factors only through Z or dividing m.
The last two rows allow even the interval and coefficients to be
chosen after looking at the block. Their bounds hold on every block
of the given length inside the grid.

| Minimum interval bits | Maximum b | Upper chance in 14 draws | Necessary draws for 50% |
|---:|---:|---:|---:|
| 221,243,944 | 84 | 0.001894% | 512,484 |
| 221,243,944 | 86,016 | 0.001895% | 512,086 |
| 221,243,944 | 16,146,276 | 0.002218% | 437,682 |
| 221,243,944 | 110,600,000 | 9.141% | 102 |
| 32,292,712 | 84 | 0.012973% | 74,802 |
| 32,292,712 | 16,000,000 | 1.423% | 678 |

Weights and support may change after each previous draw. Each bound
on a per-draw probability u holds conditionally on that history, so
the probability through j draws is at most \(1-(1-u)^j\). Empty
distributions count as misses. These are limits on candidate selection.
The time for [certification](grid_radial_order_tree.md) is additional.

## A basis on the surviving positions

For an extension cutoff \(Y\ge D\), consider the positions where
\(n_k\) avoids every prime \(p\le Y\). Every prime label is there
because \(n_k>Y\). By the Chinese remainder theorem, a complete
reduced numerator group at d is the tensor product of the local groups
at its exact prime powers. Pad the original coefficient array with zeros.
For each local group use these orthonormal changes of coordinates in
coefficient space.

* For \(p\mid m\), retain all the original modes. The label is always
  a unit at p.
* For \(p\nmid m\), shift the local index by the forbidden root
  \(k_0=-L/m\bmod p\). At denominator p the normalized sum of all
  \(p-1\) shifted nonzero modes equals \(-1/\sqrt{p-1}\) off the root.
  Retain the \(p-2\) orthogonal contrasts whose coefficients sum to zero.
  Each contrast vanishes at the forbidden root.
* At \(p^a,\ a\ge2,\ p\nmid m\), group numerators by their reduction
  modulo \(p^{a-1}\). Each group of p shifted modes has a constant
  direction that vanishes off the forbidden root by the geometric sum.
  The other \(p-1\) directions vanish on the root.

Discard the directions vanishing on all surviving positions. The
remaining components have a retained denominator h built from the
unchanged modes and contrasts, a local basis index i, and an additional
squarefree scalar denominator s coprime to mh. Their full denominator
is \(hs\). Write \(B_{hi}\) for the retained mode. The scalar
component equals \(g_s=\mu(s)/\sqrt{\varphi(s)}\) at every survivor.
The original coefficient vector \(z_{his}\) now contributes
\(C_{hi}B_{hi}\) there, with \(C_{hi}=\sum_s g_s z_{his}\).
On all integer positions the individual retained modes are orthonormal
under complete-period averaging. On the surviving classes they remain
orthogonal, each with conditional squared norm
\(P_h=h'/\varphi(h')\), where h' removes all prime powers shared with m.
This follows by deleting the zero root values at each retained contrast.

Define
\[
 G_j(x)=\sum_{\substack{s\le x\\(s,j)=1}}\mu^2(s)/\varphi(s).
\]
Among coefficient arrays through Y preserving these same values on
all surviving classes, the least squared norm comes from replacing
the components at \(hs\le Y\) by
\(C_{hi}g_s/G_{mh}(Y/h)\). Its contribution to squared norm is
\(|C_{hi}|^2/G_{mh}(Y/h)\). This is Cauchy–Schwarz with equality.
The extension agrees with f on every prime label in the actual finite
interval. Any additional dependencies on a short interval can only
offer further choices of extension.

With \(\mathcal S\) the initial denominator set and
\(G_{h,\mathcal S}=\sum_{hs\in\mathcal S,(s,mh)=1}g_s^2\), the
output to input ratio of squared coefficient norms is at most
\[
 \max_{h\le D} G_{h,\mathcal S}/G_{mh}(Y/h).
\]
This comparison permits independent coefficients even in incomplete
numerator groups. For the uniform distribution over all surviving
classes the largest squared gain in a complete divisor-closed
squarefree catalog coprime to m is already attained by the constant
sector \(h=1\). Indeed \(P_h=\sum_{r\mid h}1/\varphi(r)\) there and
each \(rs\) in the expansion of \(P_hG_{h,\mathcal S}\) is a distinct
member of the same catalog.

## Passing to actual primes in the interval

For denominators through Y the frequencies have circular spacing
at least \(Y^{-2}\). A geometric sum bounds each off-diagonal entry
of the M-position normalized Gram matrix by
\(1/(2M\|\theta_i-\theta_j\|)\). Summing on both sides gives a
row error at most
\[
 E(Y)=(1+2\log Y)Y^2/M .
\]
Thus the average squared value differs from the coefficient norm
squared by at most that relative error. Bound the prime numerator
by the entire interval energy of the extension. For
\(Y=2^y,\ y=110621928\), \(E(Y)<2^{-60}\).
For the original wave \(E(D)<2^{-132}\) at the stated sizes.

The harmonic sum through x is at least \(\log x\). Splitting each
integer into a part supported on primes dividing mh and a coprime
part, then grouping the latter by its radical, gives
\[
 P_h G_{mh}(Y/h)\ \ge\ (1-2^{-492})\log(Y/h)/2 .
\]
Here h' is odd because \(2\mid m\). The following three upper bounds
apply to \(P_hG_{h,\mathcal S}\).
\[
 7.473+\tfrac12\log D,\qquad
 66+\tfrac12\log(D/h),\qquad
 69+\tfrac12\log R .
\]
For the first multiply by \(P_h=\sum_{r\mid\operatorname{rad}(h')}
1/\varphi(r)\). The distinct odd squarefree terms \(rs\) all lie
through D. Apply the [radical sum bound](grid_select_fourier.md#can-a-smaller-list-reproduce-the-gain).
The other two bounds are proved below.

Dividing by the harmonic lower bound gives the three ratios used
in the replay. In the middle one
\((132+\log(D/h))/\log(Y/h)\) decreases with h because
\(\log(Y/D)>132\). For the other two take \(h\le D\) in the
denominator. Multiply the smallest bound by \(1+E(Y)\) to obtain
a bound A on prime mass normalized by input coefficient energy.
The first table uses
\((\sqrt A+2^{-52})^2/(1-2^{-132})\), allowing the
[original transform error](grid_select_fourier.md#removing-the-frequency-labels).
For exact classical weights the smaller \(A/(1-2^{-132})\) suffices.

## Uniform bound on the retained modes

For the second bound put \(J=D/h\). For the third use
\(J=\min(D/h,34R)\). If the latter choice drops any terms, each
dropped term satisfies \(P_h/\varphi(s)\le17/s\), giving total
loss under \(1/2\) with at most R terms. Indeed \(h's\) is odd
and at most D. The ratio \(v/\varphi(v)\) for \(v=2h's\) is
at most the inverse Mertens product through \(z=2^{27}\), less than
34, since \(\theta(z)>\log(2D)\) and using the earliest primes
maximizes this ratio. [Explicit theta and product estimates](grid_flat_transfer.md#prime-numerator)

For odd n let \(d(n)=\prod_{p\mid n,\ p\nmid h'}p\). Expanding
geometric series at the primes shows that \(P_hG_{mh}(J)\) is at
most the sum of \(1/n\) over odd n with \(d(n)\le J\). This relaxes
additional exclusions from q. Terms through \(J e^{128}\)
contribute at most \(1+\tfrac12(\log J+128)\).

For the remainder set \(t=1/16,\ V(n)=(n/d(n))^t\), extending d to
all n by the same formula. V is multiplicative with nonnegative
successive prime-power increments. Expanding in divisors and dropping
endpoint floors gives \(\sum_{n\le x} V(n)\le C x\), where
\[
 C=\prod_{p\mid h'}(1+u_p)\prod_{p\nmid h'}(1+u_p/p),
 \qquad u_p=(p^t-1)/(p-p^t).
\]
Summation by parts bounds the remaining mass by
\(J^t\sum_{n>Je^{128}}V(n)/n^{1+t}\le17Ce^{-8}\).

Concavity gives \(u_p\le p^t\log p/[15(p-1)]\).
Using \(\log(z!)\) to bound \(\sum_{p\le z}\lfloor z/p\rfloor\log p\)
and \(\theta(z)<1.0002z\) gives
\(\sum_{p\le z}\log p/p\le\log z+1.0002\).
Also \(\sum_{n\ge2}\log n/[n(n-1)]\le\log2+1\) by telescoping.
For divisors of h' above z use monotonicity of \(x^t/(x-1)\)
and \(\sum_{p\mid h'}\log p\le\log D\). Finally
\(\sum_p u_p/p\le(2/15)\sum_{n\ge2}n^{-23/16}\le32/105\).
Together these give
\[
 \log C\le\frac{z^t}{15}
 \left(\log z+1.0002+\log2+1+\frac{\log D}{z-1}\right)
 +\frac{32}{105}<5.025 .
\]
Hence \(17Ce^{-8}<0.868\) and \(P_hG_{mh}(J)<66+\tfrac12\log J\).
Adding the possible dropped terms proves the third estimate.

## Lower bound for the screened denominator

Let \(Z=2^{84}\) and
\(\mathcal M(Z)=\prod_{p\le Z}(1-1/p)^{-1}\).
All primes of q exceed Z. The complete-period survivor fraction is
\(a=2/\mathcal M(Z)\). With the stated restriction on frequencies,
the collapsed wave \(g=\sum C_{hi}B_{hi}\) equals f on every
survivor, including every prime. Write \(W=\sum |C_{hi}|^2\).
If \(W=0\), the distribution has no surviving weight.

For squarefree odd r supported through Z, the complete-period mean
of \(|g|^2 1_{r\mid n}\) equals
\(r^{-1}\sum_{(h,r)=1,i}|C_{hi}|^2\). Each retained contrast at a
prime in r vanishes on its forbidden root, and the other modes are
orthogonal there by the Chinese remainder theorem. In particular
the full-period mean on survivors, counting excluded positions as
zero, is \(a\sum P_h|C_{hi}|^2\).

Inclusion–exclusion through odd order 127 gives a lower bound on
the surviving energy, with complete-period truncation loss at most
\[
 W\left(\sum_{2<p\le Z}1/p\right)^{128}/128!
 \le W\,4^{128}/128!<W2^{-460}.
\]
For each retained term, \(g\,1_{r\mid n}\) has frequency denominators
at most Dr. Its interval error is at most \(W E(Dr)\). Summing at
most \(Z^{127}\) terms costs at most \(W Z^{127}E(DZ^{127})<W2^{-1000}\)
in all rows. Thus the actual survivor denominator is at least
\((1-2^{-450})a\sum P_h|C_{hi}|^2\).
The same extension as before bounds the prime numerator by
\((1+E(Y))\sum |C_{hi}|^2/G_{mh}(Y/h)\). Divide to get
\[
 u\le\frac{(1+E(Y))\mathcal M(Z)}
 {(1-2^{-492})(1-2^{-450})\log(Y/D)} .
\]
For an interval of length at least \(2^w\) take
\(y=\lfloor w/2\rfloor-44\). This proof concerns exact weights
after screening. Conditioning an approximate wave on arbitrarily
rare survival could magnify its error.

## Experimental checks

Five separate grids of 8,192 labels included prime powers, noncoprime
periods, incomplete sets of denominators and all numerators through
a cutoff. The extension retained the original values on every
eligible row to absolute error below \(2\cdot10^{-15}\).
An independent complex least-squares solve recovered the extension
matrix within \(10^{-10}\). Four additional direct exponential-matrix
checks reproduced 177 squared singular values within
\(3.2\cdot10^{-15}\). On a full period of 27,720 positions, the
screened Gram formula matched enumeration of all 11,520 survivors
within \(2.8\cdot10^{-14}\) per entry. The replay checks 20,480
divisor-expansion entries and uses Arb intervals for the large bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_extension.py
~~~
