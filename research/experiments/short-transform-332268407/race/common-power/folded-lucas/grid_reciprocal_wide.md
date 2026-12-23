# A wider wheel for the reciprocal grid

The [fixed template](grid_reciprocal_template.md) reuses this wheel with extra powers of two to keep every row's spacings identical.

Use 5,000 consecutive denominators in each row. Enlarging the wheel
through 150 million makes the random shift long enough to sieve directly.
It also makes the two congruences for each label pick out a unique integer
in the search interval with extremely high probability.

| Event | Independent rows given q | Positions | Probability greater than |
|---|---:|---:|---:|
| At least one prime | 959 | 4,795,000 | 50.00691514% |
| One or two rows with one prime each, every other row empty | 1,128 | 5,640,000 | 50.01281353% |

Both bounds include successful order witnesses and the uniqueness
condition in every row. The first experiment can be the prefix of the
second. The second event is sufficient for decoding with the two
weighted sums. The probabilities describe a fresh draw. Computing the
sums accurately and verifying a proposed prime are additional work.
[Grid observation](grid_reciprocal_runs.md) · [Two sums](grid_reciprocal_score.md) · [Interval replay](grid_reciprocal_wide.py)

## Draw and size bounds

Set \(N=332192810,\ X=2^N,\ H=2^{N+44},\ B=2^{23}\). Use
\[
 t=5000,\qquad Y=150000000,\qquad
 W=\left(\prod_{p\le Y}p\right)\operatorname{lcm}(1,\ldots,t),\qquad
 C=W/\varphi(W).
\]
Draw q once using 216,697 independent prime chains from the 573 grid
seeds, with the prescribed fallback. Abort on a duplicate 512-bit
output. On success q is the product of the certified outputs and
\(2^{110732167}\le q<2^{110948864}\), so \(q^3>H\) and
\(q/\varphi(q)<1+2^{-492}\).
[Seed sampler](grid_radial_seed.md#distribution-of-the-product)

For \(K=\lceil BX/(qW)\rceil\), draw independently in each row
a uniform k in \([K,2K)\) and a uniform c in \([0,W)\) subject to
\(\gcd(1+qc,W)=1\). Use integers throughout. Set
\[
 A=1+qc,\qquad R=qWk,\qquad n_d=A+R/d,\qquad 1\le d\le t.
\]
There are \(\varphi(W)\) admissible shifts since q is a unit modulo W.
Every \(W/d\) contains the entire primorial through Y, so each label
has all its prime factors above Y.

Write \(\theta(Y)=\sum_{p\le Y}\log p\), with natural logarithms.
At this Y the explicit estimates give
\[
 |\theta(Y)-Y|<0.05Y/\log^2 Y,\qquad
 C_-<C<C_+,\qquad C_\pm=e^\gamma\log Y(1\pm 0.2/\log^2 Y).
\]
The first bound applies for \(Y\ge122568683\). Both bounds on C
apply for \(Y\ge2973\). The lcm has 7,211 bits. Consequently
\[
 216380000<\log_2 W<216442000,\qquad 33.51180<C_-<C_+<33.54966.
\]
[Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

We have \(qW<X,\ 2^{4800000}<K\le k<2K<2^{5100000}\).
For the last inequality use \(2K<4BX/(qW)\). Every label lies
above X since \(d<B\), and below \(qW(2K+1)<(2B+3)X<2^{N+25}\).
This gives 100,000,001 through 100,000,008 decimal digits.

## Unique position from the two congruences

The equations for a trial integer m are
\[
 m\equiv1\bmod q,\qquad dm\equiv R\bmod A.
\]
We have \(\gcd(q,A)=\gcd(d,A)=1\), the latter because \(d\mid W\).
The equations therefore select exactly the class \(n_d\bmod qA\).
On \(qA>2H\) this class has just one representative in \([-H,H]\),
namely \(n_d\). In particular a different prime in \([X,H)\)
cannot pass both congruences at that rank.
[Nearby-prime calculation for the smaller wheel](grid_reciprocal_neighbor.md)

If \(qA\le2H\), then \(c\le2H/q^2\). For any successful q the
union bound over all 1,128 rows is
\[
 \Pr(\text{some }qA\le2H\mid q)
 \le \frac{1128(1+2H/q^2)}{\varphi(W)}
 <1128\cdot34(1+2^{N+45-2\cdot110732167})2^{-216380000}
 <2^{-105650000}.
\]
The probability calculation below charges this event once.

## One position

Including abort, the seed calculation gives a bad-step probability
below \(2^{-38}\). For every remaining q its scale \(a=1\) implies
\[
 \sup_{y\le3H}
 |\varphi(2q)\theta(y;2q,1)-\theta(y;2,1)|\le H2^{-100},
\]
where \(\theta(y;m,a)\) sums the logarithms of primes at most y
in the indicated residue class. Fix such a q throughout the estimates.
[Seed discrepancy](grid_radial_seed.md#discrepancy-on-the-920562-scales) · [Maximal estimate](grid_circle_vaughan.md)

For \(m=W/d\), write \(n_d=1+qh,\ h=c+mk\). A specified h
has at most d representations among the \(\varphi(W)K\) pairs.
For a prime label every h in the inner interval has all d
representations. Every possible h lies in the outer interval.
\[
 I_{\rm in}=[m(K+d-1),2mK),\qquad
 I_{\rm out}=[mK,m(2K+d-1)).
\]
Indeed, write \(h=r+mj,\ 0\le r<m\). Each possible shift is
\(r+mi\) with \(0\le i<d\) and the corresponding multiplier is
\(j-i\). All shifts for a prime label are admissible.
[Multiplicity argument](grid_reciprocal_density.md#why-the-shift-supplies-a-prime-count)

For either interval \([h_0,h_1)\), count primes congruent to 1
modulo \(2q\) in \((y_0,y_1]\), where \(y_i=1+q(h_i-1)\).
They are exactly the prime labels in that h interval. Its length
in y is \(\Delta=qm(K\pm(d-1))>X\), both endpoints lie between
\(X/2\) and H, and \((y_0+y_1)/\Delta<4\) since \(K>16t\).
For the small modulus, sum the explicit error \(y/(840\log y)\)
over the 32 reduced classes modulo 120. Primes 3 and 5 cancel
between endpoints. Writing \(w=(N-1)\log2,\ v=\log H\), the
relative error in the log-weighted main term \(\Delta/\varphi(q)\)
is at most
\[
 \delta=\frac{4\cdot32}{840w}+2^{45-100},\qquad
 \delta+2t\,2^{-4800000}<2^{-28}.
\]
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Use the inner interval and divide by v for the lower count, the outer
and w for the upper count. Multiply by \(d/(\varphi(W)K)\) and use
\(dm=W\). The result is
\[
 a=\frac{C_-(1-2^{-28})}{v}
 \le\Pr(n_d\text{ prime}\mid q)\le
 a_+=\frac{C_+(1+2^{-28})(1+2^{-492})}{w}.
\]
Here \(a>1.45539912\cdot10^{-7}\) and \(a_+<1.457043\cdot10^{-7}\).

## Sieve the random shift

Fix k and distinct d,e. Temporarily let c run uniformly through
**all W shifts**. Each prime label implies that c is admissible,
so multiplying the unconditional pair probability by C gives the
desired probability. The effective sieve length is W.

For a prime p the number \(\nu(p)\) of forbidden residues of c
for \(n_dn_e\) is zero at \(p\mid q\), one at \(p\mid W\)
and, for \(p\nmid qW\), one if \(p\mid k\) and two otherwise.
Indeed the labels are both 1 modulo each prime of q and both
\(1+qc\) modulo each prime of W. Elsewhere their difference is
\(qWk(e-d)/(de)\) with \(p>Y>t\), so the two roots coincide
precisely at \(p\mid k\).

Take \(z=2^{108000000}<X\) and
\[
 G=\sum_{\substack{f\le z\\ f\ \mathrm{squarefree}\\(f,q)=1}}
        \prod_{p\mid f}\frac{\nu(p)}{p-\nu(p)}.
\]
The Selberg upper weights have magnitude at most one, leading
coefficient one and quadratic main term \(1/G\). Every pair of
primes survives through z. For indices f,g the number of relevant
residues modulo their lcm is at most \(\tau(f)\tau(g)\), with \(\tau\)
the divisor count. Each residue contributes an endpoint error at
most one. Since \(\sum_{f\le z}\tau(f)\le z(1+\log z)\), the pair
probability after conditioning is at most
\[
 C\left(\frac1G+\frac{z^2(1+\log z)^2}{W}\right).
\]
[Selberg weight identities](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)

To bound G below, sum \(1/(ij)\) over \(ij\le z\) subject to
\((i,qWk)=(j,q)=1\). Group by the radical of \(ij\).
Dropping the cutoff inside a group gives local factors zero,
\(1/(p-1)\), or \((1-1/p)^{-2}-1\le2/(p-2)\), respectively
for zero, one, or two roots. Thus G dominates the restricted sum.
Restoring the excluded prime powers in the two variables costs at
most \(C(q/\varphi(q))^2J(k)\) by geometric summation, with
\[
 J(k)=\prod_{\substack{p>Y\\p\mid k}}\frac{p}{p-1},\qquad
 \log J(k)\le\frac{5100000\log 2}{Y\log Y}<0.001252.
\]
Indeed each such factor costs at most \(1/Y\) in the logarithm.
Use \(J(k)<1.003\). The unrestricted sum is at least
\((\log z)^2/2\) by integrating the harmonic lower bound.
[Harmonic argument](grid_circle_windows.md#probability-that-a-window-works)

Uniformly in k the conditional pair probability is therefore bounded by
\[
 b=\frac{2C_+^2(1+2^{-492})^2\cdot1.003}{(\log z)^2}
   + C_+(1+\log z)^2 2^{216000000-216380000}
 <4.029105\cdot10^{-13}.
\]
The second term is below \(2^{-379000}\). The same b holds on
averaging over k.

## Success and certification

Let L count the prime positions in one row, conditional on a good q.
Set \(\mu=ta,\ F=t(t-1)b\). The first moment is at least \(\mu\)
and the second factorial moment at most F. The pointwise bounds
\(1_{L>0}\ge L-L(L-1)/2\), \(1_{L=1}\ge L-L(L-1)\) and
\(1_{L=0}\ge1-L\) give lower bounds on the probabilities of
a hit, exactly one hit and zero hits, respectively.
\[
 \rho=\mu-F/2>0.000722664188,\quad
 p_1=\mu-F>0.000717628815,\quad
 p_0=1-ta_+>0.999271478594.
\]
Equal values at different ranks count separately.

For each prime label n a fresh uniform witness in \([1,n)\)
raised to \((n-1)/q\) is uniform on the subgroup of order q.
The probability it misses full order is at most \(216697/2^{511}\).
Across all 5,640,000 positions this costs less than \(2^{-470}\).
The complementary powers, gcd and discriminant test give a
deterministic proof on acceptance since \(n<q^3\).
[Order certificate](grid_radial_order_tree.md#certificate)

Let \(\epsilon=2^{-38}+2^{-470}+2^{-105650000}\). Conditional on q
the row draws are independent. With the unrounded estimates,
\[
 \Pr(\text{hit in the prefix with the stated checks})
 \ge 1-(1-\rho)^{959}-\epsilon>0.5000691514.
\]
For \(s=1128\), use the disjoint events that one or two rows have
exactly one prime and every other row has zero. Charging the same
losses gives
\[
 s p_1 p_0^{s-1}+\binom{s}{2}p_1^2 p_0^{s-2}-\epsilon
 >0.5001281353.
\]

## Replay

With \(q=101\cdot103,\ B=5,\ Y=7,\ t=4,\ X=2^{26},\ H=16X\)
the replay exhausted 2,520 shifts and 13 multipliers. All 4,808
ordered prime pairs occurred among the 576 admissible shifts.
Four of those shifts had \(qA\le2H\). Direct reconstruction recovered
all 29,744 labels in the remaining rows from their two congruences.

For \(k=13,\ d=2,\ e=3,\ z=19\) the control checked all three root
counts, including a shared root above Y. Exact rational arithmetic
verified 13 Selberg weights and all 58 distinct lcm counts, the main
term identity and equality between the direct sum of squares and
the expanded sum. The full-size replay uses 160-bit Arb intervals.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_wide.py
~~~
