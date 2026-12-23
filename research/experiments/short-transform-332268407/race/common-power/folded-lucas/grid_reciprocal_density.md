# A prime probability bound from the reciprocal grid

The seven-prime pattern in Prime Grid takes quotients by consecutive
integers. Keep that feature and let the offset of the row vary. In the
new family, **512 rows of 11,200 positions** have a probability above
**50.23080847%** of containing a prime with over 100 million digits and
a passing proof witness. After trial division through 100 million,
counting any run with over **4,990,000** survivors as a failure still
gives a bound above **50.11134786%**. These are probabilities before
sampling. The replay checked the bounds and a small complete example.
Locating and proving a prime at full size remains expensive.
[Grid observation](grid_reciprocal_runs.md) · [Replay](grid_reciprocal_density.py)

The [position decoder](grid_reciprocal_score.md) applies the one-row estimates below to 620 rows and needs two rounded sums to select a candidate. Its success bound assumes those sums can be computed to the specified precision.

## Sampling 5,734,400 positions

Put \(N=332192810,\ X=2^N,\ H=2^{N+44}\) and define
\[
 B=2^{23},\quad t=11200,\quad P_x=\prod_{p\le x}p,\quad
 W=P_B\operatorname{lcm}(1,\ldots,t),\quad
 M(x)=P_x/\varphi(P_x).
\]
The two factors of W have 12,097,366 and 16,158 bits respectively.
Their product has 12,113,524 bits. Multiplication of the 564,163 primes
and of their predecessors gives
\(C=M(B)=28.39506469136679326679\ldots\).

Draw one q as the product of 216,697 independently generated, certified
512-bit primes from the 573 grid seeds. Abort on a repeated factor.
Use the specified sampling distribution, including the fallback after
a chain exhausts its budget. Define \(K=\lceil BX/(qW)\rceil\).
For each row draw c uniformly in \([0,W)\) subject to
\(\gcd(1+qc,W)=1\), and independently draw k uniformly in \([K,2K)\).
Make the 512 draws of the pair \((c,k)\) independent given q.
[Step sampler and discrepancy](grid_radial_seed.md#distribution-of-the-product)

The random offset \(A=1+qc\) gives the row
\[
 n_d=A+q(W/d)k,\qquad d\,n_d=qWk+Ad,\qquad 1\le d\le t.
\]
Every denominator divides W and \(P_B\mid W/d\), so every prime factor
of every label exceeds B. The products \(d\,n_d\) form a progression
of step A. In a wheel \(P_B\operatorname{lcm}(1,\ldots,B)\), the
second factor has 12,101,880 bits. Restricting that factor to the
selected denominators through t saves 12,085,722 bits in its size.
For \(u=110948864\), the factor sizes imply
\[
 2^{110732167}\le q<2^u,\quad q^3>H,\quad qW<X,\quad
 K>2^R,\qquad R=N+23-u-12113524=209130445.
\]
Since \(d\le t<B\) and \(k<2K\), each label lies between X and
\(qW(2K+1)<(2B+3)X<2^{N+25}\). All have 100,000,001 through
100,000,008 digits.

## Why the shift supplies a prime count

Write \(\theta(y;m,r)\) for the sum of the natural logs of primes at
most y congruent to r modulo m. The seed calculation includes scale
\(a=1\) in its discrepancy estimate. Except on an event of probability
below \(2^{-38}\), including abort, it supplies
\[
 \sup_{y\le3H}
 |\varphi(2q)\theta(y;2q,1)-\theta(y;2,1)|\le H2^{-100}.
\]
Fix such a q. This is the only distribution estimate needed at a
modulus involving q. [Bounds replay](grid_radial_seed_bounds.py) ·
[Maximal character estimate](grid_circle_vaughan.md)

For fixed d put \(m=W/d\) and \(h=c+mk\), so \(n_d=1+qh\).
Each h has at most d representations as \((c,k)\). All lie in the
outer interval below, and the inner interval has all d representations
whenever the label is coprime to W.
\[
 I_{\rm out}=[mK,m(2K+d-1)),\qquad
 I_{\rm in}=[m(K+d-1),2mK).
\]
Indeed, writing \(h=r+mj\) with \(0\le r<m\), the possible pairs are
\(c=r+mi,\ k=j-i\) for \(0\le i<d\). Since \(P_B\mid m\), either
all these shifts satisfy the coprimality condition or none do. Every
prime label in these intervals qualifies. There are \(\varphi(W)K\)
equally likely pairs. In particular a specified integer at any position
has probability at most \(d/(\varphi(W)K)\le(d/B)Cq/X<q/X\).

For either interval \([h_0,h_1)\) take \(y_i=1+q(h_i-1)\). Primes
represented here are exactly those in \((y_0,y_1]\) congruent to 1
modulo \(2q\), since q is odd and they exceed 5. Put
\(\Delta=y_1-y_0\). The two choices have
\(\Delta=qm(K\pm(d-1))>X\) and
\((y_0+y_1)/\Delta<4\) since \(K>16t\) and \(15B>16t\).

Sum the explicit error \(y/(840\log y)\) over the 32 reduced classes
modulo 120 at both endpoints. The contributions from 3 and 5 cancel.
The discrepancy above then gives a log-weighted count between
\(\Delta(1\pm\delta)/\varphi(q)\), with
\[
 w=(N-1)\log2,\quad v=\log H,\qquad
 \delta=\frac{4\cdot32}{840w}+2^{45-100}.
\]
The endpoints exceed \(X/2>8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Use the inner interval for the lower bound and the outer for the
upper, divide by v and w respectively, and multiply by \(d/(\varphi(W)K)\).
Here \(dm=W\), \(1<q/\varphi(q)<1+2^{-492}\), and
\(\delta+2t\,2^{-R}<2^{-28}\). Thus
\[
 a=\frac{C(1-2^{-28})}{v}
 \le\Pr(n_d\ {\rm prime}\mid q)\le
 a_+=\frac{C(1+2^{-28})(1+2^{-492})}{w}.
\]

## Two positions in the same row

Fix c and two distinct denominators d and e. For a prime p let
\(\nu(p)\) count forbidden residues of k for the product \(n_dn_e\).
Primes dividing \(qW\) have none. Otherwise \(p>B\) and the two
residues are \(-Ad/(qW)\) and \(-Ae/(qW)\) modulo p. They coincide
exactly when \(p\mid A\), since \(0<|d-e|<p\). A shared divisor can
therefore occur when p divides both A and k.

Set \(z=K^{0.49999}<X\) and
\[
 G=\sum_{\substack{f\le z\\f\ {\rm squarefree}}}
       \prod_{p\mid f}\frac{\nu(p)}{p-\nu(p)},\qquad
 J(A)=\prod_{\substack{p>B\\p\mid A}}\frac{p}{p-1}.
\]
Selberg's upper weights give conditional probability at most
\(1/G+z^2(1+\log z)^2/K\) that the two labels are prime. Indeed the
weights have magnitude at most one. The error for two squarefree
indices f and g is bounded by \(\tau(f)\tau(g)/K\) by counting
forbidden classes modulo their lcm, and
\(\sum_{f\le z}\tau(f)\le z(1+\log z)\).
[Weight identities](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)

Group the terms \(1/(ij)\) for \(ij\le z,\ (i,qWA)=(j,qW)=1\)
by the radical of \(ij\). Discarding the size cutoff inside a group
gives local factors zero, \(1/(p-1)\), or
\((1-1/p)^{-2}-1\le 2/(p-2)\), according to \(\nu(p)\).
Thus G dominates this sum. Restoring excluded prime powers in i and j
costs at most \(C^2(q/\varphi(q))^2J(A)\) by geometric summation.
The unrestricted harmonic sum is at least \((\log z)^2/2\) by
integration. [Pair calculation](grid_radial_common_density.md#correlation-between-two-scales)

To average \(J(A)\), write \(D=u+12113524+1\), so \(A<2^D\).
For \(B<p\le B^3\) with \(p\nmid q\), inclusion-exclusion over
divisors f of \(P_B\) counts admissible c with \(p\mid A\).
The simultaneous congruences \(fp\mid1+qc\) give \(W/(fp)\)
solutions up to error one. Thus
\[
 \Pr(p\mid A)\le 1/p+2^{564163}/\varphi(W).
\]
If \(p\mid q\) the probability is zero. There are at most \(D/69\)
prime divisors above \(B^3\), and \(\log(p/(p-1))\le1/(p-1)\).
Using \(\sum_{j>B}1/(j(j-1))=1/B\) gives
\[
 \mathbb E\log J\le 1/B+B^3\,2^{564163}/\varphi(W)
                      + D/(69(B^3-1))<1/B+2^{-46}.
\]
Pointwise \(\log J\le D/(23B)<1\), hence
\(J\le1+2\log J\) and \(\mathbb E J<1+2^{-21}\).
The rounding error is below \((1+v)^2 2^{-0.00002R}<2^{-3000}\).
The resulting upper bound for each ordered pair is
\[
 b=\frac{2C^2(1+2^{-492})^2(1+2^{-21})}
          {(0.49999 R\log2)^2}+2^{-3000}<3.069791\cdot10^{-13}.
\]

## How many hits to expect

If Y counts prime positions in one row then
\(\mathbb E Y\ge ta=\mu\) and \(\mathbb E[Y(Y-1)]\le t(t-1)b=F\).
The integer inequality \(1_{Y>0}\ge Y-Y(Y-1)/2\) gives a row
probability at least \(\mu-F/2>0.00136191167\). Conditional on q the
rows are independent. With \(s=512\) and Z the total prime appearances,
\[
 \mathbb E[Z(Z-1)\mid q]\le sF+s(s-1)(ta_+)^2<0.518806762.
\]
This counts positions, including repetitions across rows. The
probability of an empty row is at least \(p_0=1-ta_+\), and that of
exactly one hit is at least \(p_1=\mu-F\) since
\(1_{Y=1}\ge Y-Y(Y-1)\). For j single-hit rows and the rest empty,
a lower bound is \(\binom{s}{j}p_1^j p_0^{s-j}\).

At any prime n take a fresh uniform witness in \([1,n)\).
Raising it to \((n-1)/q\) gives a uniform member of the order-q
subgroup, even if k or \((n-1)/q\) shares factors with q.
Testing the complementary powers for every prime factor of q and
applying the cubic discriminant check proves primality deterministically
on acceptance. The chance of a missed prime order at one position
is at most \(216697/2^{511}<2^{-493}\). Allow \(2^{-470}\) across
all positions by a union bound.
[Full order certificate](grid_radial_order_tree.md#certificate)

Subtract \(2^{-38}+2^{-470}\) once for the sampler and witnesses.
The lower bound for any hit is
\(1-(1-\mu+F/2)^s-2^{-38}-2^{-470}>0.5023080847\).
For the last row of the table, subtract another
\(0.518806762/(16\cdot15)\) for \(Z\ge16\).

| Prime appearances with passing witnesses | Probability lower bound |
|---|---:|
| Exactly one | 33.9242286% |
| One through three | 48.2416969% |
| One through fifteen | 50.014% |

## Optional cap after trial division

Let \(x=10^8\). Count overflow of the cap as failure. To bound its
probability, shorten the k interval to a multiple of \(P_x/P_B\).
The variation cost over s rows is at most
\(s\,2^{2x+\lceil\log_2 x\rceil-R}<2^{-9000000}\), using the
[binomial bound for the primorial](grid_circle_certified.md#placing-the-grid).
This comparison leaves the sampling rule above in force.

On complete periods, a position survives with probability \(r=C/M(x)\).
Conditional on c a pair survives with probability at most \(r^2J(A)\),
since \(1-2/p\le(1-1/p)^2\) and a shared root costs a factor
\(p/(p-1)\). Trial primes here are smaller than every prime factor
of q. For the total number S of survivors, independence across rows
gives
\[
 \mathbb E S=s t r,\qquad
 \operatorname{Var} S\le st\big[r(1-r)+(t-1)r^2\,2^{-21}\big].
\]
The bounds \(e^\gamma\log x(1\pm0.2/\log^2 x)\) for \(M(x)\)
give \(0.8649673<r<0.8659876\). With unrounded values the mean is
below 4,965,920 and the standard deviation below 832.31.
Chebyshev's inequality at 4,990,000 and the variation cost above
leave probability over 0.5011134786 of a prime with a passing witness
and at most that many survivors. The charge applies jointly since
trial division preserves every prime label.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## Replay

The control used \(q=101\cdot103,\ B=5,\ t=4,\ X=2^{26}\).
It enumerated all 96 shifts and 90 multipliers. FLINT and the order
certificate agreed on 34,560 positions. There were 6,939 prime
appearances in 5,092 rows, including 6,848 prime appearances in the
complete interiors. Direct multiplicity counts matched the formula
for every interior h. For trial primes 7 and 11 the complete-period
first and second counts agreed for every shift, including the 23
shifts with a shared root. The large-parameter checks use Arb intervals
and integer products without drawing the giant candidates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_density.py
~~~
