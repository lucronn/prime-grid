# How much sampling bias still works in 14 draws?

After screening through \(2^{22}\), the largest integer c that gives at
least a 50% chance in 14 draws is **23** in the model below. At \(2^{76}\)
the largest is **25**. Each extra distinct prime divisor multiplies a
label's sampling weight by c. The ordinary distribution on root pairs
has \(c=128\). A generator that reduced the multiplier to 16 while
keeping the same qualifying integers would need at most **six draws**
at the lower cutoff. A practical way to supply those draws remains open.

[Interval arithmetic and finite checks](grid_affine_weighted.py) ·
[Complementary lower bounds on required draws](grid_affine_weight_floor.md) ·
[Root pairs and earlier bounds](grid_affine_root_mass.md) ·
[42-bit result for short lines](grid_affine_two_buckets.md) ·
[Three degree-16 projections](grid_affine_partial_projection.md)

| Trial depth b | Multiplier c | One-draw success above | 14-draw success above | Draws sufficient for 50% |
|---:|---:|---:|---:|---:|
| 22 | 1 | 87.773% | 99.9999% | 1 |
| 22 | 5 | 52.092% | 99.996% | 1 |
| 22 | 6 | 45.720% | 99.980% | 2 |
| 22 | 16 | 12.395% | 84.319% | 6 |
| 22 | 23 | 4.968% | 51.004% | 14 |
| 28 | 1 | 87.939% | 99.9999% | 1 |
| 28 | 16 | 12.776% | 85.246% | 6 |
| 28 | 23 | 5.188% | 52.573% | 14 |
| 76 | 1 | 88.631% | 99.9999% | 1 |
| 76 | 16 | 14.481% | 88.810% | 5 |
| 76 | 25 | 4.878% | 50.351% | 14 |

Conversely the chance in 14 draws is below **49.59629%** at
\((b,c)=(22,24)\) and below **49.62786%** at \((76,26)\), even with
free recognition of primes. Increasing c increases the weight of
composites while each prime keeps weight one. These conclusions
concern the whole progression. The
[polynomial generator](grid_affine_distinct.md) samples a much smaller
family. An individual saved input has a fixed outcome.

## Population and conventions

Take \(N=332192810,\ H=N+2,\ X=2^N,\ M=256\) or \(1241560320\).
Draw a fresh [certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes, charging the duplicate abort.
Put \(S=Mq\), and take all \(n\equiv r\bmod S\) in \(I=(u,v]\), with
\(X\le u<v\le3X,\ L=v-u\ge X,\ (r,S)=1,\ r=1\bmod256q\).
The [original affine population](grid_affine_root_mass.md#which-distribution-is-being-sampled)
at each fixed admissible shift is one example.

An eligible prime is \(p>2^b,\ p=1\bmod256\). A qualifying n has only
eligible prime divisors. This is equivalent to passing the screen and
admitting a solution of \(x^{128}=-1\bmod n\). Define \(f(1)=1\),
\(f(n)=c^{\omega(n)}\) on qualifying n and zero otherwise. Here
\(\omega\) counts distinct prime divisors and \(1\le c\le26\) is an
integer in the estimates. Each draw samples proportionally to
\(f(n)/c\) over this population, independently given q and I. Write
\(R\) for the ratio of total weight to prime count. The success lower
bound for k draws is
\[
 1-(1-1/R_{\rm upper})^k-2^{-60}-k\cdot216697/2^{511}.
\]
The last term covers the [independent witness](grid_radial_order_tree.md#certificate)
for each final proof. A prime has exactly unit weight. For a bound on
success from above substitute a lower bound on R, add \(2^{-60}\)
and omit the witness term.

Use natural logs unless specified. Set
\[
 B=34000000,\quad Y=2^B,\quad J=76000000,\quad
 B_0=1000000,\quad Y_0=2^{B_0},\quad
 \epsilon=2^{-115},\quad \eta=2^{-86}.
\]
The [simultaneous prime windows](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
give, for \(d\le2^J,\ (d,S)=1\),
\[
 \sum_{dP\in I,\ dP\equiv r\bmod S}\log P
   =(1\pm\epsilon)\frac{L}{d\varphi(S)}
\]
with P prime. The cited argument uses only the endpoint range,
minimum length and reduced class. It covers \(M=256\) by summing the
reduced lifts to the larger wheel, since \(P>X/2^J>19\). In particular
the prime count lies between
\((1-\epsilon)L/(\varphi(S)H\log2)\) and
\((1+\epsilon)L/(\varphi(S)N\log2)\).
For the fixed wheel M alone the [explicit theta estimate](grid_radial_smooth_pnt.md#the-modulus-and-zero-bounds)
gives relative errors below \(\epsilon\) above Y and \(2^{-20}\)
above \(Y_0\). The largest possible quadratic conductor divides
\(4\cdot9699690\). The replay substitutes these cutoffs. When restricting
\(P\in I/d\) by either lower cutoff or by an upper cutoff, the two
endpoint errors cost at most six times the relevant relative error
times \(L/(d\varphi(M))\), since \(v\le3L\).

## Harmonic and moment estimates

Let \(A(t)\) majorize the sum of \(1/(p-1)\) over eligible \(p\le2^t\).
Write \(a=\max(33,b),\ l=a\log2\), and take \(h_b\) equal to
\(0.406,0.16416,0\) at \(b=22,28,76\), respectively. For \(a<t\le H\)
use
\[
 A(t)=\frac{h_b+\log(t/a)}{128}
       +\frac{1/l+2/l^2}{840}+\frac1{2^b-1}.
\]
The [split-prime sieve and partial summation](grid_affine_distinct.md#a-selberg-bound-at-the-finite-prize-size)
bound the sum of \(128/p\) through \(2^{33}\) after the screen by
\(h_b\) and give the remaining terms. The last term bounds the change
of denominator. In particular \(A(H)<0.13\). The same log-weighted
estimate gives uniformly on \(0\le t\le H\log2\)
\[
 \left|\sum_{p\le e^t}\log(p)/p-t/128\right|\le2 .
\]
Indeed the absolute error is at most
\(l/128+33h_b\log(2)/128+(\log(H/a)+2/l)/840\). Here and below
unqualified prime sums in Euler products run over eligible primes.

Let \(s(d)\) be the base-two logarithm of the part of d made of primes
at most Y, counting multiplicity. On all d made of eligible primes
through \(2^H\), normalize \(f(d)/d\) to a probability distribution.
The total mass is
\(\prod_p(1+c/(p-1))\le E=\exp(cA(H))\). Exponents are independent.
Partial summation of the last estimate in bits yields
\[
 \sum_{p\le Y}\log_2(p)/p\le B/128+3,\qquad
 \sum_{p\le Y}\log_2^2(p)/p\le B^2/256+6B.
\]
For each prime the first and second raw moments of its exponent are
at most \(cp/(p-1)^2\) and \(cp(p+1)/(p-1)^3\).
Both are bounded by \(c(1+2^{-18})/p\) since \(p>2^{22}\). Hence
\[
 E[s]\le\mu=c(1+2^{-18})(B/128+3),\qquad
 E[s^2]\le\mu^2+\nu,\quad
 \nu=c(1+2^{-18})(B^2/256+6B).
\]

## Bilinear sums for the large cofactors

For each of three nonnegative sums specified below, write the weight
as \(a_j b_k\) supported on \(j,k\ge Y\) with \(jk\in I\). Other
restrictions on j or k are independent of q and the endpoints.
Let \(C_m\) be this sum with \(jk=r\bmod m\).
Except on the event bounded below,
\[
 \varphi(q) C_S\le C_M+\eta X .                                      \tag{1}
\]
For the lower-bound sum, where \(jk\) is always coprime to q, the
reverse inequality with a minus error also holds. Both estimates
are simultaneous in I and r.

To see this, majorize \(\varphi(q)[z=r\bmod q]\) by
\[
 \prod_{\ell\mid q,\ \ell\ {\rm prime}}
 \left(1+\sum_{\chi\ne1\bmod\ell}\chi(z)\overline{\chi(r)}\right).
\]
A factor equals \(\ell-1\) on a match, zero on a different unit and
one on a nonunit. Equality holds on units modulo q. Expand the product.
The constant contributes \(C_M\). Every other character is primitive
of conductor \(d>1,\ d\mid q\) and occurs once. Impose the condition
modulo M by averaging all characters modulo M. Taking absolute values
after the expansion leaves an average over these fixed twists.

Split the two variables into dyadic boxes \([U,2U),[V,2V)\), with
\(X/4<UV\le3X\), and conductors into \([D,2D)\).
All coefficients below are bounded in magnitude by \(11 f(j)\) or
\(\log j\), and we truncate at \(3X\). Their squared sums on a box
of length U are at most \(2^{135}U\), since
\[
 \sum_{j<2U,\ j\le3X} f(j)^2\le 2U\exp(c^2 A(H)).
\]
Use the [large sieve (2) and common Fourier cutoff](grid_circle_vaughan.md#mean-square-for-linear-sums)
for the two endpoints. The total of the uniform Fourier majorants for
both endpoints is at most \(4(2+\log(4X))<2^{30}\). For each twist,
Cauchy–Schwarz bounds the sum of absolute values over all the primitive
characters in the box by
\[
 32\cdot2^{135}UV(1+D/\sqrt U)(1+D/\sqrt V).
\]
The common twists let us take the supremum over endpoints before
averaging in q. The [inclusion probability](grid_radial_seed_bounds.py)
of each conductor is at most \(D^{-0.85}\). There are fewer than
\(2^{58}\) variable boxes and \(2^{27}\) conductor scales,
\(2^{511}\le D\le2^{110948864}\). Dividing by X, the expected error
is at most
\[
 2^{135+5+30+2+58+27}
 \max_D\left(D^{-0.85}+2D^{0.15}2^{-B/2}
                       +D^{1.15}2^{1-N/2}\right)<2^{-177}.
\]
Assign error zero on a duplicate abort. Markov's inequality at
\(\eta\), a union over two wheels, three cutoffs, 26 weights and
three sums, and the \(2^{-74}\) failure allowance for the prime
windows give total risk below \(2^{-60}\). Put
\(\Delta=\eta\cdot1241560320\cdot H\log 2<2^{-27}\) to account
for one error after normalization by prime count.

## Labels with a prime divisor above Y

Suppose some \(P>Y\) divides a qualifying n and all such primes have multiplicity
at most c. Define \(W(s)=N/(N-s)\). Then
\[
 \frac{f(n)}c\le\frac1{\log X}
    \sum_{\substack{n=dP\\P>Y\ {\rm prime}}}
                    f(d)W(s(d))\log P .                              \tag{2}
\]
A prime occurring once gives \(f(d)=f(n)/c\). For multiplicity
\(2\le a\le c\) it gives \(f(d)=f(n)\ge af(n)/c\).
Also \(s(d)=s(n)\), so the available log weight is at least
\((N-s(d))\log2\). On this support \(d\le3X/Y\) and \(W<11\).

A prime power \(P^{c+1}\mid n,\ P>Y\) is impossible if
\((c+1)B\ge H\). Otherwise its total exceptional weight relative to
\(L/(\varphi(S)H\log2)\) is below \(2^{-1000}\). Indeed for each P
there are at most \(L/(SP^{c+1})+1\) labels if \(P\nmid S\), and
zero otherwise. The sum is bounded after normalization by
\[
 H\log(2)\ c^{H/b}\left(2^{-Bc}/c+2^{H/(c+1)-221243915}\right)
\]
using \(L/S>2^{221243915}\), the integral test, and
\(\omega(n)\le H/b\) on support.

For \(d\le2^J\), apply the full prime windows directly to (2).
For \(2^J<d\le3X/Y\) use (1) on \(f(d)W(s(d)),\log P\) with \(P>Y\),
then apply the fixed-wheel theta estimate to the inner prime sum.
The principal terms on the two ranges together cost at most
\[
 \frac{(1+6\epsilon)L}{\varphi(S)\log X}
 \sum_{d\le3X/Y}\frac{f(d) W(s(d))}{d}.
\]
Since \(s\le H-B\), one has
\(W(s)\le1+s/N+s^2/(N(B-2))\).
After this substitution the sum can be enlarged to the full Euler
product, giving the upper bound
\[
 E\left[1+\mu/N+(\mu^2+\nu)/(N(B-2))\right].                           \tag{3}
\]

## Labels with every prime divisor at most Y

Call a positive integer y-smooth if every prime divisor is at most y.
For each Y-smooth n, multiply prime occurrences until the product j
first reaches Y. Then \(Y\le j\le Y^2,\ k=n/j>X/Y^2>Y\).
Since \(f(n)\le f(j)f(k)\), apply (1) with both factors Y-smooth
and \(Y\le j\le Y^2,\ k>X/Y^2\), then divide by c.

For \(t=B,B_0\) put \(\delta_t=5/(t\log2)\). The harmonic sum on
\(2^t\)-smooth d with weights \(f(d)d^{\delta_t}\) has log bounded by
\[
 D_t=c(1+2^{-20})\left[A(t)+
       \frac1{128}\sum_{i\ge1}\frac{5^i}{i\,i!}
                +4\delta_t e^5\right].
\]
Indeed the local term in the log is at most
\(c/(p^{1-\delta_t}-1)\le c(1+2^{-20})p^{\delta_t}/p\).
Integrate \((e^{\delta_t z}-1)/z\) against the log-weighted prime
measure in \(z=\log p\). Replacing its cumulative mass by \(z/128\)
gives the series. The integrand increases, so the endpoint and
variation errors together cost at most \(4\delta_t e^5\). In the
replay the tail beyond 80 terms is below the last included term.

If k is \(Y_0\)-smooth, drop the fixed-wheel condition, use
\(1\le3X/(jk)\), and use \(k>X/Y^2\) for an exponential moment.
Relative to \(L/(\varphi(S) H\log2)\), after the main term of (1),
this costs at most
\[
 T_0=\frac{3M H\log2}{c}
   \exp\left(D_B+D_{B_0}-5(N-2B)/B_0\right)<2^{-1800}.
\]
Otherwise write \(k=eP\) for any prime \(Y_0<P\le Y\).
Here \(f(k)/c\le f(e)\) and \(je>X/Y\).
For each j,e, count P in the reduced class \(r/(je)\bmod M\)
in \(I/(je)\) clipped to this range. The fixed-wheel theta estimate
bounds the count by
\((1+6\cdot2^{-20})L/(\varphi(M)je B_0\log2)\).
Both j and e are Y-smooth. Summing their harmonic weights and using
\(je>X/Y\) gives a relative contribution at most
\[
 T_1=(1+6\cdot2^{-20})\frac H{B_0}
         \exp\left(2D_B-5(N-B)/B\right)<2^{-24}.
\]
In particular the original wheel, including its conditions at the
odd primes through 19, is allowed. The final upper bound on R is
\[
 \frac{(1+6\epsilon)(H/N)\,\text{(3)}+
             T_0+T_1+\text{exceptional power cost}+2\Delta}
      {1-\epsilon}.
\]

## Lower bound for a family of products

Let \(\mathcal D\) consist of squarefree products d of eligible primes
with \(d\le X/Y\), excluding 512-bit prime factors and excluding d
having any \(p\mid d\) with \(X<dp\le3X\). Include one.
If \(dP=n\in I,\ n=r\bmod S\), then \(P>Y\) is one modulo 256 and
\(P\nmid d\). Thus \(f(d)=f(n)/c\). For each label the sum of the
logs of these P is at most \(\log n\le H\log2\). Consequently
\[
 \sum_n f(n)/c\ \ge\ \frac1{H\log2}
          \sum_{\substack{d\in\mathcal D,\ dP\in I\\ dP=r\bmod S}}
                     f(d)\log P .
\]
Use prime windows through \(2^J\). On larger d apply (1) in reverse
with coefficients \(f(d)\mathbf1_{d\in\mathcal D,\,d>2^J},\log P\)
and \(P>Y\). All products here are coprime to q by construction. The
fixed-wheel lower theta estimate uses the whole interval \(I/d\).
Since \(\sum_{\mathcal D}f(d)/d\ge1\), the simultaneous bound becomes
\[
 R\ge\frac{(1-6\epsilon-\Delta)N}{(1+\epsilon)H}
          \sum_{d\in\mathcal D} f(d)/d
   \ge(1-2^{-25})\sum_{d\in\mathcal D} f(d)/d.
\]
The [finite Euler-product lower bound](grid_affine_weight_floor.md)
now gives the two necessary counts.

## Finite checks

The replay enumerates all 92,400 pairs of a reduced residue and an
integer modulo 385 to check the character majorant. It checks both
log inequalities as integer product inequalities on every qualifying
label in each of three reduced progressions. At the smallest scale
the tests include three smooth labels, eight labels with a repeated
large prime, and 155 exclusions of possible repeated factors.
A progression sieve identifies the support. FLINT independently tests
every label for primality.

| Exponent of X | Required prime class | Progression step | Labels | Primes | Qualifying | Weight at c=16 | Weight at c=128 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 24 | 1 mod 4 | 1,748 | 9,598 | 1,255 | 3,259 | 612,904 | 946,210,536 |
| 27 | 1 mod 8 | 21,576 | 6,221 | 1,058 | 1,545 | 21,810 | 2,761,890 |
| 39 | 1 mod 256 | 9,851,136 | 55,807 | 6,211 | 6,302 | 7,667 | 17,859 |

In the small examples the trial cutoff is omitted to exercise
composites. The table illustrates the multiplicity change. The large
size probabilities come from the finite bounds above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_weighted.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_weight_floor.py
~~~
