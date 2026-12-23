# Repeated prime factors in the affine step

The final order proof for the [affine locator](grid_order_new_theta36_line.md)
can use **1,019,024,508 modular products** in the four-way schedule,
down **32.55%** from the original 1,510,882,765 bound. The reduction
comes from wider certified primes and using some of them twice.
At the original 512-bit width the reduction from repetitions alone
is **13.76%**. The [fixed-stride search](grid_order_new_theta36_stride.md)
also admits these steps, including \(B=1\).

The counts price one final order witness, with one product per
squaring. Generating the step, extracting the exact parity coefficients,
forming the exponents, gcds and independent verification cost extra.
The time to extract the prize-size coefficients remains open.
[Interval checks and reduced certificates](grid_order_new_theta36_reuse.py)

If the proof takes half a 365-day year, the 4,096-bit schedule
allows 15.47 ms per modular product on average before charging the
other costs. The remaining half-year would allow 59,278 seconds per
coefficient in the [266-read schedule](grid_order_new_theta36_stride.md).
These are arithmetic budgets. Both full-size rates remain unmeasured.

| Prime bits | Squarefree schedule at this width | Squarings with repeats | Other products | Total with repeats |
|---:|---:|---:|---:|---:|
| 512 | 1,510,882,765 | 853,906,062 | 449,052,725 | 1,302,958,787 |
| 1,408 | 1,406,641,875 | 751,866,564 | 376,079,490 | 1,127,946,054 |
| 4,096 | 1,302,402,540 | 691,118,352 | 327,906,156 | 1,019,024,508 |

## One leaf per distinct prime

Draw \(F\) independent certified b-bit primes and abort on any
collision. Put \(R=J-F\) and
\[
 h=\prod_{i=1}^F p_i,\qquad q=h\prod_{i=1}^R p_i .
\]
Use this q in the affine step \(S=4Wq\) with \(W=9699690\),
\(N=332192810,\ X=2^N,\ K=\lceil X/S\rceil\).
The positions \(n=1+2Wq+S(A+iB)\) satisfy
\(n=1+kq,\ X<n<3X<q^3\). Each row has
\(3(b-1)J>N+44\) and \(bJ\le110948864\).

| b | J counting repetitions | F draws | R repeated | Inclusion bits a |
|---:|---:|---:|---:|---:|
| 512 | 216,697 | 178,500 | 38,197 | 436 |
| 1,408 | 78,701 | 59,300 | 19,401 | 1,312 |
| 4,096 | 27,041 | 19,520 | 7,521 | 3,980 |

For \(1\le u<n\) compute
\[
 x=u^{(n-1)/h}\bmod n,\quad
 v_i=x^{h/p_i}\bmod n.
\]
Require \(v_1^{p_1}=1\bmod n\) and
\(\gcd(n,\prod_i(v_i-1))=1\). At every prime divisor l of n,
the order of u divides \(n-1\) and fails to divide \((n-1)/p_i\)
for every i. Its valuation at each \(p_i\) is therefore exactly
the valuation of \(n-1\), including both copies of every repeated
prime. Consequently \(q\mid l-1\).

Apply the [discriminant test](grid_circle_certified.md#an-order-test-from-the-spacing)
with the full q. A composite must have exactly two prime factors
counted with multiplicity, \(n=(1+cq)(1+dq)\). Then
\(cd<q,\ c+d\le cd+1\le q\). Set
\(s=1+((k-1)\bmod q),\ t=(k-s)/q\).
Reject if \(t>0\) and \(s^2-4t\) is a nonnegative square. This
detects precisely the possible composite case since \(s=c+d,\ t=cd\),
and conversely the quadratic in c and d then has positive integer roots.
For prime n a uniform base misses with probability at most
\(\sum_i 1/p_i\le F2^{1-b}\).

The [four-way tree](grid_radial_order_tree.md#one-stream-for-several-powers)
now uses F leaves and a cap of six bits per digit. The two scalar
exponent widths are at most \(N+44-(b-1)F\) and b. The first
power costs more when h shrinks. The tree saves more than that
increase because each omitted leaf also reduces the complementary
exponents at every level. Include \(F-1\) products of differences.
For comparison the squarefree column uses J distinct primes, with
the same width and schedule. The replay aggregates counts by node
size at each level and reproduces the original depth-first count.

## Distribution after repeating factors

Use the [seed chains](grid_radial_seed.md#distribution-of-the-product)
up to 512 bits. For the wider choices append the step to 1,408 bits
with cap 8,192, then if needed the step to 4,096 bits with cap 32,768.
At each new step start uniformly in the eligible progression, screen
through 2,000, use the same base-two proof and fall back on exhaustion
to independent uniform odd draws of the required width until proven
prime. Both extensions meet \(3(c-1)\ge b\) for child width c.
The point-mass bound for cap A is
\[
 m_{29}=1/573,\qquad
 m_b\le\frac{2A m_c}{2^{b-c-2}-1}+\frac{2b}{2^b}.
\]
At most two child primes can divide the predecessor of one output,
and at most A starts can reach it per child. The last term uses
the [dyadic prime count](grid_circle_vaughan.md) for fallback.
In all rows \(\binom F2m_b<2^{-420}\) and \(Fm_b<2^{-a}\).

For a potential divisor \(d>1\) in \([2^j,2^{j+1})\), its distinct
primes must occupy different draw positions. There are at most R
extra copies available. Thus \(\omega(d)\ge\max(1,j/b-R)\)
when d can occur. Summing over injective placements gives
\[
 \Pr[d\mid q\text{ and no abort}]
 \le 2^{-a\max(1,j/b-R)} .
\]
This charges each distinct prime once even when a conductor includes
its square.

### Simultaneous prime estimates

For every small modulus \(m<2^{60}\), reduced class \(w\bmod mq\)
and \(y\le3H\), use the common bound on
\[
 H^{-1}|\varphi(mq)\theta(y;mq,w)-\varphi(m)\theta(y;m,w)|.
\]
Here \(\theta\) sums prime logarithms. Set the bound to zero on abort.
For [character induction](grid_radial_smooth.md#adding-q-without-paying-for-every-character-of-w-separately)
every primitive conductor that involves q splits uniquely as de,
\(1<d\mid q,\ e\mid m\), by the separation of prime sizes.
Each primitive character lifts once for a fixed modulus, also at
prime squares. Taking the positive sum over all \(e<2^{60}\)
handles every m simultaneously. The imprimitive correction is at most
\(\varphi(mq)\log(mq)/H\).

Take \(H=2^v,\ N-2000\le v\le N+44,\ c=399/2000\).
In the [Gauss-sum version of the Vaughan bound](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
use \(U=H^c\). The short sums contribute \(U^2\) and the mixed
long term uses \(1/\sqrt U\). For conductor scale D the resulting
bound, divided by H, is
\[
 4096(2+\log(4H))^6
 \left(D^{5/2}H^{2c-1}+1+D H^{-c/2}+D^2H^{-1/2}\right).
\]
Dyadic boxes for d and e need two conductor scales each,
\(\log_2 D\le j+61\). The three terms with a positive power of D
have slopes at least one in j before subtracting the inclusion
charge, whose slope is at most \(a/b<1\). Bound these at \(j=bJ\)
and the constant term by the charge for one draw.
With \(L=bJ+61,\ V=N-2000\) the four weighted log-base-two bounds are
\[
 2.5L-aF+(2c-1)V,\quad -a,\quad
 L-aF-cV/2,\quad 2L-aF-V/2.
\]
For the 512-bit row they are \(-100364.31,-436,-13108.2975,-22023555\).
The wider rows have smaller bounds for all four terms.
There are fewer than \(2^{27+6+1}\) boxes including both scales,
the prefactor is below \(2^{180}\), and the correction is below
\(2^{bJ+60+28-V}\). The mean common bound is below \(2^{-221}\).

At \(v=N+44\), Markov at \(2^{-160}\) costs less than \(2^{-61}\).
For \(N-2000\le v\le N\), Markov at \(2^{-120}\) over all 2,001
integer scales costs less than \(2^{-90}\). These shifted scales
cover every \(d=m^2,\ m\le2^{1000}\) used to bound composite marks,
by taking \(v=N-\lfloor\log_2 d\rfloor\).
The [small-modulus estimate](grid_radial_smooth_pnt.md) gives the
same ordinary and exceptional gap bounds before adjoining q.
At modulus \(4W\) the replay checks relative error below \(2^{-128}\)
down to \(2^{N-2000}\). Subtracting endpoints gives the required
relative errors \(2^{-59}\) for ordinary prime windows and \(2^{-115}\)
for shifted windows. Total loss from q, duplicates and one witness
is below \(2^{-60}\).

The [random-stride locator](grid_order_new_theta36_line.md#numerical-bounds)
therefore retains its 50.717% lower bound given exact answers to
all requested queries on every draw. For the
[fixed-stride locator](grid_order_new_theta36_stride.md#a-prime-pair-bound-for-fixed-stride)
the Selberg pair bound uses only \(K>2^{221243920}\),
\(q/\varphi(q)<1+2^{-492}\) and the primes dividing the step.
All sampled primes exceed the screen cutoff, the sieve remainder
is below \(2^{-3800}\), and the fixed-stride 23-query schedule
retains its 50.736% lower bound under the same assumption.

## Reduced checks

The replay checks two linked prime extensions at known offsets and
compares all tree leaves with separate modular powers on 2,048
smaller inputs. FLINT found 200 primes and 1,848 composites. The
random base certified 151 of the primes and rejected all composites.
At \(q=175=5^2\cdot7\), the composite
\(2699551=701\cdot3851\) passes both order checks at base 470387
and fails the discriminant test. The prime 6301 passes at base two
and fails at base one. Additional checks reject repeated entries
in the distinct-prime list, a composite leaf and an incompatible step.

For a 389-bit prime with twelve distinct primes and four repeated,
\(h^3<n<q^3\). Nine alternating runs gave median CPU times of
2.425 ms with independent powers and 0.470 ms with the tree.
Both verify the same repeated-step certificate using Python integers.
The full-size table uses operation counts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_reuse.py
~~~
