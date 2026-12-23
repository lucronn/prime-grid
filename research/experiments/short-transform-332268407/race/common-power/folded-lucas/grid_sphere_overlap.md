# Eight simultaneous square patterns on the full stride

Among **8,109,103** positions on a fresh [aligned line](grid_sphere_aligned.md),
the expected number passing all eight primitive representation tests is
**below 3.504**. This bound is unconditional. Every prime passes.

Given the exact intersections, pool three independent lines and sample
up to three surviving positions uniformly without replacement. Under
Dirichlet GRH the chance of including a prime exceeds **50.2351%**.
Two lines with up to four tests give **51.5325%**. Each proposed number
still needs the unconditional base-three proof and a successful proof
needs independent confirmation.

The full-stride reader took 280.765 ms on 936 small positions, while
testing all of them took 0.690 ms. Its prize-size input streams each
require at least \(2^{166096415}\) steps even with early termination.
The missing operation is to locate the few common positions cheaply.
The [direct estimate](grid_inspector.md) remains 165,480 T4 GPU-years
for a 50% chance before confirmation.

[Finite bounds and sampler](grid_sphere_overlap.py) ·
[Streaming reader](grid_sphere_overlap.cpp) ·
[Independent controls](grid_sphere_overlapcheck.py)

## The eight tests

Use the [same draw and proof](grid_sphere_aligned.md#one-progression).
In particular \(Y=2^{23},T=8109103,N_i=B+S(u+iD)\). Each candidate
is 17 modulo 24 and one modulo all primes from 5 through Y.
At each position require a positive pair for every d in
\[
 \mathcal D=\{1,2,7,11,19,43,67,163\},\qquad
 x^2+d y^2=4N_i,\qquad \gcd(x,y)\le2 .
\]
The pair may change with d. A position contributes once however many
witnesses it has.

For a prime candidate p all eight symbols \((-d/p)\) are one. The
first two follow from \(p=1\bmod8\), and for each odd \(d>2\)
reciprocity gives \((-d/p)=(p/d)=1\). The eight negative fundamental
discriminants have absolute values \(4,8,7,11,19,43,67,163\). Each has
one reduced positive form. This can be checked by taking
\(1\le a\le\sqrt{|\Delta|/3}, |b|\le a\), retaining integral
\(c=(b^2+|\Delta|)/(4a)\ge a\) with \(b\ge0\) on the boundaries
\(|b|=a\) or \(a=c\). In each case only the principal form remains.
Thus the split prime has a generator of norm p. Doubling coordinates
for the first two forms, or completing the square on
\(a_0^2+a_0 b_0+(d+1)b_0^2/4\) for the others, gives the test above.
Neither coordinate can vanish and any common divisor has square
dividing \(4p\).

Conversely, if a prime \(p>Y\) divides a passing label, then y is a
unit modulo p in every representation. Otherwise p would divide both
coordinates. Hence \(-d=(x/y)^2\bmod p\) for every d. Call such
primes split and all other primes above Y excluded. The proof only
needs this necessary condition. The gcd check matters for repeated
prime divisors.

## Mean number of occupied positions

Fix i and D. The random variable \(e+A(u+iD)\) runs uniformly over
\(L=AJ/2=2^{209364480}\) consecutive integers. The label advances
by \(3F\), a unit modulo every prime above Y. Set
\(z=2^{104680000}\) and let \(\mathcal R\) contain the squarefree
integers through z built from excluded primes, including one. Define
\[
 G=\sum_{r\in\mathcal R}\frac1{\varphi(r)},\qquad
 f=\prod_{p\le Y}(1-1/p)^{-1}.
\]
The probability of passing is at most \(1/G+z^2/L\). To verify this
finite sieve bound take weights on \(\mathcal R\) determined by
\[
 \sum_{d\in\mathcal R,\ r\mid d}\lambda_d/d
        =\mu(r)/(\varphi(r)G).
\]
Inversion gives \(\lambda_1=1\) and
\[
 |\lambda_d|=\frac{d}{\varphi(d)G}
 \sum_{\substack{m\le z/d,\ m\in\mathcal R\\(m,d)=1}}1/\varphi(m)\le1 .
\]
Indeed G includes each such m multiplied by every divisor of d.
Square the sum of weights over divisors of the label. On survivors
it equals one. Each pair of weights has expected divisibility
\(1/\operatorname{lcm}(d,e)\) with error at most \(1/L\).
Expanding \(\gcd(d,e)=\sum_{r\mid d,e}\varphi(r)\) gives main
term \(1/G\) and the stated total error.

To bound G from below decompose each integer through z into the part
supported at primes through Y, the part supported at split primes
above Y, and the remaining part with radical \(r\in\mathcal R\).
For each r the sum of reciprocals of all integers with that radical
is \(1/\varphi(r)\). With \(M=256,\ \delta=1/(M\log z)\), set
\[
 H=\exp(1/M)\prod_{p>Y,\ {\rm split}}(1-p^{-1-\delta})^{-1}.
\]
The split part has reciprocal sum at most H since for \(a\le z\)
one has \(1/a\le z^\delta/a^{1+\delta}\). Thus
\[
 \log z\le\sum_{n\le z}1/n\le fHG,\qquad
 \mathbb E O\le T(fH/\log z+z^2/L),
\]
where O is the number of joint survivors. No independence between
positions is needed, and the estimate is uniform in D.

## A finite bound on H

Let \(Q=8\cdot7\cdot11\cdot19\cdot43\cdot67\cdot163=5496233512\).
On its units take the characters of discriminants \(-4,-8,-7,-11,
-19,-43,-67,-163\) and their products. These give M distinct signs
as characters by the Chinese remainder theorem. For a split prime
all characters give one. At every other prime coprime to Q exactly
half give each sign. Put \(s_0=1+\delta\) and write \(L_{>Y}\)
for a Dirichlet L-function with all primes through Y omitted.
The Euler factors give
\[
 (H e^{-1/M})^M=
 \prod_\chi L_{>Y}(s_0,\chi)
 \prod_{p>Y,\ {\rm excluded}}(1-p^{-2s_0})^{M/2}
 \le \prod_\chi L_{>Y}(s_0,\chi).
\]

Start the principal factor at \(\zeta(s_0)\le1+1/\delta\).
For each other character modulo Q use the sum through Y of
\(\chi(n)/n\). The code bins odd units by their eight signs using
\(\lfloor2^{48}/n\rfloor\), with total error at most
\(Y/(2\cdot2^{48})\) after rescaling. Changing the exponent to
\(s_0\) costs at most \(\delta\log Y(1+\log Y)<300\delta\).
For conductor c let r count the primes of Q missing from c.
The remaining tail is bounded by
\[
       2^r\sqrt c(1+\log c)/Y .
\]
In fact a primitive character sum on any interval is bounded by
\(\sqrt c(1+\log c)\). Completion gives nonzero Fourier coefficients
of magnitude \(1/\sqrt c\) and geometric sums at most
\(c/(2\min(j,c-j))\). The zero frequency vanishes. Inclusion-exclusion
over the r additional primes gives the interval estimate for the
induced character. Partial summation starting above Y now gives
the stated tail. The two binary characters have conductor 4 and 8,
their product 8. Each selected odd prime multiplies the conductor.

To remove small primes multiply by \(1-p^{-s_0}\) for \(p\mid Q\).
For the other primes through Y multiply by \((1-p^{-s_0})^M\)
in the split case and \((1-p^{-2s_0})^{M/2}\) otherwise.
Keeping only the latter factors below 65,536 gives an upper bound.
The code evaluates these corrections at one and adds \(300\delta\)
to the logarithm after taking the Mth root. This covers the change
since the derivative there and beyond is bounded by
\(\sum_{p\le Y}\log p/(p-1)<300\).
There are 2,003 small split primes. Directed ball arithmetic gives
\(H<1.103929\). Using the [finite wheel](grid_sphere_plain.py)
gives the upper endpoint **3.503219690** for the mean.

## Sampling without replacement

Write Z for the number of primes on one line. Under Dirichlet GRH
the [single and double position estimates](grid_sphere_aligned.md#finite-probability-calculation)
give \(0.9999998<\mathbb E Z<1,\ \mathbb E Z^2<2\).
Specifically, with the p, q and \(\xi\) of that calculation, the
single-position probability is between \(p-2\xi\) and \(q+2\xi\)
by the same absolute error estimate. The upper bound for the second
moment is \(Tq(1+(T-1)q)+2^{-100}\) after summing the pair bounds.

Pool l independent lines, keeping occurrences distinct. Let m be
the number of surviving positions and v the number of primes in
that pool. All primes survive, so for a uniform sample of
\(b=\min(k,m)\) positions the success probability is
\(F_k=1-\binom{m-v}b/\binom mb\). Two pointwise inequalities suffice
\[
 F_3\ge(879v-91v^2-60m)/1820,\qquad
 F_4\ge(670v-91v^2-33m)/1092.
\]
For \(m\ge38\) both right sides are nonpositive by maximizing the
quadratic in v. The replay checks every \(0\le v\le m<38\) by
integer cross multiplication. Independence across lines gives
\(\mathbb E v^2\le l(l+1)\). Substitute also
\(\mathbb E v\ge0.9999998l,\ \mathbb E m\le3.504l\).

| Lines | Positions before screening | Maximum tests | Lower probability |
|---:|---:|---:|---:|
| 3 | 24,327,309 | 3 | 0.5023513585 |
| 2 | 16,218,206 | 4 | 0.5153257619 |

This calculation assumes access to all the joint positions on each
draw. It makes no assumption about the distribution of representation
multiplicities. A composite passing the pattern tests can be sampled.

## Applying the final stride before matching

Set \(V=4N_{T-1}\) and \(H_0=4SD\). For positive x and y take the
two entries \(V-x^2\) and \(dy^2\) in \([0,V]\). Merge their residues
modulo \(H_0\), keeping only equal residues whose first quotient
is at least the second. The difference of quotients is exactly
\(T-1-i\). The reader enumerates x downwards and y upwards within
each quotient, with one heap entry per active stream. All eight forms
share the x stream. Ties retain every pair, including cases with a
common divisor. The joint masks use the gcd test, while a separate
parity array for \(d=1,\ x=2\bmod4\) reproduces the original two-square
coefficient without a gcd test.

There are at most T quotient blocks per sequence and at most T tied
x entries. This uses linear space in T, independent of the width of
the square-coordinate interval. For each \(0\le j<T-1\), the range
\([jH_0,jH_0+H_0/4]\) for either entry with \(d=1\) has coordinate
length at least \(H_0/(8\sqrt V)>2^{166096393}\), using
\(H_0>2^{332192817}, V<2^{332192842}\). Both streams contain later
residues beyond \(H_0/4\). Since \(T-1>2^{22}\), each side must
advance at least \(2^{166096415}\) entries. This rules out the
explicit merge at prize scale.

## Reduced replay

At 176 positions the native masks, counts and original parities
agreed with direct square enumeration. The earlier dyadic lift agreed
on 177 original pairs and all 16 weighted readings. An extra check
covered 50 more strides. Both 2,753 and 6,689 passed all eight forms
and the proof. The composite \(2992408577=12329\cdot242713\)
passed every form and failed the proof.

For timing use \(W=77,s=11,h=8,T=13\) with 24 draws per J. This
reduced wheel fixes the first four signs. The other four signs vary,
so compare the full intersection on positions with all eight signs
positive. The program also checked each prime's individual form
mask against its signs and every direct decision against FLINT.

| J | Positions | Entries popped | All signs positive | Eligible primes | Joint hits | Merge ms | All direct proofs ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 312 | 1,090,694 | 40 | 0 | 0 | 28.011 | 0.194 |
| 32 | 312 | 3,150,839 | 32 | 8 | 8 | 80.911 | 0.210 |
| 128 | 312 | 6,686,024 | 18 | 3 | 3 | 171.843 | 0.286 |

The small lines have different prime densities from the full family.
The direct column includes all 936 labels. The measured Python process
used 1.030 CPU seconds and 74,973,184 bytes peak resident memory for
bounds and controls. Compilation, exploration and independent checks
are additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_overlap.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_overlapcheck.py
~~~
