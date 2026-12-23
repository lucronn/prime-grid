# Verifying whole groups of rotated three-term signs

## Protocol · December 21, 2026

A large product might cost a single Jacobi symbol. For
the [three-term family](gfn_trinomial.md) test the whole
relation space through symmetry. Set \(J=2^j,\ K=2^k\),
\(K\ge J\ge8\), \(y=\zeta_{JK},\ R=y^K,\ T=y^J\).
Use all \(J(J-1)\) non-geometric polynomials
\(1+R^b y+R^{2b+d}y^2\) with d nonzero modulo J. Allow
every element supported at two as an auxiliary factor.

* Prove that any nonzero relation of odd ideal valuations
  modulo two implies a square product selected from just
  \(J/2\) paired full rotations. Verify the full rotations
  against direct products with actual y. An independent
  trial already obtained full ranks at \(J=32,64,128\),
  \(K/J=4,16\) with actual y. Include a zero control.
* New hypothesis before the descent experiment. Norm
  down to the field of R alone and evaluate at proved
  primes \(p=1\bmod 2J\). For roots of \(X^2+X+a\)
  the K-th powers can be evaluated with exponent reduced
  modulo \(p^2-1\). This may permit testing a checkpoint
  millions of squares back even with very small primes.
  Verify the descent against actual products at the first
  three split primes for \(J=8,16,32,64\) and
  \(K/J=1,2,4,16\). Include repeated roots and compare
  fast exponents to direct squaring.
* For \(J=8,16,32,64,128\) try every \(k\ge j\) through
  the [pairwise separation threshold](gfn_trinomial.md).
  For \(J=256,512,1024\) test \(k=j,j+2,j+4,1000,\)
  \(10^6,8388584,17489909\). Require linear rank \(J/2\).
  As a diagnostic also try a constant column. Take the
  first 16 primes in ascending order in the stated
  progression, with all odd conjugates below \(J/2\).
  Stop a panel when affine rank is full. Drop rows with
  zeros. On failure keep the deficient result, then try
  more primes or an intermediate norm field as a separate
  follow-up. Verify attained ranks and a representative
  long-depth panel independently.
* Report the cost of disproving an entire family of
  proposed shortcuts separately from any time saved in a
  search. No GPU, cloud or target-sized candidates.

### Additional protocol for the physical order

The first panels all passed. A smaller coefficient field
may certify all rotations in the actual search. Restrict
only the shape \(a=R^{c-2b}\) to the group of order
\(D=256\), still allowing **all \(J=2^{24}\)** values of
the linear coefficient. If the real norm descent holds
the resulting test is the D-panel at effective depth
\(k'=k+24-8=k+16\). An independent reviewer suggested
\(p=257,769,65537\), each one modulo D. Verify that
the modular powers repeat with common period 420 after
\(k'=17\). Try all 420 residues, all 64 real orientations
at each p, linear rank 128 required and affine rank 129
diagnostic. Also try \(8\le k'\le16\) for the original
256 panel. Report any failures before using supplemental
primes. Require a second implementation for the infinite
tail. Do not transfer the resulting independence to other
shapes or to extra prime progression constraints.

### Additional test for shorter checkpoints

The reviewer found a transitive subgroup even for \(K<J\)
provided \(D\mid K\). Check the orbit formula for each
\(J=8,16,\ldots,256\) at all powers of two \(K\) from
8 through 256 and \(D=\min(J,K)\). Verify transitivity
from every b, the reflection on the singleton shape and
the effectiveness of the new depth \(k'=j+k-\log_2 D\).
At the physical J check the analogous start \(k=8\).
Verify the relative norm of the real expressions explicitly
for \(K<J\), using actual y at small primes. Preserve the
registered \(k\ge24\) conclusion separately.

## Result at the physical rotation order

For \(J=2^{24}\), any \(k\ge24\) and in fact **every
\(k\ge8\)**, take any nonempty subset of the
\(16,777,216\cdot255=4,278,190,080\) values
\[
  f_{b,a}=1+R^b y+aR^{2b}y^2,\qquad b\bmod J,\quad
  a\in\mu_{256}\setminus\{1\}.
\]
Its product has an odd valuation at some prime away from
two. This precludes a square in the dyadic tower even
with arbitrary factors supported at two, including all
nonzero dyadic binomials. It covers compressed products
as well as direct evaluation of the signs. The restriction
on a concerns the ratio of the quadratic coefficient to
the square of the linear coefficient. The proof allows
all J linear rotations. In the previous notation only
255 of \(J-1\) non-geometric shapes are covered at every
depth. The assertion concerns this algebraic mechanism.
A separate identity using the exact candidate progression
could impose additional conditions.

## A small necessary relation

More generally fix \(D=2^s\ge4\) dividing both J and K,
and use \(a\in\mu_D\setminus\{1\}\). Let \(H=T^{K/D}\)
be the primitive D-th root. Regard a subset of quadratics
as a binary vector and map it to the vector of all odd
prime ideal valuations of its product modulo two in
\(L=\mathbb Q(y)\). An ordinary or tower square, even
after multiplying by a dyadic S-unit, maps to zero since
all higher steps are unramified at odd primes.

The automorphisms \(y\mapsto y^{1+qK}, q\bmod J\) fix
a and form a 2-group. When \(J\mid K\) they rotate b
by q. In general they act by
\[
             b\mapsto b+q(1+Kb)\bmod J .
\]
The multiplier \(1+Kb\) is odd, so every orbit still
contains every b at its fixed a. Complex conjugation
takes \(f_{b,a}\) up to a root of unity to
\(f_{b+e,a^{-1}}\) where \(R^e=a\). The kernel is
invariant under the combined group, also a 2-group.
If nonzero, its even cardinality and the even sizes of
non-singleton orbits require a nonzero fixed vector.
Thus a dependence would contain a witness made of
complete rotation orbits, pairing a with its inverse
and allowing the singleton shape \(-1\). Its individual
quadratics are still paired at that singleton because
conjugation adds \(J/2\) to b. This reduction applies
also if the original relation was small or asymmetric.

## Norm down to the smallest coefficient field

Write \(\lambda+\mu=-1,\ \lambda\mu=a\) and
\(S_n(a)=\lambda^n+\mu^n\). The product of the J rotations
at shape a is exactly
\[
 G_a=(1-\lambda^J T)(1-\mu^J T)=1-S_J(a)T+T^2
\]
because \(a^J=1\). Put \(Z=T+T^{-1}\). After removing
roots of unity the fixed vector is a product of
\[
 (Z-S_J(a))(Z-S_J(a^{-1}))\quad (a\ne -1),\qquad
 S_J(-1)-Z \quad (a=-1).
\]
Each is totally positive. Conjugation pairs the factors
in the first expression, which cannot vanish since the
original quadratics reduce to one above two. In the last
expression \(S_J(-1)>2\) as the two real roots have
distinct absolute values, even J and product minus one.
All expressions are units above two. They belong to the
real field \(\mathbb Q(T)^+\). Even valuations away from
two descend from L by lack of odd ramification. The
[odd class number and full signatures](prime_norm_window_wheel_jointsign.md)
make the fixed vector product a square in this real field.

Let \(n=K/D\) and \(C=H+H^{-1}\). The monic polynomial
\(P_n(X)\) with \(P_n(t+t^{-1})=t^n+t^{-n}\) has degree n.
Then \(P_n(X)-C\) is the minimal polynomial of Z over
\(\mathbb Q(H)^+\), by the relative degree n. In computing
the norm, the n embeddings over the real subfield can be
represented by powers of T with exponent one modulo D.
These fix a even when a is non-real. Since \(\lambda^J\)
and \(\mu^J\) are inverses,
\(P_n(S_J(a))=S_{Jn}(a)\). Taking the norm of a fixed
vector square therefore yields a square product on just
**\(D/2\) columns**
\[
 \begin{aligned}
 B_d&=(C-S_{JK/D}(H^d))(C-S_{JK/D}(H^{-d})),
                       &&1\le d<D/2,\\
 B_{D/2}&=S_{JK/D}(-1)-C.
 \end{aligned}
\]
This identity includes \(n=1\), and removes the large
ambient order from the field in which to test squareness.

## Finite certificate for unbounded checkpoint depths

At primes \(p\equiv1\bmod D\) evaluate H at primitive
D-th roots in the prime field, using one orientation of
each inverse pair. All columns are integral and real.
Any nonzero square product must have positive Legendre
symbol on every row without zeros. A zero row can be
discarded for this implication. Consequently **full
binary rank** of the negative-sign bits disproves every
nonempty fixed vector and hence every original dependence.
The constant column is a separate diagnostic.

The two roots of \(X^2+X+a\) are nonzero in
\(\mathbb F_{p^2}\). At \(k'=j+k-s\), replace \(2^{k'}\)
by its remainder modulo \(p^2-1\). This also works for
a repeated root. The [norm driver](gfn_orbit_norm.py)
computes the resulting trace by binary doubling with
\(S_0=2,S_1=-1\),
\(S_{2v}=S_v^2-2a^v\) and
\(S_{2v+1}=S_v S_{v+1}+a^v\).
The size of \(2^{k'}\) has no effect on the bit length
of the reduced exponent.

Write \(p^2-1=2^h m\) for odd m. After \(k'\ge h\) the
remainder repeats with period \(\operatorname{ord}_m(2)\).
The [period driver](gfn_orbit_period.py) proves primality,
checks the exact periods and enumerates all 64 orientations
per field at D=256.

| p | h | m | Period |
| ---: | ---: | ---: | ---: |
| 257 | 9 | 129 | 14 |
| 769 | 9 | 1,155 | 60 |
| 65,537 | 17 | 32,769 | 30 |

The common period is 420 from depth 17. Every one of the
420 panels at \(17\le k'\le436\) has rank 128 and affine
rank 129 on all 192 rows. The extra nine panels at depths
8 through 16 also attain both ranks, dropping 43 zero rows
in total. Caching used just 115 distinct combinations of
a field and a reduced exponent. At the physical J,
\(k'=k+16\) so the entire requested range \(k\ge24\)
is in the periodic tail. Transitivity for \(K<J\) extends
this through \(k=8\) because even then \(k'\ge24\).

An independent implementation used trial division, binary
powering of X in \(\mathbb F_p[X]/(X^2+X+a)\) with trace
\(2u-v\) on \(u+vX\), a different bit order and elimination
at the opposite end. All 80,640 tail rows yielded the same
420 rank pairs. Independent mathematical review checked
the fixed vector, real norm and small-shape transfer.

## Other controls and accounting

At primes one modulo \(2JK\), direct multiplication of
375,360 terms matched 1,440 norm products, including two
zeros and eight double roots. Direct repeated squaring
matched 80,600 reduced powers including 390 repeated roots.
The extension to \(K<J\) passed 3,024 orbit checks across
the powers from 8 through 256 and 90 direct real norms.
An independent actual-y experiment at \(J=32,64,128\)
and \(K/J=4,16\) obtained full affine ranks in both halves
of every panel using a linear trace recurrence. It checked
15,488 complete products. One of 833 rows contained a zero
at \(p=2,752,513,\ y=2,132,654,\ J=128,\ K=512\),
\(b=119,c=7\). Here \(1+2,076,998+675,514=p\).
Operationally a zero at a prime cannot establish compositeness.

For \(D=J\) the original finite trials of the norm method
gave the following counts. All 232 panels reached linear
and affine rank, using 16,813 rows with two skipped zeros.
The largest prime was 40,961. For orders through 128 the
remaining larger depths are already covered by the
[separation bound](gfn_trinomial.md).

| J | Depth k | Panels | Valid rows | Linear rank |
| ---: | --- | ---: | ---: | ---: |
| 8 | 3–5 | 3 | 18 | 4 |
| 16 | 4–12 | 9 | 104 | 8 |
| 32 | 5–28 | 24 | 449 | 16 |
| 64 | 6–60 | 55 | 1,943 | 32 |
| 128 | 7–126 | 120 | 7,979 | 64 |
| 256 | Seven selected | 7 | 914 | 128 |
| 512 | Seven selected | 7 | 1,808 | 256 |
| 1,024 | Seven selected | 7 | 3,598 | 512 |

The seven depths are \(j,j+2,j+4,1000,10^6,8388584,17489909\).
Independent quotient-ring checks agreed at J=256,
k=8,388,584 and J=512, k=17,489,909. Both reached full
affine rank on the third prime.

These computations accelerate testing proposed mathematical
shortcuts. They provide zero reduction in the number or
duration of actual candidate tests. Retain 1.0000× speedup
and the [existing discovery estimates](gfn_phase_transfer.md).
The next test is whether the exact prime progression gives
a constraint independent of these algebraic relations. A
further enlargement of the shape subgroup needs a new
cost estimate and a way to avoid one column per shape.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_orbit_norm.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_orbit_period.py
~~~

On a single low-priority M4 thread the norm replay used
1.11 CPU / 1.18 wall seconds. The first period replay used
.52 CPU / .53 wall seconds, the extended one .59 CPU / .61
wall seconds. Peak RSS 49,627,136 bytes. Independent checks
used .83, .07 and .53 CPU seconds. No GPU or cloud work.
