# A single 40-bit coefficient and an eight-candidate shortlist

Given one exact coefficient of a fixed series, the existing prime archive
supports a shortlist of at most eight labels with a conditional discovery
floor of **50.13284%**. This leaves **11,230,991 seconds** for acquisition
and decoding under the one-year model. The exact coefficient is unknown.
Its index has 332,192,830 bits. The measured direct square sweep still
loses to individual primality tests.

The [full-width final step](proth_diffusion_pascaldual.md) works on the
known partial input. It also gives a rank bound on generating the weights
for this specific coefficient. [Cubic replay](proth_diffusion_pascalcubic.py)
· [Shortlist and archive replay](proth_diffusion_pascalcode.py)

## One coefficient for every label

Use the [two-square identity](proth_eta.md) in characteristic two. Write
\[
 E(z)=\prod_{j>0}(1+z^j),\quad F(z)=E(z^6)^3/E(z),\quad
 D=4^r,\quad e=2(D-1)/3,\quad m=2r+3.
\]
For \(0\le t<T\), let \(H_t=[z^{Dt+e}]F(z)\). It is the parity of
positive representations of \(N_t=1+(2+3t)2^m\) as \(X^2+16Y^2\).
Every prime gives one. Every composite giving one has a repeated prime
factor. Take \(r=166096402,\ T=2^{26}\) for the archived grid.

Fix a field element \(\alpha\) and define the series
\[
 z=x(1+\alpha z)^3,\qquad B_\alpha(x)=(1+\alpha z)^3F(z),\qquad z(0)=0 .
\]
Its definition is independent of depth and grid width. Substituting
\(x=z/(1+\alpha z)^3\) in the formal residue for coefficient extraction
gives \(dx/x=(dz/z)/(1+\alpha z)\), so
\[
 [x^n]B_\alpha=[z^n](1+\alpha z)^{3n+2}F(z).
\]
The inverse series and residue transformation also follow by first
working over the integer polynomial ring in \(\alpha\) and reducing
the integral identity modulo two.

Choose \(T\) a power of two and \(n=D(T-1)+e\). Then
\(3n+2=D(3T-1)\). Up to degree \(n<DT\), Frobenius gives
\[
 (1+\alpha z)^{3n+2}
 =\frac{(1+\alpha^{DT}z^{DT})^3}{1+\alpha^D z^D}
 \equiv\frac1{1+\alpha^D z^D}\pmod {z^{DT}} .
\]
In particular the exact request is
\[
 C=[x^n]B_\alpha=\sum_{t<T}H_t\alpha^{D(T-1-t)}.             \tag{1}
\]
This also describes the simpler rational multiplier when dependence
on the depth is allowed. All data fit in one field coefficient. Its
evaluation can cost many binary operations. The earlier
[25 binary questions](proth_diffusion_pascal.md) adapt their indices
to the answers.

## Decoding one or two occupied residues

For even \(k\), use \(q=2^k,\ M=q+1\), the field of size \(q^2\)
and a root \(\alpha\) of order \(M\). The replay checks irreducibility
of each polynomial below and checks the order against each prime divisor
of \(M\). The exponents include the constant term. Conjugation is
\(\bar x=x^q\), so \(\bar\alpha=\alpha^{-1}\). The inverse of the
\(D\)-power Frobenius gives
\[
 S=\overline{C^{1/D}/\alpha^{T-1}}=\sum_{t<T}H_t\alpha^t.
\]

| Bits | Exponents of the polynomial \(J\) | Period \(M\) | Largest eligible bucket |
|---:|---|---:|---:|
| 40 | 0, 19, 20, 21, 40 | 1,048,577 | 16 |
| 44 | 0, 11, 16, 22, 28, 33, 44 | 4,194,305 | 8 |
| 48 | 0, 14, 19, 24, 29, 34, 48 | 16,777,217 | 4 |
| 52 | 0, 21, 26, 31, 52 | 67,108,865 | 1 |

Group all labels by \(t\bmod M\). Even counts of hits in a bucket
vanish. With at most two odd buckets, zero means none and
\(S\bar S=1\) means one. For distinct unit-norm tags \(u,v\),
the norm of the sum is \(u/v+v/u\). A value of one would require
a nontrivial cube root of unity in the circle, impossible since
\(3\nmid M\). For two hits \(uv=S/\bar S\). Solve
\[
                 X^2+SX+S/\bar S=0
\]
and require two distinct unit-norm roots. This uses the
[earlier circle decoder](proth_diffusion_circle.md) with additive label
positions. The replay streams the forward code in blocks to match
the returned tags to their bucket indices.

With more hits an answer can suggest an unrelated pair. On the
17-bucket control, all 256 eight-bit words agreed with the explicit
table of 154 valid zero, singleton and pair words. Of 680 triples,
340 appeared to be disjoint pairs and 340 gave no candidates.
Every finalist needs a base-three Proth proof and an independent
repeat. All \(N_t\) are 17 modulo 24, so 3 is a quadratic nonresidue
at a prime. The odd multiplier after absorbing extra twos is smaller
than the power of two, giving the Proth criterion. Prize eligibility
also requires priority and publication. [EFF rules](https://www.eff.org/awards/coop/rules)

## Counting the actual collisions

Use the [filter model and archive](proth_diffusion_filter.md). The
\(A=4798585\) eligible positions, \(O=562813\) positions with a
nontrivial square small-prime part, and \(U=440\) special positions
include all possible hits. For the second group the event modeled
is primality of the remaining cofactor. The replay regenerates the
square-part map, verifies both saved digests, and joins it to the
current eligible bitmap. In the 40-bit case the joint histogram
has 90 distinct bucket types.

A type \((i,x)\) has \(i\) eligible and \(x\) possible cofactor
positions. Use up to \(c\) proof attempts. Select uniformly without
replacement within each eligible bucket. For a pair use this order.

* When both eligible counts fit individually, serve the bucket with
  fewer cofactor positions first. Do the same for equal eligible sizes.
* Otherwise serve the smaller eligible bucket first. Use remaining
  attempts on the other bucket. Ties may follow label order.

When both fit, the order leaves every pair of eligible hits covered
because one whole bucket is retained. If \(i+j>c\), putting the
\((i,x)\) bucket first loses \(x(i+j-c)\) mixed cases in this regime.
The reverse loses \(y(i+j-c)\), which explains the outside-count rule.
Without those locations the conservative worst-bucket calculation
gave nine attempts for 40 bits.

For each type with multiplicity \(m\) add \(m\min(i,c)\) to \(A_1\).
For a pair of distinct buckets ordered as above let their types be
\((i,x),(j,y)\), and set \(f=\min(i,c), g=\min(j,c-f)\). Add
\[
           ij-(i-f)(j-g)\ \text{ to } A_2,\qquad
           fy+gx\ \text{ to } P .
\]
Count each unordered bucket pair once, including \(\binom m2\) for
equal types. These are successful counts in expectation over the
within-bucket permutations. A separate enumeration of individual
positions on an uneven archive agreed at all seven tested budgets.

| Bits | \(c\) | \(A_1\) | \(A_2\) | \(P\) |
|---:|---:|---:|---:|---:|
| 40 | 8 | 4,732,467 | 11,502,563,393,323 | 2,402,473,816,456 |
| 44 | 4 | 4,765,998 | 11,511,040,918,039 | 2,663,606,139,297 |
| 48 | 2 | 4,782,809 | 11,512,837,745,917 | 2,688,746,640,662 |
| 52 | 1 | 4,798,585 | 11,513,206,601,820 | 2,700,706,019,605 |

## Conditional probability and cost

Count exactly one eligible hit, two eligible hits in distinct buckets
with at least one retained, or one eligible and one cofactor hit in
distinct buckets with the eligible hit retained. The singleton must
also be retained. Require zero other hits including all special
positions. An ignored configuration can still succeed.

In the independent comparison assume eligible marginals in
\([l,u]=[182,183]\cdot10^{-9}\), cofactor marginals at most
\(v=151\cdot10^{-9}\), special marginals at most \(u\). Set
\(a=l/(1-l), b=v/(1-v)\). Raising a special or cofactor marginal
can only hurt this event. In particular an eligible singleton with
an added cofactor hit has at most its original number of attempts.

To minimize over the eligible marginals compare forcing one hit
to leaving it absent. Divide both probabilities by the probability
that all other variables are zero. With the chosen position absent,
the success weight is at most
\[
 R+R^2/2+RO b,\qquad R=(A-1)u/(1-u).
\]
With the position present, its singleton contribution is at least
\(\min(c,I)/I\), where \(I\) is the maximum eligible size.
Each other bucket of size \(j\) contributes at least
\(\min(j,c)a\). Indeed if one bucket fits, a whole bucket is
tested. If neither fits, the smaller one has selection probability
at least \(c/j\) for its hit. Hence the forced weight is at least
\(\min(c,I)/I+(A_1-c)a\). The smallest of these four lower bounds is
1.36130, above the absent upper bound 1.33834. The event is
increasing in every eligible marginal, so all can be set to \(l\).

Use the [13th moment and square allowances](proth_diffusion_filter.md)
under the stated joint and square assumptions. The resulting floor is
\[
 (1-l)^A(1-u)^U(1-v)^O(A_1a+A_2a^2+Pab)
 -\epsilon((A+U)u+Ov)-(A+U)L(17183108573,34)-O L(2^{28},28).
\]
These are conditional estimates for the fixed archive, computed
with interval arithmetic. Allow 1,000 seconds for setup and
2,256,001 T4 seconds per proof attempt or independent repeat.
The remaining time must cover every other stage, including any
retries. A year is 365 days.

| Bits | Proof attempts | Modeled floor, rounded down | Seconds left after reserving proofs and setup |
|---:|---:|---:|---:|
| 40 | 8 | 50.13284% | 11,230,991 |
| 44 | 4 | 50.65286% | 20,254,995 |
| 48 | 2 | 50.79898% | 24,766,997 |
| 52 | 1 | 50.92216% | 27,022,998 |

For 40 bits and seven attempts at most 4,633,859 singletons are
reachable. Even granting success for every two-hit case containing
an eligible hit, including special interactions, at the indicated
independent endpoint the probability is at most 0.498177005 before
penalties. Thus eight is minimal for this mapping and this certificate
restricted to at most two hits. A more informative mapping or
successes on higher counts could change the minimum.

## Evidence and reproduction

The literal composition uses \(C(s)=1+sC(s)^3\), so
\(B_\alpha(x)=C(\alpha x)^3 F(x C(\alpha x)^3)\). It stores the
polynomial in \(\alpha\) before any field reduction. All 2,048
polynomials matched direct positive square counts with binomial
weights. All 1,354 positions across reduced grids agreed with (1).
Complete small decoding gave primes 257 and 353 together, composite
1,025 alongside prime 11,777, and prime 40,961 alone. Independent
FLINT primality results matched each proof decision. The archive
replay checked 26 supplied cases across the four widths.

| \(m\) | Labels | Odd raw hits | Primes | Sweep and sum, ms | Direct Proth, ms |
|---:|---:|---:|---:|---:|---:|
| 19 | 256 | 50 | 47 | 0.943 | 0.146 |
| 25 | 256 | 37 | 32 | 1.919 | 0.432 |
| 31 | 256 | 29 | 26 | 8.401 | 0.430 |
| 37 | 256 | 16 | 13 | 37.996 | 0.547 |

The timings use the existing [shared sweep](proth_diffusion_pascalstrips.md),
which also tracks primitive parity for control. They exclude decoding
and final trials. The four panels test correctness and cost. They have
many more hits than the decoder's two-hit guarantee.

At prize size the [high levels](proth_diffusion_pascalaligned.md)
give 6,642 odd labels and the disjoint [rational rows](proth_diffusion_pascalrays.md)
give 4,198. Their XOR contains 2,504 labels. The replay reuses the
certified formulas. Hexadecimal bits use the polynomial basis with
the constant at bit zero.

| Bits | Partial \(C\) | Partial \(S\) | Result from this part alone |
|---:|---|---|---|
| 40 | 0x94a00d5075 | 0x0e73dc541a | no tags |
| 44 | 0x7ca448deb0f | 0x3d3fcc095f3 | no tags |
| 48 | 0x6b7b70db8f74 | 0xc712fc63c502 | two spurious tags |
| 52 | 0xc2d2c945ac4cd | 0x9c4642c392d32 | no tags |

The 48-bit result names buckets 4,736,036 and 9,282,173. Neither
contains any of the contributing labels. This directly exhibits
the danger of treating a partial sum as a complete answer. There
are still 83,048,197 levels with missing contributions.

On a single low-priority M4 thread the archive replay used 13.46
seconds elapsed including compilation and the square sieve, 12.97
user and 0.21 system CPU seconds, with 194,527,232 bytes peak
Python memory. The coefficient controls used 1.3558 Python CPU
seconds and 1.97 seconds elapsed. Pilots and independent checks
were additional. No GPU or cloud resources were used. The direct
[Mersenne estimate](grid_inspector.md) remains 165,480 T4 GPU-years
for 50% before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalcode.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalcubic.py
~~~
