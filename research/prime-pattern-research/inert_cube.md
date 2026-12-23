# A full Eisenstein cube at an inert target

## Protocol · 2026-12-17

Take \(N=k2^{332192807}-1,\ 1\le k\le2^{28}\),
\(k=3,6\bmod9\), with the [TF28 sieve](eta.md).
Thus \(N=-1\bmod3\) and \(3\parallel N+1\).
Count these positions and check Lucas witness
coverage. Apply the same conditional moment model
through order 20, testing rate uncertainty. Charge
the sieve, input generation, proof and independent
Lucas replay. The target is a 50% chance in a year
including the usual reserve. Retire a literal
solver if its power alone exceeds the budget.

1. The prime-researcher agents suggested division
   by three on \(E_c:y^2=x^3+c^2\) modulo a common
   shift by \(T=(0,c)\). Use exact local group
   enumeration on primes from 5 through 61. Count
   every point with nonzero abscissa on every
   \(c\ne0\). Check the rational parametrization,
   the exact shift sets and the local count bound.
   For inert primes with \(3\parallel p+1\)
   check the predicted shift by the Eisenstein
   symbol on the planted \(w=1\) parametrization.
2. For \(A\) uniform modulo \(N\) in the full
   Eisenstein algebra, try one common shift
   \(s=0,1,2\) with \(R^3=A\omega^s\).
   This retains the scalar norm test at split
   factors. Compare with projection to norm one.
   Prove worst-case survival, distinguish squarefree
   composites and odd repeated factors, and check
   the first power exception. Test all unit inputs
   on small odd \(N\equiv2,5\bmod9\) through 161
   by direct images, factorization and the cubic
   Jacobi prediction. Include singular inputs and
   verify any rejection is safe at primes.
3. Compare random/uniform order through proof,
   TF997, the full algebra and the projected torus
   on the same deduplicated TF64 population
   \(n=7,9,11;\ k\le64,\ k=3,6\bmod9\).
   Use seed 20261217 and 20 shared independent
   pairs of 164-bit words. Each trial must recover
   and verify a cube root without factors. Track
   first failures, lost primes, enrichment, all
   setup and replay. These are exhaustive size
   controls, with no new ranking holdout.
4. Compare prices for 20 trials at worst-case
   survival and a shorter schedule only if justified
   for the entire mask. Test if access to the prime
   Frobenius or a known cubic symbol removes the
   exponent length in a multiplicative program.
   Verify short exponent and root identities on
   small fields before assigning any speedup.

### Additional gates before testing

Add \(N=275=5^2\cdot11\) to exercise the two-inert
repeated-factor exception. Test an inverse power with
Frobenius supplied at unit cost and a simultaneous
denominator degree bound for arbitrary scalar-field
programs with linear operations, multiplications,
inversions and explicit branching. Measure both the
full and projected reference solvers with all correction
choices checked by substitution. Include an additional
check of the agent's cyclic cubic norm
\(1+3t+3t^2=(t+1)^3-t^3\) at the same small primes.

## Exact supply and proof

The [sieve](dyadic_sieve.c) now also counts
\(k=3,6\bmod9\). Among 15,533,698 ordinary TF28
survivors the two classes have 2,590,181 and
2,588,951 entries, giving **5,179,132** distinct
positions with multiplier sum 695,030,545,541,439.
The sieve crossed off \(k=2^{-n}\bmod q\) for
all odd primes through \(2^{28}\), with a separate
forward-power check. It also removed pure powers
of two and proper-power values of \(k2^n\).
Here the latter has 3-adic valuation one already.
All inputs have at least 100 million digits. Distinct
survivors are coprime since a common odd prime
would divide a nonzero difference of multipliers.

The largest first negative Lucas witness is 89,
with zero missing witnesses. Use the existing
[Lucas V proof](dyadic.py) and independent
[U replay](dyadic_check.py). These fit the same
332,192,983-product ceiling. A composite survivor
has at least two distinct prime factors. An even
power is impossible modulo eight. If \(N=a^b\)
with odd \(b\ge3\), then \(a=-1\bmod2^n\) by
invertibility of odd powering on the unit group.
But \((2^n-1)^3>N\).

## Why a common shift works

### Elliptic origin

On \(E_c:y^2=x^3+c^2\) at a prime \(p>3\),
\(c\ne0\), \(T=(0,c)\) has order three by its
horizontal tangent. For \(p=2\bmod3\) cubing is
bijective, so each \(y\) gives one \(x\) and
\(\#E_c=p+1\). If \(3\parallel p+1\), the
quotient by tripling has order three and the
class of \(T\) generates it. For any point \(P\)
there is exactly one shift \(s\bmod3\) admitting
\([3]Q=P+sT\).

At an arbitrary local prime \(q>3\) take units
\(t,w\), exclude \(t^3=w^2\), and set
\[
 c=(t^3/w-w)/2,\qquad P=(t,(t^3/w+w)/2).
\]
The inverse is \(t=x,w=y-c\). This gives each
\((c,P)\) once excluding \(O,T,-T\) on each
curve. There are \((q-1)(q-2)\) pairs since
\(t^3=w^2\) has \(q-1\) unit solutions.
Condition on \(c\). The index of tripling is at
least three. If \(T\) is outside the image, each
shift loses one of the three omitted points, so
each passes on at most \(\#E_c/3-1\) inputs.
If \(T\) is in the image each loses three. Thus
a fixed shift has conditional probability at most
\(1/3\). Under independent uniform local pairs,
one common shift at \(r\) distinct factors passes
with probability at most \(3^{1-r}\). The two
prime-researcher agents supplied the construction
and the sharpened count.

### The shift and the missing root

The degree-three isogeny to
\(E':Y^2=X^3-27c^2\) and its dual are
\[
 \phi(x,y)=((x^3+4c^2)/x^2,\ y(x^3-8c^2)/x^3),
 \quad
 \psi(X,Y)=((X^3-108c^2)/(9X^2),\
 Y(X^3+216c^2)/(27X^3)).
\]
Substitution gives \(\psi\phi=[3]\). At the
inert prime the two nonidentity kernel points
of \(\psi\) have \(Y=\pm3c\sqrt{-3}\) outside
the base field. For \(w=1\), \(D=t^2+t+1\),
\(\psi^{-1}(P)=(3D,9(t+1)D/2)\). For general
\(w\) scale \(x,y,c\) by \(u^{-2},u^{-3},u^{-3}\)
where \(u^3=w\), reducing to \(w=1\).

With \(b=3c\sqrt{-3}\), the cubic character of
\(Y-b\) is multiplicative under point addition.
On a line \(Y=aX+d\) the product over its three
intersections is \((d-b)^3\) by the intersection
polynomial. A vertical line gives \(-X^3\).
The character vanishes in additive notation on
the image of \(\phi\), since
\[
       Y-b=((y-c\sqrt{-3})/x)^3
\]
there. At the preimage of \(T\) it equals the
character of \(1-\omega\), where
\(\omega=(-1+\sqrt{-3})/2\). Its exponent is
\(-(p+1)/3\bmod3\) because
\((1-\omega)/(1-\bar\omega)=-\omega\) and
every nonzero rational scalar is a cube in
\(\mathbb F_{p^2}\). Hence its kernel has the
right index three. For the normalized parameter
the character of \(Y-b\) is that of
\((1-\omega)(t-\omega^2)\). Divide its exponent
by \((p+1)/3\bmod3\) to predict \(s\).
The [cubic Jacobi algorithm](cubic_resolvent.py)
computes this prediction for a supplied \(t\).

For unrestricted inputs an actual point solver
also gives arbitrary base-field cube roots.
To extract \(\sqrt[3]a\) choose \(r=a u^3\) for
a uniform unit \(u\) and resample \(r=1\).
Take \(t=v^2/r,\ w=v^3/r\) with independent
uniform \(v\). The inverse is \(r=w^2/t^3,\ v=w/t\).
On the \(s=0\) branch, \((X,Y)=\phi(Q)\)
satisfies
\[
       ((Y-9c)/(Y+9c))^3=(y-c)/(y+c)=r
\]
by the dual formula. Divide by \(u\) to get
the desired root. Each of the three shifts occurs
equally often at a target prime by the exact count,
so this takes three calls on average. The
parameterization \(w=1\) supplies the first
cube in advance and can bias the split factors.

## A simpler full-algebra request

Use \(A=x+y\omega\) uniform in
\((\mathbb Z/N)[\omega]\). A zero pair passes.
For any other pair reject a nonunit norm, including
norm zero modulo \(N\), since inert prime inputs
give a field. Ask for
\[
                   R^3=A\omega^s,\qquad s=0,1,2 .
\]
At a prime, \(3\parallel p^2-1\) so \(\omega\)
represents all three cube classes by its powers.
The cubic Jacobi exponent of \(A\) plus
\(s(N^2-1)/3\) must vanish modulo three even
at composites. This fixes \(s\) uniquely for units.

At each inert prime there is one field component,
at a split prime two. Every component has cube
index three and lifting through prime powers
preserves that index since three is invertible.
Write \(d\) for the total number of components
counting each distinct prime once. The three
translated cube images are disjoint by the global
symbol, so exactly \(3^{1-d}\) of units pass.
Projection to \(A/\bar A\) keeps only one
component per distinct prime through the cyclic
norm-one groups, with the same shift argument.
For a squarefree composite the number of inert
factors is odd, so \(d\ge3\) and the full fraction
is at most \(1/9\). For \(275=5^2\cdot11\)
it is \(1/3\) even though \(275=5\bmod9\).
Use \(1/3+2^{-56}\) on the entire TF28 mask,
including the chance of the zero pair. The
stronger squarefree bound needs additional evidence.

### A one-power reference and a degree barrier

Set \(m=(p+1)/3,\ c=\pm1\) chosen so
\(t=(1+cm)/3\) is integral. In the projected
group \(Z=A/\bar A\), use \(Z^t\). In the full
algebra put \(e=(1+cm(p-1))/3\) and use
\[
        A^e=A^{1+c}\left(\bar A/A^{1+3c}\right)^t .
\]
Indeed \(\bar A=A^p\) and
\(e=1+c+(p-1-3c)t\). Cubing leaves the original
times a cube root of unity. At a composite the
[reference solver](inert_cube.py) tests all three
choices by direct substitution. Failure here can
reject since this specific algorithm succeeds at
every prime of the prescribed form. A failure of
an arbitrary restricted root solver cannot do so.
The power still has 332,192,806 to 332,192,832
bits across the raw interval.

More generally, at a fixed prime consider a
branch of a program with scalar field registers,
arbitrary constants, free affine combinations
and \(g\) multiplications or inversions in total.
Conjugation and Frobenius in the quadratic
algebra are linear. Maintain a common denominator
for all registers. A multiplication squares the
denominator and rescales the other numerators.
Inverting \(a/H\) uses denominator \(aH\), new
numerator \(H^2\), and rescales the others by \(a\).
All degrees stay at most \(2^g\).

If the output is \((U+V\omega)/H\), success forces
\[
  (U^2-UV+V^2)^3=(x^2-xy+y^2)H^6 .
\]
As a polynomial identity this is impossible for
nonzero \(H\). The quadratic on the right has
multiplicity one modulo three at each of its
two distinct geometric linear factors. Thus each
branch can cover at most \((6\cdot2^g+2)p\) pairs
by the polynomial zero bound. For \(L\) output
branches the fraction of all inputs covered is
at most \(L(6\cdot2^g+2)/p\). Random coins can
be fixed before applying the bound. For even
half coverage, \(g+\log_2 L\ge\log_2 p-4\).
This allows nonlinear arithmetic, supplied shifts
and arbitrary precomputed constants. It leaves
open algorithms with extensive bit operations
or many branches, and samplers supported on a
proper subset of pairs. For comparison an arbitrary
base cube root also follows from an answer on
\(A=a^2 B^3\omega^j\) for random unit \(B\) and
uniform \(j\). This is uniform on units and
\(\operatorname{Nm}(R)/(a\operatorname{Nm}(B))\)
cubes to \(a\).

### Testing a cheaper one-parameter family

The agents proposed a linear pencil
\(z=1+(2+\omega)t\) from the shifted elliptic
descent. For a root \(r=x+y\omega\) with \(r^3=z\),
\[
 x^3-6x^2y+3xy^2+y^3=1,\quad
 t=3xy(x-y),\quad
 (\operatorname{Nm}r)^3=1+3t+3t^2=(t+1)^3-t^3 .
\]
The first cubic has discriminant 729. Fermat's
theorem at exponent three excludes rational
planting of the scalar norm at any rational
\(t\ne0,-1\), by clearing denominators. The
irreducible scalar cubic cannot acquire a root
in a number field of degree prime to three.

A possible modular escape is to arrange the norm
in the rational cube classes generated by \(2,k\).
This also limits diversity. At a prime outside
\(6k\), a pole of \(t\) gives valuation twice
that of \(t\) for the norm, so its order must be
a multiple of three. For integral \(t\), the
factors \(z,\bar z\) cannot vanish at the same
prime there, by subtracting them. Hence every
valuation of \(z\) outside \(6k\) is divisible by
three. By unique factorization in the Eisenstein
integers, projection to \(z/\bar z\) leaves only
units, the ramified prime whose ratio is a unit,
and one direction per split prime of \(k\).
The fixed \(\omega\) shift absorbs the unit
direction. At most six split primes fit since
\(3\cdot7\cdot13\cdot19\cdot31\cdot37\cdot43\)
fits but multiplying by 61 exceeds \(2^{28}\).
Thus this route cannot supply 20 independent
projected cubic labels. This is a restriction on
the proposed norm classes.

## Checks and price · 2026-12-17

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror -DSIEVE_BITS=28 dyadic_sieve.c -o /tmp/prime-inert-sieve-332192807
/usr/bin/time -l nice -n 15 /tmp/prime-inert-sieve-332192807
/usr/bin/time -l nice -n 15 python3 -B inert_cube_check.py
/usr/bin/time -l nice -n 15 python3 -B inert_cube.py
~~~

The [literal audit](inert_cube_check.py) enumerated
480 curves and 19,008 regular points. Zero, one
and three shifts occurred 3,948, 14,232 and 828
times. All 8,256 eligible inert shifts agreed with
the symbol, including 201 at \(w=1\). An agent
independently matched 502 normalized parameters
through 113 by direct powering and point arithmetic.
Of 482 regular pencil arguments, 117 had a full
cube and 230 more passed just the scalar norm.

On 19 moduli, 13 prime, the 216,384 units gave
126,144 full and 136,704 projected successes,
matching both exact counts on every modulus.
The two proposals together missed 59,232 soluble
composite requests and zero prime ones. The
audit also checked 1,629 local factorizations
of the symbol, 13,464 singular nonzero inputs
and all zero pairs. Both tests at 275 had
24,000 of 72,000 unit inputs soluble.

The TF64 controls had eight distinct survivors,
six prime. Uniform, TF997, full cube and projected
cube retained 8, 6, 6 and 6 positions with all
six primes. Both cube methods rejected both
composites at the first round, using 122 attempts,
1,228 algebra squarings and 716 other power
products each. Times including setup, Lucas proof
and independent replay were 0.125, 0.182, 1.286
and 1.204 ms respectively. The descriptive lift
of \(8/6\) for the three screens is specific to
these tiny inputs.

Under the [20-moment hypothesis](theta_block.md)
applied to this mask, the modeled mean is 0.77751
and the at-least-one lower estimate is 54.04514%.
Independent mixtures with common relative rate
half-widths 0.25, 0.5 and 1 give 53.17%, 50.53%
and 39.44% before search losses. The same lower
per-position rate still requires 4,617,173 trials
for a 50% chance in the uniform model.

For a hypothetical prime-correct fast solver
take 20 independent pairs of shared words of
\(2(n+28)+128\) bits each, 3,321,929,000 bytes
in total. Reduction to one or two survivor moduli
costs at most \(\delta=40\cdot2^{-128}\) in total
variation across all rounds since they are pairwise
coprime. With \(u=1/3+2^{-56}\), let
\(\mu=\sum_{j=0}^{19}u^j\) and
\(M_2=\sum_{j=0}^{19}(2j+1)u^j\). These bound
the ideal first and second moments per composite.
For \(h=5,179,132\) positions take a cap \(1.51h\)
and charge 20 extra calls for the first prime.
The variance bound on all composite calls is
\[
 h(M_2-1+400\delta)+3h^2\cdot400\delta .
\]
Every composite needs at least one call and the
two-position law bounds the covariance. Cantelli
with slack \(h(1.51-\mu-20\delta)-20\) costs
0.003850. The false-survivor union costs at most
\(h(u^{20}+\delta)=0.001486\) rounded up. The
conditional lower estimate is **53.5116%**.

Reserve 76 days, one millisecond per position,
one Lucas proof and one independent replay. At
the historical 6.6899224 ms per scalar product
the entire draw, generation, reductions, gcd,
solver and checking must fit **2.626604 seconds**
or 392 scalar products. At twice or three times
that cost the caps are 2.058265 and 1.489926
seconds, 153 and 74 products. One literal power
already prices at 25.72 days even with only one
scalar square per bit. The one-year projection
therefore requires a missing algorithm.

Apple M4, clang 21 and Python 3.14.6 with NumPy.
The sieve took 11.17 CPU seconds and 26.45 wall
seconds, peak RSS 51,822,592 bytes. The two
Python runs used 6.45 CPU seconds, 11.25 summed
wall seconds and under 37 MiB peak RSS. No GPU,
Colab, 100-million-digit powering or ranking holdouts.
Retain the uniform estimate **325,150 T4-years**
for 50% before overhead. Next test whether the
unrestricted elliptic shift can be obtained from
a small list of rational cubic characters without
first extracting the hidden base cube. Any such
predictor still needs an independent check.
