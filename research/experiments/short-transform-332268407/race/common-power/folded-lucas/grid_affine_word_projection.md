# How much of the common power survives a projection?

On the [8,924,558-label shift grid](grid_affine_word_shifts.md)
a projection can discard some factors before the last squarings.
At the earliest end of that interval, the factors required by an
exact residue projection are **precisely the prime labels**. Finding
that minimal modulus already solves the search.

Two different restrictions give quantitative limits.

* Even given the common odd power for free, a field-arithmetic
  decision procedure supporting every unit input needs at least
  **167,772,127 sequential products** if there is a prime label.
  This allows \(2^{64}\) adaptive equality tests and 1% error per input.
* For an arbitrary residue at the later gcd checkpoint, an additive
  sketch recovering the exact ratio with 1% error per input needs
  **4.428 TB** of expected image width. The hit bit alone has a
  smaller minimum given below.

These are bounds for reusable operations. A computation specific
to the one fixed base three can exploit more information. The
[replay](grid_affine_word_projection.py) uses only small controls
and the public grid parameters.

## Where the active factors change

Use \(D=2^{24}\), \(n_i=1+u_i^D 2^{K_i}\),
\(L=\operatorname{lcm}_i n_i\), \(U=\operatorname{lcm}_i u_i\).
With all surviving shifts multiples of 32, take
\[
 K_0=10D+32=167772192,\qquad K_{\max}=17D+D/2=293601280,
 \qquad J=K_0-1,\qquad r=K_{\max}-J.
\]
After \(s\) of the J initial squares of \(3^{U^D}\), put \(j=J-s\).
The remaining function of the current state x is
\[
 F_j(x)=\frac{\gcd(x^{2^{j+r}}-1,L)}
                 {\gcd(x^{2^j}-1,L)}.
\]
Both gcds can use reduced residues. For a prime power \(p^a\Vert L\),
if \(x^{2^j}=1\bmod p\) the two valuations cancel because the
geometric quotient is \(2^r\bmod p\). Otherwise this component
of the answer is \(\gcd(x^{2^{j+r}}-1,p^a)\).
In particular it can differ from one precisely when
\(v_2(p-1)>j\). Call these components active.

At \(j=J\) each active p is a prime label. To see this, let
\(p\mid n_i\) with \(p=1\bmod 2^{K_0}\). If \(p<n_i\), write
\(n_i=(1+2^{K_0}a)(1+2^{K_0}b)\) with \(a,b\) positive.
Put \(c=2^{K_i-K_0}\). Then
\[
                  c u_i^D=a+b+2^{K_0}ab .
\]
Here \(c\mid2^{K_0}\) because \(K_i\le2K_0\). Hence \(c\mid a+b\).
Since \(ab\ge(a+b)/2\), this forces \(u_i^D>2^{K_0-1}\).
But the largest odd parameter is 1,021 and
\(\lfloor D\log_2 1021\rfloor=167701144<K_0-1\).
Thus p is the whole label. It occurs to the first power in L.
Conversely each prime label has \(v_2(p-1)=K_i\).
The margin matters. With \(K_0=6\), the weaker condition
\(49<2^6\) allows \(1+49\cdot2^8=65\cdot193\) with
\(193=1\bmod64\).

For a prime label, three is a quadratic nonresidue because
\(p=5\bmod12\). As \(u_i^D\mid U^D\) with odd quotient,
\(3^{U^D}\) has order \(2^{K_i}\) there. Consequently
\(F_J(3^{U^D})\) is the product of the prime labels,
with the empty product equal to one. If given just those primes,
their product is already the exact projected modulus for
\(F_J\) on **all** inputs.

## Can the remaining squares be skipped?

Suppose a prime label \(p=1+u_i^D2^{K_i}\) exists. Allow the input
before the common odd power to range over all units, with every
other CRT component fixed at one. After the odd power and s squares,
the possible states at p form the group of A roots of unity, where
\[
        A=2^{K_i-s},\qquad B=2^{J-s},\qquad A\ge 2B .
\]
Indeed the odd power removes the whole odd part of \(p-1\) and
the subsequent squarings remove s powers of two. The no-hit states
are the B roots of \(X^B=1\). On this group the exact hit indicator is
\[
                   1-\frac{B}{A}\sum_{\ell=0}^{A/B-1}X^{\ell B}.
\]
It has degree \(A-B\), the minimum because any two polynomials
of degree below A agreeing at A distinct points are equal. If only a
zero test is needed then \(X^B-1\) has optimum degree B, since each
decision class contains at least B elements. Thus the ordinary
remaining \(J-s\) squares attain minimum product depth for this
one-comparison problem at p. Before the odd power, multiply both
A and B at \(s=0\) by \(u_i^D\) to get the corresponding sizes
on all units. The exact indicator then has degree at least \((p-1)/2\).

### Arbitrary branching and a small error probability

Consider a procedure with constants, addition, subtraction,
multiplication and adaptive equality tests over the field.
A comparison to zero via a gcd is also allowed since all other
components are fixed and p occurs once. Constants and scalar
multiplications are free. Let g bound the depth of products of two
variable expressions, and Q the number of comparisons on each
path. The output is a decision at a leaf. Each comparison is of a
polynomial of degree at most \(2^g\) with zero.

Fix a random seed. Follow the path taking equality for identically
zero polynomials and inequality otherwise. At most \(Q2^g\) input
points can deviate from this path, by considering the first different
answer. A path unreachable on the group can be truncated when this
count already covers the group. The leaf gives the same answer on
every other point. Draw a class uniformly and then a point uniformly
in that class. The probability of a wrong answer is at least
\((1-Q2^g/B)/2\), because the less fortunate class contains at least
B points. Averaging over seeds, a worst-input error bound \(\delta\)
requires
\[
                    Q2^g\ge (1-2\delta)B .
\]
For \(\delta=0.01,\ Q=2^{64}\) and \(s=0\) this gives
\(g\ge167772127\). Charging the first s sequential squares gives
the same total-depth bound at every intermediate point. This model
allows branching on the stated comparisons. Bit extraction on
canonical large representatives, general nonlinear digit operations
and a restriction to a single input change the model.

## Exact additive and multiplicative sketches

A reusable additive sketch is a homomorphism from
\(\mathbf Z/L\mathbf Z\) followed by an arbitrary decoder.
Define
\[
   L_j=\prod_{p^a\Vert L,\ v_2(p-1)>j}p^a,\qquad
   R_j=\prod_{p\mid L_j}p.
\]
For all residues the **minimum image size** is \(L_j\) for
\(F_j\) and \(R_j\) for the bit \(F_j>1\). Reducing modulo
the indicated divisor suffices by the local calculation above.

For necessity the image is cyclic of order \(d\mid L\). For any
active p, pick x of order \(2^{j+1}\) modulo \(p^a\), one on
all other components. Such a root exists in the cyclic unit group
of the odd prime power. The local ratio is \(p^a\). Changing that
component to one flips the hit bit, forcing \(p\mid d\).
For \(a>1\), replacing it by \(x+p^{a-1}\) changes the local
ratio to \(p^{a-1}\) by the binomial expansion with derivative
a unit modulo p. This forces \(p^a\mid d\) for the exact answer.
These same pairs work for randomized additive sketches. For each p
the required power must be present with probability at least
\(1-2\delta\), since both answers must simultaneously be correct
with at least that probability. Summing the log weights gives
\[
  \mathbf E\log_2 d\ \ge\
  (1-2\delta)\log_2 L_j\quad\text{or}\quad(1-2\delta)\log_2 R_j
\]
for the two tasks, respectively. This measures the log of the
image size for each seed, allowing the decoder its own computation.

At \(j=0\) every component is active. Using the
[row-overlap bound](grid_affine_word_shifts.md#can-one-exponent-screen-the-entire-grid)
of 36,150,052,284,582 bits gives 4.428 TB at 1% error for the
exact ratio. The bit need only retain the radical. Each maximal
prime power in L occupies at most 343,885,608 bits, so there are
at least 105,123 distinct primes. Each exceeds \(2^{23}\), giving
a conservative lower bound of 2,417,829 bits for the exact hit
sketch at this point.

For a multiplicative homomorphism on units, the minimum image sizes
for the same two tasks are respectively
\[
     \prod_{p^a\Vert L_j}\frac{(p-1)p^{a-1}}{2^j},
      \qquad
     \prod_{p\mid R_j}\frac{p-1}{2^j}.
\]
Indeed a kernel element must preserve the answer under multiplication
at every input. For a local exact ratio the maximum value occurs
on the \(2^{j+r}\)-th roots minus the \(2^j\)-th roots modulo
\(p^a\). The translations preserving this difference are precisely
the smaller group. They must belong to the larger group and preserve
its removed subgroup, and they also leave \(x^{2^j}\) unchanged.
For the bit, use the same argument modulo p. The global no-hit set
is a product of nonempty local no-hit sets, so its stabilizer is
the product of the local stabilizers. Quotienting by the respective
stabilizers attains the displayed sizes.

## Weighted digit projections

In one label with digit radices \(w_i\) and
\(n=1+\prod_i w_i\), a linear projection with weights \(c_i\)
that respects every carry must satisfy
\[
 c_{i+1}=w_i c_i,\qquad w_{D-1}c_{D-1}=-c_0 .
\]
Hence \(n c_0=0\) and the projection is an additive residue sketch.
For a polynomial projection into a field of characteristic P,
assume it is invariant under all these carries on arbitrary integer
digit vectors. Collapse all digits to the first position. The
function on that position has period P by polynomial evaluation
and period n by the wrap. If \(\gcd(n,P)=1\) it is constant.
This holds coordinate by coordinate, for any degree and dimension.

For the Goldilocks field used by the existing transform,
\(P=2^{64}-2^{32}+1\) and \(2^{192}=1\bmod P\).
The replay checked all six phases \(2^{32j}\) in each of 81 rows.
P divides **zero** labels. Thus retaining such field projections
across arbitrary carries loses all dependence on the input.
The existing transform restores integer coefficients and applies
carries between squares.

### Projecting straight into the five decoder residues

The same obstruction applies to the [five output moduli](grid_affine_word_decode.py).
For the first four, the period of \(2^{32j}\) divides 3, 37, 47
and 53 respectively. All \(81(3+37+47+53)=11340\) row and phase
gcds with the corresponding modulus were one. The fifth modulus
has prime factors 2,212,009 and 2,147,483,647, which are 41 and
127 modulo 128. Every prime divisor of an even-grid label is one
modulo 128 by the [shift rule](grid_affine_word_shifts.md#an-exact-spacing-rule).
Thus each output modulus is coprime to L. The period proof above
also works for composite characteristics, so even a polynomial
vector in these five rings is constant if it respects every carry.

For a different additive sketch whose *decoder* returns just
\(F_j\bmod M\), take M to be the lcm of the five output moduli.
The exact minimum image size is the product of the active
\(p^a\Vert L\) with \(p\ne1\bmod M\). The other factors always
contribute one. The preceding pairs still force each retained
power because \(p^a-p^{a-1}\ne0\bmod M\). At \(j=J\) every prime
label is two modulo 65,537, a divisor of M. Hence all such labels
must be retained even for this shortened output. At \(j=0\)
some factors may be invisible. The 4.428 TB estimate uses the
full gcd ratio.

## Reduced controls

With \(L=3^2\cdot5\cdot17\), the replay exhausts all additive
periods and all unit translations for \(r=1,2,5\), giving 30
comparisons including both output types. At \(r=2\) the results are

| j | Exact additive | Bit additive | Exact multiplicative | Bit multiplicative |
|---:|---:|---:|---:|---:|
| 0 | 765 | 255 | 384 | 128 |
| 1 | 85 | 85 | 16 | 16 |
| 2 | 17 | 17 | 4 | 4 |
| 3 | 17 | 17 | 2 | 2 |
| 4 | 1 | 1 | 1 | 1 |

A nine-label grid with \(u=1,5,7,\ D=2,\ K=8,10,12\) includes
shared primes and a repeated factor. The active product at \(J=7\)
was \(257\cdot25601\cdot50177=330137413889\), verified with FLINT
and both gcds. The polynomial decisions agreed with the gcd ratio on
all 4,590 root inputs across 24 stages. The replay took 0.07 CPU
seconds with one arithmetic thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_projection.py
~~~
