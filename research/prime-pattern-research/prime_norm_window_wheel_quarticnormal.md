# Additional prime classes from low Hecke coefficients

## Protocol · December 20, 2026

The [single-coefficient obstruction](prime_norm_window_wheel_quarticsemiprime.md)
leaves nonlinear combinations open. Use the level-one
mod-two Hecke ring \(x=T_3,\ y=T_5,\ X=x^2,\ Y=y^2\).
For an odd nonsquare \(N=1\bmod32\) write
\(c_{ij}=[X^iY^j]T_N\). Try the following fixed tests
from the two prime-researcher agents. No coefficient
search or fitting after the controls.

* Baseline \(c_{10}=c_{01}=1\). Require the previously
  proved prime tag and ordinary square-cofactor errors.
* Require \(c_{10}=c_{01}=0,\ c_{20}=c_{02}=1\).
  For the cubic test require also \(c_{30}+c_{12}=1\).
  Predict that every squarefree mark is prime. Test a
  simplification to just \(c_{20}=c_{02}=c_{12}=1\).
  Look for collisions when a square factor is allowed.
* At the same two linear and two quadratic bits, try
  \(c_{30}+c_{12}=0,\ c_{31}+c_{13}=1\) and
  \(c_{40}+c_{22}+c_{04}=1\). Predict a unique
  odd-multiplicity prime with exponent one modulo four
  even when the input has square factors. Require
  explicit Galois elements realizing the new prime
  patterns with arbitrarily many prescribed zero low
  bits of \(p-1\). Check if degree two alone can ever
  isolate a new squarefree prime outside the old tag.
* Test the opposite direction for any finite list of
  bits with arbitrary Boolean postprocessing. Seek a
  common invisible square multiplier preserving finite
  congruences and screening. Keep the distinction between
  a full progression, squarefree labels, the finite
  panel and a proof of one integer.

Build the dual coordinates from exact \(T_3,T_5\)
on polynomials and compare with direct Fourier rows.
Enumerate all nonsquares \(N=1\bmod32\) through \(2^{18}\).
Use all primes there to check the cyclotomic requirement
and the pure-axis simplification. Independently verify
every composite mark by its multiplicities, and include
products of small primes straddling the modulo 32 gate.
Reserve the 633 signed quartic labels at \(a=5\) for a
fixed, disjoint second range. Use direct q-expansions
there if the cost pilot projects under five CPU seconds.
Count actual primes found per test and in union; use
the first two ordinary tags on the same labels as
baseline. Report bit cost and false positives even for
a genuine increase in class coverage. These small inputs
are arithmetic controls for exact identities. They do
not estimate the asymptotic candidate rate.

One low-priority M4 thread, no physical test, GPU, cloud
or large enumeration. Require a cheap coefficient reader
before crediting any calendar saving.

### Before reading the second range

At \(a=5\) the two cubic signs can coincide after moving
the multiplier by \(2X=64\). Evaluate all 633 labels but
report the number of distinct integers and count each
only once in the primary comparison. The pilot's full
derivative gave 17 repeated composite hits. A simpler
Fourier identity proposed by the agent gave seven.
Check \(c_{11}=0\) explicitly before using the identity,
since only squarefree inputs were guaranteed to permit
that simplification. Also check the new density argument
on all parity vectors of eight conjugates and a common
invisible square multiplier for the finite operator span.

## Three ordinary coefficients suffice on squarefree inputs

Write \(C_j=[q^N]\Delta^j\bmod2\). For **squarefree**
\(N>1,\ N=1\bmod32\), each of the following conditions
implies primality, and they have disjoint prime support:
\[
 C_9=C_{17}=1,\qquad
 C_{33}=C_{65}=1,\ C_{73}=0.
\]
The second condition finds a genuinely new class,
including 577. It marks \(801=3^2\cdot89\) when the
squarefree hypothesis is dropped. The full cubic
and degree-four conditions from the protocol are
analyzed below. No inexpensive proof of squarefreeness
at the physical addresses is assumed.

### Coordinates

Use the [Nicolas–Serre Hecke algebra](https://arxiv.org/pdf/1204.1039)
on odd powers of the discriminant. It is the formal
power series ring in \(x=T_3,y=T_5\). At primes
3, 5 or 7 modulo eight respectively, \(T_p\) is
\(x,y,xy\) times a unit in \(X=x^2,Y=y^2\).
At a prime one modulo eight it is a series in \(X,Y\)
with zero constant term. Coprime indices multiply,
and \(T_{p^{e+1}}=T_pT_{p^e}+T_{p^{e-1}}\).

The [dual computation](prime_norm_window_wheel_quarticnormal.py)
uses the polynomials whose dominant exponents have
binary codes \((2i,2j)\) with \(i+j\le4\).
It explicitly verifies both lowering recurrences
for \(x^2,y^2\) and the first coefficient. The other
parities vanish by support modulo eight. This certifies
the duals against all monomials. Each generator is
computed by the [triangular q-expansion method](quadratic_line_radius_strip_singular_grid_cmhecke.md#why-solving-a-finite-system-is-conclusive).
The resulting identities include
\[
\begin{aligned}
 (c_{10},c_{01},c_{20},c_{02})&=(C_9,C_{17},C_{33},C_{65}),\\
 c_{11}&=C_{17}+C_{25},\\
 c_{30}&=C_{17}+C_{25}+C_{41},\qquad c_{12}=C_{33}+C_{73},\\
 c_{31}+c_{13}&=C_{33}+C_{49}+C_{81}+C_{89},\\
 c_{40}+c_{22}+c_{04}&=C_{17}+C_{25}+C_{41}+C_{65}+C_{97}+C_{129}+C_{257}.
\end{aligned}
\]

### The cyclotomic substitution

Use the [trace construction](prime_norm_window_wheel_quarticsemiprime.md#a-scalar-trace-identity)
in every finite Hecke quotient. The trace \(t\) of
Frobenius at \(p\) is \(T_p\), with determinant one
after reduction. Indeed the trace identity holds on
every coordinate by the same scalar construction and
Hecke duality. It factors through the maximal pro-two
group unramified outside two and infinity, as also
follows from the finite Frobenian property in §7 of
Nicolas–Serre. This group is topologically generated
by complex conjugation \(c\) and \(u=\mathrm{Frob}_5\):
their actions on \(i,\sqrt2\) are independent, and
the two square classes generate all permitted quadratic
extensions. Apply the pro-two Frattini criterion.

Put \(a=t(u)=y,\ b=t(cu)\). The class of \(cu\)
is 3 modulo eight, so \(b=x\) times a unit in \(X,Y\)
by Chebotarev and the prime expansion. Hence
\(Z=b^2=X+O((X,Y)^3)\). The traces of all words are
polynomials in \(a,b\), by the two-generator trace
identity, \(c^2=1,\ t(c)=0\), and Cayley–Hamilton.
These rules can equally be used inside a longer trace:
\(t(g^2h)=t(g)t(gh)+t(h)\). In particular they agree
with the traces of any determinant-one matrices giving
\(c,u,cu\) these three traces. The formal independence
of \(a,b\) permits working in a fraction field.

Specialize \(u\) to \(\operatorname{diag}(s,s^{-1})\)
and \(c\) to the identity, with \(s\) near one in
characteristic two. Then \(Z=Y=(s+s^{-1})^2\).
On the original coordinates this is
\(X=\phi(Y)=Y+O(Y^3)\). At \(p=1\bmod8\), write
\(p=5^j\) in the two-adic units, \(j\) even.
The specialized trace is \(s^j+s^{-j}\), since
the cyclotomic character of \(c\) is −1 and that of
\(u\) is 5. Continuity follows by working first at
finite precision in \(s+1\). Its order in \(Y\) is
\[
 2^{\nu_2(j)-1}=2^{\nu_2(p-1)-3}.
\]
Indeed the order in \(s+1\) is \(2^{1+\nu_2(j)}\)
and \(Y\) has order four. In particular the sum of
the quadratic coefficients of a prime one modulo
16 equals the indicator of 17 modulo 32.

### Why the tests work

A nonzero term on **both** axes requires every prime
of odd multiplicity to be one modulo eight. An even
multiplicity gives a unit. For odd \(e\), the local
factor has order \(2^{\nu_2(e+1)}-1\) in \(T_p\),
by expanding
\((s^{e+1}+s^{-e-1})/(s+s^{-1})\) in \(s+s^{-1}\).
Hence a nonsquare with \(c_{20}=c_{02}=1\) has
at most two odd multiplicities, each one modulo four.
In the two-factor case both prime traces necessarily
start with \(X+Y\), so both primes are one modulo 16
by the [two-tag law](prime_norm_window_wheel_quarticsemiprime.md).
Their product begins with \(X^2+Y^2\).

Let \(D=c_{30}+c_{12}\). For the two factors this
equals the sum of their quadratic coefficient sums:
multiply the linear term \(X+Y\) by the two quadratic
parts. Any unit correction contributes zero to \(D\)
since \((X+Y)^2\) has zero derivative and vanishes
at \(X=Y\). For squarefree \(N\) the two primes
must coincide modulo 32 since their product is one
there and their residues are 1 or 17. Thus \(D=0\).
This proves the full cubic test.

On the axis \(y=0\) the trace rules make \(u,c\)
involutions, so an even word in both generators
has trace that of a power of \((cu)^2\). The even
parities follow from the two independent quadratic
characters at \(p=1\bmod8\). This trace is the
Dickson polynomial \(D_j(Z)\) given by
\(D_j(z+z^{-1})=z^j+z^{-j}\), or its limit.
An odd index gives only odd powers with linear
coefficient one; an even index gives only even
powers. Substituting \(Z=X\) times a squared unit
preserves that distinction. The other axis follows
by using the involutions \(c,cu\) at \(b=0\).
Consequently a prime with both pure quadratic bits
one has zero linear and pure cubic bits. The two
prime possibility also has zero pure cubic bits,
since both factors have odd pure expansions. Thus
\(D=c_{12}=1+C_{73}\) on these squarefree inputs.
This proves the three-bit version.

For the fourth-degree test assume two odd factors.
The two specialized orders are powers of two at least
two. If both are two, the product has diagonal order
four. But its degree-four diagonal coefficient is
\(c_{40}+c_{22}+c_{04}+c_{31}+c_{13}=0\) by the
test, since the lower terms start with \(X^2+Y^2\)
and \(\phi(Y)=Y+O(Y^3)\). If exactly one is two,
\(D=1\), also forbidden. Otherwise the derivative
in \(X\) on the diagonal has order at least four by
the product rule. Its coefficient at degree three
is \(c_{31}+c_{13}=1\), impossible. This argument
allows every even-multiplicity factor. The only
remaining possibility is \(N=p m^2\) with \(\nu_p(m)\)
even. It does not require computing \(m\).

## Prime witnesses, minimality and invisible squares

Take \(S=Z+Y,\ c_j=u^j c u^{-j}\).
The commutator \(c_0c_1\) has trace \(S\) by the
trace identity. The element \((cu)^4u^{-4}\) has
trace \(S^2+ZY S\): expand each fourth power by
Cayley–Hamilton and use \(t(c)=0\). Its cubic
derivative bit is one, as required. For the second
witness \(c_0c_1c_0c_5\) the trace is
\[
 S^2(1+Y^2+Y^4)+S Y^3 .
\]
Indeed \(t(c_0c_j)=S D_j(Y)/Y\), by diagonalizing
\(u\) with eigenvalues \(s,s^{-1}\) and taking
\(c\) to have diagonal entries \(b/a\) and
off-diagonal entries \(1,1+(b/a)^2\).
Apply the two-trace identity to the pairs with
\(j=1,5\). This gives all the fourth-degree bits.
Each word has cyclotomic character one. Chebotarev
realizes its finite trace data by primes one modulo
any fixed power of two, including after arbitrary
finite exclusions.

For a prime one modulo 32 with zero linear terms,
the possible quadratic parts are \(0,(X+Y)^2\),
\(X(X+Y)\) and \(Y(X+Y)\), by specialization.
All four occur at squarefree composites. Use three
primes of trace starting with \(X+Y\), two such
primes, or one such prime times a pair of primes
in class 3 or 5 modulo eight respectively. Choose
the last pair in inverse classes at the full dyadic
precision, with all primes distinct. Thus the second
degree cannot separate a new zero-linear prime class
from all squarefree composites in these progressions.

No finite list of ordinary coefficient bits can
exclude all square multiples by Boolean combination.
Fix any odd test address \(n\) and finite congruence
and screening requirements. Choose a fresh prime
\(\ell\) coprime to \(n\), above the screening bound,
splitting completely in the finite trace quotients
of the chosen polynomials and in the congruence
field. Then \(T_\ell=0\) on the finite Hecke module
by trace at the identity, so \(T_{\ell^2}=1\).
The address \(n\ell^2\) has all the same bits and
residues. This comparison allows the height to grow.
A finite check found \(T_{31^{14}}\) identical on
all 15 duals here, with \(31^{14}=1\bmod64\).

## Replays and cost

| Test | Primes | Squarefree composites | Other nonsquare composites |
|---|---:|---:|---:|
| All through 262,144, one modulo 32 | 1,428 | 5,205 | 1,495 |
| Old tag | 718 | 0 | 74 |
| Two pure quadratic bits and zero linear bits | 181 | 73 | 19 |
| Full cubic | 94 | 0 | 17 |
| Three-bit cubic | 94 | 0 | 64 |
| Full cubic plus \(c_{11}=0\) | 94 | 0 | 5 |
| Fourth degree | 21 | 0 | 0 |
| Old, full cubic or fourth degree | 833 | 0 | 91 |

An independent bitset implementation reproduced
the three-bit and fourth-degree counts. Its alternative
check \(C_{41}=C_{73}\) in the quadratic gate gave
seven repeated composites. That equality amounts to
\(D+c_{11}=1\); it agrees with \(D=1\) only when
\(c_{11}=0\). The full cubic admits \(5537=7^2\cdot113\);
even imposing \(c_{11}=0\) admits
\(80801=7^2\cdot17\cdot97\). The first squarefree
quadratic collision is \(4097=17\cdot241\).
Ten small products checked the change of derivative
at both residues one and 17 modulo 32.

The second range gave 362 distinct integers on
633 labels. One was square. Among 86 primes the
old, full cubic and fourth-degree conditions added
41, 5 and 4 disjoint marks. Of the 244 squarefree
composites and 31 other nonsquare composites, only
\(1314817=7^2\cdot26833\) passed their union, via
the old condition. The three-bit cubic alone marked
one extra composite, \(973825=5^2\cdot38953\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticnormal.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticnormal.py panel
~~~

Three low-priority M4 runs used 1.27 CPU and 2.30 wall
seconds, peak 31,096,832 bytes. The compressed coefficient
construction used .00666 CPU seconds at the dense limit
and .06605 in the second range. The pilot and final dense
run overlap. No new device, cloud or target labels.
The two original bits plus three more for the short
test cost five separate ordinary coefficients. The
larger union uses a subset of the 15 computed coordinates
through degree 257 in the discriminant. The calculation
above expands the series up to the tested address and
cannot reach physical size. Retain the
[269,031.04 projected years](prime_norm_window_wheel_quarticturn.md)
at .500091001 including proof and independent replay.
Next test for unequal orders on the two axes and
seek an evaluation using these few bits directly.

### Leads for independent confirmation

Two agents propose a density of \(1/16\) for the
new cubic class at primes one modulo 32, and one
agent obtains \(1/32\) for the fourth-degree class
at primes one modulo 64. These concern full prime
progressions. The proposed calculation writes a
word as \(\prod c_{n_j}\) followed by a power of
\(u\), with the final exponent divisible by eight.
Set \(P(s)=\sum s^{n_j}\) over the binary field.
Diagonalizing \(u\) as above, the coefficient of \(S\)
in the trace of the product of conjugates is
\((P(s)P(s^{-1}))^2/Y\) from choosing one pair of
off-diagonal entries. Its order in \(Y\) is
\(\operatorname{ord}_{s+1}(P)-1\). The 128 even
parity vectors on eight indices gave 64, 32, 16, 8,
4, 2, 1 and 1 at orders one through eight, capped
at eight. Check the final power of \(u\) and the
independent toggle of the \(S^2\) bit by
\((c_0c_1)^2\) before using these densities.

A second proposed extension requires quadratic part
\(X(X+Y)\) or \(Y(X+Y)\) with zero linear bits,
and a nonzero higher pure coefficient on the other
axis. The next two pure bits are \(C_{129},C_{257}\).
In a squarefree product, visible terms on both axes
require every prime one modulo eight. A two-factor
alternative would need one prime 9 and the other
one modulo 16, incompatible with the target.
Check the joint distribution of the two coordinate
valuations by the norm classes in the Gaussian and
\(\mathbb Q(\sqrt{-2})\) towers. The proposed
additional mass is \(1/8\) at the fourth power
and \(1/4-2^{-H-1}\) through axis order \(2^H\).
No rate from either lead is used in the calendar.

