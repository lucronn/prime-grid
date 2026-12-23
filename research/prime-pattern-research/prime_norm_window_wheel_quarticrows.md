# Four short blocks for a large shifted multiplier

## Protocol · December 20, 2026

The [adjacent digit obstruction](prime_norm_window_wheel_unithalo.md)
assumes a dense reciprocal multiplier and its quadratic
fold. Instead let \(X=2^a,\ L=X^2\), and take
\[
 N=X^4+tX^3+vX^2+1=L^2+(tX+v)L+1
\]
with \(t=\pm1\) and odd signed \(1\le|v|\le63\).
The huge high bit becomes an ordinary block shift
in a degree-four quotient. This is a different
population. The target is faster squares on identical
labels than the straightforward centered quartic
with the same deterministic proof conditions.
Use \(83048202\le a<83048202+2^{21}\).

1. Derive a proof for bases 3 and 6, candidate
   distinctness and polynomial reducibility before
   power substitution. Keep only \(17\bmod24\).
   Check signed corrections and both Euler tests
   against direct labels on all toy inputs through
   30 bits for which \(|v|<X\), including negative
   shifts. Retain explicit witnesses for the
   reducible quartics.
2. Divide by \(X^2\) after squaring. Compare the
   triangle bound, the exact maximum of each of
   the two four-by-four signed Hankel forms, the
   agent's row shear, and **any four independent**
   integral forms of the eight raw columns that
   descend to the quotient. Rank four suffices when
   exact small-denominator recovery is charged. Use
   the maximum over the two inner carries and the
   complete-cycle bound. This minimax is for the
   per-pair symmetric box. Derive a finite search
   bound from anti-diagonal multiplicity and the
   polynomial recurrence. Verify rank, integrality
   and the previous threshold independently. Check
   uniform and fractional toy radix squares, every
   trit and all signs, including deliberate errors
   in the shear or centering. Include candidate and
   basis changes when the center is shifted.
3. Test widths \(w=96,\ldots,101\) times 65,536
   words, \(n=w2^{14}\) per block. First grant two
   fields of product \(2^{128}\), diagonal parity and
   post-lift trit adjustment. Use the same monotone
   cycle limit as [the trinomial grid](prime_norm_window_wheel_trifold.md).
   Count the full eligible intervals and exact
   survivors through 251, with independent direct
   modular checks. Test whether even the favorable
   later TF17 rate on every such survivor funds .50
   after .002002 execution debit. Give arithmetic
   price floors including one replay and 75 days.
   Advance only a width meeting this necessary
   supply criterion, with its own verified fields
   and sieve required for a matched discovery price.
4. First implementation target under four CPU
   seconds on one low-priority M4 thread, with no
   GPU, cloud or production powers. Do not credit
   a transfer of the leading prime density or T4
   throughput.

### Follow-up after the first uniform search

The fixed integral bound was seven at \(v=1\),
just too large at 96 units. Retain the original
grid and the uniform definition. As a competing
method the agent proposes lifting \(A_0,A_3\)
and \(D=A_2-tA_3\) first, then recovering \(A_1\)
with an interval centered at \(tD/2\). Verify both
inner-carry norms, signed parity lift and endpoint
ties by exact integer calculations. Compare to a
fixed interval about zero on the same observations,
including a case requiring the shift if it exists.
Price this one extra option at 96 with a separate
supply count through 251. Do not transfer counts
between layouts.

Independently check each integer optimum one unit
below its threshold using ordinary polynomial
reduction and sign evaluations with a separate
direction of enumeration. Verify the full cap
formulas across both signs and all odd magnitudes
on the grid. Check signed exponent corrections by
complete small digit scans. The full physical field
catalog and TF17 price remain a separate experiment.

The agent then supplied two other explicit shifted
intervals. Use the recovery order \(0,3,2,1\) with
residuals
\(A_0,\ A_3-tA_0/4,\ A_2-3A_0/4-tA_3/2,\)
\(A_1+tA_0/9-4tA_2/9+4A_3/9\).
Compare a dyadic variant using \(A_1-3tA_2/8+A_3/2\)
last. Test the claimed \(50/9\) and \(45/8\)
factors, the same finite grid and the same census.
These are explicit proposed ceilings, with no claim
of real-coordinate optimality.

The agent found a matching lower certificate after
the replay. Independently validate the three sign
pairs giving its separating vector, both signs of
the cubic coefficient and the sharpness of the
ninths choice in the uniform triangular model.
Verify the exact upper caps for arbitrary shifted
intervals by checking both inner carries in the
sign representation. Keep the distinction from
attainment at an actual finite inner position.

## Proof and the shifted square

Write \(u=tX+v\), which is odd and has \(|u|<L\)
on the physical panel. Its sign determines \(t\).
The exponent of two in \(N-1\) recovers \(2a\),
then \(u\) recovers \(v\). Even the lower bound
\(2^{4a-1}\) qualifies at the first exponent.
The congruence \(v+t(-1)^a=0\bmod3\) gives
\(N=17\bmod24\). At a prime, 3 and 6 are therefore
quadratic nonresidues. A minus-one Euler endpoint
at either forces each prime divisor to be one modulo
\(L\). A composite would be at least \((1+L)^2\)
and, unless equal to it, at least \((1+L)(1+2L)>N\).
Equality to the smaller number would require \(u=2\).
Use both proofs independently. The signed exponent is
\[
 (N-1)/2=2^{4a-1}+t2^{3a-1}+v2^{2a-1}.
\]
A negative bit divides by the base using the
[signed correction](prime_norm_window_wheel_signedfold.md).
In digit arithmetic add a suitable multiple of \(N\)
at the top, at zero and at blocks two and three.
Divide exactly from the top and recenter.

Represent the tested residue \(z\) by \(X^2 z\bmod N\).
For the raw square block coefficients \(C_0,\ldots,C_7\)
at an inner site, reduce after division by \(X^2\).
With \(X^{-2}=-X^2-tX-v\) the resulting rows are
\[
 \begin{aligned}
 A_0&=C_2-C_6-vC_0+tC_7,\\
 A_1&=C_3-C_7-tC_0-vC_1,\\
 A_2&=C_4-C_0-tC_1-vC_6+tvC_7,\\
 A_3&=C_5-C_1-tC_6+(1-v)C_7 .
 \end{aligned}
\]
If \(Y\) is the unadjusted digit integer with extra
top \(hX^4\), the exact correction after lifting is
\(2hX^2Y+h^2X^6\). The first term uses the last
four columns of the same map and the second uses
ordinary polynomial division. This leaves the
trit out of the coefficient threshold.

### Algebraic filters

The quartic has a rational root exactly for
\(v=-1,-3\), giving factors \(X+t,X-t\), respectively.
In a product of two monic integral quadratics the two
constants must be equal to the same sign. The linear
coefficient would then be \(\pm t\), impossible.
Omit these reducible slots. For all other odd \(v\)
a root \(\alpha\) cannot be either sign of a square
in the quartic field. Otherwise \(f(\pm Y^2)\)
would factor as \(g(Y)g(-Y)\) with
\(g=Y^4+A Y^3+B Y^2+C Y+D,\ D=\pm1\).
The zero quadratic term gives \(2BD=C^2\), forcing
both \(C\) and \(B\) even. The fourth-degree
coefficient \(B^2+2D-2AC=v\) is then even.

The prime-researcher agent also proved that at \(v=1\)
the quartic stays irreducible after every positive
power substitution. The square argument excludes
the exceptional negative four times a fourth power.
Suppose instead \(\alpha^{-1}=\gamma^p\) for an
odd prime \(p\) in the same field. The norm of
\(\gamma\) is one. Its first three elementary
symmetric functions \(q,b,c\) are integers congruent
to \(0,1,-t\bmod p\) by Frobenius and the reciprocal
polynomial \(Y^4+Y^2+tY+1\). At three the equation
\(0=q^3-3qb+3c\) contradicts \(c=-t\bmod3\).
For \(p\ge5\) every conjugate of the reciprocal
root has modulus below two by the triangle inequality.
Hence \(|q|<4\cdot2^{1/p}<5\), so \(q=0\).
Newton identities give
\(|b|<2\cdot2^{2/p}<3,\ |c|<4\cdot2^{3/p}/3<3\).
Thus \(b=1,c=-t\). Raising to the \(p\)-th power
permutes the roots of that same polynomial. They
would be roots of unity, impossible for this
nonreciprocal irreducible polynomial. The binomial
irreducibility criterion over the quartic field and
degree multiplication give the result. Other odd
power substitutions at other \(v\) remain open here.

## Optimizing the integer rows

For a linear functional with coordinates
\((a_0,a_1,a_2,a_3)\) on the four outputs put
\(s_j=\ell(X^{j-2})\) for \(0\le j\le7\).
Its middle four entries are exactly those coordinates.
The recurrence is
\(s_{i+4}+t s_{i+3}+v s_{i+2}+s_i=0\).
The exact uniform pair cost on symmetric input boxes is
\[
 F(s)=\max_{h=0,1}\max_{y\in\{\pm1\}^4}
 \sum_{i=0}^3\left|\sum_{j=0}^3 s_{i+j+h}y_j\right|.
\]
Here \(h\) is the inner index carry. The box maximum
is at endpoints by separate linearity. Fixing the
second vector leaves the signs of the first vector
free. For actual squares this gives a sufficient
bound even on diagonal pairs. With
\(2a=kn+z\) the
[cycle estimate](prime_norm_window_wheel_narrowfold.md)
gives at most \(F(s)H_0,\ H_0=(n+z)2^{k-1}\).
The separate maxima over carries may overstate
the realizable cost at an individual site.

Any four independent integer rows give exact
recovery after parity lifting and linear inversion.
A change of the monomial center also just changes
the four coordinates since \(X\) is a unit.
It preserves the integral row lattice. Changing
\(t\) to \(-t\) conjugates signs by alternating powers.
For any threshold \(K\), \(F\le K\) requires
\[
 |s_i|\le \lfloor K/m_i\rfloor,\qquad
 m=(1,2,3,4,4,3,2,1).
\]
To isolate one anti-diagonal, couple the two sign
vectors along it with a common chosen sign and
choose the remaining signs independently. The
expectation isolates that coefficient times its
multiplicity. Apply the recurrence as well to bound
\(|v s_{i+2}|\) by the three other entry bounds.
Enumerate the resulting four-coordinate integer box
at the better of the original and sheared bounds.
Sorting by cost and accepting rank increases gives
the exact smallest maximum. At the preceding threshold
a column of the inverse basis annihilates all admitted
rows. A second pass used 70 sign restrictions formed
by polynomial reduction, excluding all 74,026 possible
vectors off the specified hyperplanes.

For both signs, the 64 signed \(v\) values all
admitted determinant-one minimizers. The following
uniform integer optima apply on the tested grid only.

| \(v\) | Minimum \(F\) |
|---|---:|
| \(-m\le-3\) | \(2m+5\) |
| −1 | 8 |
| 1 | 7 |
| 3 | 11 |
| 5 | 17 |
| \(m\ge7\) | \(2m+8\) |

For instance at negative \(v\le-5\) replace
\(A_2\) with \(A_0+A_2+tA_3\) to reduce the
native \(3|v|+5\) bound to \(2|v|+5\).
The ordinary shear in the comparison replaces only
\(A_2\) by \(A_2+tA_3\).

## Sharp shifted intervals when \(v=1\)

Use the order \(0,3,2,1\). The four residuals in
the follow-up above have exact uniform costs
\(5,21/4,21/4,50/9\). The last dyadic alternative
costs \(45/8\). For a known center \(h/d\) take
the representative of the original integral row
modulo \(2Q\) nearest to \(h/d\). The parity and
residue determine this class for odd \(Q\).
Compare integers after multiplication by \(d\).
Strictly less than \(Q\) residual magnitude gives
uniqueness. The simple scheme with \(D=A_2-tA_3\)
has costs \(5,6,6,6\).

The agent found a matching lower certificate.
At \(t=1\) three sign pairs give outputs

| Carry | First signs | Second signs | Four outputs |
|---:|---|---|---|
| 0 | ++−− | −−++ | \(3,7,5,1\) |
| 1 | −+−− | ++−+ | \(-1,3,-4,2\) |
| 1 | −−+− | +−−+ | \(-3,5,-4,-2\) |

Their convex combination with weights \((8,3,7)/18\)
is \((0,50/9,0,0)\). In any fixed triangular scheme
using integer residue rows and real linear recentering
by earlier recovered rows, consider the first row
with a nonzero \(A_1\) coefficient. That coefficient
remains a nonzero integer. Its residual must therefore
reach at least \(50/9\) in the uniform pair model.
The same argument applies to the other sign by
conjugation. This proves sharpness in this model.

For \(m=|v|\ge5\), normalize that first residual to
have \(A_1\) coefficient one. Denote the remaining
coefficients by \(a,c,d\) in order.
Coupling signs along the permutation \((1,0,3,2)\)
gives \(K\ge2|s_1|+2|d|\) at carry zero and
\(K\ge2|a|+2|s_6|\) at carry one. At carry one
the permutation \((0,3,2,1)\) gives
\(K\ge|s_1|+3|d|\).
Thus \(m\le K/2+|c|\) and \(m|c|\le5K/6\).
The resulting \(K\ge6m^2/(3m+5)\ge7.5\) rules
out the 6M uniform ceiling at all these magnitudes.
The only admissible irreducible case below five
on the base-three and base-six panel is \(v=1\).

## Supply and limits

The [replay](prime_norm_window_wheel_quarticrows.py)
counts each allowed parity of \(a\), striking
every prime through 251 by direct periods. The
four columns in the middle give surviving counts
for the triangle bound, native sign bound, ordinary
shear and optimal fixed integer rows, respectively.
The last two columns use the favorable TF17 model
of the protocol at the best integer cap, with
\(17e^\gamma/332192808\) assigned even to the
earlier survivors. The .50 count is 7,648,772.
The hypothetical price uses one T4, one M4 thread,
one second per handoff, the original 128-bit
spectral scaling and 332,192,807 squares per path
including one replay and 75 reserve days. All
other costs are granted free in this screen.

| Units | Eligible at optimum | Triangle | Native | Shear | Optimal | Score | Floor years |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 96 | 0 | 0 | 0 | 0 | 0 | 0 | 499,609 |
| 97 | 791,067 | 267,029 | 329,403 | 179,692 | 329,403 | .02758 | 504,813 |
| 98 | 4,002,982 | 1,105,063 | 1,238,077 | 1,358,414 | 1,582,757 | .13234 | 510,018 |
| 99 | 13,004,666 | 3,209,469 | 3,333,901 | 4,405,373 | 4,524,625 | .33594 | 515,222 |
| 100 | 32,979,024 | 7,321,899 | 7,466,945 | 10,620,702 | 10,714,295 | .62140 | 520,426 |
| 101 | 60,908,350 | 15,013,568 | 15,135,408 | 19,128,349 | 19,202,593 | .82427 | 525,630 |

At 96 units the simple, dyadic and sharp shifted
schemes for \(v=1\) supply 57,808, 96,608 and
104,376 survivors respectively. Even the sharp
version gives only .007466 under the favorable model.
At 100 units the optimal fixed integer scheme
passes the initial supply threshold where the native
sign scheme falls short. The two passing widths
need actual field pairs and the full later sieve.
No production timing or prime gain follows from
the extra supply. The [leading direct estimate](prime_norm_window_queueprice.md)
remains near 138,000 years at .50.

### Reproduction

There were 29 trial primes among 124 toy labels
and all 248 Euler powers agreed. All 864 digit
squares matched across 3,024 tiles. Both incorrect
controls failed in all 864. Another 16 complete
two-scan powers agreed at 1,296 intermediate steps
including 16 signed divisions and 32 multiplications.
Those 16 endpoints were all negative. The shifted
lift checks covered 3,072 rows of four outputs.
Centering every coordinate at zero missed 24 values
per method. Direct polynomial multiplication verified
both separating vectors for the sharp certificate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticrows.py
~~~

Three full runs and one targeted replay took 2.83
CPU and 3.22 wall seconds on one low-priority M4
thread, peak RSS 49,709,056 bytes. The agent also
used a small linear program for the interval choices,
about .7 seconds observed tool wall time, with
uninstrumented CPU and RSS. The final certificates
use integer arithmetic. No GPU, cloud or target powers.
