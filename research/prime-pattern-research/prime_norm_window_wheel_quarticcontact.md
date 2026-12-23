# Contact via the modular equation at three

## Protocol · December 20, 2026

The [first column exclusion](prime_norm_window_wheel_quarticprimecolumns.md)
bounds how many initial coefficients an algebraic formula
can get right. Its numerical bound grows exponentially
in the theta degree, and the fifth column disappears on
the actual shallow sieve. Try to resolve both weaknesses.

* Test the prime-researcher agent's multiplicity estimate
  for \(t=\Delta(q^b)\), \(\Delta\) the odd-square series
  over \(\overline{\mathbf F}_2\). For a nonzero
  polynomial \(P(X,Y)\) of bidegree bounded by \(D,S\),
  predict order at most \(16DS+D+bS\) at \(q,t\).
  Check the equation \(t t_3=(t+t_3)^4\) directly
  through 262,144 at scales 1, 25 and 289. At these
  scales check all polynomial spaces through bidegree
  (16,16) by binary elimination. Use the actual
  maximum vanishing order in each full space, not
  random equations. Test the pure-coordinate bounds.
  Require an argument against a shared mixed factor
  after tripling the variable.
* Apply the result to the unsieved primitive parity
  series on one modulo eight, retaining the exact
  fifth-column construction and degree bounds. Require
  simultaneous degrees at least \(2^{16609638}\)
  excluded through a prefix ending before \(10^{99999999}\).
  Treat this as a bound on the size of a degree box,
  with no implication for individual coefficient costs.
* Next choose the first prime \(p=17\bmod24\) above
  \(2^{18}\). In the primitive series keep inputs
  surviving trial primes through \(2^{18}\) with
  \((3/N)=-1\). Test the projected column at \(p\)
  and at \(q^{p^2}\). Require a finite exclusion
  even for degree bounds \(D,S,e\le2^{290}\), using
  just the degrees of modular equations and a common
  field of degree at most \((p+1)^{2p+2}\). Check
  the analogous projected identities with trial limits
  8, 32 and 64 through 262,144. Confirm removal of
  even powers and exhibit why deleting all higher
  powers invalidates the proof.
* Verify the big inequalities with exact small integers
  or directed bounds, using no physical-length polynomial,
  primality power or sieve. Use one low-priority CPU
  thread. Compare to the latest paired rotation price
  with no GPU, cloud or new target test.

### Extension fixed before the replay

For the same screened prime-only series, try
\(\Pi_p F+q^p\) with \(D<p\). Its nonvanishing
should follow from the pole at infinity of \(q\) over
the algebraic theta field. Use only the \(p\) twists
and \(t=\Delta(q^p)\). Target simultaneous theta and
equation degrees \(2^{600}\), including deletion of
all higher powers. Check this separately from the
proper-power recurrence. Also price the sharper
\(p^2\)-torsion degree argument on the odd column
against the elementary modular-polynomial bound.

## A linear bound in the size of the coefficient rectangle

Let \(k=\overline{\mathbf F}_2,\ b\ge1\) and \(t=\Delta(q^b)\).
For every nonzero \(P\in k[X,Y]\) of bidegrees bounded by
\(D,S\), respectively, the prime-researcher argument gives
\[
 \boxed{\operatorname{ord}_q P(q,t)\le16DS+D+bS.}
\]
This replaces the exponential dependence on \(S\) in the
[earlier estimate](prime_norm_window_wheel_quarticprimecolumns.md).
The space has dimension \((D+1)(S+1)\), so cancellation of
at least \((D+1)(S+1)-1\) initial coefficients is possible
by linear algebra. The pure \(Y\) case needs the scale \(b\).

### Proof

The modular equation at three is
\(\Phi(Y,Z)=YZ+(Y+Z)^4=0\) at \(Y=t(q), Z=t(q^3)\).
One elementary proof uses the product of odd-square sums.
For positive odd \(x,y\) choose the sign of \(y\) so that
\(x=y\bmod4\). Put \(u=(x+3y)/4,\ v=(x-y)/4\).
Then \(u,v\) have opposite parity and
\(x^2+3y^2=4(u^2+3v^2)\). Conversely such pairs modulo
simultaneous sign recover the original positive pair by
taking absolute values of \(u+3v,u-v\). Nonzero coordinates
pair under a single sign change, leaving just the two
odd axes. This proves the identity at every scale.

Take a mixed irreducible \(P\) and set
\[
 R(X,Y)=\operatorname{Res}_Z(\Phi(Y,Z),P(X^3,Z)).
\]
Its bidegrees are at most \(12D,4S\), by the degrees
of the two lists in the resultant. By Bézout evaluated
at \(Z=t(q^3)\), its order at \(q,t\) is at least three
times that of \(P(q,t)\).

The factors \(P\) and \(R\) are coprime. Otherwise, in
the function field of \(P(X,T)=0\) with a finite extension,
there is \(Z\) satisfying \(\Phi(T,Z)=P(X^3,Z)=0\).
Indeed \(\Phi\) is monic in \(Z\) and the leading
coefficient of the other equation depends only on the
transcendental \(X\). Both \(T\) and \(Z\) are nonconstant.
The two pairs \((X,T)\) and \((X^3,Z)\) give isomorphic
copies of the same plane function field by irreducibility.
Their ratios of pole degrees are equal in a common
overfield, since field extension scales both heights by
the same degree. Thus \(h(Z)=3h(T)\). Yet at a pole
where their valuations differ, the fourth power of the
sum strictly dominates the product. Hence their pole
divisors agree, a contradiction.

It follows that \(\operatorname{Res}_Y(P,R)\) is a nonzero
polynomial of degree at most \(16DS\) in \(X\).
Bézout again gives order at least that of \(P(q,t)\).
This proves the mixed bound. Add orders over irreducible
factors, paying \(D\) and \(bS\) for the pure factors.
The sum of products of individual bidegrees is bounded
by the product of their sums. This proof also establishes
the algebraic independence of \(q,t\).

## Consequences for finite formulas

Consider a formal series \(F\) satisfying a nonzero
polynomial relation \(A(q,\Delta(q),F)=0\) of degrees
at most \(D,S,e\), \(e\ge1\). We ask for exact agreement
from exponent zero through a stated cutoff with the
indicated bit series. All cutoffs below are strictly
below the least qualifying integer. These are **impossibility
results for whole prefixes**. Each bound includes every
smaller coordinate degree.

| Desired series on \(N=1\bmod8\) | \(D\) | \(S\) | \(e\) | Cutoff |
| --- | ---: | ---: | ---: | ---: |
| Unsieved primitive parity | \(2^{16609638}\) | \(2^{16609638}\) | \(2^{16609638}\) | \(2^{332192800}\) |
| TF18, Jacobi gate, primitive parity | \(2^{298}\) | \(2^{298}\) | \(2^{298}\) | \(2^{332000000}\) |
| Same with torsion field bound | \(2^{316}\) | \(2^{316}\) | \(2^{316}\) | \(2^{332000000}\) |
| TF18, Jacobi gate, primes only | 262,192 | \(2^{600}\) | \(2^{600}\) | \(2^{332000000}\) |

The Jacobi gate here requires \((3/N)=-1\). These
sequences are zero outside the indicated conditions.
They model the arithmetic screen and its ordinary
first witness on a larger set of integers. No claim of
agreement on the other coefficients is imposed on a
reader designed just for the 633 quartic rows.

### Unsieved

At the fifth column use the
[ten substitutions and norm](prime_norm_window_wheel_quarticprimecolumns.md).
A nonzero error at order greater than the cutoff forces
a nonzero coefficient polynomial at \(q,\Delta(q^{25})\)
vanishing to at least that order. The earlier bounds are
\(r\le1500e^9(130D+25e),\ s\le15000Se^9\)
for its two degrees. Here \(r<2^{166096398}\),
\(s<2^{166096394}\), so
\(16rs+r+25s<2^{332192797}\). This gives the first
exclusion. The numerical cutoff uses
\(99999999\log_2(10)>332192800\), checked with rational
upper and lower sums for the logarithms.

### Keeping one column after trial primes and a witness

The first prime \(p=17\bmod24\) above \(2^{18}\) is
262,193. Write \(\Pi_p\) for projection to exponents
divisible by \(p\), using the sum over all \(p\)-th
root twists in characteristic two. The primitive series
has only split prime powers. The whole \(p\) column
survives the shallow sieve, then exactly the odd powers
survive the Jacobi gate since \((3/p)=-1\).
Consequently
\[
 E=(\Pi_p F)(q)+(\Pi_p F)(q^{p^2})+q^p
\]
would vanish through the required cutoff. It cannot
vanish identically, since that would make the projected
series equal to the infinite odd-power column up to a
constant, contradicting the
[infinite-column theorem](prime_norm_window_wheel_quarticprimecolumns.md).
This also works with any other screen retaining this
column and excluding all non-powers divisible by \(p\).

Use \(t=\Delta(q^{p^2})\). The \(p\) twisted inputs at
\(q\) are neighbors of \(\Delta(q^p)\) and the \(p\)
twisted inputs at \(q^{p^2}\) are neighbors of
\(\Delta(q^{p^3})\). Both intermediate vertices are
neighbors of \(t\), via the degree-\(p+1\) modular
polynomial on reciprocal invariants. Adjoining these
vertices one at a time gives a common field of degree
\(d\le(p+1)^{2p+2}\) over \(k(t)\). Along an edge the
height ratio is bounded by \(p+1\). Indeed, in the field
generated by that pair the degrees over either single
vertex field are between one and \(p+1\). Hence each
input has pole degree at most \(d(p+1)^2\).

Alternatively, the cyclic subgroups and all their
two-step quotients are defined over the field of the
\(p^2\)-torsion of the curve with generic invariant
\(1/t\). A returning path is already rational. Thus
\(d\le |{\rm GL}_2(\mathbf Z/p^2)|<p^8\) also suffices.
This uses just the action on the étale torsion and
the modular polynomial description of the neighbors.

As before, form the product of
\(Y+Q^p+\sum_i\alpha_i\) over tuples of the \(2p\)
input roots with multiplicities, clearing each leading
coefficient to power \(e^{2p-1}\). The free \(Q\) degrees
of the inputs are at most \(D\) and \(p^2D\) in the two
blocks. Norm to \(k(t)\), clear common denominators and
remove common \(Y\) powers. The nonzero constant coefficient
must vanish through the prescribed cutoff. Its bidegrees
satisfy
\[
 r\le d e^{2p-1}\big[p(1+p^2)D+p e\big],
 \qquad s\le 2p\,d(p+1)^2 S e^{2p-1}.
\]
The \(s\) estimate sums common pole allowances over all
places, including infinity. The contact bound now gives
a contradiction at \(b=p^2\).

### Deleting all proper powers

For primes only the desired column equals \(q^p\).
The earlier recurrence fails already at \(p^3\). Use
\(E=(\Pi_p F)(q)+q^p\) instead. At a single valuation
with \(v(q)=-1\) trivial on the algebraic theta field,
all twists have pole order at most \(D\) by the
[leading-term argument](prime_norm_window_wheel_quarticprimecolumns.md).
Thus \(D<p\) forces \(E\ne0\). Use \(t=\Delta(q^p)\).
The \(p\) inputs are immediate neighbors, so the
corresponding degree bounds are
\[
 d\le(p+1)^p,\qquad r\le d e^{p-1}p(D+e),
 \qquad s\le p\,d(p+1) S e^{p-1}.
\]
In this case use \(b=p\) in the contact bound.

### Integer checks

The following are upper exponents for powers of two.
The last column bounds \(16rs+r+bs\), with five
extra bits beyond the sum of the two degree exponents.
The elementary field exponents use blocks of 1,024
factors rounded upward.

| Case | Field | \(r\) | \(s\) | Contact |
| --- | ---: | ---: | ---: | ---: |
| Odd column, 290 bits | 9,439,596 | 161,511,591 | 161,511,592 | 323,023,188 |
| Odd column, 298 bits | 9,439,596 | 165,706,679 | 165,706,680 | 331,413,364 |
| Torsion, 316 bits | 152 | 165,706,183 | 165,706,184 | 331,412,372 |
| Prime only, 600 bits in the last two degrees | 4,719,779 | 162,035,599 | 162,035,616 | 324,071,220 |

## Reproduction and cost

The [replay](prime_norm_window_wheel_quarticcontact.py)
verified tripling through 262,144 at scales 1, 25, 289.
Column elimination checked every one of the 867
rectangles of degrees through 16 at these scales.
The three largest boxes had maximum orders 303, 416
and 4,640 against bounds of 4,128, 4,512 and 8,736.
The small mixed boxes of degrees one gave orders
9, 26 and 290. Binary pivots remain independent over
the algebraic closure. A separate agent checked 324
rectangles at scales 1, 9, 25, 49 through degree eight.
Omitting the scale in the pure term failed on 48 boxes.

At trial cutoffs 8, 32 and 64 the direct primitive
counts and sieve agreed. The screened supports had
2,892, 2,890 and 2,888 positions. The projected columns
were \(\{17,4913\}\), \(\{41,68921\}\) and \(\{89\}\)
through 262,144. Only their first terms survived the
prime-only control. All 12 witness checks on powers
of 262,193 agreed with exponent parity.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcontact.py
~~~

The parent run used .10 M4 CPU and .19 wall seconds,
peak 32,079,872 bytes. No new cloud, GPU or target
verdict. Repeated roots and enormous degree bounds
are handled symbolically. No eliminated polynomial of
target size was generated.

The independent [paired rotation confirmation](prime_norm_window_wheel_quarticturn.md)
now gives 269,031.04 projected years at .500091001,
including setup, proof and replay. The two observed
CPU overruns motivate the 303,700.37-year stress case.
No speed credit from these exclusions. Next restrict
the degree-four ordinary parity series to the actual
power-of-two classes and align the signed positions.
