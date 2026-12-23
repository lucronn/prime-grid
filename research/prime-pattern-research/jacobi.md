# A sum-of-squares certificate for Proth numbers

## Protocol · 2026-12-16

Use \(D=2^m,\ d=D/2,\ N=kD+1\) with \(d\le k<D\) and \(k\) odd,
\(m\ge4\). At \(m=166096404\) this is exactly the plus-sign
[binary target population](digit_sieve.md). Test the following
proposed equivalence in \(\mathbb Z[X]/(X^d+1)\).

\[
 N\text{ is prime}\quad\Longleftrightarrow\quad
 F(X)F(X^{-1})=N,\qquad
 \gcd\left(N,\sum_{i=0}^{d-1}(-1)^i f_i^2\right)=1
\]

for some integral \(F=\sum_i f_iX^i\). The constant coefficient
of the product gives \(\sum_i f_i^2=N\). A short description
allowing fast verification might replace hundreds of millions of
modular squarings. Charge both obtaining and checking the witness.

For existence on primes try the Jacobi sum of a character of order
\(D\) and the quadratic character. Predict exactly \(d/2\) initial
zeros and \(d/2\) subsequent nonzeros among the odd powers of the
oriented root modulo \(N\). Test whether this forces more than
\(d/2\) nonzero coefficients and exponential matrix rank on a split
of the index bits into low and high halves. Retire the explicit
sparse and ordinary binary tensor representations if storing their
indices or state alone exceeds the one-year budget. An unrelated
certificate could have a different zero set.

At each \(m=5,\ldots,10\), take the smallest and largest eligible
prime by exact trial division, the least primitive root, and compare
the character construction to direct integer negacyclic products,
modular evaluation, support and rank. Check the order argument at
every factor up to the square root on all composites in the same
intervals. Seek a composite passing the product equation alone.
Test the smaller multiplier \(k=d/2-1\) when \(d-1=31,127\) is prime
by constructing the same character sum over the quadratic extension
of that field. This is an attempted counterexample outside the
interval. Reject the corresponding claim on any in-scope failure.
Require a second proof review and a separate check of the finite
algebra. Preserve the earlier degree-eight and binary holdouts.

### Refinement after the first checks

All twelve Jacobi witnesses had full rank at the balanced cut. The
ordinary half-zero argument uses a specific spectral orientation.
The independent review extended the support argument to other
two-character sums by counting changes of the addition carry along
an arithmetic progression. Test a broader obstruction with two
separate inputs. First, how many spectral entries must change under
the sign automorphism for **any** integral certificate? Second, if
the zero pattern is a Boolean function of carries using at most one
million distinct modular slopes, can any low-to-high binary tensor
representation keep all ranks below \(2^{67}\)? This budget grants
one year of 320 GB/s traffic at one bit per state.

Use the Frobenius at 3 and the norm of an auxiliary algebraic
integer to force many changed entries. Apply simultaneous rational
approximation to choose the step and the coefficient split. Check
all nondegenerate second characters against a fixed primitive first
character at the smallest selected prime for \(m=5,6,7\). Compare
direct character sums, the carry formula, sign changes, the gcd,
the norm divisibility at 3 and at the prime, and the determinant
inequality at each nontrivial power-of-two split. Preserve degenerate
cases and distinguish certificate necessity from sufficient conditions
for particular descriptions.

## Deterministic equivalence

Write \(F^*(X)=F(X^{-1})\) and \(\tau F(X)=F(-X)\). The scalar
\(T=\sum_i(-1)^if_i^2\) is the constant coefficient of \(F^*\tau F\).
Both operations are automorphisms of the ring.

**Sufficiency.** If \(q\mid N\) is prime and some \(q^a\equiv1+d\bmod D\),
then \(\tau F\equiv F^{q^a}\bmod q\) by Frobenius. It follows that
\(F^*\tau F\equiv0\bmod q\), contradicting the gcd. Every odd
residue of order at least four modulo \(D\) generates \(1+d\).
Indeed its half-order power is a nonidentity square of order two,
and \(1+d\) is the only such square among the three involutions
\(-1,d-1,d+1\), since an odd square is 1 modulo 8. The residue
\(1+d\) itself is also excluded.

Any prime divisor below \(D\) must therefore equal \(d-1\) or
\(D-1\). The latter would divide the even \(k+1\le D\), impossible.
The former would divide \(2k+1\in(2d,4d)\). The only possible odd
multiple for \(d\ge8\) is \(3(d-1)\), which is 1 modulo 4 while
\(2k+1\) is 3. Since \(N<D^2\), this proves primality. In fact the
sufficiency argument needs only \(FF^*=0\bmod N\) in the same ring.

**Existence.** Let \(p=N\) be prime, let \(g\) generate
\(\mathbb F_p^*\), and let \(\eta\) be its quadratic character
extended by zero. Form

\[
 F(X)=\sum_{j=0}^{p-2}\eta(1-g^j)X^j\bmod (X^d+1).
\]

At each complex root \(\zeta\) of \(X^d+1\), this is the Jacobi
sum with \(\chi(g)=\zeta\). Its squared modulus is \(p\).
Indeed write the two nonzero field variables in the expansion as
\(ty,y\). For \(t=1\) the inner sum is \(p-2\). For \(t\ne0,1\),
\(\sum_{y\ne0}\eta((1-ty)(1-y))=-\eta(t)-1\), by the bijection
\(y\mapsto(1-ty)/(1-y)\) away from its pole and omission of 0.
Summing against \(\chi(t)\) gives \(p\) because both \(\chi\)
and \(\chi\eta\) are nontrivial. Equality at all \(d\) roots proves
\(FF^*=p\) in the ring.

Put \(\omega=g^k\bmod p\). For odd \(1\le j<D\),

\[
 F(\omega^j)\equiv\sum_{u\ne0} u^{kj}(1-u)^{kd}\pmod p .
\]

Only an exponent divisible by \(p-1=kD\) survives the binomial
expansion. For \(j<d\) there is none. For \(j>d\) exactly one
survives, with nonzero binomial coefficient since \(kd<p\).
Thus there are \(d/2\) consecutive zeros on the grid of odd powers,
then \(d/2\) nonzeros. A polynomial with \(s\le d/2\) nonzero terms
cannot have these first \(s\) zeros. The corresponding Vandermonde
matrix has distinct nodes \(\omega^{2i}\) for the retained indices
\(i\). Therefore **more than half the coefficients are nonzero**.
Both parities occur, implying \(|T|<p\). Since \(T\) is odd,
\(\gcd(T,p)=1\). This construction proves existence. It uses a field
generator and a sum of exponential length.

## Why the standard binary tensor is also too big

Write \(d=ab\), with \(a\ge2\) the number of low-index settings.
If the matrix \(f_{i+aj}\) has rank \(r\) modulo \(p\), then

\[
 F(X)=\sum_{\ell=1}^r A_\ell(X)B_\ell(X^a),\qquad \deg A_\ell<a ,
\]

with independent \(A_\ell\). Let \(\rho\) have order \(a\) in
\(\mathbb F_p^*\). The determinant
\(H(X)=\det[A_\ell(X\rho^u)]_{0\le u<r,\,1\le\ell\le r}\)
is nonzero. Choose a basis with distinct leading degrees. The
top coefficient is a nonzero Vandermonde determinant times the
leading coefficients. In any term of the multilinear expansion the
selected degrees must be distinct or the determinant vanishes.
The gap between the highest and lowest possible total degree is
at most \(r(a-r)\). Hence there are at most this many nonzero roots.

At any start of \(r\) consecutive zeros on a \(\rho\)-orbit that
also has a nonzero value, the vector of \(B_\ell(X^a)\) is nonzero
and lies in the kernel. Take \(\rho=\omega^{2b}\) for the above sum.
Each of the \(b\) orbits has exactly \(a/2\) initial zeros. Thus

\[
 b(a/2-r+1)\le r(a-r).
\]

At the target \(a=2^{83048201},\ b=2a\) this gives
\(r>(3-\sqrt5)a/2>2^{83048199}\). A nonzero minor modulo \(p\)
also gives a nonzero minor over the rationals, reals and complex
numbers. It bounds the width of any exact tensor train reading the
index bits in ordinary order, since splitting its matrix product
at that cut factors the displayed coefficient matrix. The direct
sum has support exceeding \(2^{166096402}\). Even one bit per
explicit term or state exceeds a year at 320 GB/s, below \(2^{67}\)
bits. An implicit formula can have a very different cost.

## Controls and scope

The full six small intervals have 79 primes and 425 composites.
Every one of the 789 small prime-factor incidences generated the
required involution. A second check also covered composite divisors,
1,352 incidences in all. The twelve selected primes gave the exact
predicted zero sets, both product and gcd tests and full smaller-side
ranks at all 78 splits checked. The second implementation reconstructed
the polynomials from binomial values by inverse interpolation and
checked the products by balanced integer substitution.

* At \(N=545=5\cdot109,\ m=5\), \(F=4+23X^8\) has \(FF^*=545\)
  but \(T=545\). The gcd condition is essential.
* At \(k=d/2-1\) the equation gives \(N=(d-1)^2\). Over quadratic
  fields of sizes 961 and 16,129 the Jacobi construction gave
  \(T=-191\) and \(1281\) respectively. Both pass the product
  **and** gcd tests. These are genuine counterexamples to extending
  the equivalence without controlling the exceptional factors.

Run [python3 -B jacobi.py](jacobi.py) and
[python3 -B jacobi_check.py](jacobi_check.py). The Apple M4 runs
used 0.46 and 0.29 s wall, 0.42 and 0.24 s CPU and 43.0 and 15.6 MiB
peak RSS with Python 3.14.6 and NumPy 2.5.1. The latter run includes
the two-character orbit tests described in the [extension](jacobi_carries.md).
All controls use small exact labels before sieving. The target
calculation is algebraic and needs no labels.

The plus-sign pool has \(2^{m-2}\) candidates and over \(2^{m-9}\)
survivors using just the [uniform mask survival bound](mirror.md).
The same conditional 84-bit comparison gives 1,539,058 ordinary
tests or 110,020 T4-years with one replay, before search overhead.
The new equivalence does not reduce this projection. The character
construction alone is already too expensive for one proof. Other
integral witnesses, modular products and different representations
need separate bounds.
