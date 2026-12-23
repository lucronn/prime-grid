# Three cubic traces and a one-coefficient decision

For the [fixed-sign grid](grid_parallel_pelldiskmiddenserectsign.md)
let \(N=X^2-X+1,\ g=514\). Put
\[
  C(Z)=\sum_{x\bmod N} Z^{x^3},\quad
  U(Z)=\sum_{r=0}^{N-1}Z^r,\quad
  A(Z)=\sum_{j=0}^2 C(Z^{g^j})
           \qquad\bmod Z^N-1 .
\]
At **any unit r**, the coefficient of \(Z^r\) in A is 3 modulo
nine exactly for primes. A second identity reads the sum of three
squared traces over the field of 257 elements. A third uses one
complex cubic exponential sum. All avoid the long candidate power
in their statement. Computing the traces cheaply remains unresolved.

I tested cyclic polynomial arithmetic at 709,542 positions for each
identity on 30 reduced inputs, including 11 primes. All decisions
matched FLINT. A shortcut using translated cubic symbols had a
measurable effect on a small example. On screened composites its
selection advantage under the model below is less than **0.000246**.

[Replay](grid_parallel_pelldiskmiddenserectsigntrace.py) ·
[Earlier multiplicative Jacobi sums](../cubic-jacobi/proof.md)

## Why the same multiplier works everywhere

Every prime divisor p of N is one modulo \(6D\) by the order of B.
Also \(X=0,1\bmod3,\ X=-1\bmod257\), and \(N=3\bmod257\).
In the Eisenstein integers write \(\omega^2+\omega+1=0\) and
\(\pi=1+X\omega\). Its norm is N. Use the associate
\[
        \Pi=-\pi\quad(3\mid X),\qquad
        \Pi=\omega\pi\quad(3\nmid X),
\]
which is minus one modulo three. The cubic symbol \(\rho\)
with denominator \(\Pi\) is the product of the local cubic
characters raised to the multiplicities of the prime divisors.
The local orientation sends \(\omega\) to \(X-1\bmod p\).

Cubic reciprocity gives \(\rho(2)=\Pi\bmod2\), equal to one or
\(\omega\) respectively. At the inert prime \(\ell=257\), the
symbol is \(\Pi^{(\ell^2-1)/3}\bmod\ell\).
As \(X=-1\bmod\ell\) and \((1-\omega)^2=-3\omega\), the value
from \(\pi\) is \(\omega\). Indeed \((\ell^2-1)/6\) is one
modulo three and a multiple of \(\ell-1\). The extra unit in
the second case contributes \(\omega^2\). Thus
\[
                           \rho(g)=\omega .
\]
This calculation also holds for the reduced controls with
\(\ell=5\bmod9,\ X=-1\bmod\ell,\ g=2\ell\), using prime \(\ell\)
and even X. At a prime N this says g is a noncube.

## A single coefficient

At a prime, multiplication by \(1,g,g^2\) gives the three cosets
of the cubes. Each nonzero residue belongs to exactly one, with
three preimages. The zero coefficient is also three, so \(A=3U\).

A grid composite has at least two distinct prime divisors.
The symbol \((257/N)=-1\) excludes squares. An odd prime power
\(p^e\) would give \(v_2(p-1)=v_2(N-1)\), impossible for a proper
divisor by the [single-divisor proof](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality).
If k denotes the number of distinct prime divisors, each local
unit cube has three roots, including at prime powers by simple
lifting. Moreover at most one scaling can contribute by \(\rho(g)\).
Consequently
\[
       [Z^r]A\in\{0,3^k\}\quad (\gcd(r,N)=1),\qquad
       [Z^r]A=3\bmod9\iff N\text{ prime}.
\]
For \(r=1\) the coefficient always equals \(3^k\). Merely finding
one preimage cannot read the multiplicity. A uniform unit has a
nonzero coefficient with probability \(3^{1-k}\), at most one
third for composites. This remains exact conditional on any value
of \(\rho(r)\). The local character exponents form a uniform vector
in \(\mathbf F_3^k\), and the three successful vectors are the
multiples of the vector for g. The aggregate symbol distinguishes
those three vectors and has fibers of size \(3^{k-1}\).

## A quadratic identity in characteristic 257

Even with multiplicities reduced modulo 257 the following is exact
on the grid.
\[
  N\text{ prime}\iff
    \sum_{j=0}^2 C(Z^{g^j})^2=6N+(3N-6)U(Z)
                 \quad\bmod(257,Z^N-1).
\]
On this grid the right side is \(18+3U\). We prove it for the
reduced controls as well when \(N\ne0,1/2\bmod257\).

At a primitive pth root z in the algebraic closure, the values of
\(\sum_x z^{a x^3}\) for unit a modulo p form a triple indexed by
the cubic cosets. Their sum is zero and their sum of squares is
\(6p\). For instance, use a cubic character and its inverse to
write the values as
\[
       u_i=\omega^i G+\omega^{-i}G',\qquad GG'=p.
\]
The Gauss-sum product follows by additive orthogonality since minus
one is a cube. These identities hold in characteristic 257. Thus
at a prime N every nontrivial frequency gives \(6N\), and at one
both sides give \(3N^2\). All roots of \(Z^N-1\) are simple.

Conversely, at every pth root the sum for N is \(N/p\) times the
local sum. The three squares \(u_i^2\) cannot all agree, since
three signed copies of a nonzero number cannot sum to zero here.
Therefore g must be a noncube at every p, or varying the frequency
among the three cosets would give different answers. Comparing
\(6p(N/p)^2=6N\) yields \(N/p=1\bmod257\).
If \(p^2\mid N\), at any primitive \(p^2\)th root the local cubic
sum is p. Grouping x by its residue modulo p cancels the terms
except at zero. This gives \(3(N/p)^2=6N\), excluded by the
hypothesis on N.

For distinct p and q, at a primitive \(pq\)th root the cubic
sum factors into the two local sums times \(N/(pq)\), by CRT.
The two starting cosets can be chosen independently. The three
squared sums therefore require the cyclic correlation of the two
triples of squares to be constant in the relative shift. Both
nonconstant Fourier coefficients of each triple are nonzero.
Indeed raising to the 257th power shifts the triple cyclically
and exchanges the two nonconstant modes since \(257=-1\bmod3\).
A zero in either mode would force both to vanish and the triple
to be constant. The corresponding coefficients of the correlation
are products of nonzero modes, a contradiction.

## A single complex trace

Let \(z=\exp(2\pi i/N)\) and \(L=\Pi+\bar\Pi\), equal to
\(X-2\) if \(3\mid X\) and \(-X-1\) otherwise. Then
\[
                     N\text{ prime}\iff C(z)^3-3NC(z)-NL=0 .
\]
At a prime p the two Gauss sums above have cubes p times the
conjugate cubic Jacobi sums. This follows by grouping pairs of
additive arguments by their sum and using \(GG'=p\).
The Jacobi sum generates the oriented prime above p and is
minus one modulo three by the
[local formula](../cubic-jacobi/proof.md#why-the-ordinary-sum-misses-composites).
Thus at \(p=N\) their sum of cubes is NL. Equivalently at a prime
the polynomial identity is
\[
         C^3-3NC-NL=(N^2-3N-L)U\pmod{Z^N-1}.
\]

For a prime divisor p, \(p\nmid L\) since either substitution
\(X=2,-1\) gives N equal to three. If \(p^e\parallel N\) any
root of the proposed cubic has p-adic valuation \(e/3\), by
comparing the three terms. For the actual local cubic sum at a
primitive \(p^e\)th root the valuations for \(e=3j,3j+1,3j+2\)
are respectively \(2j,2j+1/3,2j+1\). In fact at exponent one the
local prime cubic gives valuation \(1/3\), as its Jacobi trace is
prime to p. At exponent two the sum is p. At higher exponents
summing over the last digit leaves only \(p\mid x\), giving
\(p^2\) times the sum three levels down. All other local sums
are algebraic integers, so any \(e>1\) contradicts \(e/3\).

For squarefree N the product has \(3^k\) distinct conjugates by
independent choices of cubic cosets. Each local orbit has size three
by its valuation and cubic equation. If a product were unchanged
by the choices, each ratio of conjugates would be rational by
independence of the cyclotomic fields of coprime conductors.
Cycling three times makes this rational ratio a cube root of one,
hence one. Thus a squarefree composite cannot satisfy the cubic.

## Testing inexpensive predictions of a coefficient

Let I mean that the unit r has a nonzero coefficient in A. Suppose
a rule sees only \(\rho(r)\) and up to thirteen adaptively chosen
\(\rho(r+h)\), where \(1\le h\le2^{20}\). It may use parameters
of the candidate, its own randomness and previous answers. Write
E for the event that it selects r. For every composite surviving
the full grid sieve through \(2^{40}\), with uniform unit r,
\[
        \Pr(E\cap I)\ \le\ \Pr(E)/3+0.000246 .
\]
This bounds the excess fraction of the whole sample. It allows
selection of rare subsets with a higher conditional hit rate.

If a prime has multiplicity divisible by three, fix all the other
local inputs. At this prime the queries reveal only zeros.
The chance of any zero among all allowed shifts is below
\(2^{20}/(2^{40}-1)\). Ignoring these zeros the decision is
independent of this local phase, and at most one of its three
values gives I since the other primes determine the scaling.

Otherwise fix all local inputs except those at two primes p,q,
and fix the aggregate symbol at r. There are three equally likely
pairs of phases left, of which at most one can give I. For each
phase pair compare the real answers with a simulation using a
fresh uniform cubic symbol per new shift unless one of the fixed
components forces zero. Repeated queries reuse the same answer.
The simulated selection probability is independent of the pair.

For a path with m distinct shifts whose answers are simulated
uniformly, expand its probability by cubic character orthogonality.
At one prime p conditioned on the local phase, the constant mode
for m shifts is at least \(1-3m/(p-1)\), accounting for zeros.
Every nonconstant mode has absolute value at most
\[
           \frac{m\sqrt p+m+1}{p-1}
           \ \le\ \eta=\frac{13\cdot2^{20}+14}{2^{40}-1}.
\]
Indeed expand the condition on the local phase using three powers
of the cubic character. Each resulting polynomial has at most
\(m+1\) distinct roots and a translated root of multiplicity one
or two modulo three. The multiplicative Weil bound gives
\(m\sqrt p\), and excluding zero and any omitted roots costs
at most \(m+1\). The nonzero multiplicities of p,q modulo three
preserve the nonconstant modes at both primes.

Multiplying the two local bounds, the path probability is at least
\(3^{-m}(1-6m/(2^{40}-1))-\eta^2\). This argument fixes the shifts
on each path, so adaptivity is allowed. Summing probability deficits
over at most \(3^{13}\) simulated leaves bounds total variation by
\(78/(2^{40}-1)+3^{13}\eta^2<0.000246\), including unexpected zeros.
For any selection event, the expected value of
\((\mathbf1_I-1/3)\mathbf1_E\) increases by at most that error.

## Measurements and implementation limits

The replay takes the ten auxiliary primes listed in the source,
\(X=(2j+1)\ell-1\le256\) with \(X=0,1\bmod3\), and the modulus
exclusions above. It checks every unit coefficient modulo nine and
both polynomial identities modulo 257. The complex test is checked
through its polynomial reduction on these examples. The exact
complex implication uses the valuation and conjugate argument.

For the independent small control \(N=65281=97\cdot673\),
the replay enumerates all 64,512 units and checks the cube counts
by direct substitution. The rule sees the aggregate phase, then
chooses \(h=1+4j+b\) at step j, with b the previous answer coded
0,1,2 for the powers of \(\omega\) and 3 for zero. Selecting every
transcript with observed hit fraction above one third gives these
in-sample maxima of \(\Pr(E\cap I)-\Pr(E)/3\).

| Shifts | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Excess | 0 | 0.00659 | 0.00942 | 0.01381 | 0.02134 | 0.03230 |

Direct expansion uses N positions. At a grid prime a linear image
over \(\mathbf F_{257}\) that respects cyclic shift needs dimension
at least \(2^{112814208}\) to retain any nonconstant frequency.
Indeed all irreducible factors of \((Z^N-1)/(Z-1)\) have degree
the order of 257 modulo N. Its order contains the full two-part
of \(N-1\) by the [sign theorem](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality).
Smaller shift-compatible images see only the sum of coefficients.
Directly computing a coefficient by another operation remains open.
