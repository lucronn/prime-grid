# The Mersenne endpoint via four binary-field traces

Let \(r=2h+1\ge9,\ q=2^r,\ p=r+2\). For each integer \(t\equiv1\bmod4\)
with \(|t|<2\sqrt q\), define the bit
\[
 b_t=\frac{\tau(4q-t^2)}2\bmod2.
\]
Here \(\tau\) counts positive divisors. At \(t=1\) this is the
[unrestricted endpoint](../folded-ternary/proof.md). Every prime gives
one. A prime times a square can give one as well. A candidate still
needs a proof of primality. This grouping includes multiples of three
among the traces and uses the signed trace itself.

For a power of two \(D\), form the \(D\) parities
\[
 B_j=\bigoplus_{(1-t)/4\equiv j\bmod D} b_t,\qquad 0\le j<D.
\]
At \(D=2^h\), class zero isolates \(t=1\). The following results
give exact outputs at lower resolution, including a range where the
whole output is predetermined.

* If \(D\le r\), **only class zero is odd**, for every such exponent.
* For \(1\le D-r\le125\), four traces and a matrix of dimension
  \(D-r\) suffice. When \(r\ge D-r\) the result, with the single bit
  at zero toggled, repeats a short table depending only on \(D-r\).
* The Fourier expansion used to prove this has many higher-weight terms.
  At the leading search exponent the expansion at isolating precision
  has more than \(2^{273582254}\) individually relevant terms even
  within a single weight. The calculation here works by combining
  entire weights. Extending that compression to high weights remains open.

## From a divisor count to a field sum

Use the absolute trace over \(\mathbb F_q\) and put
\[
 S=\{x:\operatorname{Tr}(x)=1\},\qquad
 C(a)=\#\{x\in S:a/x\in S\},\qquad C(0)=0.
\]
For \(a\ne0\), inclusion-exclusion gives the binary Kloosterman sum
\[
 K(a)=1+\sum_{x\ne0}(-1)^{\operatorname{Tr}(x+a/x)}=4C(a)-q .
\]
The curve \(y^2+xy=x^3+a^2\) has \(q+K(a)\) points, by dividing by
\(x^2\) for nonzero \(x\) and counting the point at zero and infinity.
Its trace \(t=1-K(a)\) is 1 modulo four. The invariant \(j=1/a^2\)
runs over the ordinary invariants. The two twists for each such
invariant have opposite odd traces, so exactly one occurs here.

We use the ordinary Deuring class-number theorem in its unweighted
isomorphism-class convention. For odd trace \(t\) the number of these
curves of that trace is
\[
 \sum_{d^2\mid N} h(-N/d^2),\qquad N=4q-t^2\equiv7\bmod8,
\]
where \(h\) is the proper ideal class number of the order. There
are no exceptional unit groups at these discriminants. See R. Schoof,
*Nonsingular plane cubic curves over finite fields*, J. Combinatorial
Theory A 46 (1987), 183–211, and the ordinary isogeny class count.
By genus theory an odd negative discriminant has odd class number
exactly when it has one distinct prime factor. Since \(N\) is nonsquare,
the parity vanishes unless just one prime occurs to odd exponent \(e\).
Then \((e+1)/2\) summands are odd. This proves that the parity is \(b_t\),
including repeated factors.

In characteristic two take \(X=1+u\) and
\[
 G_r(u)=\sum_{a\in\mathbb F_q}X^{C(a)} .
\]
Modulo \(u^D\) one has \(X^D=1\). For the stated range \(D\mid q/4\)
and \(C(a)\equiv(1-t)/4\bmod D\) at \(a\ne0\). Thus \(B_j\) is the
coefficient of \(X^j\) in the cyclic class table of \(G_r\), toggled
at zero to remove the artificial \(a=0\) term.

## Exact Fourier costs

For a nonzero field element \(a\), let \(z\) be its Teichmüller lift,
the unique \((q-1)\)-st root of unity reducing to \(a\) in the unramified
2-adic extension. Use \(z=0\) at zero. Write
\[
 1_S(a)=\sum_e I_e z^e,\qquad C(a)=\sum_e c_e z^e,\quad
 c_e=(q-1)I_e^2,\qquad 0\le e<q-1
\]
on the nonzero elements, by multiplicative convolution. The coefficients
are rational 2-adic integers, constant on doubling orbits by Frobenius.
For \(0<e<q-1\), write \(w(e)\) for its binary weight. Then
\[
 v_2(I_e)=w(e)-1,\qquad v_2(c_e)=2w(e)-2.                 \tag{1}
\]
Indeed \(A=\sum_{i<r}z^{2^i}\) reduces to the trace, so
\(A^{2^j}\to1_S(a)\). In the multinomial expansion a term with counts
\(m_i\) has coefficient of valuation \(\sum_i w(m_i)-1\) by Legendre's
formula. Cyclic binary carries can only lower the weight of the exponent.
This proves the lower bound. For the opposite index the weights sum to
\(r\). The intersection \(S\cap aS\) has size \(q/4\) for \(a\ne1\)
by independence of two trace forms, and \(q/2\) at 1. Its Fourier
coefficient gives \((q-1)^2 I_e I_{-e}=q/4\), proving equality.
The constant \(c_0=(q/2)^2/(q-1)\) has valuation \(2r-2\).

Let \(E(v)=\exp(\sum_{j\ge0}v^{2^j}/2^j)\) be the Artin–Hasse
exponential, integral by the Euler product
\(\prod_{n\ {\rm odd}}(1-v^n)^{-\mu(n)/n}\). Use \(X=E(v)\), an
invertible parameter change at \(u=0\). For nonzero \(a\),
\[
 E(v)^{C(a)}=\prod_e E(vz^e)^{c_e}.                       \tag{2}
\]
Taking logarithms proves this because each embedded sum at
\(z^{2^j}\) is the same \(C(a)\). Reduce the integral series modulo two.
At our precision the constant factor can be dropped since it starts
changing at degree \(2^{2r-2}\). Then (2) also works at zero.

An atom from a coefficient with valuation \(b\) contributes a term
of degree \(j2^b\) and exponent \(j2^b e\) in \(a\), by Frobenius.
The exponent can be written with at most \(j w(e)\) powers of two.
After summing over all \(a\), only a positive exponent divisible by
\(q-1\) survives. Its representation needs at least \(r\) powers,
since cyclic carrying terminates at the nonempty all-ones vector.
Hence every such atom in a surviving product adds at least
\(j(2^b-w(e))\) to the minimum degree \(r\). This also applies to
the difference between two doubling-invariant exponent lists by
extracting the correction factors in (2).

The sole way to attain degree \(r\) is the linear term at each of the
\(r\) single-bit indices. Repeating one index would require a carry.
Thus \(G_r\) has **exact order \(r\)**. This proves the first result.

## Four traces suffice through degree \(r+124\)

Use \(A_i=\sum_{j<r}z^{i2^j}\), \(A=A_1\), and let \(e_j\) now denote the
elementary symmetric functions of the \(r\) conjugates of \(z\).
Replace \(C(a)\) by the 2-adic integer
\[
 C^*(a)=55A+60e_2+32A_5+64A_9-16e_3-64e_4.               \tag{3}
\]
The change to the **sum** \(G_r\) has order at least \(r+125\).
The individual values can have less agreement.

* Weight at least five costs at least \(256-5=251\) excess degrees.
* At weights three and four the square of an odd unit is 1 modulo
  eight. By (1), \(c_e=-16\bmod128\) and \(-64\bmod512\) respectively.
  Thus the correction costs at least 125 and 508.
* At weight two, \(I_e\bmod32\) is the cyclic coefficient of \(A^8\)
  because an odd integer raised to the eighth power is 1 modulo 32.
  Consequently \(c_e\bmod128\) is the negative square of that coefficient.
  At cyclic distances 1, 2, 3 and all larger distances the residues are
  respectively **60, 92, 124 and 60**. The last two shifts in the
  weight-two part of (3) give precisely the corrections for distances
  two and three. The remaining error costs at least \(128-2=126\).
* At weight one \(c_e=55\bmod128\), costing at least 127 for the error.

Here are finite checks sufficient for the two smaller weights. Eight
bits reducing to two require exactly six cyclic carries. Partition
the original terms by their two final bits in any valid carry forest.
Each term starts at most six positions behind its final bit.
When a gap between the two final bits exceeds six, changing that
gap while keeping it above six never changes the count. Indeed,
inside that gap only the last six positions can have inputs or carries
to the terminating bit, and no carry can cross the entire gap.
Thus gap lengths can be capped at seven. The checker enumerates the
eight inputs with multiplicities at \(r=9,11,13,15\), covering all
possible pairs of capped distances for odd \(r\ge9\). Pairs with both
distances at least seven give the same count as distances seven and
eight. Each multiset is weighted by its multinomial coefficient.

At \(a=1\), \(C(1)=(2^r+1-s_r)/4\) where \(s_0=2,s_1=-1\) and
\(s_{n+2}=-s_{n+1}-2s_n\) by the Frobenius polynomial of the curve over
\(\mathbb F_2\). The remaining coefficient is determined by
\[
 C(1)\equiv r c_1+60\binom r2+96r-16\binom r3-64\binom r4\bmod128.
\]
The checker verifies \(s_{n+128}=s_n\bmod512\) at \(n=9,10\), hence
for all \(n\ge9\). The displayed expression on the right has period
128 modulo 128 for fixed \(c_1\) by binomial expansion. Checking all
64 odd representatives gives \(c_1=55\), unique since \(r\) is odd.

Newton's identities give \(e_2=\binom A2\),
\(e_3=\binom A3+(A_3-A)/3\) and \(e_4=\binom A4+A(A_3-A)/3\).
Therefore
\[
 C^*=\psi(A)+\lambda(A) A_3+32 A_5+64 A_9,\quad
 \lambda(a)=-(16+64a)/3,\quad
 \psi(a)=(55-\lambda(a))a+60\binom a2-16\binom a3-64\binom a4 .
\]

## A single small matrix for the required coefficients

Put \(g=D-r\) with \(1\le g\le125\). For formal tags \(y_3,y_5,y_9\)
form the sum over the entire field of
\[
 E(v)^A E(y_3 v^{16})^{A_3} E(y_5 v^{32})^{A_5} E(y_9 v^{64})^{A_9}.
\]
Factor each trace as in (2). At one bit position choose respective
degrees \(m,n,l,k\) in the four series. For the total exponent in \(a\)
to survive, the incoming and outgoing carries \(i,j\) satisfy
\[
 m+3n+5l+9k=2j-i .
\]
A surviving nonempty configuration has a unique cycle of positive
carries. The starting carry is the weighted sum of the digits divided
by \(2^r-1\) when positions start at the low bit. Rotating gives
the other carries. The total degree in \(v\) is
\(r+\sum(j-1+13n+27l+55k)\). Thus after dividing by \(v^r\) the
sum modulo \(v^g\) is \(\operatorname{tr}(M^r)\), with \(1\le i,j\le g\),
\[
 M_{ij}=\sum E_m E_n E_l E_k\,v^{j-1+13n+27l+55k} y_3^n y_5^l y_9^k .
\]
Sum over the displayed carry equation with nonnegative degrees.
Here \(E_i=[v^i]E(v)\bmod2\). The implementation uses the rational
recurrence \(i E_i=\sum_{2^j\le i} E_{i-2^j}\) before reduction.

Modulo \(v\) the matrix is an idempotent of rank one. Over the
truncated series ring the simple eigenvalue at 1 lifts to a unit
\(\rho=1+O(v)\) with a rank-one projector \(P\), and the complementary
block is divisible by \(v\). For example, lift the coprime factors
\(X-1,X^{g-1}\) of the characteristic polynomial by Hensel and split
by Bézout. The image of the first projector has a basis from its first
column by reduction modulo \(v\). Thus \(M^b=\rho^b P\) for \(b\ge g\).
If \(r\ge g\), the answer is \(\rho^{-g}\) since \(\rho^D=1\).
The ratio \((M^g)_{11}/(M^{2g})_{11}\) supplies it. For \(r<g\) use
the direct matrix trace.

## Recovering the table and its period

Let \(V(u)\) invert \(E(v)-1\), and \(V_c(u)=V((1+u)^c-1)\).
For a term of tag degrees \(n,l,k\), undo the normalization by
multiplying by \(v^{r-16n-32l-64k}\), then substitute \(v=V(u)\).
The resulting row is a sum of \(X^A\), weighted by the corresponding
three ordinary Artin–Hasse coefficients. Apply linearly the rule
\[
 X^a\mapsto X^{\psi(a)} V_{\lambda(a)}(u)^n V_{32}(u)^l V_{64}(u)^k .
\]
This reconstructs \(X^{C^*}\) by substitution in all four traces.

For precision, the rule increases the order of a row by at least
\(16n+32l+64k\). To see this, a function of a 2-adic integer \(a\)
depending only on \(a\bmod2^j\) is a binary combination of the
functions \(\binom ai\bmod2,\ i<2^j\) by Lucas and triangularity.
Give the bit at position \(i\) weight \(2^i\). Then \(\binom ai\)
has weighted degree \(i\). Vanishing below degree \(b\) in \(u\)
is precisely vanishing of sums against all such functions of degree
below \(b\). The isometry \(\psi\) preserves this filtration because
each output bit depends only on input bits up to its position. It is
an isometry since every term beyond \(55a\) gains at least one bit
on differences, by the binomial formulas.

After removing \(u^{16}\), the coefficient of degree \(L>0\) in
\(V_{\lambda(a)}\) has weighted degree at most \(L/2\). For
\(2^j\le L<2^{j+1}\) and \(j\ge1\), changing \(a\) by \(2^{j-1}\)
first affects order at least \(64\cdot2^{j-1}-16>L\). For \(L=1\)
the coefficient is constant. This proves the asserted degree bound,
which persists under products. In particular truncating before
substitution discards only terms of degree at least \(D\) afterward.

For \(r\ge g\) take \(d\) the smallest power of two at least \(2g\)
and \(r'=d-g\). Both normalized traces are \(\rho^{-g}\). Restoring
the powers adds a factor \(V(u)^{D-d}\equiv u^{D-d}\bmod u^D\)
because \(V=u+O(u^2)\) and \(d\mid D-d\).
This factor commutes with the substitution above at the requested
precision. In the cyclic basis it repeats every residue over its
lifts, since \(u^{D-d}=\sum_{j<D/d}X^{jd}\). The isometry permutes
the lifts. The normalized weight coefficients of degree \(L<2d\)
are constant on these lifts by the \(64d-16\) bound. For \(L\ge2d\)
their weighted degree is at most \(L/2\), so they contribute only
at order at least \(D-d+L/2\ge D\). This proves repetition of the
small table before toggling class zero. The proof uses \(r'\) as a
matrix power, so the procedure also works if \(r'<9\).

## Results and limits

The [projection code](project.py) and [record](project.json) give the
following numbers of odd groups after removing the artificial term.

| \(p\) | \(D\) | \(D-r\) | Table period before toggle | Odd groups | Class zero |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 332268407 | 268435456 | −63832949 | 1 | 1 | odd |
| 337223773 | 268435456 | −68788315 | 1 | 1 | odd |
| 536870717 | 268435456 | −268435259 | 1 | 1 | odd |
| 536870909 | 536870912 | 5 | 8 | 268435455 | even |
| 536870879 | 536870912 | 35 | 64 | 234881023 | even |
| 536870869 | 536870912 | 45 | 64 | 268435457 | odd |
| 536870849 | 536870912 | 65 | 128 | 268435455 | even |
| 536870839 | 536870912 | 75 | 128 | 251658241 | odd |
| 536870819 | 536870912 | 95 | 128 | 285212671 | even |

The first two class-zero results are forced, as is the result for
\(p=536870717\) with known factor \(4294965737\). At \(p=13,D=16\)
class zero is even although \(M_{13}\) is prime. Exact isolation at
\(D=2^h\) gave the correct bits \(0,1,0,1\) for \(p=11,13,15,17\).

The gap between these projections and individual selection is large.
Take \(w=\lfloor(h+1)/2\rfloor\). Each index of weight \(w\) contributes
its first factor at \(v^{4^{w-1}}\). Omitting that one factor programmatically
from (2) changes the coefficient at degree
\(r+4^{w-1}-w<2^h\) at the two target exponents. Its rotated \(w\)
bits must be completed by the unique set of complementary singletons
to achieve that degree. Higher terms or any other nonsingleton cost
strictly more. In this individual-factor argument the factor with its
entire exponent \(c_e\) is omitted, with no need to preserve Frobenius
symmetry of the resulting product. At \(p=337223773\) the number of
these indices alone is
\(\binom{337223771}{84305943}>2^{273582254}\).
This precludes enumerating the factors individually. It leaves open
further cancellations across weights or direct computation of one bit.

The [checker](check.py) compares the trace counts with direct Walsh
transforms on 43,516 nonzero field elements, factors 46,318 small
integers, and checks 1,448 class bits. At large height it checks the
eigenvalue using another starting row, reconstructs the carry action
using the Euler product, and inverts the class basis by binary elimination.
[Recorded checks](check.json)

Run the projection with Python 3 and the checker with Python 3.12 and
python-flint from the parent directory.

    rtk proxy nice -n 19 python3 -B kloosterman/project.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B kloosterman/check.py
