# Quadratic spin and a second word reversal

At the [adjacent endpoint](../folded-ternary/proof.md) write
\(M=2^p-1=w^2+6y^2\), with \(p\ge5\) odd and \(w,y>0\).
Both coordinates are odd. The Jacobi symbol gives the exact integer weight
\[
 \left(\frac M y\right)=\left(\frac{w^2}y\right)
 =[\gcd(w,y)=1]=[\gcd(y,D_2)=1],\qquad
 D_2=\prod_{\ell^2\mid M,\ \ell\ \mathrm{prime}}\ell .
\]
Indeed \(\ell\mid y,M\) implies \(\ell\mid w\), hence \(\ell^2\mid M\).
Thus only repeated prime factors can affect primitivity here. For a prime
exponent \(p\) each such \(\ell\) has \(\operatorname{ord}_\ell(2)=p\)
and \(2^{\ell-1}=1\bmod \ell^2\), by \(p\mid\ell-1\). Computing \(D_2\)
at scale remains open.

## Exact rank of a periodic filter

For odd squarefree \(D\), the binary sequence \(a_j=[\gcd(2j+1,D)=1]\)
has shortest monic linear recurrence \(\Phi_D\) modulo two, degree
\(\varphi(D)\). Over the algebraic closure, the shift on a period
of length \(D\) splits into distinct eigenvalues. In each prime CRT
component exactly one position is excluded. The Fourier coefficient
at the trivial character vanishes because \(\ell-1\) is even. Every
nontrivial coefficient is a root of unity, since the full character
sum vanishes and one term is omitted. Taking the product, the surviving
characters have order exactly \(D\), proving the recurrence claim.
This includes \(D=1\), the constant sequence.

For the unrestricted Jacobi symbol reduced modulo two use
\(D=\operatorname{rad}(M)\). On the representation points the smaller
choice \(D_2\) suffices. The rank concerns a full period of that filter.
It gives no lower bound on computing the weighted sum only.

A fixed coordinate modulus \(L\) cannot enforce primitive parity for
all \(n\equiv7\bmod24\). Start with \(n=7\), with single positive
pair \((1,1)\). Choose a prime \(\ell\equiv23\bmod24\) coprime to
\(7L\), by Dirichlet, and \(e>0\) with \(\ell^e\equiv1\bmod L\).
The symbol \((-6/\ell)=-1\), so every pair for \(7\ell^{2e}\) is
divisible by \(\ell\) in both coordinates. Repeating gives exactly
the original pair scaled by \(\ell^e\). All coordinate residues agree
and primitive parity changes. This comparison uses general inputs in
the progression, without asserting a square factor for any Mersenne number.

## Why the same reversal cannot target the adjacent pole

Use \(Q,R,A_s,v_0\) of the [ternary path](../folded-ternary/proof.md),
where \(Q=\operatorname{diag}(1,3,1)\) and \(v_0=(0,1,1)^t\).
For \(t=x\pm z\) the desired covector is \(e=(1,0,\pm1)^t\).
A bilinear reversal extracting \(t\) at the boundary requires
\(Bv_0\) proportional to \(e\). Write
\(W(s)=A_{s_k}\cdots A_{s_1}\), and let \(\sim\) denote equality
up to a nonzero scalar, a unit over a finite ring. Suppose
\[
 B W(s)\sim W(\operatorname{rev}\pi(s))^t B
\]
for all words of length \(k\), with \(B\) invertible. Since
\(R W(s)=W(\operatorname{rev}s)^tR\), the matrix \(C=R^{-1}B\)
satisfies \(C W(s) C^{-1}\sim W(\pi(s))\).

**Position-dependent sign changes.** Let \(\pi(s)_i=\epsilon_i s_i\)
for fixed signs. For every \(k\ge2\), over the rationals or modulo
any modulus greater than one coprime to six, this cannot give the
required covector.

Indeed, changing just the first sign gives the quotient
\(W(s)^{-1}W(s')=\operatorname{diag}(1,-1,1)\), a reflection with
normal \(e_2=(0,1,0)^t\). Changing just the second sign gives its
conjugate by \(A_{s_1}\), with normal proportional to
\(A_{s_1}^{-1}e_2=(3,s_1,0)^t/4\). Orthogonality uses \(Q\).
Each quotient has trace one, so projective conjugacy of quotients
is exact. Hence \(C\) preserves the negative eigenspace of the first
reflection, the line of \(e_2\). It also preserves the common positive
eigenspace of the two reflections, the line of \(e_3\), since both
values of \(s_1\) give that same intersection. It follows that
\(Bv_0=RCv_0\) has first coordinate zero.

**Arbitrary permutation of blocks over the rationals.** For \(k\ge3\)
even an arbitrary permutation \(\pi\) of all length-\(k\) words
cannot give the required covector. Determinants of words have equal
absolute values, so the rational projective factors are signs.
Every \(W\) scales both \(Q\) and \(C^t Q C\) by \(4^k\). Therefore
\(Q^{-1}C^t Q C\) commutes with all words and their quotients.
The first three single-sign changes with preceding signs positive
give reflections with normals
\[
 (0,1,0)^t,\quad(3,1,0)^t,\quad(3,1,6)^t.
\]
Each line is invariant. These vectors form a basis and the first
has nonzero \(Q\)-inner product with each other one. Commuting with
the first reflection therefore forces all three eigenvalues equal.
Thus \(C\) is a similitude of \(Q\), and so is \(Q^{-1}B\) since
\(Q^{-1}R\) scales \(Q\) by four. The multiplier of a rational
ternary similitude is a rational square by taking determinants.
But \(Q(v_0)=4\) and \(Q(Q^{-1}e)=2\), in different square classes.
This excludes that boundary identification. A nonlinear pairing or
an identity valid only after summing lies outside these hypotheses.

## Checks

The [checker](check.py) verifies 3,501 representations across 2,731
inputs, including 306 imprimitive pairs. It checks four scaled examples,
computes binary cyclic ranks for 209 odd squarefree periods through 511
and tests 440 reflection quotients by direct matrix multiplication.
[Results](result.json)

    rtk proxy nice -n 19 python3 -B check.py
