# Signed branch selection by two integer polynomial norms

The [logarithmic search](proth_cm58wraplogtrace.md) has an integer
version if we accept a prime of either sign. Each branch decision is
one integer dot product. The first decision is a comparison of two
positive integers. This removes complex logarithms, field division
and the need to choose floating precision in the decision itself.

The [replay](proth_cm58wraplognorm.py) matched all 13 independent
small comparisons. Its explicit input for the first prize-size split
alone has \(2^{332192805}\) nonzero coefficients. The open problem is
to compute the sign without building that input or the norms.

## Reflect the progression

Let \(M=332192807\), \(Q=2^M\), \(s\ge2\) even. At depth b take
\(L=3\cdot2^b\), \(0<r<L\), \(r=2\bmod3\). Sum the positive
weights \((Q/p^a)^s/a\) over prime powers in either progression
\[
 p^a=1+kQ,\quad k=r\bmod L,\qquad
 p^a=kQ-1,\quad k=-r\bmod L,\qquad k>0.
\]
The union selects the unit residues \(\pm u\), \(u=1+rQ\),
modulo \(LQ\). It kills all odd characters. Let \(\Delta\)
be the mass in the r child minus that in the \(r+L\) child,
both modulo \(2L\).

Write
\[
 d=2^{b+1},\qquad f=Qd,\qquad H=Q/4,\qquad h=f/4=Hd.
\]
Use the even character \(\theta_j\) modulo f sending 5 to
\(\zeta_h^j\), where \(\zeta_h=\exp(2\pi i/h)\). Let
\(\epsilon\) and \(\lambda\) be the nontrivial characters modulo
4 and 3. The characters modulo \(3f\) discriminating between
children take value \(-1\) on \(1+3f/2\). Their even part
consists of \(\theta_j\) inflated to modulus \(3f\) and
\(\theta_j\epsilon\lambda\), for j odd modulo h.
Here \(\epsilon(u)=1\) and \(\lambda(u)=-1\).

Define \(c,t\) by \(3=\pm5^c\bmod f\) and
\(u=5^{Ht}\bmod f\). Only c and t modulo d are needed.
Indeed \(\langle5^H\rangle\) is the subgroup of units 1 modulo
Q, by \(v_2(5^{2^a}-1)=a+2\), and c is odd by reduction
modulo 8. For odd e modulo d put \(y_e=\zeta_d^{-e}\) and
\[
 Z_e^+=\sum_{j=e\bmod d}\log\big[(1-\theta_j(3)3^{-s})L(s,\theta_j)\big],
 \qquad
 Z_e^-=\sum_{j=e\bmod d}\log L(s,\theta_j\epsilon\lambda),
\]
using the absolutely convergent Euler series. Both sums use
\(0\le j<h\). Character orthogonality now gives
\[
 \Delta=\frac{4Q^s}{f}\sum_{e\ {\rm odd}} y_e^t(Z_e^+-Z_e^-)
       =2Q^{s-1}\operatorname{Avg}_{e\ {\rm odd}} y_e^t(Z_e^+-Z_e^-).
\]
In either Z sum, summing over j first leaves only prime powers
congruent to \(\pm1\bmod Q\). For each sign
\[
 |Z_e^\pm|\le W=H\zeta(s)\big[(Q-1)^{-s}+Q^{-s}\big].
\]
At the prize settings \(s=2,30\), \(W<Q^{1-s}\).
Consequently the principal log of the ratio of products is exactly
the difference of Euler logs, with no winding ambiguity.

## Integer polynomials

Let \(D_s\) clear the denominators of the Bernoulli polynomial
\(B_s\). Set
\[
 C_F(\overline\chi)=D_s F^s\sum_{a=1}^F\overline{\chi(a)}B_s(a/F).
\]
For primitive even \(\chi\bmod F\), the Fourier series of \(B_s\)
and \(\tau(\chi)\tau(\overline\chi)=F\) give
\[
 L(s,\chi)=
 \frac{(-1)^{1+s/2}(2\pi)^s\tau(\chi)}
      {2s!\,D_s F^{s+1}}\,C_F(\overline\chi).
\]
Build P and T in \(\mathbf Z[X]/(X^{h/2}+1)\) representing
\(C_f(\overline{\theta_j})\) and
\(C_{3f}(\overline{\theta_j\epsilon\lambda})\) at
\(X=\zeta_h^{-j}\). An odd a contributes \(X^i\) when
\(a=\pm5^i\bmod f\), multiplied by \(\epsilon(a)\lambda(a)\)
in T. The common factor is the scaled Bernoulli value. Grouping
\(a,-a,a+F/2,-a+F/2\) leaves \(0<a<F/4\) with coefficient
\(2D_s F^s[B_s(a/F)-B_s(1/2-a/F)]\). At \(s=2\) this is
\(12F(F/4-a)\).

For a polynomial V let \(N(V)(Y)\) be its relative norm over
\(X^H=Y\), evaluated modulo \(Y^{d/2}+1\).
At \(Y=y_e\), it is the product over \(j=e\bmod d\) of
\(V(\zeta_h^{-j})\). To compute it, write
\(V(X)=E(X^2)+XO(X^2)\) and replace it by \(E(Y)^2-YO(Y)^2\),
halving the modulus degree each time. Stop after \(\log_2 H\)
folds. Set
\[
 A(Y)=3^{H/2}(1-3^{sH}Y^c)N(P)(Y),\qquad B(Y)=N(T)(Y).
\]
Then
\[
 \frac{A(y_e)}{B(y_e)}=\exp(Z_e^+-Z_e^-).
\]

To check the phases, let \(\theta_j(1+f/4)=i^v\), v odd.
Shifting a by \(f/4\) in the Gauss sum multiplies its summand
by \(i^{1+va}\). Grouping these four shifts leaves only
\(a=-v\bmod4\), so
\(\tau(\theta_j\epsilon)=\epsilon(-v)\tau(\theta_j)\).
The Gauss product at coprime conductors f and 3 gives
\[
 \tau(\theta_j\epsilon\lambda)
   =-\theta_j(3)\lambda(f)\epsilon(-v)i\sqrt3\,\tau(\theta_j).
\]
Thus the ratio of the inflated and mixed L-values equals
\[
 i\sqrt3\,\lambda(f)\epsilon(-v)
 (3^s\overline{\theta_j(3)}-1)\frac{P(X)}{T(X)}.
\]
For \(M\ge5\), H is divisible by four. When \(d\ge4\) all
j in a group have the same v modulo 4. For \(d=2\) both signs
occur \(H/2\) times. In both cases their product is one, and
the Euler factors multiply to \(1-3^{sH}y_e^c\) because c is
odd. At the first split \(Y=-1\) and the two norms are positive
integers by conjugate pairing. The exact sign is the sign of
\(3^{H/2}(1+3^{sH})N(P)-N(T)\).

## Remove the division

For any split use the ordinary dot product on coefficient vectors
of length \(d/2\) after reduction modulo \(Y^{d/2}+1\).
The proposed integer score is
\[
 S=\langle Y^t(A-B),B\rangle .
\]
This equals the average of
\(y_e^t(A(y_e)-B(y_e))\overline{B(y_e)}\) over odd e.
The common positive normalization
\[
 K=\left(\frac{2s!D_s(3f)^{s+1/2}}{(2\pi)^s}\right)^{2H}
\]
satisfies \(|B(y_e)|^2=K\exp(2\Re Z_e^-)\). Consequently
\[
 \frac{(A(y_e)-B(y_e))\overline{B(y_e)}}K
   = \exp(Z_e^+ + \overline{Z_e^-})-\exp(2\Re Z_e^-).
\]
Both exponents have modulus at most \(2W\). Truncating each
exponential after the linear term proves
\[
 |2Q^{s-1}S/K-\Delta|\le8Q^{s-1}W^2\exp(2W)<9Q^{1-s}
\]
at the prize settings. Only the sign of S is used. A discrepancy
near zero is covered by the allowed comparison error.

## Conditional guarantee and final proof

Assume there is a prime in the original positive progression
with \(k<3\cdot2^{26}\). The [prior supply estimate](proth_eta.md)
for this hypothesis is heuristic. After b splits with absolute
error at most \(\delta\), following the estimated larger side
retains mass exceeding
\[
 F=(3\cdot2^{26})^{-s}2^{-b}-\delta.
\]
For the two progressions combined, all terms past the two first
candidates have mass at most
\[
 U=\frac{(1+2^{-s}+2^{1-s}/(s-1))(1+(1-2^{-40})^{-s})}
          {(3\cdot2^b)^s},
\]
using \(Q>2^{40}\). Fraction arithmetic checks the following.

| s | Splits | Allowed error | Lower bound on F/U |
|---:|---:|---:|---:|
| 2 | 54 | \(2^{-116}\) | 1.1328 |
| 30 | 27 | \(2^{-860}\) | 3.9085 |

At least one of \(1+rQ,(L-r)Q-1\) is a prime power. The positive
candidate is 2 modulo 3 and the negative candidate is 7 modulo 8,
excluding squares. An odd power with exponent at least three has
base congruent to the corresponding sign modulo Q, since the odd
unit group has power-of-two order. Its cube is at least
\((Q-1)^3\), too large. The two candidates therefore include a
prime. Small positive multipliers 2,5 give divisors 97,7. Small
negative multipliers 1,4 are composite because \(31\mid M\)
and \(167\mid 2^{M+2}-1\). All others exceed \(6Q>10^{100000000}\).

A positive output admits the usual base-three Proth proof.
For a negative output n one can seek an independent Lucas
\(n+1\) certificate. Choose parameters \(P_0,Q_0\) with
\(D=P_0^2-4Q_0\), \(\gcd(2Q_0D,n)=1\). Verify
\(U_{n+1}=0\bmod n\) and \(\gcd(U_{(n+1)/2},n)=1\).
For every prime divisor p of n, the ratio of the two Lucas roots
modulo p then has order divisible by the full power of two in
\(n+1\). Its order divides \(p-(D/p)\), so \(p\ge Q-1>\sqrt n\).
This provides a proof path for either output.

## Small controls and remaining cost

The replay compared all 13 branch contrasts at selected levels
\(b=0,1,2\), exponents 5 and 7, and \(s=2,4,30\), with independent
336-bit interval Dirichlet L-values. Reconstructed log contrasts
agreed within \(2^{-100}\). The integer scores selected the same
side in every case. A separate check compared root norms with
polynomial resultants.

Three splits at each of exponents 5, 7, 9 and 11 gave the same
terminal pairs at both s settings. Direct FLINT primality testing
verified the hits.

| m | Positive candidate | Negative candidate | Verified primes |
|---:|---:|---:|---:|
| 5 | 737 | 31 | 31 |
| 7 | 2945 | 127 | 127 |
| 9 | 8705 | 3583 | 3583 |
| 11 | 40961 | 8191 | both |

Median CPU times over three runs for the 12 decisions together
were 28.803 ms for \(s=2\) and 171.425 ms for \(s=30\).
Testing all 64 small candidates directly took 0.027 and 0.023 ms.
The full replay used 3.365 internal CPU seconds, 3.87 seconds
elapsed and 86,556,672 peak resident bytes.

At the root the \(f/8=H\) odd representatives \(0<a<f/4\)
hit distinct coefficients of P. They represent the odd residues
up to sign modulo \(f/2\). Their weights are nonzero at \(s=2\)
by the formula above. For even \(s\ge4\), \(B_s\) is strictly
monotone on \((0,1/2)\). In its derivative's Fourier sine series
the first term dominates since \(|\sin(nx)|\le n\sin(x)\)
on \(0<x<\pi\) and \(\sum_{n\ge2} n^{2-s}<1\).
Thus even the pure initial vector has \(2^{M-2}\) nonzero
entries in both settings.

At \(s=2\) the Euler bound
\(|L(2,\chi)|\ge\zeta(4)/\zeta(2)=\pi^2/15\)
and the functional equation give
\(B(-1)\ge[(2/5)(3f)^{5/2}]^H\).
Raw denominator bit lengths at \(M=5,7,9,11\) were
146, 744, 3,616 and 17,022. The explicit calculation needs
\(\Omega(M2^M)\) bits for this integer alone. The bound concerns
the unfolded inputs and raw norms. A sign calculation from an
implicit representation remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplognorm.py
~~~
