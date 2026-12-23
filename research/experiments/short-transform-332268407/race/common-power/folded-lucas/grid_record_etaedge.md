# Quarter strips in the shifted Prime Grid

For the [level-13 probe](grid_record_eta23.md), split the positive odd
square shifts \(x^2\) by \(x\bmod16\) up to sign. The four resulting
bits together use at most **three shared bits** across 316,736 surviving
midpoints. For 156,277 labels all four bits are provably zero. For a
further 49,237 labels all four are equal to the same unknown global bit.
This includes the quarter containing \(x=1\), the desired primality probe.

| Midpoints | All four zero | All four equal \(f(P^2)\) | Up to 2 bits | Up to 3 bits |
|---|---:|---:|---:|---:|
| \((N\mid13)=-1\) | 85,364 | 26,902 | 45,012 | 15,901 |
| Other | 70,913 | 22,335 | 37,011 | 13,298 |
| Total | 156,277 | 49,237 | 82,023 | 29,199 |

Columns classify the number of shared input bits sufficient after using
the local label, before learning anything further about \(P\).
Both half strips, for \(x=\pm1,\pm3\bmod8\) respectively, give exactly
\(f(a^2)f(P^2)\). Splitting into halves therefore adds nothing to the
complete polynomial probes. **Primality eliminations from these
identities are zero.** The scaled pair at the end has the same four
bits and opposite individual primality outcomes.

## Finite Hecke check

Use \(p=110564921,\ P=2^p-1,\ s=111062969,\ N=2^s(aP)^2-1\),
and the series \(B,\Delta,\Delta_{13},t,G,F\) from the linked proof.
Use \(f=G+F\) also for its coefficient function. Work modulo two.
For \(a_i=3^i\bmod16\) up to sign in order \(1,3,7,5\), put
\[
 Y_i=\sum_{x>0,\ x=\pm a_i\bmod16}q^{x^2},\qquad
 V_r=(U^r(BY_i))_{i=0}^3,\qquad U=U_2,\quad
 (\sigma v)_i=v_{i+1\bmod4}.
\]
The four bits sought are the coefficient of \(q^{(aP)^2}\) in \(V_s\).

The entries of \(V=V_{10}\) lift to weight two at level 208 on the
subgroup of \(\Gamma_0(208)\) with \(d=\pm1\bmod16\) and
\((d\mid13)=1\). To see this, lift \(B\) by the odd part of
\(\theta_{2,2,7}/4\), a weight-one form at level 104 with character
\(\chi_{-52}\). Taking the odd part subtracts the dilation by two of
the \(U_2\) transform. The four signs of the positive odd coordinate
pair in \(X^2+13Y^2=2n\) give integrality.
Lift \(Y_i\) by multiplying by \(\sum_{z\in\mathbf Z}q^{z^2}=1\bmod2\).
Decompose into the four even Dirichlet characters \(\chi\bmod16\).
The unary theta transformation law gives the product of the two unary
thetas weight one at level \(4\cdot16^2\), character \(\chi_{-4}\chi\).
Together with \(B\) this gives weight two, level \(2^{10}13\), character
\(\chi_{13}\chi\). For imprimitive characters one can subtract the
even terms of the primitive lift, whose dilation by four fits this
level. Lower the two-part of the level to 16 by \(U_2\), using the
standard level-lowering property when \(2^2\mid M\) and the character
has conductor dividing \(M/2\). Further \(U_2\) steps preserve level.

For an odd prime \(\ell\ne13\), write \(\ell=\pm3^j\bmod16\).
In the character decomposition a diamond multiplies by
\(\chi_{13}(\ell)\chi(\ell)\), sending orientation \(i\) to \(i-j\)
up to sign. Thus modulo two
\[
 T_\ell V=U_\ell V+\sigma^{-j}V(q^\ell).
\]
At 2 and 13 use \(U_2,U_{13}\). The index of the subgroup is
\(8\cdot208(1+1/2)(1+1/13)=2688\), giving Sturm bound 448.
The [replay](grid_record_etaedge.py) evaluates the strips literally
through degree \(448\cdot443\) after ten sections. It verifies
independence of the eight entries of \(V,UV\), and on all four
orientations verifies
\[
 U^2 V=(1+\sigma+\sigma^2)V,\qquad
 T_\ell V=(A_\ell(\sigma)+U C_\ell(\sigma))V
\]
for all 86 primes through 448. For instance
\(U_{13}=\sigma+\sigma^2+U\sigma\) on this space. Commutation with
\(U\) gives the same action on \(UV\).

For completeness, consider the span of **all** Hecke and diamond
translates of the entries of \(V\). All forms have zero constant term,
so Sturm makes each coefficient functional \(a_m\) a fixed linear
combination of \(a_1,\ldots,a_{448}\) on this span. Apply this to
\(T_k h\) for every \(k\), using
\(a_m(T_k h)=a_1(T_mT_k h)=a_k(T_m h)\). Thus \(T_m\) is the same
linear combination of \(T_1,\ldots,T_{448}\). Hecke recursion builds
these operators from the checked primes and diamonds, proving the
displayed form of the action for all primes.

## Square indices

Put \(J=1+\sigma,\ R=\mathbf F_2[J]/J^4,\ \Omega=1+J+J^2\).
Here \(U^2=\Omega,\ U^8=1\). The first coefficient vectors of \(V,UV\)
are \(e_0=(1,0,0,0)\) and \(Je_0=(1,0,0,1)\). Hence
\[
 V_s=V_{17},\qquad [q]V_s=\Omega^3Je_0=(0,0,1,1).
\]
At an unramified prime set \(D=\sigma^{-j}\). Since
\(T_{\ell^2}=T_\ell^2+D\) and \(U^2\in R\), all square operators
belong to \(R\), including the squares of \(U_2,U_{13}\). The grid
vector is therefore
\[
       T_{a^2}\,T_{P^2}\,\Omega^3Je_0 .
\]
The labels are coprime to \(P\) by the order bound in the level-13
proof. Only \(T_{P^2}\bmod J^3\) matters, at most three bits total.

The sums of the entries of \(V,UV\) are \(G,F\). Applying \(T_\ell\)
to these sums and reading the first coefficient gives
\(A_\ell(1)=G[\ell],\ C_\ell(1)=F[\ell]\), with powers expressed
in \(\sigma\). Thus \(T_{n^2}\bmod J=f(n^2)\) by Euler recursion.
Each half sums two opposite entries of the vector, reading precisely
the coefficient of \(Je_0\) since \(J^2e_0\) and \(J^3e_0\) give
zero on both halves.

For \(e=v_\ell(a)\) at an unramified prime write
\[
 Z=T_\ell^2/D,\qquad T_{\ell^{2e}}=D^e Q_e(Z),\qquad
 Q_0=1,\quad Q_1=1+Z,\quad Q_e=ZQ_{e-1}+Q_{e-2}.
\]
Then \(Q_e(0)=1\), and \(Q_e(1)=0\) exactly for \(e=1\bmod3\).
In the latter case the root is simple, since
\(Q_e(x+x^{-1})=\sum_{i=-e}^{e}x^i\), with \(2e+1\) odd.
Call a prime active if \(f(\ell)=1\) and \(e=1\bmod3\), excluding
2 and 13. All other local factors are units. For an active prime
the valuation equals that of \(T_\ell^2+D\). Its linear term is
\[
 F[\ell]+j\bmod2
 =[(13\mid\ell)=-1]+[(2\mid\ell)=-1]
 =[(-1\mid\ell)=-1],
\]
since \((-26\mid\ell)=1\). Thus each active prime contributes one
if \(3\bmod4\) and at least two if \(1\bmod4\). Sum the valuations,
truncated at three. Valuation two gives four equal bits since
\(J^3e_0=(1,1,1,1)\), and three forces the zero vector.

## The remaining local bit

Exactly 23,482 labels have a single active prime \(\ell=1\bmod4\).
To distinguish valuations two and three use
\[
 [J^2](T_\ell^2+D)
   =c(\ell)+F[\ell]+[J^2]D,\qquad
 c(\ell)=[J](A_\ell+C_\ell).
\]
An inexpensive formula for this bit uses only the binary theta
table \(f\) and sparse square shifts. With \(y=\sum_{k\ge0}\Delta^{2^k}\)
and \(y_{13}=y(q^{13})\),
\[
 c(\ell)=[q^\ell]\big(f^2\Delta+f y_{13}^2\big),\qquad
 y_{13}^2=\sum_{m>0}(q^{26m^2}+q^{52m^2}).
\]
The replay computes \(f\) through 58,712,149 by signed binary forms,
then evaluates these short sums at 5,009 distinct primes. Exactly
2,541 give zero second bit. A direct comparison to the original
strip coefficients checks 24,808 indices congruent to one modulo four.

Here is a derivation. Let \(S_r=(V_r)_1+(V_r)_3\), the half strip
for \(x=\pm3\bmod8\). For a vector \(w(\sigma)e_0\), summing the
odd positions gives \([J]w\). The first coefficients of \(T_\ell V\)
and \(T_\ell UV\) are respectively \((A_\ell+JC_\ell)e_0\) and
\((JA_\ell+\Omega C_\ell)e_0\). Consequently
\(c(\ell)=[q^\ell](S_{10}+S_{11}+G)\).

The [half-sum identity](proth_eta_field.md) at modulus eight gives
\(Y_1+Y_3=\Delta y^8\) in the present orientation notation. Indeed
\((Y_1+Y_3)/\Delta\) solves \(X^2+X=\Delta^8\) with zero constant
term. Put \(L=1+t^3,\ W_r=U^r(B\Delta)\). Then
\(W_3=t/((1+t)L)\), and from \(r=4\) onward \(W_r\) alternates
between \(G,F\). Since \(y=y^2+\Delta\),
\[
 S_3=yW_3,\qquad S_r=yW_r+R_r/L^4\quad(r\ge4),
 \qquad R_4=tL.
\]
For \(W_r=t^\nu/L\), reduce the recurrence by retaining the even
powers of \(t\) and halving their exponents:
\[
 R_{r+1}=U\big(t^{1+\nu}(1+t+t^2)^2L+R_r L^4\big).
\]
It gives \(R_{10}=t^{10}+t^5+t^3\) and
\(R_{11}=t^{11}+t^5+t^3+t^2+t\). Hence
\[
 S_{10}+S_{11}+G=fy+(t^2+t^4+t^7+t^{11})/L^4 .
\]
The odd part of the rational term is the odd part of
\(f(t^3/L)^2\), since the odd part of \(f\) is
\(t(1+t)^4/L^2\). Now
\[
 \Delta+\Delta_{13}=t/(1+t)^2,\qquad
 y+y_{13}=t/(1+t),\qquad t^3/L=y+y_{13}+f .
\]
The middle identity follows by applying \(X^2+X\) and comparing
constant terms. At odd indices this leaves \(f\Delta+f y_{13}^2+f^3\).
The even part of \(f\) is \(f^2\), so at odd indices the first term
contributes \(f^2\Delta\). The odd part of \(f^3\) is
\[
 \frac{t^3(1+t)^2}{(1+t+t^2)^4}
 =t^2(\Delta+\Delta_{13})\left(\frac{1+t}{1+t+t^2}\right)^4,
\]
supported on \(3\bmod4\). This proves the formula.

## Opposite individual outcomes

At \(p=37,\ s=73\), both \(a=435\) and \(a=615\) have active
primes exactly \(3,5\), giving four zero bits. Each has
\((N\mid13)=-1\) and passes trial division through 1,073,676,289.

| \(a\) | \(N\) | Individual bit |
|---:|---:|---:|
| 435 | 33758868081044401125130431121726190081035940659199 | 1 |
| 615 | 67477594820732031262002680993604905500857807667199 | 0 |

The first is prime. The second is the product of primes
\(1336666266676608991\) and \(50482006244164055198414904837089\).
The [replay](grid_record_etaedge.py) verifies both, the grid table,
and the SHA-256 of the 160,459 possibly nonzero labels as sorted
little-endian uint32 values. It used about 5.8 CPU seconds on one
low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_etaedge.py
~~~
