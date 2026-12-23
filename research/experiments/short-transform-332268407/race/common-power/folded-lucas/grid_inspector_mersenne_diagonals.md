# Exact periods of the shifted sphere coefficients

Use the [sphere walk](grid_inspector_mersenne_sphere.md) and write
\(n=k-2,\ k=(p-1)/2\). Let \(f_d(n)\) be the coefficient of
\(t^d\) in \(D_k(1+t)/t^{k-1}\). For \(n\ge 2d+2\) the following
degrees in the binary binomial basis and periods in n are exact.

| d | Degree | Least period |
|---|---:|---:|
| Even | \(d\) | \(2^{\lceil\log_2(d+1)\rceil}\) |
| 1 | Zero polynomial | 1 |
| 3 | 0 | 1 |
| \(1\bmod4,\ d\ge5\) | \(d-2\) | \(2^{\lceil\log_2(d-1)\rceil}\) |
| \(3\bmod4,\ d\ge7\) | \(d-3\) | \(2^{\lceil\log_2(d-1)\rceil}\) |

These results describe the low coefficients after shifting by one.
The original constant-term extraction still needs contributions
beyond a short initial segment.
[Finite symbolic proof and separate walk check](grid_inspector_mersenne_diagonals.py)

## Keeping four diagonals

Work over \(\mathbf F_2\). Write \(J=ABC-1,\ X_n=J^{-n}H_n\).
For a homogeneous term of degree d in \(A-1,B-1,C-1\) use the
coordinates
\[
 A=1+ta,\quad B=1+tb,\quad C=1+tc,\qquad c=1+a+b .
\]
The sum of the three translated variables is t. A term with
denominator a power of that sum becomes \(t^d\) times a polynomial
in a and b. Conversely this polynomial and d recover the full
homogeneous term by scaling. Call the polynomial \(X_{n,d}\).

For clarity the two substitutions in the transfer are
\[
 \phi_\pm=((BC)^{\pm2},A,B^3/C),\qquad
 w_+=B,\quad w_-=C^{-1}.
\]
They have \(J(\phi_\pm)/J=1+u_\pm\), where
\[
 u_+=t^4 ABC\, b^4/J,\qquad u_-=t^4 ABC\,(c/C)^4/J.
\]
Set \((x_\pm,y_\pm,z_\pm)=(\phi_\pm-(1,1,1))/t\) and
\(L_\pm=x_\pm+y_\pm+z_\pm=1+O(t)\).
For a source polynomial h of degree label m, the map
\(R^{(m)}_{i,j}\) to gain i and multiplier \(\binom n j\)
takes the coefficient at \(t^{i+1}\) in
\[
 \sum_{\pm}
   \frac{w_\pm}{J/t}\,u_\pm^j\,L_\pm^m
             h(x_\pm/L_\pm,y_\pm/L_\pm).
\]
The sum has zero constant term. For \(j>0\) it starts at order
at least \(3j\), so \(j\le\lfloor(i+1)/3\rfloor\).
At gain zero this gives the map
\[
 Gh=(1+a)h(0,a),\quad G^2h=Ph=(1+a)h(0,0),\quad G^3=P .
\]

The [degree bound](grid_inspector_mersenne_sphere.md) gives the
unique expansion on the stated tail
\[
 X_{n,d}=\sum_{u=0}^d F_{d,u}\binom n{d-u}.
\]
Only \(0\le u\le3\) will be needed. Multiplication by
\(\binom n j\) replaces a basis index l by its bitwise OR with
j, since each binomial modulo two tests containment of index bits.
For \(0\le u\le d\), sum the following terms to form \(S_{d,u}\):
\[
 R^{(d-i)}_{i,j}F_{d-i,v},\qquad
 1\le i\le d,\quad 0\le j\le\lfloor(i+1)/3\rfloor,\quad
 0\le v\le d-i,\qquad j\mathbin{\rm OR}(d-i-v)=d-u .
\]
The OR is at most the sum, so \(i-j+v\le u\). In particular
\(v\le u-1\). Pascal's identity in the update for \(X_{n+1,d}\)
gives
\[
       (I+G)F_{d,u}=F_{d,u-1}+S_{d,u},\qquad F_{d,-1}=0 .
\]
Since \((I+G)^2=I+P\), applying \(I+G\) once more gives
the complementary component of \(F_{d,u}\). Applying P to the
equation at \(u+1\) gives its projected component. Together these
give the forward calculation, for \(d>u\),
\[
 F_{d,u}=(I+G)(F_{d,u-1}+S_{d,u})+P S_{d,u+1}.
\]
For \(d=u\le3\) use \(F_{d,d}=X_{8,d}\), since all the higher
binomials through index three vanish at eight and stability has
begun by then. The replay computes those four values by eight
ordinary updates starting at \(X_0=B^{-1}\).

## Recovering the output

The readout uses the same coefficient formula for \(R\), replacing
the prefactor \(w_\pm/(J/t)\) by 1 and \(w^{-1}\), respectively,
with \(w=1+t\). The other inputs are
\[
 \begin{aligned}
 (x_+,y_+,z_+)&=(t,w^{-1},0), & u_+&=0,\\
 (x_-,y_-,z_-)&=(t/w^2,w^{-1},0), & u_-&=t^3/w^3 .
 \end{aligned}
\]
Indeed the two substitutions in \(D_k\) have J values t and
\(w^{-3}-1=t(1+t^3/w^3)\). Division by \(t^{n+1}\) explains
the same \(i+1\) coefficient extraction. Use these maps in the
sum for \(S_{d,u}\), now including gain zero. The result is the
coefficient of \(\binom n{d-u}\) in \(f_d(n)\).

## Why this finite computation covers all d

The largest lag needed in a forcing term is four. The inequality
\(i-j+v\le4\) and \(3j\le i+1\) force \(i\le6\) and \(j\le2\).
Thus six preceding rows of four polynomials suffice. The output
uses at most lag three. Every gain used is computed through
\(t^7\) in the numerator, so it is enough to keep the input
substitutions through \(t^8\) before dividing by t.
Since \(L_\pm^8=1\bmod t^8\), the degree label m in each map can
be reduced modulo eight. Increasing d by eight preserves the OR
condition because j uses only its two lowest bits.

The replay verifies equality of the full polynomial rows
\(F_{d,0},\ldots,F_{d,3}\) at \(d=3,\ldots,8\) and their
counterparts at \(d+8\). Thus the complete state, including the
degree residue, is the same at 8 and 16. The recurrence now
repeats by induction. This equality is checked before evaluating
the polynomials at a particular point.

For the arithmetic, bit \(i+32j+1024k\) stores \(a^i b^j t^k\).
Every input polynomial encountered has total degree at most eight
in a and b, checked directly. A radial coefficient of order l in
\(x,y,z\) has total degree at most \(l+1\). For \(L\) and \(J/t\)
the constant is one and higher coefficients have degree at most
\(2l\). Their inverses and powers obey the latter bound by
multiplication. Thus \(x/L,y/L\) have degree at most \(2l+1\)
at order l. The weights and perturbations also satisfy the
\(2l\) bound, using that each perturbation starts at order three.
In every retained product the total degree through order eight is
at most \(8+2\cdot8=24\). Consequently neither variable can
overflow a 32-wide slot. Discarding higher radial terms cannot
affect a retained coefficient. The recurrence uses exact finite
arithmetic independently of the ultimate target precision.

The leading coefficients at \(d=0,1,2\) are respectively 1,
00, 111 in descending order. From \(d=3\) the four coefficients
at degrees \(d,d-1,d-2,d-3\) repeat as follows.

| d modulo four | Four coefficients |
|---:|:---|
| 0 | 1101 |
| 1 | 0010 |
| 2 | 1111 |
| 3 | 0001 |

A nonzero binary binomial polynomial of degree e has period the
smallest power of two strictly greater than e. Indeed shifting by
\(2^s\) and adding the original polynomial replaces every index
j by \(j-2^s\), dropping negative indices. This vanishes exactly
when \(2^s>e\). The least period must divide any known period,
so the power-of-two test suffices. The table gives the stated
exact periods.

For an independent check the replay walks the three unshifted
exponents directly modulo 64 for 48 heights. This preserves the
expansion through degree 63 since \((1+t)^{64}=1\bmod t^{64}\).
Ordinary finite differences recovered 58 leading coefficients
across \(0\le d\le15\). Every value agreed.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_diagonals.py
~~~
