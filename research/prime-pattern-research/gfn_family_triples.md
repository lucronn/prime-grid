# Sharing whole arrays across three generalized Fermat candidates

## Result · December 22, 2026

On the [common literal-three power](gfn_family_power.md#exact-common-instructions),
fix one lane that will pass the full sign and side tests. **At most six
consecutive transitions** can each share both full input and full output
arrays with two other lanes. All three use the same multiplier at each
transition. The other two lanes may change between steps. Allow arbitrary
signed rotations of each array and fresh legal encodings of the same
anchor value between steps. For consecutive aligned transitions the
stronger limit is **four**, even allowing re-encoding.

Consequently a design requiring a single evolving array for the whole
13-member family must separate the data regularly even late in the
power. The bound also applies to six matching field planes at each end
in a common orientation after undoing scaling. Their combined modulus
exceeds twice the largest digit. It leaves open two-lane sharing,
individual frequencies, partial planes, and kernels processing different
arrays with common instructions. A run on a composite might last longer.
This supplies no advance certificate about an untested candidate.
The [two-lane follow-up](gfn_family_pairs_bound.md) counts possible
inputs even with adaptive peer choice and bounds a class of
consecutive transitions for the literal witness.

## Three carry equations

Let \(N=2^{21}\), \(R=\mathbb Z[J]/(J^N+1)\) and \(K=\mathbb Q(J)\).
The polynomial is cyclotomic. The power basis is an integral basis.
For each lane \(\ell\), let \(C_\ell=d_\ell S\) with distinct even
\(458\le d_\ell\le638\), \(S>2^{149}\) a product of five distinct
odd primes, \(3\nmid C_\ell\), and \(2^{158}<C_\ell<2^{159}\). Put
\(P_\ell=C_\ell^N+1\) and \(D_\ell=J-C_\ell\).
The kernel of evaluation modulo \(P_\ell\) at \(C_\ell\) is \((D_\ell)\).
The anchor value is \(3^t\), starting at \(t=1\). Each update replaces
\(t\) by \(2t+[a=3]\). Throughout the common exponent
\(1\le t\le T=2^{N-1}S^{N-2}\le E_j\).

Use the actual input and output arrays \(X,Z\) of anchor lane \(j\).
Write \(c=\min(C_i,C_j,C_k)\), so both coefficient sup norms are
at most \(c\). In lane \(\ell\) the represented input and output are
\(d_\ell C_\ell^{r_\ell}X(C_\ell)\) and
\(d_\ell C_\ell^{s_\ell}Z(C_\ell)\). Set
\(b_\ell=J^{s_\ell-2r_\ell}\), with \(b_j=1\).
The sign is included since \(J^N=-1\). A common operation
\(x\mapsto a x^2\), \(a\in\{1,3\}\), gives

\[
 S b_\ell Z-aJX^2=D_\ell Q_\ell,\qquad Q_\ell\in R .
\]

Modulo \(S\) all \(D_\ell\) equal the unit \(J\). Hence
\(V_i=(Q_i-Q_j)/S\) and \(V_k=(Q_k-Q_j)/S\) are integral.
Write \(\delta_i=d_i-d_j,\ \delta_k=d_k-d_j\). Subtracting the
anchor equation and dividing by S gives

\[
 (b_i-1)Z=D_i V_i-\delta_i Q_j .
\]

### Aligned equations

If all b equal one, the same left side \(Y=SZ-aJX^2\) is divisible
by all three \(D_\ell\). These are pairwise comaximal. Modulo
\(D_i\), \(D_j\) maps to \((d_i-d_j)S\), a unit modulo \(P_i\).
Indeed every prime divisor of \(P_i\) is odd, coprime to S and
at least \(2N+1\) by the order of \(C_i\). Their product ideal
therefore contains Y. Multiplication by \(D_\ell\) increases the
coefficient sup norm by at least \(C_\ell-1\), since J permutes
coordinates up to sign. But

\[
 \|Y\|_\infty\le Sc+3Nc^2<(c-1)^3 .
\]

Thus \(Y=0\). Modulo each prime of S the polynomial \(J^N+1\)
is separable and a is a unit. It follows that \(X=S A\) and
\(Z=S B\) for \(A,B\in R\), with \(B=aJA^2\).
Set \(H=1,\ W=JB=aJ^2A^2\). Then \(W(C_j)\) represents the output.

### Unequal rotations

For the other case eliminate \(Q_j\). Write

\[
 H=\delta_k(b_i-1)-\delta_i(b_k-1),\qquad
 HZ=\delta_k D_i V_i-\delta_i D_k V_k=U+S V ,
\]
where \(U=J(\delta_k V_i-\delta_i V_k)\) and
\(V=-\delta_k d_i V_i+\delta_i d_k V_k\).
If H vanished, the three unit complex numbers \(1,b_i,b_k\)
at a primitive root would be collinear, with distinct real
parameters \(d_j,d_i,d_k\). This forces all three equal.
We have \(\|H\|_1\le360\), and put

\[
 W=d_j U+J V=J\delta_i\delta_k(V_k-V_i).
\]

In both cases \(W(C_j)=H(C_j)d_j Z(C_j)\bmod P_j\).
The small nonzero H cannot vanish modulo \(D_j\). For a prime
anchor, \(W(C_j)/H(C_j)\) equals the physical state \(3^t\),
so \(W\ne0\).

## Why two adjacent fractions lift exactly

At each of the N conjugates \(\zeta\) of J, write \(X_\zeta=X(\zeta)\)
and similarly for the other polynomials. From
\(V_k-V_i=(Q_k-Q_i)/S\),

\[
 |W_\zeta|\le
 \frac{2|\delta_i\delta_k| |Z_\zeta|}{c-1}
 +\frac{3|\delta_i\delta_k(\delta_i-\delta_k)| |X_\zeta|^2}{(c-1)^2}.
\]

The product of the three multiplier differences in absolute value
is at most \(180^3/4\), achieved when the middle point bisects the
full span. Parseval gives mean \(|Z_\zeta|\le\sqrt N c\) and
mean \(|X_\zeta|^2\le N c^2\). With \(R_0=c/(c-1)\),

\[
 \operatorname{mean}(|W_\zeta|+|H_\zeta|)\le
 2\cdot180^2\sqrt N R_0+3(180^3/4)N R_0^2+360 < 2^{44}.
\]

The aligned case satisfies this bound as well, since each B
coefficient is at most 638 in magnitude. Fourier inversion gives
\(\|W\|_\infty<2^{44}\). The absolute logarithmic height in bits
of \(\alpha=W/H\) is below 44 by the integral projective coordinates
and the arithmetic-geometric mean inequality.

For the next step with multiplier \(a'\) and fraction \(W'/H'\),
the following element vanishes on evaluation modulo \(P_j\).

\[
 W'H^2-a' W^2 H'.
\]

Its coefficient sup norm is bounded by
\(2^{44}360^2+3N2^{88}360<2^{120}<C_j-1\). Hence it is
zero already in R. This uses only the represented anchor value
across the join, so it tolerates different encodings. Over m further
shared updates the last fraction is exactly

\[
 \beta=3^e\alpha^{2^m},\qquad 0\le e<2^m
\]
in K. The peer identities, rotations and chosen carries may change.

## The first fraction prevents seven transitions

**Unequal rotations first.** Use the valuation at the unique place
above two, normalized by \(\nu(2)=1\). For distinct powers of J,
\(0<\lambda(b,b')=\nu(b-b')\le1\). In fact if their ratio has
order \(2^h\), the valuation is \(1/2^{h-1}\), by the norm of
one minus a primitive \(2^h\)-th root. All \(D_\ell\) are units
here. Let \(u=\nu(\delta_i)\le v=\nu(\delta_k)\) after swapping
the two peers. Both are at least one. The identity

\[
 D_k(V_k-V_i)=(b_k-b_i)Z+(d_k-d_i)Q_i
\]

gives \(\nu(V_k-V_i)\ge\lambda(b_i,b_k)\) for distinct b,
and at least \(\nu(d_k-d_i)\) for equal b.

* If \(b_i=b_k\ne1\), then
  \(\nu(H)=\nu(d_k-d_i)+\lambda(b_i,1)\).
* If \(b_i\ne b_k\) and \(u=v\), expand H as
  \(\delta_k(b_i-b_k)+(\delta_k-\delta_i)(b_k-1)\).
  The second summand has valuation strictly above \(u+1\),
  including when zero. Thus \(\nu(H)=u+\lambda(b_i,b_k)\).
* If \(u<v\) and \(b_k\ne1\), then
  \(\nu(H)=u+\lambda(b_k,1)\le u+1\).
* If \(u<v\) and \(b_k=1\), then
  \(\nu(H)=v+\lambda(b_i,1)\).

In each case \(\nu(W/H)\ge1\). After six further steps
\(\nu(\beta)\ge64\), so the integral numerator at that point
is divisible by \(2^{64}\) in R. All its coefficients would
be divisible by \(2^{64}\), contradicting the size bound and
nonvanishing.

**Aligned first.** Here \(\alpha=aJ^2A^2\).
If \(A=\pm J^s\), the input \(d_jX(C_j)=C_j A(C_j)\) is a
signed rotation of one. The [passing-lane order bound](gfn_family_power.md#how-much-can-a-branching-exponent-plan-save)
excludes this for every positive prefix through the tested exponent.
The input also cannot be zero. Thus \(A\bar A\ne1\), because
averaging \(|A_\zeta|^2\) gives the integral sum of squared
coefficients.

For real \(x>0\), \(|x-1|\sqrt x\le(2/(3\sqrt3))\max(1,x)^2\)
by maximizing \((1-t)\sqrt t\) on the unit interval. Apply this
to \(x=|A_\zeta|^2\) and multiply over all conjugates. The norms
of \(A\bar A-1\) and A are nonzero integers, so
\(4h(A)\ge\log_2(3\sqrt3/2)\). Since \(\beta\) is integral,
its archimedean height is at least \(2\cdot 2^m h(A)\).
For \(m=6\) this exceeds 44 bits, another contradiction.

**Consecutive aligned transitions.** Each output Z and the next
input \(X'\) are multiples of S. Since they represent the same
anchor value, \(X'-Z=D_j Q\). Reducing modulo S forces \(S\mid Q\),
and \(\|Q\|_\infty\le2C_j/(C_j-1)<3\). Thus \(Q=0\).
Consequently \(A_{\rm next}=Z/S=aJA^2\), so
\(\|A_{\rm next}\|_2\ge\|A\|_2^2\) by Parseval.
For initial squared norm at least three, five updates force norm
at least \(3^{16}>638\sqrt N\). At squared norm two, the initial
array has two signed terms, so its 32nd power has at most 33 terms
even before collecting. The norm would be at least \(2^{16}\)
and at most \(638\sqrt{33}\). Four updates are possible in the
abstract digit model starting from \(1+J^{N/2}\), with all
multipliers one and coefficient peaks 2, 4, 16 and 256.
Reachability of that example from literal three is open.

## Checks and the two-lane exception

The [integer replay](gfn_family_triples.py) checks the physical
constants and uses the actual [five-prime core](gfn_family_power.py).
Set \(d_1=490,d_2=500\),
\(L=350(J^{N/4}-J^{3N/4})\), so \(L^2=490\cdot500\). With
\(X=1+SLJ^{-1}\), \(Z=990+2L\), the digit caps hold and

\[
 SZ-JX^2=-J^{-1}(J-490S)(J-500S)\ne0 .
\]

Both lanes admit this transition yet S does not divide X.
This counterexample concerns the abstract equations only.

At \(N=2,S=5\) the replay enumerated 102,436 nonzero anchor
input-output choices including both multipliers. Anchor d ranged
over 2, 4, 6, 8 with all larger even peers through 12 and all
signed rotations. Exactly 348 triple hits were aligned, and
zero had unequal rotations. A separate CRT construction removed
the digit cap to force 5,400 unequal-rotation cases. It checked
the carry identities, nonzero numerators, anchor evaluations
and dyadic inequality in every case. The large-size height and
lifting conclusions use the digit cap.

Run `python -B gfn_family_triples.py` in the pinned offline environment.
The final replay used 1.04 M4 CPU seconds and 83,918,848 peak
bytes. The wider exploratory small search used 29.12 CPU seconds.
These checks used one low-priority thread and no device time.
