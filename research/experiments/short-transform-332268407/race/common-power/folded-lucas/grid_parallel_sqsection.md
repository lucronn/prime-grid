# One inverse section for every corrected circle layer

On the [square-lift grid](grid_parallel_squarelift.md) all four tested parity layers share the same mask weights. One composition builds the weights of any selected subset. Changing the draw or the positions reuses the same inverse samples. A compressed implementation generated the raw inverse samples 35–41 times faster than the previous explicit inverse at three small cutoffs. This measures an auxiliary step. The required input precision still grows exponentially with the prize bit length.

For every draw and every nonempty subset, the compressed weight sequence needs linear recurrence order at least \(2^{146052407}\). Its binary split has rank at least \(2^{48684136}\). Both statements concern finite weights on those actual sparse targets. They leave open computing the scalar directly or exploiting dependencies in the specific inverse samples.

[Replay](grid_parallel_sqsection.py) · [Old inverse](grid_run_inverse.py) · [Theta coordinate](grid_read_modular.md) · [Earlier square-index rank proof](grid_run_hecke.md)

## Coordinates and inverse samples

Work over \(\mathbb F_2\). Take \(R=2^m,\ m=186140406,\ T=K(a+6Sz)\) in the notation of the grid, with z the random draw. Write \(H=Tj^2\), so the target is \(1+RH\). All H are odd and \(1\bmod3\). They are congruent modulo 24 since every j is a unit modulo six, including the rational multipliers, and hence \(j^2=1\bmod24\).

Use a fresh variable u for \(q^{24}\). Define
\[
 W(q)=\sum_{r>0,\,3\nmid r} q^{r^2},\quad D=W+W^4,\quad
 w=W(q),\quad q=v(w),\quad E_i(u)=\prod_{n>0}(1-u^{in}).
\]
The [product formulas](grid_run_octets.md) give
\[
 q W'(q)=D,\quad D=q E_1(u),\quad
 x=w^{24}=u E_3(u)^9/E_1(u)^3,\quad
 F(x)=E_1(u)/(1+x),\quad
 Q(w)=w/v(w)=(1+w^3)^7 F(x).
\]
Denote the inverse of \(x(u)\) by \(u(x)\). Since \(u x'/x=1+x\), Newton inversion uses the derivative \((x(u)/u)(1+x(u))\).

For any layer k write \(A_k(q)=q^{17}g_k(q^{24})\), where \(g_k\) has coefficient \(G_k(17+24i)\) at index i. Define
\[
 U_k(x)=(1+x)E_1(u(x))^{-16}g_k(u(x)).
\]
Indeed,
\[
 \frac{A_k(v(w))}{v(w)(1+w^3)}
 =w^{16}(1+w^3)^7 U_k(w^{24}).
\]
This follows by inserting \(v=w/Q\) and using \((1+w^3)^8=1+x\). For the raw circle \(A_2=D W^{16}\), so \(U_2=F\). Thus the raw inverse requires only the two Euler products. Corrected inverses can use the corresponding compressed \(g_k\) in the same variable. The measured corrected calculation supplied those series by direct circle counting and rescaling.

Set
\[
 X_{k,t}=[x^{(Rt-16)/24}]\,U_k(x)\quad(t>0,\ t=1\bmod3).
\]
The samples are independent of the chosen H. Since \(R=16\bmod24\), only the constant term of \((1+w^3)^7\) contributes at exponent Rt. No terms at multiples Rt with other t modulo three can contribute.

## One composition for a pooled read

For every power of two R,
\[
 U_R\big((1+W^3) W^b\big)=
 \begin{cases}(1+W^3) W^{b/R}&R\mid b,\\0&\text{otherwise},\end{cases}
\]
where \(U_R\) on the left retains every R-th coefficient and renumbers the exponents. For one halving, the even part of W is \(W^4\), its odd part is D, and the even part of \(1+W^3\) is \(1+W^6\). Also \(W(1+W^3)=D\) has only odd powers of q. This proves one step for even and odd b respectively, and iteration proves the formula.

Expanding \(A_k(q)/q\) by the preceding identity and taking the coefficient at RH now gives
\[
 G_k(1+RH)=\bigoplus_{0<t\le H,\ t=1\bmod3}
 X_{k,t} d_t(H),\qquad
 d_t(H)=[q^H](1+W^3)W^t=[w^{H-t}]Q(w)^H .
\]
The last equality is the formal residue substitution \(q=v(w)\), using \(qW'/W=1+W^3\).

Let \(H_*\) be the largest H in a nonempty selected subset. The integer \(c=(-H_*)\bmod8\) belongs to \(\{1,3,5,7\}\). For every selected H,
\[
 Q(w)^H=(1+w^3)^c R_H(x),\qquad
 R_H(x)=(1+x)^{(7H-c)/8} F(x)^H .
\]
Write \(\delta_H=(H_*-H)/24,\ \mu(u)=\sum_H u^{\delta_H}\). The pooled weight polynomial through index \(\lfloor H_*/24\rfloor\) is
\[
 Y(x)=\sum_H x^{\delta_H}R_H(x)=R_{H_*}(x)\mu(u(x)).
\]
Indeed \(x/Q(w)^{24}=v(w)^{24}=u(x)\). Each coefficient \(Y_i\) multiplies the XOR of the samples with
\[
 t=H_*-24i-3b>0,\qquad \binom cb\text{ odd}.
\]
This groups two, four or eight identical weights according to c. Taking the XOR over i gives the selected parity at layer k.

## A target-specific prefix

Here \(T>2^{146052405}\) by the bit length of \(6KS\). For distinct multipliers \(|j^2-j'^2|>384\). The only possible multipliers below 289 are 49 and the Gaussian values at \(d=5,7\), all separated from each other and from 289 by more than 24. Above that threshold the Gaussian values increase by at least 35 at every integer step. For \(d>1\) the distance of \(36d+12+1/d\) to an odd integer is at least \(1-1/d\ge4/5\). Thus for two multipliers at least 289 the squared separation exceeds \(2\cdot289\cdot4/5\).

It follows that for \(N=2^{146052409}\),
\[
 Y=R_{H_*}\pmod{x^N}.
\]
Indeed all other gaps exceed \(16T>N\). Even at the smallest possible top multiplier 49, \(H_*>24N+21\), so every grouped sample in the prefix is present.

### Linear recurrence

Let \(S=u E_1'(u)/E_1(u)\). The [quadratic differential equation](grid_read_modular.md) gives
\[
 S^2+S=x(1+x)^3,\qquad
 xR_{H_*}'/R_{H_*}=(S+e x)/(1+x),\quad
 e=1+(7H_*-c)/8\bmod2.
\]
If \(A/B\) with both constant terms nonzero matches that prefix, put \(J=AB\) and \(I=x(1+x)J'+e xJ\). Then \(I/J=S\bmod x^N\). But \(I^2+IJ+x(1+x)^3J^2\) has degree exactly \(2\deg J+4\), since only its last term attains that degree. Hence \(N\le2\deg J+4\). An order-l recurrence on the prefix gives \(\deg A<l,\ \deg B\le l\) after multiplication by its connection polynomial. Even if both polynomials have a common zero of order s at zero, cancellation loses only s precision while lowering the degree sum by \(2s\). Thus \(N\le4l+2\), giving the claimed order bound.

### Binary split rank

Write \(B=2^{48684139},\ C=B/8,\ h=H_*\bmod24,\ H_*=24M+h\), and \(h=a+8u_0\) with \(a=8-c\). Consider rows \(0\le i<C\) and columns \(n\ge0\) of \(Y_{i+Cn}\) using complete columns in the prefix. We show full row rank.

The same residue substitution gives for \(0\le j<N\)
\[
 Y_j=[q^{H_*}]D^a W^{8u_0+24(M-j)} .
\]
The extra factor in the w coordinate is \((1+w^3)^{a-1+c}=(1+w^3)^7\), of which only the constant term is selected.

Set \(r=C+(M\bmod C),\ \beta=h+24r\). For a nonzero row combination use
\[
 L=D^a\sum_{i=0}^{C-1}\lambda_i W^{8u_0+24(r-i)} .
\]
It is nonzero by distinct leading powers and supported on exponents \(h\bmod24\). The [cyclic theta tower](proth_eta_field.md) and the [section pole bounds](grid_run_hecke.md) give the following facts. Modulo \(B'=2^b\ge8\), the sections of D and W are integral in a common tower of degree \(B'/8\) over \(\overline{\mathbb F}_2(W)\), with W normalized to pole order one. Their pole orders are at most \(B'^2/4\). Automorphisms multiply the section indices by odd squares, transitively on any fixed odd class modulo eight, and this action respects products by convolution.

Consequently the section of L retaining exponents \(H_*\bmod B\) is nonzero. Its pole order is at most \(5B^2/8\). In detail, each bit \(2^i\) of a contributes at most \(B^2/(4\cdot2^i)\) by raising a section at modulus \(B/2^i\) to the \(2^i\)-th power. Their sum is at most \(7B^2/16\). The W exponent is a multiple of eight below \(6B\). Bits from 8 up to \(B/4\) contribute at most \(B^2/16\) in total, using \(D,W^4\) for the residual modulus four. The possible \(B/2\) bit costs at most \(2B\), and powers divisible by B cost at most \(6B\). This yields the bound for \(B\ge64\).

The norm of this nonzero integral section is a polynomial in W of degree at most \(5B^3/64\). All conjugates have nonnegative q order. Its first exponent \(\alpha\) therefore satisfies \(\alpha\le5B^3/64\). It is congruent to \(\beta\bmod3B\) and no smaller than \(\beta-24(C-1)>\beta-3B\). Hence \(\alpha=\beta+3Bn\) for some \(n\ge0\). Also \(Cn+C-1\le\alpha/24+C< N\), since \(B^3=256N\) and \(C<N/8\). Multiplying L by \(W^{H_*-\alpha}\) now gives
\[
 1=[q^{H_*}]L W^{H_*-\alpha}=\sum_i\lambda_i Y_{i+Cn}.
\]
Only the retained section contributes, because \(H_*-\alpha\) is a nonnegative multiple of B and W starts at q. This proves the rank, also over extension fields.

## Checks and costs

- At \(R=16,64\) the four layers \(G_2,G_4,G_8,G_{16}\) passed 2,328 individual reads and 128 pooled reads. The test compared the circle calculation to independent prime-power enumeration and the single mask composition to separate weight sums. In particular \(1+16\cdot2551=17\cdot7^4\) passed layer four and failed layer eight.
- At \(H_*=101251,133225,165199,197173\), the first 4,096 weights had Berlekamp–Massey orders 2047, 2051, 2047, 2048. All four rank tests at \(B=64\) gave eight independent rows.
- The times below are medians of three CPU measurements on one low-priority thread. Both versions returned identical coefficients of \(Q(w)\) at every multiple of 24 through the listed cutoff.

| Degree in w | Previous inverse | Compressed inverse | Ratio |
|---:|---:|---:|---:|
| 1,920 | 4.390 ms | 0.125 ms | 35.1 |
| 3,840 | 14.503 ms | 0.355 ms | 40.9 |
| 7,680 | 49.313 ms | 1.409 ms | 35.0 |

At prize scale the dense raw inverse would still need coefficients through \((RH_*-16)/24\), beyond \(2^{332192806}\). The timing establishes no comparable improvement in end-to-end prime discovery.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqsection.py
~~~
