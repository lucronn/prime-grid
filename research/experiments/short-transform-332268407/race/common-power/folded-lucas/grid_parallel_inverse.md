# Choosing a label around an eighth root

One inverse construction gives the **100,002,785-digit** candidate
\[
 R=2^{166100992},\qquad
 N=1+637656^2R+193385761056^2R^2 .
\]
It passed all 148,933 trial primes through two million. Its primality is open. The construction supplies a primitive eighth root modulo N. The exact test still needs the residue of \(5^{(N-1)/8}\), saving at most two terminal squarings against the Euler test. Ten primes and 1,004 composites passed through the complete reduced test with a negative base symbol. Every one had an eighth root.

I also tried taking an arbitrary number of square roots of the input variable. For any rational scale and any admissible rational multiplier, the field of the resulting equation **never contains a primitive sixteenth root**. The single candidate above uses a 4,096th power. Even an equation specific to this candidate cannot supply a sixteenth root as a ratio of degree-32,768 polynomials with 512-bit coefficients in the smaller variable. [Offline replay](grid_parallel_inverse.py)

## Inverting the two square identities

Use the [two norms](grid_parallel_prioritize.md) with \(j>24\):
\[
 N=1+j^2T^2(1+144T^2)
   =(1\pm12T^2j)^2+T^2j(j\mp24).
\]
Choose positive integers \(A,X,Y\) with \(X<A,\ X^2+2Y^2=2A^2\). Set
\[
 B=A^2-X^2,\quad j=24A^2/B,\quad
 j(j-24)=(jX/A)^2,\quad j(j+24)=2(jY/A)^2.
\]
In particular \(j^2-576=2(jXY/A^2)^2\) is nonsquare. Assuming the denominators are units modulo N, put
\[
 i=\frac{1+12T^2j}{TjX/A},\qquad s=\frac{1-12T^2j}{TjY/A},\qquad
 z=\frac{i-1}{s}.
\]
Then \(i^2=-1,\ s^2=-2,\ z^2=i\). These identities hold even at composite labels. They imply that every prime divisor is 1 modulo eight.

For the single candidate use
\[
 (A,B,X,Y)=(163,25273,36,161),\qquad
 D=2^{20276},\quad T=B D^{4096}=B\sqrt R .
\]
The code checked the residues at each small prime directly, using \(R\bmod p\). All denominator prime factors are in that range. The candidate came from checking early rows in the parametrization below, with this new scale. It is 1 modulo four and a nonsquare modulo five, so its Jacobi symbol for 5 is negative. The digit count follows from interval logs between \(R^2 u^2\) and \(R^2(u^2+1)\), with \(u=193385761056\).

Here and below let \(R=2^m,\ T=L\sqrt R,\ w=Lj,\ u=12Lw\) with \(L,w\) integral, \(w^2<R,\ u^2+1<R\). Any proper factor greater than one that is 1 modulo R forces
\[
       N=(1+Ra)(1+Rb),\qquad a,b>0 .
\]
We have \(ab\le u^2,\ a+b\le ab+1<R\), hence \(a+b=w^2,\ ab=u^2\). The discriminant \(w^4-4u^2=(wL)^2(j^2-576)\) is nonsquare. Thus no such factor exists.

For the single candidate compute \(V=5^{(N-1)/8}\). At a prime, Euler's criterion gives \(V^4=-1\). The four possible values are precisely \(\pm z,\pm iz\). Conversely, a match gives \(V^4=-1\) at every prime factor. Since \(v_2(N-1)=m+6\), the order of 5 at such a factor is a multiple of \(2^{m+6}\), proving primality by the split argument. Cross multiplication suffices for the four comparisons.

## A second application at the original common scale

Take odd \(1\le t\le1414\) and \(1\le k\le1000\) with \(\gcd(t,k)=1,\ 3\mid tk\), putting
\[
 A=t^2+2k^2,\qquad X=4tk,\qquad Y=|t^2-2k^2|.
\]
Require \(X<A,\ A+X\le2000000\) and all primes in \(A,A-X,A+X\) at most 65,536. The replay verifies \(A,B\) coprime to each other and to six, \(\gcd(A-X,A+X)=1\), and \(1<A^2/B<2^{18}\). This gives 22,135 distinct reduced ratios \(j=24A^2/B\). Their two-adic valuation is three, so the [earlier odd ratios](grid_parallel_prioritize.md) are disjoint.

Use \(m=160044210,\ L=P L_0,\ \Lambda=L L_0^2\) from the [Gaussian family](grid_parallel_transfer.md). Here P is the product of primes from five through two million and \(L_0\) uses the largest prime powers below \(2^{30}\) for primes from five through 65,536. Both A and B divide \(L_0\). Thus \(P\mid w\), all the eighth-root denominators are units, and \(N=1\bmod24\). The above bit bounds hold by \(\log_2 L<3026094,\ j<24\cdot2^{18}\). All labels have 100,000,000 to 100,000,012 digits.

For \(g=2000003\), the first prime above two million, \(T\bmod g=673465\) and \(C=T^2(1+144T^2)\bmod g=1936628\). Exactly **11,072** labels have \(B^2+C(24A^2)^2\) nonsquare modulo g. None is zero. On those 11,072 labels the Jacobi symbol of g is negative. A common exponent now works since
\[
 \frac{3\Lambda}{w/8}=B(L_0/A)^2\text{ is odd},\qquad
 V=g^{8R(1+144T^2)(3\Lambda)^2}.
\]
The exponent is \((N-1)/8\) times an odd square. As above, \(\gcd(V^4+1,N)\) is N for a prime and one for a composite. This variant changes the common base and exponent. The root supplies the four target values, leaving the power to compute.

## A bound for repeated changes of variable

Let \(j>24\) be rational with \(j^2-576\) nonsquare. Choose any nonzero rational \(c\) and \(e=2^k\) for any \(k\ge0\). For **every** complex root \(\beta\) of
\[
       1+j^2(cD^e)^2(1+144(cD^e)^2)=0,
\]
the field \(\mathbb Q(\beta)\) lacks a primitive sixteenth root of unity. The scale and j may be chosen together. A further invertible rational fractional linear change of D preserves the generated field.

Put \(x=\sqrt{1+24/j}>1,\ y=\sqrt{1-24/j}<1\), using positive square roots. The four possibilities for \(\alpha=c\beta^e\) are \(i(\pm x\pm y)/24\). Let \(K=\mathbb Q(ix,iy)=\mathbb Q(\alpha)\), the latter equality following by recovering the difference from the sum using \(x^2-y^2=48/j\). Write \(C=K(\mu_{2^\infty})\), adjoining all roots of unity of two-power order. This is an abelian extension of the rationals. In particular every conjugate of a real element is real.

If \(\alpha/c\) is nonsquare in C, then adjoining \(\beta\) to C has degree e. Indeed the extension is Galois with cyclic group acting by multiplication by e-th roots of unity, and any proper subgroup would fix \(\beta^{e/2}\) for \(e>1\). The same argument gives degree \(e/2\) if \(\alpha/c\) is square but no fourth power and \(e>1\). Consequently
\[
 [K(\beta)\cap C:K]\ \le\ [K(\beta):K]/[C(\beta):C]
\]
is at most one or two respectively. The case \(e=1\) is immediate since K is multiquadratic.

* If x is irrational, \(\alpha/c\) is nonsquare in C. Otherwise a real square would equal a positive rational multiple of \(x\pm y\), after multiplying by a root of unity. An automorphism flipping x sends this to a negative number, since x dominates y.
* For rational x, y is irrational by the hypothesis on \(j^2-576\). Put \(F=\mathbb Q(y)\), so \(K=F(i)\). The real part \(C^+\) is the compositum of F and the real two-power cyclotomic tower. Each finite real cyclotomic layer at conductor \(2^n,\ n\ge3\) is cyclic of degree \(2^{n-2}\), from the unit classes modulo sign, and its unique quadratic field is \(\mathbb Q(\sqrt2)\).

When \(F=\mathbb Q(\sqrt2)\), any square root in \(C^+\) of \(c'(x\pm y)\) with \(c'>0\) rational is in F or \(F(\sqrt{2+\sqrt2})\), the next layer. Hence \(x^2-y^2\) must be a rational square or twice a rational square, by taking norms. But writing \(y=r\sqrt2\) gives \(x^2+2r^2=2\), which makes x even with odd denominator by reduction modulo two and four after clearing denominators. Thus \(x^2-y^2=2(x^2-1)\) has two-adic valuation one and \(x^2-1\) is 3 modulo four. Both options fail. This rules out a square of \(\alpha/c\) in C even when \(K=\mathbb Q(\zeta_8)\).

If F differs from \(\mathbb Q(\sqrt2)\), then \([K(\zeta_{16}):K]=4\) since K intersects the cyclotomic field exactly in \(\mathbb Q(i)\). It is enough to rule out fourth powers. Suppose
\[
         v^4=c'(x+y),\qquad c'\in\mathbb Q_{>0},\quad v\in C^+ .
\]
This covers every sign and the factor i by conjugation and multiplication by a sixteenth root. Now \(v^2\) lies in F or in \(\sqrt2 F\) since the unique quadratic layer over F is \(F(\sqrt2)\). The second case contradicts total positivity under the automorphism changing only the sign of \(\sqrt2\). Hence \(v^2\in F\), and applying the same quadratic-layer argument to v makes \(\operatorname{Norm}_{F/\mathbb Q}(v^2)\) a rational square.

Write \(v^2=h+\ell y\) with rational \(h,\ell\). Set \(a=\operatorname{Norm}(v^2)/c'>0\). Then
\[
 a^2=2(x^2-1),\qquad 2h^2=c'(x+a),\qquad c'a\text{ is a square}.
\]
Thus \(2a(x+a)\) is square. With \(t=a/(x+1)>0\),
\[
 x=(2+t^2)/(2-t^2),\qquad a=4t/(2-t^2),
\]
and this forces a point of positive first coordinate \(U=2t\) on
\[
       E:\quad V^2=U(U^2+8U+8).
\]

### Descent on E

For \(E_{a,b}:v^2=u(u^2+au+b)\) with \(b(a^2-4b)\ne0\), use the rational two-isogeny to \(E_{-2a,a^2-4b}\) sending \((u,v)\) to \((v^2/u^2,v(b-u^2)/u^2)\). Applying the second isogeny back and rescaling by 4 and 8 gives doubling up to sign. The square class of u, with values 1 at infinity and b at \((0,0)\), is a homomorphism by the chord and tangent product of the three abscissas. Its kernel is the image of the dual map. Indeed a dual image has square u, and for \(u=s^2\ne0\) the preimage abscissas solve \(w^2-(2a+4u)w+(a^2-4b)=0\) with discriminant \(16(v/s)^2\). The preimage ordinate is \(\pm 2sw\). At the two-torsion point the same criterion reduces to b being square.

On E and \(E':v^2=u(u^2-16u+32)\) the possible square classes are \(\pm1,\pm2\), since negative valuations of u are even and positive valuations away from divisors of b are even. On \(E'\) the polynomial is negative for negative u. On E the class \(-1\) would give \(u=-(a/b)^2\) in lowest terms and the integer \(-a^4+8a^2b^2-8b^4\) would be square. It is 7 modulo eight for odd a, or 8 modulo sixteen for even a. This also excludes \(-2\) since the class 2 occurs at \((0,0)\).

Both groups therefore have coset representatives infinity and \((0,0)\) modulo the incoming isogeny, and each outgoing isogeny kills the latter point. Hence \(E(\mathbb Q)=\{O,(0,0)\}+2E(\mathbb Q)\). Finite generation by the Mordell–Weil theorem gives rank zero. The good reductions at 3, 5 and 7 have 2, 6 and 8 points, so injectivity of prime-to-characteristic torsion leaves only \(O,(0,0)\). This proves the claimed field obstruction.

## Individual specialization

Assume \(j=A/B,\ c=p/q\) with nonzero integer components below \(2^{60}\) in absolute value. For an integer \(D>1\) let \(T=cD^e\) with \(|T|\ge2^{83048000}\) and integral N as above. Take \(e=2^k,\ 0\le k\le12\). There is no solution to
\[
        U(D)^8+V(D)^8=0\bmod N,\qquad \gcd(V(D),N)=1
\]
in integer polynomials of degrees at most \(d=32768\) and coefficient magnitudes below \(2^{512}\).

Reduce \(U^8+V^8\) by
\[
 H(Z)=B^2q^4+A^2p^2q^2Z^{2e}+144A^2p^4Z^{4e}.
\]
Each step splits off the terms of degree below \(4e\), scales them by the leading coefficient, and replaces the entire higher part \(Z^{4e}P\) with \(-(B^2q^4+A^2p^2q^2 Z^{2e})P\). Degree falls by at least \(2e\) and the coefficient one-norm grows by at most \(2^{368}\). The final remainder has log-base-two one-norm below
\[
     H_0=8\cdot512+8\cdot16+1+368(4d/e).
\]
In all thirteen cases \((H_0+240)e<83048000-60\). Therefore \(D>2^{H_0+240}\). A nonzero remainder cannot vanish at D by dominance of its leading term, and its magnitude there is below \(2^{-240}D^{4e}<N\). Yet it is divisible by N because \(H(D)=B^2q^4 N\). So the remainder must vanish identically.

Every complex root of H would then annul both U and V by the sixteenth-root obstruction. H is separable, so its primitive part divides V over the integers. Its content divides \(B^2q^4\), forcing \(N\mid V(D)\), a contradiction.

## Checks

The replay tested every eleventh row of the 22,135 sorted quadruples. It used \(L=B\operatorname{oddpart}(X)Y\) and the smallest \(m=2\bmod4\) meeting the bit bound. All 2,013 labels gave the explicit eighth root. Exactly 1,014 had a negative symbol for 2,000,003. The four-way comparison, gcd test, Euler test and FLINT agreed on all of those. For each of the ten primes the program also formed an actual sixteenth root by modular powering.

Separately, 60 scaled polynomial examples gave 63 irreducible factors over the rationals, including three split substitutions. For each factor the code found a simple root modulo a prime \(p\not\equiv1\bmod16\). Hensel lifting embeds the corresponding field into \(\mathbb Q_p\), independently excluding a primitive sixteenth root. The code also checks the descent congruences, reductions and coefficient bounds.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_inverse.py
~~~
