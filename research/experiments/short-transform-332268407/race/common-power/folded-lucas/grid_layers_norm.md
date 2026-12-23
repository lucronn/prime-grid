# A shorter elliptic point certificate for 32 exponent layers

For every candidate in the [32 layers](grid_proth_windows.md),
**47,742,164 elliptic doublings** suffice to check a supplied point.
A size bound alone on the corresponding quadratic norm takes about
83 million doublings. A single eight-bit window of the shared lcm
supplies the stronger bound for all 268,435,456 candidates.

The projective doubling formulas below cost 238,710,820 modular
products counting squares. The [original scalar certificate](grid_proth_gap.md)
takes 95,484,302 squares in layer zero. Generating the elliptic point
adds a scalar multiplication and more doublings. This arithmetic
schedule costs more than the direct Proth calculation.

[Replay](grid_layers_norm.py)

## The norm exclusion

Write \(A=6j+5=d r^2\) with squarefree \(d\), and use
\(L=\operatorname{lcm}_{i\le50331647,\ (i,6)=1}i\). Set
\[
 D=2d,\quad u=93482100+t,\quad S=2^uL/(dr),\quad
 n=1+DS^2,\quad \omega=\sqrt{-D},\quad \pi=1+S\omega .
\]
The even squarefree \(D\) has \(10\le D<2^{27}\) and \(r<2^{13}\).
All prime divisors of \(n\) avoid \(6D\) and split in
\(\mathbb Z[\omega]\), since \(-D\equiv S^{-2}\) there.

Take \(k=47742164,\ R=2^k,\ M=166096420+t\).
Then \(|\pi|<2^M\) by the bit length of \(L^2\) and \(A\ge5\).
Put \(G=2^{M-3k}\), \(\delta=2k-u-1\). The replay verifies
\[
 G\ge1,\quad 4k\ge M+6,\quad k\le u,\quad 2u\ge M,\quad \delta\ge0,
\qquad
 2^{32}G^2\le 2^{u+1-k},\quad 2^{46+\delta}G^2\le 2^{k-2}.
\]
The bits of \(L\) at positions \(k-1\) through \(k-8\) read
**10010000**, giving \(\operatorname{dist}(L,R\mathbb Z)>R/4\).

**No proper prime divisor of \(n\) has a generator congruent to 1
modulo \(R\) in this quadratic ring.** Otherwise that generator or
its conjugate divides \(\pi\), by splitting and the ideal norm.
Its cofactor is also 1 modulo \(R\). Write
\[
 \pi=\alpha\beta,\quad \alpha=1+R(a+b\omega),\quad
 \beta=1+R(c+e\omega),\qquad |\alpha|\le|\beta|.
\]
Both \(b,e\ne0\), since an integer factor divides the real part 1.
The real part gives \(a+c=Rz\), \(ac-Dbe=-z\).

If \(z=0\), then \(a^2=-Dbe\). Divide \(b,e\) by their positive
gcd \(w\). Exactly one quotient is even, since \(v_2(D)=1\).
The imaginary part \(S/R=b+e+Ra(e-b)\) then has valuation
\(v_2(w)\). Both factors have magnitude at least \(\sqrt D\,2^u\),
contradicting \(|\pi|<2^M\le2^{2u}\).

Otherwise \(|a|\le(2^{M/2}+1)/R<R/2-1\), so
\(|1+Rc|\ge R^2/2\) and \(|\alpha|<2GR\). Consequently
\(|a|,|b|<4G\). Since \(|\alpha|\ge R\), also
\(|\beta|<GR^2\), giving \(|z|<4G\).
Eliminate \(e\) using \(Dbe=z(1+Ra)-a^2\). The imaginary part becomes
\[
 \frac{2^{u+1-k}bL}{r}
   = z-a^2+Db^2
     + R(2az-a^3-Dab^2)+R^2 z(a^2+Db^2).
\]
As \(r\mid L\) and \(u+1-k\le k\), the first three terms
\(z-a^2+Db^2\) form a multiple of \(2^{u+1-k}\).
Their absolute sum is below \(2^{32}G^2\), hence \(z=a^2-Db^2\).
It follows that \(B=b/2^\delta\) is integral because \(L\) is odd, and
\[
 BL=r\big[a^3-3Dab^2+R(a^4-D^2b^4)\big].
\]
Modulo \(B\) this gives \(B\mid r a^3(1+Ra)\).
A common divisor of \(B\) and \(1+Ra\) divides both coordinates
of \(\alpha\) and hence the real part 1 of \(\pi\).
Thus \(B\mid r a^3\), and both coefficients on the right divide
exactly by \(B\). This yields
\[
 \operatorname{dist}(L,R\mathbb Z)
 \le |ra(z-2Db^2)/B|
 \le r|a|\big(|z|+2D\,2^\delta|b|\big)
 <2^{46+\delta}G^2\le R/4 ,
\]
contradicting the window. This argument uses ordinary ideal
factorization and allows a nontrivial class group.

## A point on a maximal CM curve

Supply a Montgomery coefficient \(C\) and projective abscissa
\((X:Z)\). Require \(6(C^2-4)\) a unit and
\[
 H_{-4D}\left(256(C^2-3)^3/(C^2-4)\right)=0\bmod n ,
\]
where \(H\) is the Hilbert class polynomial. On the curve
\(y^2=x(x^2+Cx+1)\) double the abscissa \(k\) times. Require the
last numerator zero and the last denominator a unit. With
\(U=(X+Z)^2,\ V=(X-Z)^2,\ W=U-V\), one doubling gives
\[
 (X':Z')=(UV:W(V+((C+2)/4)W)).
\]

At each prime \(p\mid n\) the abscissa belongs to the curve or
its quadratic twist, whose doubling maps agree. The unit check
excludes invalid projective coordinates throughout. The final point
is the nonidentity point \((0,0)\), so the initial point has order
\(2^{k+1}\). Ordinary CM reduction at the split prime \(p\nmid 2D\)
gives exact endomorphism ring \(\mathbb Z[\omega]\), and Frobenius
\(\rho=x+y\omega\) of norm \(p\).

Put \(\ell=\min(v_2(x-1),v_2(y))\), allowing infinite valuation at
zero. The group contains all \(2^\ell\)-torsion since
\(2^\ell\mid\rho-1\). Its order \((x-1)^2+Dy^2\) has valuation
either \(2\ell\) or \(2\ell+1\), since the two summands have
valuations of opposite parity when nonzero. The two cyclic factors
of its 2-primary subgroup therefore have exponents at most
\(2^{\ell+1}\). The point forces \(\ell\ge k\), hence
\(\rho\equiv1\bmod R\). The norm exclusion forces \(p=n\).

## Selecting a starting point at a prime

At prime \(n\), the two twists have Frobenius \(\pm\pi\) up to
conjugation. Choose a maximal CM invariant and the unique horizontal
2-isogeny, using the level-zero edge in the
[modular parameter calculation](grid_companion_cmshort.md).
Put its kernel at \((0,0)\) in Legendre coordinates
\(y^2=x(x-1)(x-\lambda)\). If \(v\) is the edge parameter, then
\(v=16(1-\lambda)^2/\lambda\). All the invariants here are rational
since \(\pi\) is principal, and the correct twist contains full
4-torsion. In this twist all differences of the three roots are
squares by the halving criterion for rational 2-torsion and
\(-1\) is a square. Rescaling the second root to 1 preserves the
twist and makes \(\lambda\) a square.

Choose any \(x\) for which **both \(x\) and \((x-1)(x-\lambda)\)
are nonsquares**. Their product is a square, so this gives a rational
point. The condition on \(x\) excludes the image of the dual
2-isogeny by the usual 2-descent map. On the target and the source
the 2-primary group has cyclic factors of orders \(2^u,2^{u+1}\),
since \(\pi-1=S\omega\). Multiplication by \(2^u\) on that group
has image the kernel of the ramified ideal \((2,\omega)\). Indeed
multiplication by \(\omega\) kills that image since the odd part
of \(S\) acts invertibly. The dual kills the corresponding horizontal
kernel, so its index-two image is precisely the subgroup with
2-part of order at most \(2^u\). Every selected point therefore has
maximal 2-part. Exactly \((n-1)/4\) abscissas qualify.

For \(s^2=\lambda\) use \(C=-(1+\lambda)/s\) and abscissa \(x/s\).
The odd part of the group exponent divides \(L/r\), since
\(DS=(L/r)2^{u+1}\) annihilates the group by \(\pi-1=S\omega\).
Multiply by \(L/r\) using a differential ladder and then double
\(u-k\) times. This gives the required witness.

Each ladder bit after the first uses one differential addition and
one doubling, ten modular products counting squares. In layer zero
at \(r=1\) the full schedule uses 72,614,320 such bits, an initial
doubling and 93,482,100 further doublings, totaling **1,193,553,705**
products before curve and seed setup. A faster way to generate the
point would be needed for a search advantage.

## Can a smaller CM endomorphism replace the scalar?

At a prime, the scalar above has **minimum degree among all CM
endomorphisms** \(\gamma\) that work on every selected point of the
chosen curve. The abscissa map of such an endomorphism has degree
at least
\[
                 \deg\gamma\ \ge\ (2^{u-k}L/r)^2.
\]

Indeed the selected rational points form a coset of an index-two
subgroup. Let \(F=[2^k]\gamma\). If \(F\) sends this entire coset to
the same horizontal point of order two, differences show that \(F\)
kills the subgroup. Thus \(F(E(\mathbb F_n))\) has order two.
The endomorphism \([2]F\) kills all rational points and factors
through the separable map \(\rho-1\). Write
\[
                   [2]F=\eta(\rho-1).
\]
Then \(F(E(\mathbb F_n))=\eta(E[2])\). For a rational point \(P\)
choose \(Q\) over the algebraic closure with \(2Q=P\). Its image is
\(F(P)=\eta((\rho-1)Q)\) and \((\rho-1)Q\in E[2]\). Conversely every
2-torsion point occurs as \((\rho-1)Q\) by surjectivity, and
\(2Q\) is then rational.

On \(E[2]\), \(\omega\) is a nonzero square-zero operator, since
\(\omega^2=-D\) and \(\omega/2\) is outside the endomorphism ring.
For \(\eta=a+b\omega\) to have rank one there, \(a\) must be even
and \(b\) odd. Hence \(\deg\eta=a^2+Db^2\ge D\), attained only at
\(\pm\omega\). Taking degrees and using \(\deg(\rho-1)=DS^2\)
proves the bound with equality for the proposed scalar.

For layer zero at \(r=1\), the minimum abscissa degree has
236,708,513 bits. A rational formula in the variable abscissa with
binary products, sums and quotients needs depth at least 236,708,513
when it implements the global rational map. Each operation at most
doubles the maximum numerator and denominator degree, and the
minimum degree is above \(2^{236708512}\). Appending \(k\) explicit
doublings adds \(2k\) levels to this degree budget, giving
332,192,841 in total. This argument covers global endomorphisms.
A method specialized to a single selected point could have different
costs.

## Checks

The replay verified all 32 sets of full-size inequalities and the
common window. For eight small primes it tried all 13,592 qualifying
abscissas. At 1,024 scaled inputs spanning 32 layers the norm
inequalities held and FLINT agreed with Proth's test. Four points
on each of 19 primes from 279 to 329 bits passed. Doubling the
supplied witness caused rejection in all 13,668 cases. Direct
matrix enumeration on the two-dimensional space over \(\mathbb F_2\)
checked 3,615 elements of norm at most \(D\) for 81 discriminants.
Only \(\pm\omega\) attained the required image.

The single-thread run used 1.381 internal CPU seconds, 1.67 elapsed
and 337,723,392 bytes peak resident memory. The checks at prize size
concern the common parameters. The actual prime locations remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_layers_norm.py
~~~
