# Two prescribed digits at the final Proth checkpoint

For all **7,572,086** survivors of the [column sieve](grid_affine_word_bands.md)
there is a single known target for the shorter power below. It has two
signed digits exactly half a grid length apart. The first example has
\(-456704\) at zero-based indices 4,980,735 and 13,369,343 and zero elsewhere.
This saves **6 to 24 terminal squares** over the Euler exponent, one more
than the [unlifted rotation rule](grid_affine_word_orbits.md). The prefix
still has over 332 million binary positions. The target alone gives no
decision about an untested candidate.

A further lift by a ratio of two digit vectors, even with individually
chosen positions and signs, is impossible when each vector has at most
**94,586** signed unit digits. The bound below also covers larger digit
magnitudes with a weighted sum-of-squares condition.

[Replay](grid_affine_word_orientation.py) · [Earlier rotated root](grid_parallel_roottower.md) ·
[Earlier orientation at one lower level](../../quartets/characters/README.md) ·
[Final square filter](grid_affine_word_window.md) ·
[Earlier Jacobi checks](grid_affine_word_characters.md)

## Exact single candidate and common power tests

Write \(D=2^{24}\), \(s=16k\) for even k and \(b=2^h u\) with u odd.
Put
\[
 d=\gcd(s,D),\quad w=s/d,\quad m=4d,\quad
 t=b^{D/(2d)}2^{(w-1)/2},\quad R=2t^2,\quad
 n=1+b^D 2^s=1+R^d .
\]
Here w is odd and \(d=2^{4+v_2(k)}\). Define
\[
 H=t(R^{d/4}-R^{3d/4}),\qquad
 a=\frac{3^d-1}{m},\qquad j=d-a+2d\,\mathbf 1_{t\equiv1\bmod3}\pmod m .
\]
Compute a modulo m using \(3^d\bmod m^2\) before dividing. The criterion is
\[
 \boxed{\qquad n\text{ prime}\quad\Longleftrightarrow\quad
 3^{(n-1)/m}=H^j\bmod n .\qquad}
\]
At every label \(H^2=R\bmod n\) by \(R^d=-1\), so \(H^{m/2}=-1\).
The integer a equals 1 modulo 4, starting at \(d=2\) and using
\(a_{2d}=a_d(1+2d a_d)\). Thus j is odd. Raising a pass to \(m/2\)
gives the standard base-three Proth congruence. Every prime divisor would
then be 1 modulo \(2^{hD+s}>\sqrt n\), proving sufficiency.

Let U be the lcm of all odd row parts. Replacing the exponent with
\(U^D 2^{hD+s}/m\) works too. The ratio \((U/u)^D\) is odd and equals
1 modulo m since \(m\le 2^{25}\) and the exponent of the odd units
modulo \(2^{25}\) divides D. A prime therefore keeps the target.
A pass at the modified exponent forces the same two-part in the order
of 3 as before. The calculation below proves the necessary prime target
for every power of two \(d\ge8\), \(4\mid t\), \(3\nmid t\). The grid
has \(v_2(t)\ge10\). Sufficiency uses the Proth size condition as well.

## Orientation of the lifted root

Let \(L=\mathbf Q(\zeta)\) with \(\zeta\) primitive of order m, and set
\[
 S=\zeta^{d/2}+\zeta^{-d/2},\quad S^2=2,\qquad
 \alpha=1-tS\zeta^{-1}.
\]
Pair embeddings sending \(\zeta\) to its opposite signs. They agree
on S, and each pair contributes a conjugate of \(1-R\zeta^{-2}\).
Hence \(\mathrm N(\alpha)=\Phi_{2d}(R)=n\). At a prime n the quotient
by \(\alpha\) is its prime field. In that quotient \(\zeta^2=R\),
\(\zeta=tS=H\). The m-th residue symbol \((3/\alpha)_m\) reduces to
\(3^{(n-1)/m}\).

Power reciprocity gives \((3/\alpha)_m=(\alpha/3)_m\) once the local
correction above 2 vanishes. The infinite places are complex and
\(n=2\bmod3\). We use the product formula for Hilbert symbols,
their tame evaluation, bimultiplicativity and Galois equivariance.
[Milne, Class Field Theory, VIII §§5.7–5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

### The dyadic correction

In the unique completion above 2 normalize \(v(2)=1\). Write
\(m=2^\ell\), and let \(\chi(z)=(z,3)_m\) be the local Hilbert
character. For an odd r and \(\sigma_r(\zeta)=\zeta^r\) one has
\(\chi(\sigma_r z)=\chi(z)^r\), since 3 is rational. We need
\(\chi(\alpha)=1\) even when the crude condition
\(v(\alpha-1)>\ell+1\) fails.

The 2-adic logarithm and exponential are inverse on this neighborhood.
Put \(Y_i=-(tS\zeta^{-1})^i/i\). Then
\(\alpha=\prod_{i\ge1}\exp(Y_i)\), and
\(v(Y_i)\ge 5i/2-v_2(i)>2\).

* For \(a'=v_2(i)\le\ell-3\) choose \(r=1+2^{\ell-a'-1}\). Then
  \(\sigma_r(\zeta^{-i})=-\zeta^{-i}\). For odd i, r is 1 modulo 8
  and fixes S. For even i, \(S^i\) is rational. Thus
  \(\beta_i=\exp(Y_i/2)\) satisfies \(\sigma_r(\beta_i)=\beta_i^{-1}\).
  Consequently \(\chi(\beta_i)^{r+1}=1\). Since \(v_2(r+1)=1\),
  \(\chi(\exp Y_i)=\chi(\beta_i)^2=1\).
* For \(a'\ge\ell-2\), \(i\ge2^{\ell-2}\) and
  \(v(Y_i)\ge2i>\ell+1\). Therefore
  \(\exp(Y_i)=\exp(Y_i/m)^m\), giving the same trivial character.

Continuity gives the result for the infinite product. This use of the
Galois action permits small dyadic valuations at the final columns.

### The two primes above three

The order of 3 modulo m is d, by \(v_2(3^{2^r}-1)=r+2\) for
\(r\ge1\). Its generated subgroup excludes \(-1\) modulo 8. The two
Frobenius orbits of primitive m-th roots can therefore be represented
by \(\xi,\xi^{-1}\) in \(\mathbf F_{3^d}\). Put
\(\delta=\xi^{d/2}+\xi^{-d/2}\), so \(\delta^2=-1\) in this field.
Write \(u_3=t\bmod3=\pm1\) and \(x=u_3\delta\xi\). Since \(u_3\delta\)
has order four, x is primitive of order m. Transporting the second
local output back to the first orientation inverts it. The product is
\[
 (\alpha/3)_m\longmapsto
 \left(\frac{1-u_3\delta\xi^{-1}}{1-u_3\delta\xi}\right)^a
 = x^{-a}\left(\frac{1+x}{1-x}\right)^a .
\]
Now \(3^{d/2}=1+m/2\bmod m\), so \(x^{3^{d/2}}=-x\). Since
\((1-x)^a\in\mu_m\), the last ratio to power a equals
\((1-x)^{a m/2}=\mathrm N_{\mathbf F_{3^d}/\mathbf F_3}(1-x)\).
For \(d\ge8\), \(x^{d/2}=\xi^{d/2}\), whose conjugate over
\(\mathbf F_3\) is \(\xi^{3d/2}\). Hence the minimal polynomial of x is
\[
 X^d-\tau X^{d/2}-1,\qquad \tau=\xi^{d/2}+\xi^{3d/2}=\xi^d\delta .
\]
Indeed it vanishes at x and x has degree d. Evaluating at 1 gives
\(-\tau\). Thus the product is
\(-\tau x^{-a}=-u_3\xi^{d-a}=\xi^j\) since \(a=1\bmod4\).
The global symbol is \(\zeta^j\), proving necessity.

At \(d=4\) the equality \(x^{d/2}=\xi^{d/2}\) fails. For instance
\(t=20\) gives the prime \(1+800^4\) and index 7 in place of 15.
The implementation enforces the degree, divisibility and residue
hypotheses when constructing grid digits.

## Exactly two digit positions

Let \(e(i)=\lceil si/D\rceil\), \(W_i=2^{e(i)}b^i\) and
\(r_i=W_{i+1}/W_i\). Use
\(A=(j-1)/2+d/4\) and \(I=(2A+1)D/(2d)\). Then
\[
 H^j=tR^A(1-R^{d/2})
      =\tfrac12(W_I-W_{I+D/2})\bmod n .
\]
The fractional part of \(sI/D\) is \(1/2\). Fold both indices modulo
D with a sign flip for each wrap. Each folded index i is positive and
\(W_i/2=(r_{i-1}/2)W_{i-1}\). The magnitudes are \(b/2\), except
at \(s=D/2\) where they equal b. The indices depend only on d,
because the two choices of j differ by \(2d\), negating the target.
For \(k<2^{19}\), \(D/(2d)\) is even and t modulo 3 depends only
on k. Thus the signs are shared across all rows of each such column.

A balanced half-digit may instead be negated with its sign carried to
the next digit. Check both encodings at each of the two positions. They
are nonadjacent and both have a successor. For the grid, even allowing
three extra units at position zero, the absolute balanced value is at
most \((n-1)b/(2(b-1))+3\) while the target is at most \((n-1)/b\).
Thus equality modulo n forces integer equality. Reading from the low
end modulo each radix leaves exactly these half-digit choices.

Call `matches_digits(state, base, shift)` on the balanced int32 vector
returned by the [native chain](grid_affine_word_split.py). Here shift
means s in bits. The comparator checks both signed digits and the
two successor digits before counting the nonzero entries of a possible
match. Both successors are in bounds since the folded indices are at
most D minus one. This requires no second full-size array.

## Why one more sparse lift fails

Take the formal shift base \(\beta\) satisfying \(2^s\beta^D=-1\)
over the complexes. Set \(l=D/(2d)\), \(B=\beta^l\), and use the
preceding construction with \(b=\beta\) to obtain a primitive m-th
root \(\eta=2^{(w-1)/2}B S\) where \(S^2=2\) is built from R.
The maximal abelian subfield of \(\mathbf Q(\beta)\) is
\(K=\mathbf Q(\eta)\).

Indeed B lies in K and is a nonsquare in **any** finite abelian
extension F of the rationals containing K. Otherwise adjoining
\(\zeta_{2m}\) to F gives a square root of \(\eta\) and hence one of S,
since \(2^{(w-1)/4}\in K\). This would put \(2^{1/4}\) in an abelian
extension, which is impossible since its real fourth-root field is
non-Galois. Now \(X^l-B\) remains irreducible over F. At each successive
quadratic step the norm of the new square root is minus its radicand,
a nonsquare because \(-1\) is a square. Thus the next step also has
degree two. Taking F first equal to K and then any abelian subfield
containing K proves the assertion. In particular
\([\mathbf Q(\beta):\mathbf Q]=2d l=D\) and there is no primitive
\(2m\)-th root in that field.

For an actual prime label, let \(P=\sum p_i W_i\) and \(Q=\sum q_i W_i\)
with integral coefficients and \(Q\ne0\bmod n\). If \(P/Q\) had order
\(2m\), its square would equal some odd power of H. For its folded
index \(0<I<D\) and sign \(\sigma\), this implies
\[
 2P^2-\sigma W_I Q(Q-W_{D/2}Q)=0\bmod n .
\]
Multiplication by \(W_{D/2}\) rotates with signed wrap and no weight
since s is even. The rotation J is orthogonal and \(J^2=-1\), hence
\(\|q-Jq\|_2=\sqrt2\|q\|_2\). When grouping products by output index
modulo D, the weight for a pair of places is at most 2 and for three
places at most 4, by the ceiling definition of e. The second term uses
one fixed place. Cauchy–Schwarz bounds every resulting coefficient by
\[
          4\|p\|_2^2+4\sqrt2\|q\|_2^2 .
\]
Below b, every coefficient has magnitude at most \(b-1\). The integer
sum has magnitude at most \((b-1)\sum W_i\le n-2\), so it must vanish.
Reducing successively by the radices forces all coefficients to vanish.
The same polynomial identity would hold at \(\beta\) because the
formal place products obey identical reductions. The polynomial for Q
cannot vanish there since its degree is less than D. Thus \(P/Q\)
would furnish the excluded primitive \(2m\)-th root in the formal field.
At the minimum base 913408 the bound allows 94,586 signed unit digits
in each vector. It permits adaptive choices of all positions and signs.
Dense targets and procedures avoiding this checkpoint remain open.

## Checks

The [script](grid_affine_word_orientation.py) checked both residue
fields and both signs at seven degrees, giving 28 symbol comparisons.
On 233 reduced Proth labels, both the lifted target and ordinary
Euler congruence agreed with FLINT, including 17 proven primes. Eight
of those primes were below the direct dyadic logarithm threshold.
It checked 20 reduced layouts, 80 tie encodings including a carry
into the last position, 400 sign or digit perturbations, 160
coefficient bounds and all 262,144 even columns
at full parameter size. Ten native chains used 8,514 updates, saving
62 terminal squares. Every residue agreed with GMP. The digit check
accepted all five FLINT primes and rejected all five composites. At the
full parameters only the digit targets and small exponents were
evaluated. One run took 0.71 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_orientation.py
~~~
