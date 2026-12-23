# One log for arbitrary shifted integers and fractions

Fix \(M=332192807\), \(s=3073+6i\) for \(0\le i<2^{26}\),
\(k=29s^2\) and \(n=1+k2^M\). Take **both** kinds of words
\[
 \pm2^e a,\quad 1\le a<2^L,\quad L=83{,}048{,}193,
 \qquad
 \pm2^e a/b,\quad 1\le a,b<2^R,\quad R=41{,}524{,}096.
\]
Each exponent is arbitrary in \(0\le e<M\), independently for
each word. Use numerators and denominators coprime to \(n\).
The test of coprimality can itself expose factors.

For every such \(n\), including composites, a single map from
these residue classes to \(\mathbb Z/2^M\) satisfies
\[
 \begin{aligned}
 \lambda(3)&=1,\qquad \lambda(-1)=2^{M-1},\qquad
 (-1)^{\lambda(A)}=(A/n),\\
 AB=\epsilon CD\bmod n
 &\quad\Longleftrightarrow\quad
 \lambda(A)+\lambda(B)=
 \lambda(C)+\lambda(D)+\lambda(\epsilon)\bmod 2^M
 \end{aligned}
\]
for **all** words \(A,B,C,D\) in the union and
\(\epsilon=\pm1\). Here \((A/n)\) is the Jacobi symbol and
\(\lambda(1)=0\). This rules out detecting a composite by
inconsistency of these constraints. [Replay](proth_cm58wraplogrational.py)

If \(n\) is prime, genuine discrete logs in its group of order
\(k2^M\) preserve equalities after projection to the dyadic part.
Three is a nonsquare since \(n=17\bmod24\), so its projected log
is odd and can be scaled to one. **Inequalities can require the
odd part of a genuine log.** The displayed converse is an extra
property of the constructed assignment. It shows that even a
system demanding separation of these products in the dyadic part
admits a solution. One can give this assignment a zero odd
component by CRT. Additional group constraints or actual modular
powers can carry further information.

## The lift for mixed products

Use the group of signed rational units at \(n\), quotient by the
single generator \(-k2^M\), and denote this quotient by \(G\).
Reduction modulo \(n\) descends to \(G\). For a signed comparison,
form the ratio of the two sides and invert it if necessary to give
the shift a nonnegative sign. The ratio has the form
\[
 \sigma 2^S x/y,\qquad \sigma=\pm1,\quad 0\le S<2M,\quad
 1\le x<2^U,\quad 1\le y<2^V.
\]
With \(j,l\) integer words on the numerator and denominator sides,
respectively, the remaining words are fractions. Thus
\[
 U=jL+(4-j-l)R,\qquad V=lL+(4-j-l)R,\qquad 0\le j,l\le2 .
\]
Since \(L=2R+1\), we have
\(U+V=8R+j+l\le M-35\) and \(\max(U,V)\le3L<M-1\).

Write \(S=qM+r\), \(q=0,1\), \(0\le r<M\), and
\(h=\lfloor\log_2 k\rfloor\). If the ratio is one modulo \(n\),
there are two ways to move powers across the equality.

* When \(r\le M+h-U-1\), use
  \(2^r x\equiv\sigma(-1)^q k^q y\bmod n\).
  The magnitudes are bounded above by \(2^{M+h-1}\) and
  \(k2^V\), both below \(n/2\).
* Otherwise \(r\ge M+h-U\). Use
  \(x\equiv\sigma(-1)^{q+1}2^{M-r}k^{q+1}y\bmod n\).
  The right side has magnitude below
  \(2^{U+V-h}k^{q+1}<2^{U+V+1}k\), also below \(n/2\).
  The left side is below \(2^{3L}<n/2\).

Either congruence is an integer equality. Undoing the move in
\(G\) proves the original ratio is one there. This argument
allows large differences between the two unshifted operand sizes.
Taking \(B=D=1\) also shows that different descriptions of the
same residue have identical lifts in \(G\).

## A free quotient with fixed parity

Write \(c_p=v_p(k2^M)\). Here \(s<29^6\), so
\(c_{29}\in\{1,3,5,7,9,11\}\). Each is coprime to \(c_2=M\).
The valuation vector \(c\) is primitive. Also \(c_3=0\) since
\(s=1\bmod3\). Complete \(c\) to an integral basis among the
prime coordinates other than three. This can be done first in
coordinates 2 and 29 by Bézout, then adding the other components
of \(c\) to that basis vector. Choosing its signed representative
to be \(-k2^M\) leaves the sign element free of the relation.
Thus \(G\) is a free abelian group times \(\{1,-1\}\), with three
as one of its free generators. Only finitely many primes are
needed for this finite panel and the relation.

The Jacobi character factors through \(G\), is positive on
\(-1\), and is negative on 3. Assign \(\lambda(-1)=2^{M-1}\)
and \(\lambda(3)=1\). Independently on each remaining free
generator, choose a uniform residue modulo \(2^M\) with the
prescribed Jacobi parity. Every assignment preserves all the
equalities above. We next bound the chance that even one unequal
comparison acquires log difference zero.

## Bounds for the inequalities

For a ratio as above let \(v_p\) be its valuation at \(p\).
For each \(p\ne2,3\), the integer functional
\[
 D_p=Mv_p-c_p v_2
\]
annihilates \(c\), three and the sign. If every \(D_p\) vanishes,
subtracting the three-coordinate leaves a rational multiple of
\(c\), necessarily integral by primitivity. The ratio in \(G\)
is then \(\pm3^a\) with \(|a|\le3L\). Only the identity among
these can have log zero. A nonidentity residue always has a
nonidentity lift.

Otherwise some \(D_p\ne0\). Using \(k<2^{63}\) gives
\[
 |D_p|\le M(3L)+64(2M+3L)
       =82{,}764{,}095{,}512{,}775{,}605<2^{57}.
\]
Let \(t\) be the minimum two-adic valuation of the nonzero
coefficients on the random generators. Since \(2^t\) divides
each \(D_p\), \(t\le56\). Conditional on all random logs except
one attaining this minimum, the log of the ratio is uniform on
a coset of \(2^{t+1}\mathbb Z/2^M\). Its probability of being
zero is at most \(2^{t+1-M}\).

For \(t=0\) sum over the nine rectangles and count the possible
ratios themselves. There are fewer than \(4M\) choices of sign
and shift together. The failure probability is at most
\[
 8M \sum_{j,l=0}^2 2^{U+V-M}
 = \frac{8M(1+2+4)^2}{2^{39}} <0.237 .
\]
Counting the four original shifts independently would overcount
these ratios.

For \(t\ge1\) every \(v_p\) with \(p\nmid6k\) is even, since
the relation, the sign and three have zero valuation there.
Reduce \(x/y\) to lowest terms. Each part is a square times a
squarefree divisor of \(6k<2^{67}\). There are at most
\(2^{67+U/2}\) choices for the numerator and \(2^{67+V/2}\)
for the denominator. With \(4M<2^{31}\), nine rectangles and
the individual bound \(2^{57-M}\), the failure probability is
below
\[
 2^{31+4+134+57+(M-35)/2-M}=2^{-166096195}.
\]
The two bounds sum to less than one, proving simultaneous
existence. This probabilistic argument establishes consistency
without computing a log table of prize size.

## Direct controls

At \(M=67\) use the same family with \(L=5,R=2\) and the full
range of shifts. Both controls are composite. The script sets
parities by Jacobi, fixes the log of three, and solves the
relation for the log of 29, whose coefficient is odd. It checks
both directions by dictionaries from signed product residues
to log sums and from log sums to signed product residues.
The 35 distinct positive fractions before shifting yield
\(2\cdot35^2\cdot133=325{,}850\) entries per control by visiting
every sum of two shifts. Both dictionaries agree throughout.

| Index | Proper divisor | \(c_{29}\) | Distinct signed products |
|---:|---:|---:|---:|
| 0 | 37 | 1 | 36,450 |
| 5 | 313 | 3 | 36,450 |

The arithmetic checks cover all nine prize-size rectangles, the
two shift branches, all possible \(c_{29}\), and both probability
bounds. The replay used 0.165 internal CPU seconds on one
low-priority thread, 0.37 seconds elapsed and 34,521,088 peak
resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wraplogrational.py
~~~
