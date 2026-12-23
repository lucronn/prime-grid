# Cancelling the complete trial screen at the original signed label

## Protocol · 2026-12-19

At \(n=2K+1=332981293,\ H=n+2\), test whether the
[primitive word count](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
at every \(N=2^H-z^2>0,\ z=1\bmod4\) is even
whenever any prime through \(2^{45}\) divides \(N\).
Include the ends of the complete shell, without a deep
address or a size restriction. In particular require a
proof for \(N=p^a\), where changing a local orientation
alone can be invisible modulo simultaneous conjugation.
Try to exclude all such bases by an elementary bound for
the order of a prime above two and a congruence on the
coefficient of a trace power. Price the strongest cutoff
certified by these inequalities.

For distinct trial divisors predict commuting flips on
the primitive representations of one label and an exact
bound on the order of intersections needed at any binary
precision. Check direct even spins and every set of trial
primes in \(\{7,17,23,31,41\}\) at \(K=3,\ldots,8\),
then \(9,\ldots,12\). Retain the prime powers in these
checks. Compare integer exclusion and binary exclusion
at every label and all low signed classes at depths two
through six. Check the local flips by constructing roots
at the original \(N\) and changing their signs by CRT.
Test ordinary words, fixing the last sign and asking
for one more binary digit as controls. Require a small
counterexample if a control is rejected.

At the production height check the three possible
power multipliers, the linear term of their recurrence,
and the reduced-form summatory bounds by small integer
calculations. A first estimate by plain divisor counting
reached 49 bits. After excluding multiples of five and
correcting the factors at two and three, test \(2^{52}\)
and \(2^{53}\) independently. No production powers,
large trial masks, model fitting or accelerator work.

## The entire physical screen disappears modulo two

Let \(K=166490646,\ n=2K+1=332981293,\ H=n+2\).
Take **all** signed \(z=1\bmod4\) with \(z^2<2^H\).
Write \(N_z=2^H-z^2\) and
\[
     R(N)=\#\{(u,v)>0:2u^2+5v^2=N,\ (u,v)=1\}.
\]
This counts [primitive even words](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
of that label after including both final signs. For
every subset \(\mathcal P\) of primes at most \(2^{52}\),
and **any** integer weights \(a_z\) depending on the
label, one has
\[
 \boxed{\displaystyle
 \sum_z a_z R(N_z)
       \prod_{p\in\mathcal P}[p\nmid N_z]
       \equiv\sum_z a_z R(N_z)\pmod2 .}                       \tag{1}
\]
The statement is pointwise in \(z\). In particular the
weights may select any signed residue or any collection
of positions, including those outside the proof range.
Every trial-hit intersection has parity zero separately.
This permits dropping all the trial events together
before a full primitive parity calculation, including
TF40, TF42 and TF45. It does not drop the gcd test.

### A simultaneous pairing at the original norm

Here \(N=N_z=7\bmod8\) is prime to five. If \(N\) is
a square modulo five the count is zero. Otherwise
the primitive pairs correspond bijectively to
\[
      b^2=-10\bmod N,\qquad b\sim-b .
\]
The map takes \(b=\pm 2u/v\bmod N\), with \(v\)
invertible by primitivity. For injectivity, a collision
implies \(N\mid u_1v_2\pm u_2v_1\), but the absolute
value is at most \(N/\sqrt{10}\) by Cauchy–Schwarz.
Thus the two positive pairs agree. Conversely
\([N,2b,(b^2+10)/N]\) is a primitive form of
discriminant \(-40\). The reduced forms are \([1,0,10]\)
and \([2,0,5]\), by leading coefficient at most three.
Only the second can represent \(N\) modulo five.
If the two substitution columns are \((u,v),(a,h)\)
with \(uh-av=1\), then \(b=2ua+5vh\) and
\(bv=Nh-2u\). Taking absolute values recovers the
claimed root up to sign.

At each \(p^e\parallel N\), change the sign of the
root modulo \(p^e\) and leave every other component
unchanged. These commuting involutions are well-defined
on the quotient by the simultaneous sign. In particular,
if \(N\) has another prime factor, the change at \(p\)
has no fixed point, since all roots are units. This
pairs trial hits without changing \(N\), the signed
address, or any of the other trial outcomes. If roots
exist their total count after pairing by global sign is
\(2^{\omega(N)-1}\), agreeing with the
[primitive count](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md).
It remains to exclude a power of one small prime.

## No small prime base anywhere on the shell

Suppose \(N=p^{2a+1}\), allowing \(a=0\). Then
\(p=7\bmod8\), and we need only consider a nonsquare
\(p\bmod5\). In the maximal order of
\(\mathbb Q(\sqrt{-p})\) the element
\[
              (z+p^a\sqrt{-p})/2
\]
has odd trace and norm \(2^n\). Since two splits,
its ideal is a pure \(n\)-th power of a prime
\(\mathfrak p\) above two. Thus \(h\), the order of
the class of \(\mathfrak p\), divides \(n\), as in the
[trace lifts](quadratic_line_radius_strip_singular_grid_order.md).

### The order is exactly \(n\)

If \(h<n\), take a prime \(\ell\mid n/h\) and
\(d=n/\ell\). Here
\[
 n=43\cdot1429\cdot5419,\qquad d\ge61447,\qquad
 \ell\ne p,\qquad v_2(\ell-1)\le2.
\]
All three prime factors are three or five modulo eight.
Let \(\alpha=(x+v\sqrt{-p})/2\) generate
\(\mathfrak p^d\). Both coordinates are odd since
the reductions at the two primes above two are zero
and one. The only units are signs. Writing \(Q=2^d\),
the imaginary coordinate of \(\alpha^\ell\) gives
\[
 |v U_\ell|=p^a,\quad
 U_j=\frac{\alpha^j-\bar\alpha^j}{\alpha-\bar\alpha},
 \qquad U_0=0,\quad U_1=1,\quad
 U_{j+1}=xU_j-QU_{j-1}.
\]
At the prime above \(p\) the geometric quotient is
\(\ell\alpha^{\ell-1}\) modulo that prime, a unit.
Therefore \(U_\ell=\pm1\). But
\(U_\ell=x^{\ell-1}\bmod 2^d\), so it equals plus
one by reduction modulo eight.

Since \((\ell-1)/2\) has at most one factor of two,
\(x^2=1\bmod 2^{d-1}\). Indeed odd powering is
bijective on the units and \(x^2+1\) has valuation
one. Thus \(x=1\) or \(-1\bmod2^{d-2}\). From
\(|x|<2^{d/2+1}\) we get \(x=\pm1\) as an integer.
Now the recurrence to first order in \(Q\) gives
\[
 U_\ell=x^{\ell-1}-(\ell-2)Qx^{\ell-3}
          =1-(\ell-2)Q\bmod Q^2 ,
\]
contradicting \(U_\ell=1\) since \(\ell-2\) is odd.
This proves \(h=n\) without any bound on \(p\).
The factorization of the height matters. For example
at \(n=7,\ z=13\), the label \(343=7^3\) is a true
odd primitive term and the ramified-prime step fails.

### The class number bound through 52 bits

For \(p\le2^{52}\) every reduced form of discriminant
\(-p\) has leading coefficient \(A\le X=
\lfloor\sqrt{2^{52}/3}\rfloor=38745320\), and in
fact \(A\le\sqrt{p/3}<p\). Since \((-p/5)=-1\),
five cannot divide \(A\). For each \(A\) there are
at most \(2^{\omega(A)}\) possible middle coefficients
in \((-A,A]\), by \(b^2=-p\bmod4A\). Each odd
prime power contributes at most two roots, and when
two divides \(A\) the four roots modulo
\(2^{v_2(A)+2}\) reduce to two modulo
\(2^{v_2(A)+1}\).

Put \(D(X)=\sum_{a\le X}\tau(a)\) and
\(D_5(X)=D(X)-2D(X/5)+D(X/25)\), using floors.
The latter counts ordered products with neither
factor divisible by five. At two and three replace
the local divisor count \(e+1\) by its difference
with the count two exponents earlier. This gives
two at every positive exponent and one at zero.
The other prime powers still majorize two choices.
Consequently
\[
 \begin{split}
 h\le h(-p)&\le\sum_{\substack{A\le X\\5\nmid A}}2^{\omega(A)}
       \le\sum_{j\mid6}\mu(j)D_5(X/j^2)\\
      &=316879582<332981293 .
 \end{split}                                                   \tag{2}
\]
The hyperbola identity
\(D(X)=2\sum_{j\le\sqrt X}\lfloor X/j\rfloor
-\lfloor\sqrt X\rfloor^2\) suffices to check this.
At \(2^{53}\) the same upper bound is 456,237,970,
too large for the contradiction. Equations (1) and
(2) now hold without constructing the large norm.

## Precision and scope

For the [signed child differences](quadratic_line_radius_strip_singular_grid_cmspinimbalance.md)
take \(a_z\) to be the signed difference of two
child indicators. Every such integer changes by
an even number. More generally at order \(2^j\),
the difference of the two primitive root-of-unity
sums belongs to \(2\mathbb Z[\xi]\). Thus all
coefficients below order \(2^{j-1}\) in \(\xi-1\)
agree. If one valuation is below this threshold,
the other is identical. This conclusion requires
the full pair of terminal branches.

For an integer answer modulo \(2^b\), an intersection
on \(k\ge1\) distinct trial primes contributes a multiple
of \(2^{\max(1,k-1)}\). This follows from the root
count and the single-base exclusion. Inclusion-exclusion
through order \(b\) therefore suffices modulo \(2^b\),
and even the first order can be omitted at \(b=1\).
For higher precision the pairings need not cancel.
At \(K=3,\ z=-15,\ N=287=7\cdot41\) there are two
primitive representations, with root classes 61 and
103 in opposite last-sign slices. Trial division by
seven changes the full count modulo four, and changes
the parity on each fixed slice. At \(K=4,\ z=5\),
\(N=2023=7\cdot17^2\) has a single ordinary
representation, which is imprimitive.

On the [actual target windows](quadratic_line_radius_strip_singular_grid_cmspinprimitivefold.md)
the deeper congruence \(N=-1\bmod2^{K-W}\) already
excludes proper powers. All their \(N>2^{H-25}\),
so any lower trial cutoff leaves the primitive parity
unchanged there. The new complete-shell statement
also covers the ancestors with no such bound on
their signed inputs. It allows an exact scalar parity
algorithm to bypass the trial-prime products, provided
it can compute the original primitive sum. No price
for that input follows. The physical terminal sieve
still identifies the candidates for the decoder.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspintrialjoin.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.py)
checked 8,184 words, including 7,761 primitive words,
and 11,574 signed labels. Of 5,642 trial-hit labels,
three required single-base corrections including one
proper power. All 5,495 local root flips and 1,086
commutation checks passed. All 34,944 subset comparisons
over 1,092 occupied low cells matched the original-label
formula and integer inclusion-exclusion. The class-bound
pilot and replay used **.19 M4 CPU seconds**, .21 summed
wall, peak RSS 20,578,304 bytes. No production search,
training, accelerator or cloud.
