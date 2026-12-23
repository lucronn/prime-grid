# Can the checkpoint be built backwards with a few binary shifts?

On the [Proth block after the second sieve](../aggregate-collision/result.json),
642 of 8,386,358 inputs have a direct formula for the residue one squaring
before the expected final value. Five of those have a formula two
squarings back. These formulas predict the target if the input is prime.
They hold as roots of unity even on composites.

For both this block and the [Riesel survivors](transfer.md) the next
missing reverse step on a prime cannot be written as a ratio using
**ten or fewer shared binary shifts with 64-bit coefficients**.
The bounds below also cover direct jumps of several levels. They
weaken with each additional level. They do not rule out a direct
jump to the [83-million-step certificate](suffix.md).

## Direct residues on the Proth block

Write
\[
 n=1+k2^m,\quad k=5^{24}(6j+1),\quad m=332192752,\quad 0\le j<2^{27}.
\]
If \(6j+1=w^D\) for \(D=2\) or 4, set \(Y=5^{24/D}w2^{m/D}\).
Then \(n=Y^D+1\) and \(Y\) has order \(2D\) at every prime divisor.
Let \(u\in\{1,-1\}\) be \(Y\bmod3\). Specializing the
[power reciprocity calculation](../../quartets/characters/README.md)
at orders four and eight gives
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 3^{(n-1)/(2D)}\equiv
 \begin{cases}
 -u Y&D=2,\\
 uY^3&D=4
 \end{cases}
 \pmod n.
\]
Indeed at order eight the index in that derivation is 3 or 7, and
\(Y^4=-1\). The powers of two dividing \(Y\) exceed the required
dyadic cutoff. For sufficiency, raising the congruence to \(D\)
gives the ordinary Proth proof. Predicting the right side removes
one or two terminal squarings. Evaluating the left side is still expensive.

| Power dividing the multiplier exponents | Positions | After trial to \(2^{27}\) | After trial to \(2^{28}\) |
| --- | ---: | ---: | ---: |
| Square | 9,459 | 662 | 642 |
| Fourth power | 56 | 5 | 5 |
| Eighth power | 4 | 0 | 0 |

The rows are nested. The five fourth roots of \(6j+1\) are
31, 77, 95, 119 and 143. Verifying the prediction modulo the archived
divisor ruled out all 20 square cases removed in the second band.
Those exclusions were already in the archive.

## Sparse formulas and the two target equations

In the rest of this note take \(D\) to be the largest of 1, 2, 4
for which the Proth multiplier \(k\) is a \(D\)-th power. Since no
eighth powers survived, some odd prime has valuation in \(k\)
divisible by \(D\) but not \(2D\). On the Riesel block use \(D=1\),
\(m=332192808,\ k=2^{30}+1+6j\), and \(n=k2^m-1\).
Put \(b=86\) for Proth and 31 for Riesel, so \(k<2^b\).

Allow two signed integer sums with the same set of \(t\) shift positions
\[
 P=\sum_{i=0}^{t-1}a_i2^{e_i},\qquad Q=\sum_{i=0}^{t-1}b_i2^{e_i},
 \quad |a_i|,|b_i|\le A,\qquad 0\le e_i<m+b.
\]
Either coefficient at any position may vanish. Require \(Q\) invertible
modulo \(n\). The positions and coefficients may depend on the specific
input. Subtract the smallest shift from all positions, so \(e_0=0\).

For a jump of \(j\ge1\) missing levels put \(w=2^j\).

* Riesel requires \(C_w(P/Q)=0\bmod n\), where \(C_2(X)=X^2-2\)
  and \(C_{2v}=C_2\circ C_v\). The first missing step is a square
  root of 2.
* Proth requires \((P/Q)^w=Y^a\bmod n\) for some odd \(a\), where
  \(Y=(k2^m)^{1/D}\). For \(D=1\), \(Y=-1\bmod n\).
  On a prime, any element of order \(2Dw\) has such a power because
  the multiplicative group is cyclic. This includes either choice
  of sign at the intermediate square roots.

With \(c=20\) for Riesel and 8 for Proth put
\[
 F=\frac w2\left\lceil \log_2\big(c(2^b-1)^2t^2 A^2\big)\right\rceil.
\]
A sufficient condition for the corresponding equation to have **no**
such representation is
\[
 \boxed{ D F(2w)^{t-1}<m. }
\]
For \(A=2^{64}-1\), the largest counts certified by this inequality are

| Missing levels jumped | Riesel | Proth \(D=1\) | Proth \(D=2\) | Proth \(D=4\) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 11 | 11 | 10 | 10 |
| 2 | 7 | 7 | 7 | 6 |
| 3 | 5 | 5 | 5 | 5 |
| 4 | 4 | 4 | 4 | 4 |
| 6 | 3 | 3 | 3 | 2 |
| 8 | 2 | 2 | 2 | 2 |

## A lift that accommodates the odd multiplier

Use the [span method](../../cofactor/reuse/transfer/reverse.md) with
the lattice of \((d,r_1,\ldots,r_{t-1})\) given by
\[
 D\mid d,\qquad r_i=d e_i-m q_i,\qquad q_i\in\mathbb Z,
 \qquad r_0=q_0=0,\qquad S=\max r_i-\min r_i.
\]
Its determinant is \(Dm^{t-1}\). The region \(F|d|+wS<m\) is symmetric
and convex, with volume \(2m^t/(F w^{t-1})\). In a section \(S<v\)
the volume is \(t v^{t-1}\) by splitting according to the location
of the minimum, including zero. Integrating in \(d\) gives the stated
volume. The boxed inequality makes it exceed \(2^t\) times the determinant.
Minkowski's theorem gives a nonzero lattice point. At \(d=0\), the
bounds force every \(r_i=0\), so we can take \(d>0\).
Since \(S<m/2,\ d<m/F,\ F>2b\), we have \(0\le q_i\le d\).

Put \(C=k2^m\) for Riesel and \(C=-k2^m\) for Proth. In either case
\(C=1\bmod n\). Let \(\beta^d=C\), using the real positive root
in the Riesel case. The field \(K=\mathbb Q(\beta)\) has degree \(d\)
as proved below. Thus evaluation at \(\beta=1\bmod n\) defines a
homomorphism on \(\mathbb Z[1/(2k),\beta]\).
Replace each \(2^{e_i}\) in both sums by
\[
 L_i=k\,2^{h+e_i}\beta^{-q_i},\qquad h=\lceil-\min r_i/d\rceil.
\]
It specializes to the old term times the common unit \(k2^h\).
It is integral because \(L_i^d=\pm k^{d-q_i}2^{dh+r_i}\) is an integer.
Every conjugate has absolute value at most \(2k\,2^{S/d}\).
Write \(P',Q'\) for the lifted sums. Both have conjugate magnitudes
at most \(R=2ktA\,2^{S/d}\), and \(Q'\ne0\) by specialization.

For Riesel form the algebraic integer \(Z=Q'^w C_w(P'/Q')\).
The roots of \(C_w\) are opposite pairs of real numbers of magnitude
at most 2, by the identity \(C_w(z+1/z)=z^w+z^{-w}\).
Pairing them bounds each conjugate of \(Z\) by \((5R^2)^{w/2}\).
For Proth use \(\eta=Y\beta^{-d/D}\), an exact primitive root of
order \(2D\) since \(\eta^D=-1\). Put \(Z=P'^w-\eta^a Q'^w\).
Each conjugate has magnitude at most \(2R^w\le(2R^2)^{w/2}\).

The field argument below gives \(Z\ne0\). If the target equation
holds, \(Z\) specializes to zero, so its integer norm is divisible
by \(n\). Indeed the characteristic polynomial of multiplication by
\(Z\) is integral, and specializing its equation at zero kills all
but its constant term. But both conjugate bounds give
\[
 0<|\operatorname{Norm}Z|\le 2^{Fd+wS}<2^m<n ,
\]
a contradiction.

## Field degree and missing roots

Neither block's \(k2^m\) is an odd prime power of an integer, in the
sense \(c^\ell\) with \(\ell\) an odd prime. For Riesel,
\(m=8\cdot9\cdot19\cdot37\cdot6563\). The sieve removed the cube
cases and \(k\equiv5\bmod6\) gives \(5^{19}>k\) for any remaining
possible power base at least 5. For Proth,
\(m=16\cdot151\cdot359\cdot383\) and \(3^{151}>k\).

For Riesel, \(k\equiv5\bmod6\) also excludes squares. Thus the
exponents in the factorization of \(C\) have gcd 1. Taking norms of
\(\beta^d=C\) shows \(d\mid[K:\mathbb Q]\), so the degree is \(d\).
Any totally real element \(\sum_{i<d}c_i\beta^i\) belongs to
\(\mathbb Q(\sqrt k)\). Indeed all embeddings give real values under
\(\beta\mapsto\beta\zeta_d^j\), so Fourier inversion forces
\(c_i\beta^i=c_{d-i}\beta^{d-i}\) for \(1\le i<d\). Independence
leaves only the constant and possibly the middle term.
The roots of \(C_w\) have degree \(w\) by Eisenstein at 2
(the constant term is \(\pm2\) and the reduction is \(X^w\)).
At \(w=2\) the roots \(\pm\sqrt2\) are outside \(\mathbb Q(\sqrt k)\)
since \(k\) is odd. Thus no root belongs to \(K\).

For Proth, \(E=\mathbb Q(\eta)\) is cyclotomic of degree \(D\).
Set \(f=[K:E]\). Taking norms of \(\beta^{d/D}=Y/\eta\) shows
\(d/D\mid f v_q(Y)\) at every odd prime \(q\), since only 2 ramifies
in \(E\). At 2 the corresponding condition is \(d/D\mid f D v_2(Y)\).
The gcd of these valuations with that dyadic weight is 1. An odd
common prime would give a forbidden odd power, and at least one
odd-prime valuation is odd by the choice of \(D\). Thus \(f=d/D\)
and the full degree is \(d\).

If \(\eta^a\) were square in \(K\), the field would contain a primitive
root of order \(4D\). Taking norms of \(\beta^d=C\) down to this
larger cyclotomic field of degree \(2D\) would force \(2D\mid v_q(k)\)
at every odd prime, a contradiction. The odd-prime valuation condition
matters. For example if \(k=3^8,m=764\), then \(k2^m=Y^4\)
for \(Y=9\cdot2^{191}\) and
\((27\cdot2^{286}-2187\cdot2^{668})^2=Y\bmod (k2^m+1)\).
This example has an eighth-power multiplier and lies outside the
screened family.

## Checks

The [replay](lifts.py) verified the two bitmaps and the factor archive,
then enumerated all possible square, fourth-power and eighth-power
multipliers. Both predicted powers agreed with deterministic primality
on 320 smaller tests including 15 primes. Separately, 198 exact
resultants checked the lift and conjugate bounds. In 99 constructed
matches the norms were divisible by the modulus. In 78 cases the
strict size bound applied and ruled out the requested root.
[Results](lifts.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B lifts.py
