# A column pass, a row pass and one elliptic test for the whole grid

On the [fixed-sign grid](grid_parallel_pelldiskmiddenserectsign.md),
four rational starting coordinates suffice. The test multiplies once per
column, once per row and then once over the entire product. The final
quotient of two gcds is **exactly the product of the prime entries**.
It works for any subset, including ones with shared composite divisors.

This reduces the sum of elliptic scalar bit lengths by a factor above
**4,970** on the full mask. The direct computation makes each of the
last two projective coordinates more than **196.63 TB** wide. In three
small panels the direct implementation was slower than testing separately.
[Replay](grid_parallel_pelldiskmiddenserectsignbatch.py) ·
[Earlier curve on a different grid](grid_parallel_pelldiskmiddenserectcurve.md)

## Four starting coordinates

Let \(X=A^D s^M q^M,\ N=X^2-X+1,\ K=403D=112814208\), using
the constants and coordinates of the fixed-sign grid. Put
\[
 E_d:\quad d y^2=x^3+1,\qquad t=a/b,\qquad d=t^3+1,\qquad P=(t,1).
\]
For each column take the first applicable row of this table.

| Condition | \(t\) | \(h=a^2-ab+b^2\) | Sign \(\epsilon\) |
|---|---:|---:|---:|
| \(3\nmid s\) | \(-31/288\) | \(13\cdot37\cdot193\) | −1 |
| \(7\nmid s\) | 3 | 7 | +1 |
| \(19\nmid s\) | 8 | \(3\cdot19\) | +1 |
| Otherwise | 59 | \(3\cdot7\cdot163\) | +1 |

The last case has \(163\nmid s\), since \(7\cdot19\cdot163>12000\).
For every entry with N prime, the claim is
\[
                    x([X/2]P)=X\bmod N .
\]
For every prime divisor p of any entry, reaching **either** root of
\(x^2-x+1=0\bmod p\) with this scalar forces \(p=N\).

### The signs

Write \(\omega=X-1\bmod N\), a primitive cube root of unity. With
\(\chi\) the quadratic character for prime N, the table gives
\[
 \chi(b)=\chi(h)=1,\quad
 \chi(t+1)=\chi(d)=\epsilon,\quad \chi(t+\omega)=-\epsilon.
\]
Here X is 1 modulo 3 in the first case and 0 in the other three.
For the primes \(3,5,7,13,19,37,163,193\), each prime minus one
divides D, so X is zero or one and N is one. Also \(X=-1\bmod257\)
and \(N=3\bmod257\). These facts, \(N=1\bmod8\) and reciprocity
give the first signs using \(d=(a+b)h/b^3\). They also show that
every prime divisor of N is a prime of good reduction with b invertible.

For the last sign put \(u=a-b+bX\) and remove its factors of two to
obtain the odd part w. Since \(b^2N=h\bmod u\), reciprocity gives
\(\chi(t+\omega)=(h/w)\) using the Jacobi symbol. The odd part is u in
the first and third rows and \(u/2\) in the others. Thus X modulo
\(8h\) suffices. In the first row h is 1 modulo 8. At a prime r of h
the two possibilities for u reduce to either a or \(a-b\). Dividing
these residues by b gives a primitive sixth root or its square, both
squares since \(r=1\bmod12\). The product of the symbols of b is one.
In the other rows the pairs \((h,w\bmod h)\) are
\((7,5),(57,46),(3423,1415)\) with the last w congruent to
\(29,29,59/2\) modulo \(3,7,163\) respectively.
The replay evaluates the Jacobi symbols in all 5,977 columns.
All q exceed the primes in these conditions, so the signs apply
to every row.

### Why the endpoint is exact

Suppose N prime. On \(y^2=x^3+1\) let the unit \(\omega\) multiply
the x-coordinate by that value. The endomorphism
\(\pi=1+X\omega\) has degree N and zero differential since
\(1+X(X-1)=0\bmod N\). It is therefore Frobenius up to an automorphism
by the purely inseparable factorization through Frobenius. It acts
trivially on the two-torsion, which is rational, leaving units
\(\pm1\). On the point \((0,1)\) of order three it acts by \(1+X\),
equal to \(\epsilon\bmod3\). Consequently the untwisted Frobenius is
\(\epsilon\pi\). Transporting the twisted curve by
\((x,y)\mapsto(x,\sqrt d\,y)\) changes Frobenius by \(\chi(d)\),
so the Frobenius of \(E_d\) acts by \(\pi\).

It follows that \([X]P=0\). For a half R of P,
\(\operatorname{Frob}(R)-R=\omega [X/2]P\). For any \(e^3=-1\)
this difference equals zero or \((e,0)\) exactly when
\(\chi(d(t-e))=1\). Indeed the
[halving function](grid_parallel_pelldiskmiddenserectcurve.md#fixed-point-and-sign)
on the untwisted curve squares to \(t-e\) and changes sign on
translation by either of the other two nonzero two-torsion points.
Dividing that function by \(\sqrt d\) makes it rational on the twist
and changes the square to \((t-e)/d\). The signs at \(e=-1,-\omega\)
are respectively positive and negative. Thus the difference is
\((-1,0)\) and \(x([X/2]P)=-\omega^2=X\).

Conversely let p be any prime divisor. If the terminal x-coordinate
is either primitive sixth root modulo p, the terminal point has order
two. The order of P then contains \(2^K\). A point of that exact
order and its \(\omega\)-multiple form a basis of \(E_d[2^K]\).
Their reductions to two-torsion are independent since \(\omega\)
cycles its three nonzero points. The Weil pairing gives
\(p=1\bmod 2^K\). The
[single-divisor argument](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality)
forces \(p=N\). In particular no prime entry divides a different entry.

## Transposing without modular inverses

Use homogeneous x-coordinates \((u:v)\). The formulas for doubling
and adding adjacent multiples with difference \((a:b)\) are
\[
\begin{aligned}
 D(u:v)&=(u(u^3-8v^3):4v(u^3+v^3)),\\
 S((u:v),(y:z))&=(b(2uy(uz+yv)+4(vz)^2)-aH:bH),\\
 H&=(uz-yv)^2.
\end{aligned}
\]
They follow from the chord law on any of the twists. Doubling never
gives a zero pair from a valid point in characteristic above three.
For finite difference, equal affine inputs in x are opposite points,
and give infinity with nonzero numerator since their difference is
nonzero. An infinite input with a finite one gives the finite coordinate.
If an entire ladder starts at infinity, repeated doubling gives
infinity and the differential formula may give a zero pair. Such a
start cannot lead to the required endpoint.

1. Multiply P by \(s^M\) on the product of selected entries in each
   column. Reduce its coordinates modulo each entry.
2. Regroup these pairs by row. To combine pairs \(V_i\) with moduli
   \(n_i\), put \(L=\prod n_i\) and use
   \(\sum_i (L/n_i)V_i\bmod L\). Multiply by \(q^M\) per row.
3. Combine rows in the same way. Multiply by
   \((61487\cdot21523)^D\), then double \(K-1\) times. The total
   scalar at each position is \(X/2\).

At primes belonging to a single modulus the sum preserves the
projective point. At primes shared between moduli the sum is a zero
pair. A zero pair stays zero through subsequent ladders. By homogeneity
of the final doublings a zero pair modulo p before those doublings
is zero modulo \(p^{4^{K-1}}\) before reduction by L. This covers the
entire p-part of L since the bit length of L is below \(4^{K-1}\).
No valid point becomes a zero pair during these doublings. A prime
entry is always isolated and its intermediate points are finite,
since the final point has order two. With \((U:V)\) the result and
L the full product, the exact answer is
\[
         \frac{\gcd(L,U^2-UV+V^2)}{\gcd(L,U,V)} .
\]

## Counts and controls

All 5,977 columns and 1,089 rows have survivors. The sums of scalar
bit lengths are 131,591,741,923 for columns, 26,531,287,288 for rows
and 8,482,505 for the common odd part. Adding 112,814,207 doublings
gives **158,244,325,923**. Separate elliptic tests would use at least
\(4734622\cdot166121460\) scalar bits. These steps differ in operand
width and in the number of modular products.

Writing the two fixed-width coordinates once at every final doubling
at 320 GB/s alone would take over **4,393 T4-years**, or over **3,022**
on the 3,256,872 smallest survivors. The bounds use 332,242,919 bits per
entry and apply to that write schedule. Recovering only the quotient
without materializing the intermediate products remains open.

The reduced controls take \(X=2^{208}(5\cdot13\cdot37\cdot193)sq\)
with \(q=1+3\cdot7\cdot19\cdot163\cdot257j\). The replay checks the
same signs and size conditions directly. Two selected four-by-four
panels include a prime for each seed. A third has none. The batch
returned the exact prime products in all three, including the empty
product. The discarded gcds had 12, 45 and 33 bits. The independent
base-257 test and GMP agreed on all 48 entries, and affine scalar
multiplication confirmed all eight prime endpoints. One CPU run
took 17.69, 18.89 and 15.97 ms for the batches versus 0.68, 0.67
and 0.81 ms for the separate powers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignbatch.py
~~~
