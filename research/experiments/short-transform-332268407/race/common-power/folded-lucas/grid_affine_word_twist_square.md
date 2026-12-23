# Three fields for an exact Gaussian square

The [powered grid](grid_affine_word_twist.py) can run the
[one-digit base-three test](grid_affine_word_twist_proof.md) in its
own Gaussian radix. Each update needs **12,582,912 scalar transform
entries in each direction**, 25% fewer than the earlier
[shifted Proth square](grid_affine_word_split.md). The new arithmetic
uses three fields and wider carries. Actual full-size throughput
remains unmeasured.

The [replay](grid_affine_word_twist_square.py) verified 2,610 updates
in six complete reduced tests, including all four terminal units.
A separate set used full-width digits with shortened transform lengths.

## Folding the square

Write \(m=2^{21},\ k=54,\ w=2^k z,\ R=|w|,\ P=|z|^2\). Work in
\(\mathbb Z[i]/(1+iw^m)\), so \(w^m=i\). A state consists of
Gaussian integers \(d_j\) with \(|d_j|\le 3R/4\), representing
\(D(w)\) for \(D(X)=\sum_{j=0}^{m-1}d_jX^j\). Form
\[
                     F=D^2\bmod(X^m-i).
\]
For each coefficient, exactly m ordered products contribute, each
with weight 1 or i. Thus every real and imaginary component is
bounded in magnitude by
\[
 L=9mR^2/16,\qquad R^2\le2^{108}\cdot38615141\cdot38659981 .
\]
This gives \(L<2^{179}\). Three scalar primes suffice to recover
each signed component. Use \(q=2^{64}-2^c+1\) and
\(\lambda=g^{(q-1)/(4m)}\bmod q\). The replay verifies primality
and \(\lambda^{2m}=-1\) independently for each row.

| c | g | q |
|---:|---:|---:|
| 24 | 43 | 18,446,744,073,692,774,401 |
| 32 | 7 | 18,446,744,069,414,584,321 |
| 34 | 5 | 18,446,744,056,529,682,433 |

Set \(I=\lambda^m\) and \(\omega=\lambda^4\). For each sign
\(\epsilon=\pm1\), map \(i\) to \(\epsilon I\) and twist digit j
by \(\lambda^{\epsilon j}\). The transform with root \(\omega\)
evaluates D at \(\lambda^\epsilon\omega^s\), the m roots of
\(X^m=\epsilon I\). Square each value, invert the transform and
undo the twist. For the two results A and B, the real and imaginary
outputs are \((A+B)/2\) and \((A-B)/(2I)\) respectively.
All grid cells can reuse these roots and weights. The replay uses
the [existing radix-two transform](grid_parallel_switch.py) with
real twiddles, running both scalar channels in parallel.

## Recovering and carrying with at most 128-bit intermediates

The three-prime product exceeds \(2^{191}\). To avoid constructing
a 192-bit CRT value, let \(Q=q_0q_1\) and take the ordinary two-prime
reconstruction \(0\le u<Q\) of a component x. The third field gives
\[
 v=(x\bmod q_2-u)Q^{-1}\bmod q_2
\]
as a centered residue. Since \(L/Q+1<2^{51}\), \(x=u+Qv\) exactly.
Write \(S=2^k,\ u=S u_1+u_0,\ Q=S Q_1+Q_0\) with nonnegative
remainders. For the multiplier \(c\in\{1,3\}\), return
\[
 c x=S Y+e,\qquad
 (b,e)=\operatorname{divmod}(c(u_0+Q_0v),S),\qquad
 Y=c(u_1+Q_1v)+b .
\]
The two-prime reconstruction fits unsigned 128 bits. Each finite
field multiplication uses reduced inputs. The low product before
division has magnitude below \(2^{107}\). The high part and its
intermediates fit signed 128 bits since \(Q_1<2^{74}, |v|<2^{51}\)
and \(3L/S<2^{126.2}\).

Now take Y and e as Gaussian pairs. For \(T=S Y+e\), the nearest
Gaussian quotient by w can also be computed in pieces. In each
coordinate write \(Y=P A+B,\ 0\le B<P\) and set
\[
 H=\left\lfloor
     \frac{B\bar z+\lfloor e\bar z/S\rceil}{P}
   \right\rceil,\qquad
 q=A\bar z+H,\qquad
 t=S(B-Hz)+e.
\]
Here rounding acts coordinatewise with half ties toward positive
infinity. Since P is odd, the half-integer thresholds after division
by P are half-integer thresholds before division as well. The inner
rounding therefore preserves the final result. Thus \(q=\lfloor
T/w\rceil,\ t=T-wq\) and \(|t|\le R/\sqrt2\).
The bound \(2^{50}<P<2^{51}\) puts A below \(2^{78}\) in each
coordinate. The sum of the absolute coordinates of z is below
\(2^{26}\). Consequently the rotation products \(A\bar z,B\bar z,
e\bar z\) fit easily, even though directly multiplying T by \(\bar w\)
would have needed over 250 bits in the worst case.

In each pass send q to the next digit, multiplying by i on wraparound.
A bound \(R/\sqrt2+Z\) before one pass becomes
\(R/\sqrt2+\sqrt2+Z/R\) afterwards. Initially \(Z\le3mR^2\).
For \(R\ge64,\ m\le R/4\), the excess after three passes is at most
\(\sqrt2(1+1/R+1/R^2)+3m/R<(3/4-1/\sqrt2)R\).
This restores the input bound. The first carried state fits signed
128 bits per component, so later passes only need simple division
by S to prepare the same carry procedure.

## Exact terminal test and paired labels

For a [target](grid_affine_word_twist_proof.md) \(Cw^r\), C a
Gaussian unit and \(0\le r<m\), the difference satisfies
\[
 |D(w)-Cw^r|\le(3R/4)\frac{R^m-1}{R-1}+R^{m-1}
              < R^m-1\le|1+iw^m|.
\]
Consequently congruence forces equality. Every digit of the difference
has magnitude below R, so reduction modulo w followed by division
by w forces each digit to vanish in turn. Comparing the digit vector
with a single unit at position r is exact, including when the
Gaussian modulus has noncoprime coordinates.

For the conjugate radix \(\bar w\), conjugating the whole computation
changes the polynomial relation to \(X^m=-i\). For two input
polynomials D and H the single polynomial
\[
             C(X)=D+\bar H-iX^m(D-\bar H)
\]
reduces to \(2D\) and \(2\bar H\) at the two signs. Square it modulo
\(X^{2m}+1\), fold at both signs, divide by four in each field and
conjugate the second result. The existing \(4m\)-th roots suffice.
This uses the same total scalar entries as two separate squares.
A direct length-\(2m\) radix-two transform has one more stage.
Pruning the encoding and decoding butterflies recovers the two
separate transforms. Reusing the result of only one sign would lose
the wrap information.

## Checks and costs

The first positive factor pair has norms 38,570,069 and 38,615,149 and gives
\(z=11026055+36983984i\). For both signs of each factor, the replay
used lengths 8, 32 and 128 at the actual k. It compared 24 dense
updates with schoolbook convolution and direct Gaussian evaluation.
All 12 packed conjugate tests reproduced the separate coefficients
in every field. At the production bound, 4,096 split carry quotients
agreed with direct rounding of the full Gaussian numerator. The
replay also checks CRT recovery at both endpoints of the allowed range.

| z | k | m | Bits | Target index | Unit | Accepted |
|---|---:|---:|---:|---:|---|---|
| \(5-8i\) | 8 | 16 | 360 | 11 | 1 | yes |
| \(15+4i\) | 8 | 16 | 383 | 3 | i | yes |
| \(1+4i\) | 9 | 32 | 707 | 19 | −i | yes |
| \(17+4i\) | 9 | 16 | 421 | 11 | −1 | yes |
| \(9+2i\) | 8 | 16 | 359 | 3 | 1 | no |
| \(9+16i\) | 9 | 16 | 423 | 3 | −1 | no |

These six runs start at three and follow the binary expansion of
\((N-1)/(4m)\). Direct modular powering and FLINT primality agreed.
Both composites have nonprimitive Gaussian coordinates. One replay
took 1.34 CPU seconds after imports.

At full length six forward and six inverse transforms require
\(6m\log_2m=264241152\) radix-two butterflies per square.
The [earlier traffic model](grid_affine_word_bands.md) charges
32 bytes per transform entry for the forward and inverse pair,
or 402,653,184 bytes per square. Over 332,196,491 to 332,203,535
squares at 320 GB/s, the model gives **4.838 days per complete test**
and **75 complete tests per device-year**. It omits arithmetic,
CRT, carries and additional memory passes. All full-size timing
figures are projections.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_square.py
~~~
