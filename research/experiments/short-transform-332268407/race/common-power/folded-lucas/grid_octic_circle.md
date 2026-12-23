# One circle sweep for a whole prime grid

The [replay](grid_octic_circle.py) recovered the exact prime flags of **13,440** scaled Proth numbers. The largest group of 8,192 took 0.145 CPU seconds for one shared sweep and 0.020 seconds for direct Proth tests. On the [center diagonal in Prime Grid](grid_circle_overlay.md), it also found all **829** primes among 5,461 positions. Neither test supplied the sweep with factors.

At prize size the shared Proth sweep can reduce a square-root enumeration to cube-root scale. Even the best binary grid spacing needs at least **\(2^{110730943}\)** row visits or point visits in this algorithm. That bound covers explicit visits before final filtering. Algorithms summing many rows at once have a different cost question.

## The exact bit

Use either the [octic polynomial](grid_octic.md) or the [Proth family](proth_eta.md)
\[
   n_t=1+2^m(2+3t),\quad m=332192807,\quad 0\le t<2^{26}.
\]
Count representations \(x^2+y^2=n\) with \(x\equiv1\bmod4\) signed, \(y>0\) and \(\gcd(x,y)=1\). Since \(n\equiv1\bmod8\), the even coordinate y is divisible by four. Choosing the sign of x gives one representative for each positive odd-first pair. This is the Gaussian version of [primitive parity](grid_octic_primitive.md).

A prime factor congruent to three modulo four divides both coordinates, so there are no primitive pairs in that case. Otherwise each prime splits in the Gaussian integers. Primitivity puts the entire power of each prime on one of the two conjugate factors. The units fix the odd coordinate and its sign, and conjugation fixes the sign of y. For a nonsquare this gives \(2^{\omega(n)-1}\) pairs, with \(\omega\) counting distinct prime factors. The parity is the prime bit when proper prime powers are excluded.

The Proth numbers are 17 modulo 24, hence nonsquares. If \(n=a^e\) for odd \(e\ge3\), the geometric sum in \(a^e-1\) is odd, forcing \(2^m\mid a-1\) despite \(n<2^{2m}\). For the octics the nonsquare condition follows from residue 5 modulo 7. The same argument uses \(k=\nu_2(n-1)=124572225\) and \(n<2^{3k}\). Summing the octic prime bits with weights \(v^{-3}\bmod 2^{26}\) therefore gives the [single-hit location code](grid_octic_shift.md) directly.

## The shared scan

Take \(B=2^b,\ b\ge3,\ H=B/2,\ X=\lfloor\sqrt{\max n}\rfloor\) and one target residue \(T\bmod B^2\), with \(T=1\bmod8\). Lift \(c^2=T\bmod 2B\) with \(c=1\bmod4\). For every even \(0\le w<H\), use
\[
 (r,s)=\frac{c}{1+w^2}(1-w^2,2w)\pmod B .
\]
Each pair satisfies \(r^2+s^2=T\bmod 2B\) for any lifts. The difference of the second coordinates at two parameters has valuation \(1+\nu_2(w-w')\) before reduction, since the remaining factors are odd units. So s runs through every multiple of four modulo B once. For each s the square congruence fixes exactly one \(r=1\bmod4\) modulo B, by factoring the difference of two squares.

Write \(x=r+Ba,\ y=s+Bj\). The target congruence becomes
\[
 a=\lambda j+\mu\bmod H,\qquad
 \lambda=-s/r=-2w/(1-w^2),\qquad
 \mu=\left((T-r^2-s^2)/(2B)\right)r^{-1}.
\]
Divide exactly by \(2B\) before taking the inverse modulo H. Use \(|x|\le X,\ 0<y\le X\). The [modular minimum](grid_record_skip.md) over an interval of j either rejects the interval or returns a position to emit, after which each remaining side is searched recursively. There are at most the number of rows plus twice the number of emitted points in minimum queries. Check the exact norm against the label progression and toggle its flag for a coprime pair.

Every Proth label shares \(T=1\) if \(2b\le m\). For the octics, the cubic term gives \(\nu_2(N_v-N_{v'})=k+\nu_2(v-v')\). Indeed the quotient of the difference of cubes by the difference of the odd inputs is odd and every higher term has an extra power of two. Thus two labels share T exactly when their indices agree modulo \(2^{\max(0,2b-k-1)}\).

| Octic b | Distinct targets among 5,504,563 survivors | Largest group |
|---:|---:|---:|
| 62,286,118 | 1,024 | 5,578 |
| 62,286,122 | 262,144 | 40 |
| 62,286,124 | 3,232,541 | 7 |
| 62,286,125 | 5,075,055 | 2 |
| 110,730,943 | 5,504,563 | 1 |

The 429,508 double groups in the fourth row are the collisions in the 25-bit code. For any sharing of distinct labels, \(2b\le k+25\). Every octic here has \(X\ge2^{166096406}\) from \(F(t)>16t^8\) on the specified interval. For each y divisible by four, the allowed x class repeats every \(B^2/2\). The rectangle thus has at least \(2^{2\cdot166096406-2b}\ge2^{207620562}\) raw points for a shared target.

## Why changing the binary spacing cannot rescue the Proth sweep

Put \(W=110730945\). The top of the complete progression is
\[
 1+(3/4-2^{-28})2^{3W},\qquad X^2>(11/16)2^{3W}.
\]
The loss from rounding the square root down, as a fraction of \(2^{3W}\), is below \(2^{-28}\).

The slopes \(\lambda\) run through all multiples of four modulo H twice. The difference formula has valuation \(1+\nu_2(w-w')\), now reduced modulo H. The lattice \(L_\lambda=\{(u,j):u=\lambda j\bmod H\}\) has determinant H. For \(0<D<H\) any nonzero vector with both absolute coordinates at most D can be signed so \(1\le j\le D\). At each j, put \(g=\gcd(4j,H)\). There are at most \(1+2D/g\) possible u divisible by g. Each such residue occurs at \(g/2\) parameters w, by solving a linear congruence in the slope divided by four. This bounds the number of incidences across all rows by
\[
 \sum_{j=1}^{D}(D+2j)=2D^2+D .
\]

**Upper bound at the balanced cut.** At \(b=W\), put \(D=\lfloor 2X/B\rfloor<H\). Subtract a point of least j in each occupied row from every other point there. No horizontal difference is possible since \(D<H\). The differences for a row are distinct, so the raw point count is at most \(B/4+2D^2+D=O(B)\). This counts rows and points, with an additional arithmetic cost for modular minima and exact checks.

**Lower bound for every cut.** If \(b\ge W\), there are already \(2^{W-2}\) rows. For \(b\le8\), the points \(x=1,\ y=Bj\) suffice. For \(9\le b<W\), take \(D=\lfloor\sqrt{B/18}\rfloor\). The bound \(2D^2+D<B/8\) leaves at least \(B/8\) rows with no short vector. In any such lattice the shortest Euclidean length r satisfies
\[
     1/18 < z=r^2/B\le1 .
\]
The upper inequality follows by mapping the \((\lfloor\sqrt H\rfloor+1)^2>H\) integral points of a square to the H residue classes and subtracting a repeated pair. A shortest vector is primitive in the lattice and extends to a basis. Points of its translate lie along parallel lines spaced \(H/r\) apart, with point spacing r on each line.

Let \(q=W-1-b\). Divide the continuous j interval into \(2^q\) equal parts. Each resulting rectangle contains an open disk of radius \(\rho=X/(2B2^q)\), so \(\rho^2/B>(11/8)2^q\).

* For \(1/18<z\le1/4\), the nearest line lies within \(H/(2r)\) of the center. Its chord exceeds \(4r\) since \(1/(16z)+4z<11/8\).
* For \(1/4\le z\le1\), the two nearest lines each lie within \(H/r\). Each chord exceeds \(2r\) since \(1/(4z)+z\le5/4\).

Both inequalities follow from convexity and the two endpoint values. In either case the open disk contains at least four points. Hence at least \(4(B/8)2^q=2^{W-2}\) points are visited. This uses the full rectangle of the method, even for labels ultimately rejected by the sieve.

## Can the intermediate grid use a small matrix?

For odd \(b\ge11\) take \(d=2^{(b+1)/2},\ h=d/4\). Use rows \(r=1,\ s=d\ell\) for odd \(0<\ell<h\). Choose high-word columns
\[
 a=-\ell^2\bmod d\ \text{centered},\qquad
 j=-\frac{a+\ell^2}{d}\ell^{-1}\bmod h .
\]
All spliced norms are below \(2B^3/3\), by \(|a|\le d/2,\ s<B/2,\ j<h\). Since \(d^2=2B\), a match requires \(a+\ell^2+d\ell j=0\bmod H\). The diagonal works. An off-diagonal match requires equal odd squares modulo d, impossible for two distinct positive odd inputs below \(d/4\). This gives an identity submatrix of size \(d/8\), or \(2^{55365470}\) at \(b=W\). It bounds the rank of the **intermediate congruence mask** before the norm, label and coprimality checks. The final prime decisions may allow different compression.

## Reproduction

The independent check joined squares modulo \(2^m\) and classified each small number with FLINT. The replay checks the resulting hashes and compares with the deterministic base-three test.

| m | Labels | b | Rows | Minimum queries | Raw points | Label pairs | Primitive | Primes | Sweep / direct CPU seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 128 | 9 | 128 | 1,424 | 757 | 139 | 128 | 26 | 0.00084 / 0.00007 |
| 25 | 1,024 | 12 | 1,024 | 12,762 | 6,203 | 1,130 | 1,036 | 128 | 0.00889 / 0.00176 |
| 31 | 4,096 | 15 | 8,192 | 57,055 | 24,910 | 4,502 | 4,093 | 399 | 0.04971 / 0.00843 |
| 35 | 8,192 | 17 | 32,768 | 131,201 | 49,692 | 8,743 | 7,911 | 761 | 0.14492 / 0.01983 |

Two spacing controls minimized rows plus points across all allowed cuts. At \(m=27\) and 1,024 labels the minimum was 8,173 at \(b=13\). At \(m=33\) and 8,192 labels it was 65,807 at \(b=16\). Whole-period lower bounds skipped cuts already above a known comparison threshold. The replay checked every target residue for \(b=3\) through 7. The short-vector row counts at \(b=10,14,18\) were 24, 508 and 8,680. The four intermediate matrix ranks were 8, 32, 128 and 256. All eight small signed octic inputs also agreed with FLINT.

~~~sh
python -B grid_octic_circle.py
~~~
