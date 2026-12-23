# When two extended Prime Grid paths hit the same number

Inserting a long run of plus signs into the 4,096 paths at exponent 27 generated **28,672 distinct paths** and **27,760 distinct numbers** with at least 103,666,839 decimal digits. Exactly 912 numbers occurred twice. All 912 had a divisor of 7 or 79, so the overlaps added **zero** exclusions after trial division through 65,535. There were 5,117 survivors. The [seven-step pattern](grid_record_ternary_alignment.md) gives a better way to choose the run length when starting at a prime.

[Replay](grid_record_ternary_insertion.py) · [Sphere tree](grid_sphere_tree.md) · [Period of the counts](grid_record_ternary_period.md)

## Extending a visible number

Use the signed point \(v=(x,y,z)=(2u,y,z)\) with \(u,y,z=1\bmod4\). From \(v_0=(2,1,1)\), apply one of
\[
 G_s(x,y,z)=(2z,sx-y,sx+3y),\qquad s=\pm1,\qquad G=G_+.
\]
At depth \(d\) write \(e_0=2d+3,\ N_0=2^{e_0}-z^2=x^2+3y^2\).
For a word of length \(d\), split its matrix as \(SP\) at any position and use \(S G^j P v_0\) to define \((x_j,y_j,z_j)\) and \(N_j=2^{e_0+2j}-z_j^2\). Within a run of plus signs all insertion positions give the same word. Use the position immediately before a minus or at the end. For \(j>d\), the unique long run identifies the original word and canonical position. The number of paths is \(2^d+d2^{d-1}\).

Choose \(d=12,\ b=3^{16},\ k=4b=172186884\), giving \(E=344373795\). Since \((G/2)^4=I\bmod3\), successive cubing gives \((G/2)^k=I\bmod3^{17}\). Also \(2^k=1\bmod3^{17}\), so \(N_k=N_0\bmod3^{17}\) at every slot. The appends alone reproduce the whole source table of representation counts. By the period theorem, all other leaves at the full depth have combined contribution zero in each cell modulo three.

| Appending at the end | Source paths | Divisible by 7 at the new exponent | No prime divisor through 65,535 |
|---|---:|---:|---:|
| Prime source | 803 | 503 | 97 |
| Composite source | 3,293 | 1,419 | 630 |
| Total | 4,096 | 1,922 | 727 |

For example, [Prime Grid](<../../../../../../Explore Prime Grid.html>) shows **129,042,103** at zero-based \((10727,12445)\). Its unique representation has point \((-2654,6377,-2275)\). Its full residue cell has count one modulo three. Appending \(k\) times gives \(z_k=36\bmod49\) and \(N_k=35\bmod49\), proving a single factor of seven.

## Classifying exact overlaps

For each slot, three small signed coordinates \((z_0,z_1,z_2)\) determine every later one by the characteristic polynomial
\[
 (X-2)(X^2+3X+4)=X^3+X^2-2X-8.
\]
In the experiment 26,848 triples appeared once and 912 twice. Separately, 160-bit interval arithmetic on the companion matrix for \(2^{-j}z_j\) separated all distinct absolute values at \(j=k\) by more than \(0.0000115\) after dividing by \(2^k\). The minimum \(N_k/2^E\) exceeded \(0.000352\).

More generally, for any \(d\) and \(k\ge e_0+16\), equality of two extended numbers is **equivalent** to equality of their triples. Here is a bound using only integer recurrence sizes. Let \(a_i\) be the difference of the two \(z_i\)'s. Equality of squares at \(k\) forces \(a_k=0\), because both signed coordinates are one modulo four. Put
\[
 C=a_2+3a_1+4a_0,\qquad h_i=14a_i-2^i C .
\]
The \(h_i\) satisfy the quadratic recurrence with polynomial \(X^2+3X+4\). Modulo \(2^k\) this polynomial has distinct roots, one odd \(\alpha\) and one divisible by four \(\beta\), by lifting the two roots modulo two. Since \(h_k=0\bmod 2^k\), the coefficient of \(\alpha^i\) vanishes modulo \(2^k\). Thus \(h_1-\beta h_0=0\bmod2^k\). This gives
\[
 2^k\mid h_1^2+3h_0h_1+4h_0^2 .
\]
With \(B=2^{e_0}\), one has \(|a_i|\le2^{i+1}\sqrt B,\ |C|\le28\sqrt B\), hence \(|h_0|\le56\sqrt B,\ |h_1|\le112\sqrt B\). The positive definite form is at most \(43904 B<2^k\). It must be zero, forcing \(h_0=h_1=0\) and then \(C=0\) by \(a_k=0\). This proves the claim.

## Why exact overlaps force a fixed divisor

Use the inner product for \(D=\operatorname{diag}(1,3,1)\). Normalize each branch by two to make it an isometry. Write \(P_*,S_*\) for the normalized prefix and suffix and use
\[
 A=G/2,\quad v=P_*v_0,\quad n=S_*^{-1}e_3,\qquad
 2^{-d-j}z_j=\langle n,A^j v\rangle .
\]
Here \(A\) fixes \(w=(3,1,3)\) of squared length 21 and rotates the perpendicular plane with cosine \(-3/4\). Both \(v,n\) have nonzero plane components, since neither 8 nor 1 is 21 times a rational square.

For equal triples, the constant, cosine and sine coefficients of these inner products agree. Write \(a,c\) for the fractions of squared length on the axis for \(v,n\). The squared constant gives \(ac\) after normalization, and the squared cosine and sine coefficients together give \((1-a)(1-c)\). These determine the unordered pair. Swapping two distinct fractions would make 8 a rational square by comparing nonzero axial projections of vectors of squared lengths 8 and 1. Hence both fractions agree in order.

There is a common rational isometry \(U\) commuting with \(A\) and carrying the first \(v,n\) to the second pair. Choose the sign on the axis from any nonzero projection, using the constant coefficient for compatibility. On the plane send \(v_\perp,(A+3I/4)v_\perp\) to the corresponding pair for the second path. The basis is rational and orthogonal. The cosine and sine coefficients then force the mapping of \(n_\perp\).

The final isometry \(S'_* U S_*^{-1}\) fixes \(e_3\). On the first two coordinates it takes the form
\[
 (x,y)\longmapsto ((g x-3\epsilon h y)/L,(h x+\epsilon g y)/L),
 \quad g^2+3h^2=L^2,\quad \epsilon=\pm1,\quad\gcd(g,h,L)=1.
\]
Multiplying by the inverse of the two-coordinate linear system gives
\[
 g/L=(x x'+3\epsilon y y')/N_j,\qquad h/L=(x y'-\epsilon y x')/N_j.
\]
Thus \(L\mid N_j\) for every \(j\). If \(L=1\), the map gives only sign changes. Signed normalization and the unique parent in the sphere tree then give identical paths, impossible for distinct canonical words at \(k>d\). So \(L>1\). Independently, any two distinct leaves with the same signed final coordinate already prove compositeness by the representation theorem.

The complete experiment found three maps.

| \(g\) | \(h\) | \(L\) | \(\epsilon\) | Pairs |
|---:|---:|---:|---:|---:|
| 1 | 4 | 7 | −1 | 534 |
| 1 | −4 | 7 | −1 | 370 |
| −71 | 20 | 79 | −1 | 8 |

Checking each map on \(j=0,1,2\) verifies it for every \(j\) by recurrence. Three of the eight pairs with fixed denominator 79 also had a factor of seven at this length. The first factors were 7 for 907 pairs and 79 for five.

## Where the two paths must agree

The squared axial fraction of \(n\) determines the canonical suffix length \(s\). It is
\((e_3^T S w)^2/(21\cdot4^s)\). For \(s=0\) it is \(9/21\), and for \(s=1\) it is zero. For \(s\ge2\) the first minus takes \(w\) to \((6,-4,0)\). After the next move the point divided by two has first component even and other components odd, preserved thereafter. Thus the fraction has 2-adic valuation \(2-2s\). Equal triples force the same slot and two distinct original words. The original \(N_0\) is therefore composite. In particular paths starting at visible primes cannot gain a second representation by this construction.

For \(s=0\), the two normals are both \(e_3\), so the commuting isometry is the identity. If the prefix length \(i=d-s\) is zero, both starting vectors are \(v_0\), with the same consequence. In the latter case the common suffix row determines the suffix word. Indeed \((a,b,c)G_t=(t(b+c),-b+3c,2a)\), starting from \((0,0,1)\). The new second coordinate is odd and the negative ratio of first to second modulo four gives \(t\), permitting inversion one step at a time. Thus an overlap needs \(s,i\ge1\).

A uniform small-divisor bound follows for \(d\ge3\). The odd denominator of \(U\) equals \(L\) because the suffixes and their inverses are dyadic and \(N_j\) is odd. For integral vectors \(a,b\) mapped to integral vectors by \(U\), the matrix with columns \(a,b,(Da)\times(Db)\) also has integral image under \(U\), by the cross product transformation formula. Its determinant is \(\langle a,a\rangle\langle b,b\rangle-\langle a,b\rangle^2\). Cramer's rule gives divisibility by \(L\). Apply this to \(w\) paired first with \(Pv_0=(x,y,z)\), then with \(D^{-1}S^T D e_3\), which is integral by the branch matrices. The resulting bounds are
\[
 L\mid168\cdot4^i-9(x+y+z)^2,\qquad
 L\mid21\cdot4^s-(e_3^T S w)^2 .
\]
The two determinants are positive. In the first, \(x+y+z\) is divisible by eight for every positive prefix length, since the next coordinate sum is \(2(z+t x+y)\) with \(x=2\bmod4,\ y=z=1\bmod4\). The second has \(3\mid e_3^T S w\) and \(2\mid e_3^T S w\). As \(L\) is prime to six, removing factors \(3\cdot64\) for \(i\ge2\) (or \(3\cdot32\) for \(i=1\)) and 12, respectively, gives
\[
 L\le7\cdot2^{2i-3}\ (i\ge2),\qquad L\le7\ (i=1),\qquad L\le7\cdot2^{2s-2}.
\]
Taking the smaller bound gives \(L\le7\cdot2^{d-3}\). Through depth 16 ordinary screening to 65,535 catches every overlap of this kind at the stated extension lengths.

## Replay

Run `python -B grid_record_ternary_insertion.py` with the [period replay dependencies](grid_record_ternary_period.md). Every reported factor is recomputed with the original signed matrices. A separate implementation using all 6,541 odd primes through the cutoff and direct matrix cubing reproduced the append counts. Taking the gcd of \(N_0,\ldots,N_4\) independently gave 7 for 904 pairs and 79 for eight. The test uses modular powers and certified real intervals, with zero full-length primality tests.
