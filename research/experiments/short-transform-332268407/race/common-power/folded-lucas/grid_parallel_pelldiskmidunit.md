# Sampling the two odd sections at the midpoint

At the full grid width, **33,520,843 individual coefficients** of
\(f\Psi\) suffice to reconstruct all **268,435,455** representation
parities, including the extra multiplier 1. Packed, these inputs use
3.996 MiB. They come from the two ordinary sections that feed the
[16 MiB mixed series](grid_parallel_pelldiskmid.md#the-decoder-input).
Computing the samples is the open step. One exact expansion still
involves 2,783,845,957,442,596 distinct positions of \(\Psi\).

The two ordinary sections are transcendental. Dividing by the natural
unit before taking the final sections gives two algebraic series with
the same required prefixes. **Each separately has degree
\(2^{332192805}\)**. This constrains whole-series representations.
The cost of computing a finite set of bits remains open.

[Replay](grid_parallel_pelldiskmidunit.py) ·
[Midpoint grid](grid_parallel_pelldiskmid.md) ·
[Scalar tower](grid_parallel_pelldisklowlog.md)

## Four triangular systems

Work over the binary field with
\[
 q=332192808,\quad h=q-3,\quad K=2^h,\quad H=2^{27},\qquad
 N_k=1+k2^q,\quad k=2i+1,\quad 0\le i<2H-1.
\]
Write \(p(n)\) for the parity of positive solutions to \(x^2+8y^2=n\).
On odd nonsquares congruent to 1 modulo 8 this marks precisely
\(n=P u^2\) with P prime and \(v_P(u)\) even. In particular every prime
in the grid is marked. All the \(N_k\) are nonsquares by the same
square-root bound as for the neighboring pairs.
[Norm count](grid_parallel_pelldisklog.md#compressing-the-marks) ·
[Square-root bound](grid_parallel_pelldiskmid.md#pairing-and-screening)

Use
\[
 \psi(z)=\sum_{j\ge0}z^{j(j+1)/2},\quad t=\Delta(z)=z\psi(z)^8,\quad
 \Psi(\Delta(z))=\psi(z),\quad f(t)=\sum_{j\ge0}t^{4^j}.
\]
Let \(\Lambda_{a,b}\) retain degrees \(aj+b\) and renumber them to j.
Put \(U_h=\Lambda_{K,0}(f\Psi)\) and \(P_h=\Lambda_{K,0}\Psi\).
Then \(p(N_k)=[z^k]U_h(\Delta)\), since zero sections commute with
composition by \(\Delta\). The ordinary sections are
\(\Lambda_{4,c}U_h=\Lambda_{4K,cK}(f\Psi)\) for \(c=1,3\).
[Derivation](grid_parallel_pelldiskmid.md#the-decoder-input)

Split again by \(a=1,3,5,7\). Since \(\Delta(z)^j\) has support only
in degrees congruent to j modulo 8, Frobenius gives
\[
 S_a=\Lambda_{8,a}U_h,\qquad
 Y_a(z)=\sum_{j\ge0}p(N_{8j+a})z^j
       =\psi(z)^a S_a(\Delta(z)).
\]
This is a triangular linear map with ones on the diagonal. Wherever
an output bit is certified zero the earlier input bits determine the
current input. Supply the input bit at every other position. This
recovers both the full input and the full output in increasing order.
If every uncertified output were free to vary, recovering all outputs
would require one bit each by counting. Further arithmetic relations
could reduce the number.

The replay uses blocks with power-of-two length b and start j divisible
by b. Their shifted substitution uses the same local map since
\(\Delta^j/z^j=\psi^{8j}=1\bmod z^b\). Solve the left half recursively,
then add the upper half of its image to the carry for the right half.
At a leaf the incoming carry is the contribution from earlier inputs.

## Which samples to supply

For each odd prime \(r\le65536\), an odd \(v_r(N_k)\) at a marked
position would force \(r=P\), hence \(r\equiv1\bmod8\) and \(rN_k\)
square. On all **84,660,932** incidences of \(r\mid N_k\) with
\(r\equiv1\bmod8\), the replay found a prime through 137 modulo
which \(rN_k\) is a nonsquare. This uses only small modular powers.
Consequently every odd valuation in this screen certifies a zero.

The code sieves i by successive prime powers, keeping a position
exactly when every tested valuation is even. This mask serves the
recovery of all parities, including parities outside the
[eligible candidate list](grid_parallel_pelldiskmid.md#pairing-and-screening).

| \(k\bmod8\) | Supplied coefficients |
|---:|---:|
| 1 | 8,378,695 |
| 3 | 8,380,755 |
| 5 | 8,380,255 |
| 7 | 8,381,138 |
| Total | 33,520,843 |

In increasing i, with the low bit first in each byte and the final
padding bit zero, the mask has SHA-256
`70dbd33738b248a7213d18b21db2832b6a223ff7893d55876d0d3e86c0278087`.

## Cost of expanding each sample separately

Put \(n=Kk\). Since \(t\Psi'/\Psi=f+f^2\), the coefficients of
\(f\Psi\) and \(f^2\Psi\) agree in every even degree. Choose the one
whose shifts \(2^r\) have \(r=2j+e\) with \(e=1-(h\bmod2)\).
For every s, \(P_s=1+O(t^{2^{s+1}-1})\).
[Logarithmic derivative and gap](grid_parallel_pelldisklog.md#zero-sections-and-normalization)

For \(r>h\), the index \(n-2^r\) is negative or is a positive
multiple of K inside the gap of \(P_h\) after division by K, using
\(k<2K-1\) and k odd. For \(r<h\), read degree \(2^{h-r}k-1\) of
\(P_r\), which can contribute only if \(2^{h-r}k\ge2^{r+1}\).
Thus the sample is
\[
 [t^n]f\Psi=\bigoplus_{0\le j<J(k)}
      [t^{n-2^{2j+e}}]\Psi,\quad
 J(k)=\max\left(0,1+
    \left\lfloor\frac{h+\lfloor\log_2 k\rfloor-1-2e}{4}\right\rfloor
 \right).
\]
Here \(J(k)\le83048209\). Each index has valuation r, so it determines
r and then k. Summing \(J(k)\) over the mask gives the distinct
position count above. It measures this expansion alone.

## Degree of the two normalized sections

For any \(h\ge22\) put \(R_h=U_h/P_h\). For \(c=1,3\),
\[
 \boxed{\quad [\overline{\mathbf F}_2(t,\Lambda_{4,c}R_h):
                   \overline{\mathbf F}_2(t)]=2^h.\quad}
\]
Since \(P_h\) has the stated gap, the samples at odd \(k<2K-1\)
coincide with those of \(R_h\). This includes every target position.

Write \(E_j\) for the cyclic odd-square field of degree \(2^j\)
over \(\overline{\mathbf F}_2(t)\). We use \(R_j+f\in E_j\) and the
conjugate projection formula for \(R_j\) in \(E_j(f)\).
On algebraic extensions here, define binary sections by
\(X=(\Lambda_0 X)^2+t(\Lambda_1 X)^2\), with
\(\Lambda_i=\Lambda_{2,i}\) on binary coefficients. Both fields have
the decomposition \(F=F^2\oplus tF^2\), so sections preserve them and
commute with automorphisms fixing t. The same holds for the derivative
\(X'=(\Lambda_1 X)^2\). Since \(\Lambda_{4,1} f=1\) and
\(\Lambda_{4,3} f=0\), both normalized sections belong to \(E_h\).
[Field and conjugation formulas](grid_parallel_pelldisklog.md#exact-degree-of-the-scalar)

Use \(B_j=t(\Lambda_1P_j)/(\Lambda_0P_j)\) and
\(C_j=t^{2^{j-1}-1}B_{j-1}\) for \(j\ge1\). We have
\[
 R_h=\Lambda_0 R_{h-1}+B_{h-1}\Lambda_1R_{h-1},\qquad
 B_j^2+B_j/C_j+t=0 .
\]
The involution \(\sigma\) over \(E_{h-1}\) lifts fixing f and replaces
\(B_{h-1}\) by \(B_{h-1}+1/C_{h-1}\). Thus
\[
 (\sigma+1)R_h=\frac{\Lambda_1R_{h-1}}{C_{h-1}},\qquad
 \big((\sigma+1)R_h\big)^2=\frac{R_{h-1}'}{C_{h-1}^2}.
\]
[Scalar updates](grid_parallel_pelldisklowlog.md#two-scalar-updates) ·
[Quadratic basis](grid_parallel_pelldiskdual.md#telescoping-the-relative-duals)

For each c we show a conjugate of the last square has a nonzero
coefficient at some exponent \(2c\bmod8\) in z. Substitution
\(t=z\psi^8\) preserves classes modulo 8 even for Laurent series.
Hence \(\Lambda_{4,c}((\sigma+1)R_h)\ne0\), since a vanishing section
would still vanish under conjugation. The involution then moves each
section. Every nontrivial subgroup of the cyclic group contains that
involution, proving the degree claim.

### Detecting the two residue classes

Set \(L=2^{h-1}\), take \(b=2j+1\) in \((0,2L)\) and put
\(Z_b=\sum_{v\in\mathbf Z}z^{2Lv^2+bv}\). At root multiplier b,
the conjugate of \(R_{h-1}\) is, up to an additive constant,
\[
 \frac{1}{Z_b}\sum_{\substack{m>0\\m\equiv b^2\bmod8L}}
             p(m)z^{(m-b^2)/(8L)},
\quad\text{and the conjugate of } C_{h-1}\text{ is }\quad
 z^{L-1-j}\psi^{4L-4}\frac{Z_{2L-b}}{Z_b}.
\]
[Projection formula](grid_parallel_pelldisklog.md#exact-degree-of-the-scalar) ·
[Theta units](grid_parallel_pelldiskdual.md#a-formula-valid-at-all-powers)

Seek an odd u coprime to 17 with
\[
 n=17u^2,\qquad d=(n-b^2)/(8L)\in\mathbf Z,\quad
 d+b\equiv2c\bmod8,\qquad n<8L\delta,\quad
 \delta=\min(b,2L-b).
\]
Then \(p(n)=1\) by the norm count, and d is odd. Both Z units have
first positive power at least \(\delta\). In differentiating the
quotient use \(d/dt=\psi^{-8}d/dz\), so that division by the square
of the second expression contributes the combined \(\psi\) factor
\(\psi^{-8L}=1+O(z^{8L})\). No earlier m can reach the chosen
coefficient via a unit correction, since \((n-m)/(8L)<\delta\).
This also covers terms where differentiation falls on the unit,
as the exponent drops by one in either case. The term at n therefore
gives a nonzero coefficient at
\[
 d-1-2(L-1-j)=d+b-2L\equiv2c\bmod8 .
\]

### Existence of the witnesses

Choose a root \(r\equiv1\bmod4\) of 17 modulo \(64L\), lifting from
modulo 8. For \(22\le h\le26\) the replay checks the following signed
u pairs for its choice of r, in order of increasing h and \(c=1,3\).
\[
 (-3,15),\quad(-31,7),\quad(-7,35),\quad(-3,7),\quad(-7,15).
\]
For \(h\ge27\) we first obtain \(u\equiv c\bmod4\) with
\(17\nmid u,\ |u|<1803\sqrt L\) and
\[
 7/100<\left\|u(r-8cL)/(32L)\right\|<12/100,
\]
where the bars denote distance to the nearest integer. Write
\(x=ur\bmod32L\) between 0 and \(32L\). Since \(uc\equiv1\bmod4\),
this says \(x/(32L)\) lies in \((.13,.18)\) or \((.32,.37)\).
Put \(b=4L-|x-8L|\), so \(.16L<b<1.76L\).
In the first case \(x=4L+b\), giving \(d\equiv b\bmod8\) and
\(b\equiv c\bmod4\). In the second \(x=12L-b\), giving
\(d\equiv-3b\bmod8\) and \(b\equiv-c\bmod4\). Both follow by
squaring modulo \(64L\). The size bound follows from
\(17\cdot1803^2<8\cdot.16\cdot2^{26}\).

To obtain u, the replay intersects rational intervals exactly. On
\([0,1/2]\) exclude points y for which \(\|fy\|\in(.07,.12)\)
for any positive odd \(f\le601\) coprime to 17. The complement has
36 intervals, each within \(1/1400\) of a rational center of
denominator at most 24. The centers are separated by at least
\(1/330\) and \(y\mapsto\|3y\|\) sends centers to centers. This map
triples distance to the corresponding center within those
neighborhoods, including centers at folds. Because \(4/1400<1/330\),
two consecutive non-hits must follow corresponding centers.

Take \(y_0=\|(r-8cL)/(32L)\|\), and let A be least with
\(3^A\ge\sqrt L\). If all the points \(\|3^a y_0\|\) through A
missed, \(y_0\) would be within \(1/(1400\sqrt L)\) of a center
\(p/v\) with \(v\le24\). But
\[
 (32L v y_0-32L p)^2\equiv17v^2\bmod L.
\]
This integer square is at least L since \(17v^2<L\) is nonsquare.
The distance is therefore at least \(1/(32v\sqrt L)\), a
contradiction. Take \(u=\pm3^a f\) at a hit, choosing the sign
to give \(u\equiv c\bmod4\). Then \(3^a<3\sqrt L\), as needed.

## The ordinary sections

The finite part of the product for \(\Psi\) gives
\[
 P_h=P_{h+2}^4(1+B_{h+1}^2/t)^2(1+B_h^2/t).
\]
Here every \(B_i\) is algebraic and every \(P_i\) is transcendental.
Indeed \(\Psi^8=t/z(t)\) is transcendental by transcendence of the
inverse odd-square variable \(z(t)\). The product starting at zero
then gives the claim for \(P_i\).
[Unit product](grid_parallel_pelldisklowlog.md#reconstructing-the-inverse-unit) ·
[Transcendence](proth_eta_field.md#returning-to-the-normalized-series)

Thus \(\Lambda_{4,c}(P_hR_h)\) is \(P_{h+2}\) times an algebraic
series, by extracting the fourth power and applying the sections in
\(E_{h+2}(f)\). If this product vanished, substitution by \(\Delta\)
would give zero parities at every positive multiplier \(k\equiv c\bmod4\).
Dirichlet's theorem gives primes in the progression
\(1+c2^q\bmod 2^{q+2}\), each with parity one. The algebraic factor
is therefore nonzero, proving transcendence for each ordinary section.

## Replay scope

The full-width replay computes the input mask, the nonsquare
certificates and the expansion count. Six smaller controls at
\(q=8,9,10,11,12,14\) tested the bit values and the decoder. Of
372 inputs, 116 were supplied. The decoder recovered all of them,
including 106 ones among the omitted bits. All outputs matched
direct representation counts, with 85 marks including all 65 FLINT
primes. Both degree witnesses passed at every height from 22 through
256, with maximum absolute multiplier 7,425.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidunit.py
~~~
