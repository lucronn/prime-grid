# Reading a full diagonal contribution and changing its direction

The scan tested one congruence condition on the coordinates of
**all 7,460,416 labels** of the [Jacobi coefficient](grid_sphere_jacobi.md).
A fresh grid took 0.690 CPU seconds and gave zero in that direction.
On a second legal grid the scan recovered a known point at address
5,467,891 in 3.738 CPU seconds. The computed contribution for that band was
26996712771691.

In the selection distribution even one point in that band has
probability below \(2^{-83048190}\). Changing both the direction
and offset of successive bands still costs more than \(2^{110730902}\)
projected values for 50% coverage in the [enumeration model](#changing-slopes-and-offsets).
The full word can in principle be computed without recovering any
particular point. Its acquisition is the unresolved step.

[Full-size computation](grid_sphere_jacobiband.py) ·
[Independent checks](grid_sphere_jacobicheck.py)

## Two possible windings per address

Use \(N_i=K-Ht_i^2\) from the [quadratic grid](grid_sphere_jacobi.md#quadratic-addresses).
For each \(N_i=x^2+y^2\) take the unique sign \(x=1\bmod4\) and
\(y>0,\ 4\mid y\). Rotate as in the [earlier band](grid_sphere_fourband.md#two-projections),
\[
       V=-3x+4y,\qquad T=-4x-3y,\qquad V^2+T^2=25N_i .
\]
We ask for the contribution with \(2^g\mid T\), where
\(g=83048219,\ Q=2^{2g-1}=2^{166096437}\).
Now \(H\) need only be divisible by \(2^{g+1}\), so V can vary
from label to label. Define residues in \([0,Q)\) by
\[
 A=5+5(K-1)/2\bmod Q,\qquad C=-5H/2\bmod Q .
\]
The square of \(5+5(N_i-1)/2\) equals \(25N_i\bmod2^{2g}\), since
\(N_i=1\bmod2^{g+1}\). Choosing the odd root congruent to one
modulo four fixes V modulo Q. Write
\[
 V=A+Ct_i^2-mQ,\qquad m_0=\lfloor(A+Ct_i^2)/Q\rfloor.
\]
Since \(25K<Q^2\), \(|V|<Q\). Only \(m_0\) and \(m_0+1\)
are possible. Test both, including when one lies outside the circle.

Use the first 80 fractional bits of \(A/Q,C/Q\), in five limbs of
16 bits. For \(\tau=t_i^2<2^{47}\) let \(a_j,c_j\) be the limbs,
least significant first. Update an integer carry by
\[
     r\leftarrow\left\lfloor\frac{r+a_j+c_j\tau}{65536}\right\rfloor .
\]
Starting at zero gives a lower bound on \(m_0\). Starting at
\(\tau\) gives an upper bound since the discarded part of the
numerator in units of \(2^{-80}\) is strictly below \(\tau+1\).
Only its integer part can affect the final floor. The bounds differ by at most one.
In the ambiguous case include the third possible winding. Every
intermediate sum fits signed 64 bits since it is bounded by
\(65536(\tau+1)-1\le2^{63}-1\), which in turn keeps the carry
at most \(\tau\). The maximum actual square is \(11190623^2\).

For each prime from 7 through 401, \(N_i=1\bmod p\) on the
full-size grid. Look up whether \(25-V^2\) is a square including
zero. The residues of A,C,Q are shared. Only the surviving rows
need the actual big integers. Check \(25N_i-V^2\) for an exact
square, test both signs of T and require integral coordinates
\[
 x=(-3V-4T)/25,\qquad y=(4V-3T)/25
\]
with the specified signs and parities. The reduced tests also allow
labels varying modulo the small primes and use \(25N_i-V^2\) directly.

## Full-size controls

Use GMP random seed 20261230 and two consecutive uniform draws u,v.
For the second test keep v, replace u by \(L/2\) provisionally, and
let \(N_*\) denote label 5,467,891. Aim for \(V=7a,\ T=a\), with
\(a\) a 100-bit leading approximation to \(\sqrt{N_*/2}\). This
gives \(x\) near \(-a\) and y near a.

Let \(W'=W_0/5\). Round the targets down on the grids
\[
       V=5+2^{s-1}W'k,\qquad T=2^gW'l,\quad l\text{ odd}.
\]
Choose k and l modulo 375 so \(V=-3+4\cdot125,\ T=-4-3\cdot125\)
modulo 375. Both strides are units there. This gives
\(x=1,\ y=125\bmod15\) after division by 25. Thus
\(N'=x^2+y^2\) is two modulo three and one modulo five.
The other wheel primes see \(V=5,\ T=0\).
The low bits of the projections give \(N'=1\bmod2^s\).
Set \(u=L/2+(N'-N_*)/(3F)\). The construction checks exact
divisibility, the interval \(0\le u<L\), and the valuation of T.
The scan takes just K, H, the width and g. It receives no address or
coordinates. Both K values have 332,192,866 bits.

| Small primes applied | Fresh grid | Constructed grid |
|---:|---:|---:|
| 0 | 14,920,832 | 14,920,832 |
| 4 | 1,931,337 | 1,935,367 |
| 8 | 179,049 | 179,470 |
| 16 | 896 | 1,017 |
| 24 | 1 | 3 |
| All | 0 | 1 |
| Exact points | 0 | 1 |

Both runs needed zero extra windings. The recovered point matched the
construction exactly. Replacing large modular inversions in the
construction with small ones modulo 375 and using one square root
with remainder reduced total replay CPU from 47.65 to **13.02 seconds**
including input construction and checking. The initial replay hit
its CPU cap at shutdown. The revised run exited cleanly. Peak resident
memory was 1,067,515,904 bytes on one low-priority Mac CPU thread.
After tightening the carry bound and fixing zero decoding, a separate
replay reproduced all four digests and both sets of filter counts.
The two scans took 0.701 and 3.905 CPU seconds, 12.36 seconds total
including construction and checking, with 1,048,821,760 bytes peak
resident memory. No GPU or Colab time was used. The construction supplies one known
representation. Primality and the unrestricted parity remain unknown.

SHA-256 digests use minimal unsigned little-endian encodings. The
order is fresh K, constructed K, constructed \(|x|\), constructed y.

~~~text
b0747376e9baca4a77a497baddf0b9639ef8f136ef4790963786c6751b9dfc8a
07714c964e7b7df7950e42f7193d229527c359a58604061b857ad6925a5e50e3
ec9417b68a68af4dc5db647f2a08c7a8091b756ccc2d670d2fd3607852df66e2
331c7498239bcbd945881e3535f97ee3c763b3733684a28badd2cefa61e12424
~~~

Direct enumeration at smaller sizes agreed on 324 bands, including
37 nonempty ones with 41 points. Integer division independently
checked 6,864 quotient bounds with 306 ambiguous cases.

## Coverage with some bits revealed

Fix the entire slope parameter v. Also reveal any fixed high and low
segments of u, respectively h and l bits with \(h+l\le6962400\).
The remaining bits are uniform. At each address the norm progresses
with step \(G'=8UC_0\) and length \(L'\), where
\[
 U=2^{s+l-3},\quad C_0=3W_0,\quad L'=L/2^{h+l},\qquad
 R=2^{166096434},\quad R_0=2^{166096419}.
\]
All norms lie strictly between \(R_0^2\) and \(R^2\).
Use \(x=1+4z,\ y=4j\), with j here denoting the scaled ordinate.
Each seed \(t=j\bmod U\) fixes one \(z_t\bmod U\) by
\[
 z_t+2z_t^2+2t^2=(N_i-1)/8\bmod U.
\]
The right side is fixed under the conditional distribution.

Use the [half-annulus count](grid_sphere_fourphase.md#counting-all-points-in-one-seed)
with tile side \(J=C_0U\). For each seed and odd residue pair, each
tile holds one grid point. The odd residue count is \(C_0\rho\)
with \(\rho=\prod_{p\mid C_0}(1-\chi_4(p)/p)\le f/2<31/2\).
The boundary ratio \(RJ/(G'L')\le2^{-84}\) gives relative error
below \(2^{-72}\). The expected number of points per seed is at
most \((1+2^{-72})\pi\rho/(4U)<13/U\).

For any integer direction \((a,b)\) with a odd let \(T=ay-bx\).
The map \(t\mapsto at-bz_t\) permutes residues modulo U. Indeed,
subtracting the two seed equations shows that \(z_t-z_{t'}\)
is divisible by twice the two-part of \(t-t'\), up to the precision
of U. Thus any affine band \(T=c\bmod2^g\) contains at most
\[
                    52\cdot 2^{-\min(g,s-1)}
\]
expected points per address. The factor four allows the fixed
residue of T modulo four. The tested diagonal has \(a=-3,b=4,c=0\).
Multiplication by n proves the fresh-grid bound \(2^{-83048190}\).

## Changing slopes and offsets

Consider explicit scans of \(T=ay-bx=c\bmod2^g\) using the
perpendicular projection \(V=ax+by\), with integer a odd and any
integer b. The lists may differ by address. Let \(A=\sqrt{a^2+b^2}\),
\(r=\min(g,\nu_2(c))\) with \(\nu_2(0)=\infty\). Charge a nominal
range cost
\[
               w_i=\max(1, A R_0/2^{g+r+2})
\]
per band per address. This allows one initial test and charges
explicit enumeration of the whole projected interval using just the
forced square congruence. Indeed \(T^2\) is fixed through at most
\(g+r+2\) bits. For \(r=g\) the exact precision is \(2g\).
At \(r=g-1\) the odd-square identity gives \(2g+1\) bits.
For \(r<g-1\), changing T by \(2^g\) changes its square at bit
\(g+r+1\). Any feasible projected residue at that precision repeats
with period at most \(2^{g+r+2}\) over the interval
\(|V|<A\sqrt{N_i}\). The charge allows a factor two for rounding.

Give every address budget D, even if the same operation serves all
addresses in parallel. Up to the first point the list can be selected
on the all-empty path using the revealed information and independent
randomness. First charge all bands \(g\ge s-1\) at their maximum
combined mass \(52D\,2^{1-s}\) per address. For each remaining
direction let w be its total cost and put \(z=w/(AR_0)\).
At any integer cutoff d between zero and \(s-1\), all bands with
\(r\ge d\) lie in the one band \(2^d\mid T\). For \(r<d\) use
\(2^{-g}\le w_i2^{d+1}/(AR_0)\). Their union therefore has expected
count at most
\[
                52(2^{-d}+2z\,2^d)\le 52\cdot3\sqrt z
\]
for d nearest to \(\tfrac12\log_2(1/(2z))\) when \(2z<1\). The
rounding loss is at most \(\sqrt2+1/\sqrt2\) times \(\sqrt{2z}\).
The cutoff fits since a shallow band has \(g\le s-2,\ r\le g\).
When \(2z\ge1\) the single mass bound 52 suffices.

There are at most D distinct directions. The square shell
\(\max(|a|,|b|)=k\) contains at most \(8k\) directions and \(A\ge k\).
Sum through \(\lfloor\sqrt D\rfloor\) and bound the rest by their
count times \(1/\sqrt D\), giving \(\sum 1/A\le9\sqrt D\).
Cauchy–Schwarz over the directions gives the final bound
\[
 \Pr(\text{any point})\le
 52n\left(9D^{3/4}/\sqrt{R_0}+D\,2^{1-s}\right).
\]
At \(D=2^{110730902}\) this is below **0.406462**.
With up to 83,048,120 additional binary answers about the current
draw available to select the lists, union over the possible
transcripts. Even then \(D=2^{75}\) gives a bound below **0.341792**.

These bounds count explicit projected ranges. They allow early
stopping on a point and charge just the empty path up to that point.
An algorithm that skips ranges in bulk, learns more than emptiness
from intermediate results, or computes the sum without locating a
point requires a different analysis.
