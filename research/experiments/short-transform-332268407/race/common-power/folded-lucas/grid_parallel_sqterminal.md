# A million matching digits at each end of a sphere label

I constructed 1,048,576 different 100,001,109-digit numbers sharing the
**first and last 1,000,000 decimal digits** of the [29-path endpoint](grid_parallel_sqactual.md).
They also match its first and last million bits. Of these companions,
200,599 survived trial division through four million. Each survivor
has a single Lucas primality criterion. The first companion has divisor
43. The third passed the screen, and its Lucas computation is pending.

A short path cannot reach any of them. For every path from each of the
six distinguished starting points and every denominator product through
\(2^{1839}\), an exact lattice computation places the exponent of
three in the label plus one below 3,500. The Lucas construction needs
over 69 million. The bound also covers primes extracted at a terminal
after division by a common square, with cutoff 4,660.
[Offline replay](grid_parallel_sqterminal.py)

## Which paths does this cover?

Use \(T=2\cdot3^e\), and actual solutions \(z^2+x^2+y^2=T\) up to
signs, with z and x odd. At the deleted marks from the
[original exchange](grid_parallel_sqfamily.md), the start after crossing
has coordinates \((\sqrt{p_0-4}B,A,2B)\), where
\[
 A+B\sqrt{-p_0}=(u+\sqrt{-p_0})
 \left((u^2-p_0)/2+u\sqrt{-p_0}\right)^{(e/d-1)/2}.
\]
For \(e=209592651\) take \((d,u,p_0)=(1,1,5),(3,5,29),(3,1,53)\).
For \(e=209590379\) take the first triple only. For both e include the
exchange-fixed start \((A,A,2B)\), using \(A+B\sqrt{-2}=(1+\sqrt{-2})^e\).

Let H be the product of denominators of the rational orthogonal moves,
including repeated factors. Exchanges and signs have denominator one.
The same reasoning works with the common denominator of the resulting
matrix after cancellation. Orthogonality gives
\[
 Hz=u_1 A+v_1 B,\qquad |u_1|\le2H,\quad |v_1|\le8H.
\]
Indeed the two initial coefficient columns have lengths \(1,\sqrt{p_0}\)
at a deleted mark and \(\sqrt2,2\) at the fixed point. Write
\(H(x,y)^\mathsf T=U(A,B)^\mathsf T\). Since A and B are coprime,
\(Hg\mid\det U\) for \(g=\gcd(x,y)\) by taking the adjugate. If the
determinant is nonzero the same lengths give \(g\le8H\).

The calculations below use \(P=(T-z^2)/g^2\) with either \(g=1\)
for the ordinary label or the observed common divisor for an extracted
prime. At a singular projection the transformed normal to the original
plane lies in the last two coordinates. It has squared length \(p_0\)
or 2 and is rational and perpendicular to \((x,y)\). Thus P is that
squared length times a rational square. For P prime this merely gives
the starting prime or the impossible value two. The displayed prime
bounds hold for these small possibilities directly.

## Excluding a Lucas position

In the [folded Lucas family](grid_parallel_sqfold.md) a number
\(T_0Y^2-(Yj+1)^2\) with \(Y=3^a>4T_0\) is \(-1\bmod 3^a\) and below
\(3^{3a}/4\). Exceeding \(10^{100000000}\) therefore requires
\(a>69000000\). For any of our six starts, an integer \(s\) coprime to
three and \(r\le e\), the condition
\[
             P=-s^2\bmod3^r
\]
requires \(z=\pm sg\bmod3^r\). Indeed \(3\nmid z\), so only one of the
two factors \(z-sg,z+sg\) is divisible by three. This yields
\[
                  u_1 A+v_1 B+w=0\bmod3^r,\qquad w=\pm sHg .
\]
The following bounds exclude every such triple in the indicated boxes.
Write \(H\le W\) and \(1\le |s|\le C\).

| Starts | W | C | Readout | Excluded r and above |
|---|---:|---:|---|---:|
| All six | \(2^{1839}\) | 1 | Ordinary label | 3,500 |
| All six | \(2^{1839}\) | 1 | Label or extracted prime | 4,660 |
| All six | \(2^{1839}\) | \(2^{32}\) | Label or extracted prime | 4,700 |
| 29 | \(2^{65536}\) | \(2^{65536}\) | Label or extracted prime | 210,000 |

It suffices to exclude the smallest r listed in each row. Use the
lattice with basis
\[
       (L,0,-A),\quad (0,L,-B),\quad (0,0,3^r)
\]
with A and B reduced modulo \(3^r\). For ordinary labels take \(L=C\).
A required vector \((Lu_1,Lv_1,w)\) is nonzero and its squared length
is at most \(69W^2L^2\). Allowing the square correction, take \(L=CW\)
and bound the squared length by \(132W^2L^2\).

The replay reduces the basis, verifies the exact integer change of
basis and its determinant \(\pm1\), and takes the leading Gram
determinants \(D_i\) starting with \(D_0=1\). For a nonzero integer
combination with last nonzero coefficient i, projection orthogonal to
the earlier rows gives squared length at least \(D_i/D_{i-1}\).
All these inequalities use integers. In the first three rows of the
table, the smallest verified ratios to the required squared-length
bound were at least \(2^{12},2^{10},2^{29}\), respectively. The
last row gave a ratio above \(2^{3400}\).

## Other powers near the extracted prime

For the 29 start, \(W=2^{1839}\), and any prime \(5\le q\le4096\),
take the smallest r with \(q^r>2^{18480}\). If \(q^r\mid P\pm1\) then
\[
 (H^2-u_1^2)A^2-2u_1v_1 AB+(29H^2-v_1^2)B^2\pm(Hg)^2=0\bmod q^r.
\]
Here \(|u_1|\le H,\ |v_1|\le\sqrt{29}H,\ g\le\sqrt{29}H\).
Use the same construction with three input coefficients
\(A^2,AB,B^2\), modulus \(q^r\), and scale \(W^2\) on the first three
coordinates. The squared bound is
\((1+4\cdot29+29^2+29^2)W^8=1799W^8\). All 562 exact checks exceeded
the bound by a factor of at least \(2^{30}\).

Since \(P=5\bmod24\) and an odd prime divides at most one of
\(P-1,P+1\), the entire part of their product supported on primes
through 4,096 is below
\[
                 2^3\,3^{4659}\,2^{562\cdot18480}<2^{10393148}.
\]
This is less than the cube root of a prize-size P. Any certificate
requiring that much known factorization must obtain larger primes too.

## Building the companions

Use \(e=209592651,\ (d,u,p_0)=(3,5,29)\) above. The actual endpoint
coordinate and its fraction of the sphere radius are
\[
 Z=(-7790000 A+22400685 B)/10302889,\qquad
 \alpha=Z/\sqrt{T}\simeq0.17536908608572946 .
\]
Choose
\[
 f=8390001,\quad a=(e-f)/2=100601325,\quad Y=3^a,\quad
 T_0=2\cdot3^f,\quad M=10^{1000000}.
\]
Take \(b=\lfloor\alpha\sqrt{T_0}\rfloor\) and define
\[
 j_0=b+\big((Z-1)Y^{-1}-b\bmod M\big),\quad
 j_k=j_0+kM,\qquad P_k=T-(1+Yj_k)^2,\qquad 0\le k<2^{20}.
\]
The residue in parentheses lies in \([0,M)\). The endpoint denominator
and Y are both units modulo M. Every \(j_k\) is even and the coordinates
\(1+Yj_k\) agree with Z modulo M. Thus every \(P_k\) has the claimed
trailing decimal digits and bits.

To calculate b, raise \((5+i\sqrt{29})/\sqrt{54}\) to power 69,864,217
in a 6,650,200-bit complex ball. The real part is \(A/\sqrt T\), the
imaginary part is \(\sqrt{29}B/\sqrt T\), and the floor above is unique.
The resulting \(j_0\) has 6,648,917 bits. All \(1+Yj_k\) are positive,
increasing, strictly above Z and below \(\sqrt T\). At both extremes
and at Z, the replay used 3,322,200-bit intervals to certify identical
floors after dividing the labels by each of
\(10^{100001109-1000000}\) and \(2^{332196494-1000000}\).
The leading blocks have the full stated widths. Monotonicity proves
the claim for every intermediate label.

For a trial prime \(q>5\), divisibility requires six to be a square
and gives two possible k residues
\[
     k=\big(\pm\sqrt6\,3^{(f-1)/2}-Y^{-1}-j_0\big)M^{-1}\bmod q .
\]
The small primes 2, 3 and 5 never strike. A remainder tree reduces
\(j_0\) at all trial primes. Among the 200,599 survivors, the first
suitable cubic nonresidue witness always has prime norm at most 109.
The mask SHA-256 in increasing k, little bit first, is
0de13ab3d2fcf0a264fe993ae95ad91b8d8959edf7a66cd47fd6fbc6d72c9d17.

A separate primorial check found gcd \(43\cdot3673\cdot186773\) at
\(k=0\) and gcd one at \(k=2\). For the latter the witness has norm
seven. With \(V_0=2,\ V_1=-13/7,\ V_{i+1}=V_1 V_i-V_{i-1}\) modulo
\(P_2\), primality is equivalent to \(V_{(P_2+1)/3}=-1\). Producing
that trace remains expensive. Every companion lies outside the stated
path bounds because \(3^{100601325}\mid P_k+1\).

## Folded groups and controls

The 512-cell parity recurrence placed the original 29 mark in cell 292
and the actual endpoint in cell 180. After the three known corrections
cell 292 is odd and cell 180 even. All the million-digit matches stay
in cell 180. With the separate shorter choice \(f=21\) and
\(a=(e-f)/2\), screening all 144,639 even j with
\(|j|<\sqrt{2\cdot3^{21}}\) left 16,531 positions. Every cell had
19 to 53 survivors, with 40 in cell 292 and 32 in cell 180. The 250
odd cells contained 8,045 survivors. These counts concern the position
of the labels and give no measured advantage in prime probability.

The small checks tested 56,080 integer triples directly against a
reduced ternary exclusion and compared a full Lucas test with FLINT
on all 67 labels of a smaller strip, including five primes. The
complete replay used 8.52 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqterminal.py
~~~
