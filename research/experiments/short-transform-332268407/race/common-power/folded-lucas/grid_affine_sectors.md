# Prime frequency inside one angular sector

Fix any eligible residue pair modulo \(4L\) in the
[point sampler](grid_affine_point_rate.md). Choose any interval of
angles in the first quadrant of width at least \(2^{-1000000}\)
radians. Among the screened points in this sector, the fraction of
prime norms is below **\(8.611\cdot10^{-7}\)**. The same bound holds
after requiring coprime coordinates. For a good q in the
[affine prime estimate](grid_affine_depth.md#prime-count-on-one-attempt),
the gain over uniform screened labels is below **6.13505 times**.
[Interval calculation and exact controls](grid_affine_sectors.py)

The absolute bound applies to every permitted q. One may select the
residue and sector first, then draw uniformly among their surviving
points. Any mixture of these draws obeys the bound. The argument
uses uniformity within the chosen set.

## Lattice counts for the sieve

Keep \(a,b,X,K,L,W,P\) from the point sampler. Write
\(H=\sqrt X,\ T=4L,\ Y=75800000,\ z=2^{54147000}\). The sector has
angle \(\theta\) and squared radii \(a\le x^2+y^2<b\). Its area is
\(A=\theta(b-a)/2\ge\theta H^2/2\). Normalize counts by \(A/T^2\).
The fixed point modulo T has x odd, \(y=2\bmod4\) and norm one
modulo L.

For any translated and rotated square grid of side s the count
differs from \(A/s^2\) by at most \(64H/s+16\). Center a square
at each retained point. The area difference lies within s of the
boundary. Each arc costs at most \(4\pi\sqrt3Hs+\pi s^2\) by using
the full circle. Each radial segment costs at most
\(2\sqrt3Hs+\pi s^2\). Summing two of each proves the claim.

For a squarefree d coprime to T, count points whose norm is divisible
by d. In the Gaussian integers a split prime \(p=\pi_p\bar\pi_p\)
contributes
\[
 [\pi_p\mid x+iy]+[\bar\pi_p\mid x+iy]-[p\mid x+iy].
\]
An inert prime contributes just the last indicator with positive
sign. Multiply these expressions. Each of the at most \(3^{\omega(d)}\)
terms requires membership in a principal ideal of norm \(m\ge d\).
By CRT its intersection with the T-class is a translate of T times
the ideal, a square grid of side \(T\sqrt m\). Thus the normalized
main term is multiplicative with
\[
 h(p)=1-(1-1/p)(1-\chi_4(p)/p),
\]
where \(\chi_4\) equals 1 on split primes and \(-1\) on inert primes.
The absolute counting error before normalization is bounded by
\(256\cdot3^{\omega(d)}(1+H/(T\sqrt d))\).

Use the [Selberg weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
on squarefree indices at most z coprime to T. A prime norm exceeds
z and contributes one to the square. The weights have magnitude at
most one. There are at most \(3^{\omega(d)}\) ordered pairs of
indices with least common multiple d. On squarefree integers,
\(9^{\omega(d)}=\tau_9(d)\), the number of ordered factorizations
into nine positive integers. Summing the first eight factors
harmonically, then counting the ninth or summing its inverse square
root, bounds the total error by
\[
 256(1+2\log z)^8(z^2+2zH/T).
\]
After normalization this is below \(2^{-296}\) since
\(H/T>2^{55147516}\).

## Main term and screening

Put \(F_D=\prod_{p\mid D}(1-\chi_4(p)/p)\) for odd D and
\(C(D)=D/\varphi(D)\). The normalized main term of the square is
\(1/G\), where G sums \(\prod_{p\mid d}h(p)/(1-h(p))\) over the
sieve indices. Each local factor is exactly the sum of reciprocal
norms of nontrivial Gaussian ideals supported above p. Group ideals
of norm at most z by the radical of their norm outside T. Restoring
all powers above primes of T costs \(C(Wq)/F_L\), including a
factor two at the ramified prime. Therefore
\[
 G\ \ge\ \frac{F_L}{C(Wq)}
     \sum_{0<N\mathfrak a\le z}\frac1{N\mathfrak a}
 \ \ge\ \frac{\pi F_L}{4C(Wq)}(\log z-4).
\]
For the second inequality count nonzero Gaussian integers up to units.
Unit squares centered in the disk of radius \(\sqrt t\) cover the disk
of radius \(\sqrt t-1/\sqrt2\). For \(t\ge1\) the number of ideals
is at least \(\pi(t-\sqrt{2t})/4\). Integrating against \(dt/t^2\)
already gives the stronger subtraction \(2\sqrt2\).

The normalized count clearing P is at least \(V-2^{-164}\) for
\(V=F_P/C(P)\). Use the [orders 59 and 60](grid_affine_point_rate.md#counting-at-prize-size)
of inclusion-exclusion. Their main terms differ by at most
\(3.42^{60}/60!<2^{-165}\). For each intersection use ordinary
tiles of side \(Td\le T Y^{60}\). The relative error per residue
class is at most \(512T Y^{60}/(\theta H)\) and the sum of main
fractions is below \(\exp(3.42)\).

A common prime divisor of the coordinates must exceed Y. Through
\(U=2^{20000000}\) use the same grid count at side \(Tp\).
The total normalized loss is at most \(1/(2(Y-1))+2^{-1000}\),
by summing \(1/p^2\) over odd integers. Above U there are fewer
than \(3H/T\) possible x, each with at most eight such divisors.
For each divisor there are at most \(2H/(TU)+1\) possible y.
The resulting normalized loss is below \(2^{-1000}\).

Divide the prime bound \(1/G+2^{-296}\) by the resulting lower
count \(V-2^{-164}-1/(2(Y-1))-2^{-990}\).
For the gain comparison use the good-q uniform screened label rate
\[
 \frac{C(W)C(P)(1-2^{-26})}{\log X\,(1+2^{-1000})}
 >1.40343688\cdot10^{-7}.
\]
Here \(1/C(P)+P/K\) bounds the acceptance probability from above.

## Independent small counts

Use \(T=12,\ K=\lceil 2^{20}/24\rceil,\ a=13+24K,\ b=a+24K\)
and \(z=65\). For each of the 176 least common multiples in each
sector, counting multiples of Gaussian generators agreed with
direct divisibility. Exact rational arithmetic verified both the
Selberg main-term identity and the upper bound on survivors.

| Residue | Sector | Points | Clear through 65 | Prime norms | Selberg square |
|---|---|---:|---:|---:|---:|
| (1, 6) | \(y<x\) | 2,856 | 1,034 | 565 | 1,252.975 |
| (3, 2) | \(y>x\) | 2,857 | 1,052 | 599 | 1,268.562 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_sectors.py
~~~
