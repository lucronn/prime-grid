# A deterministic upper bound on expected double strikes

For a new coefficient uniform modulo each trial prime q, fewer than
**134,921** primes above \(2^{27}\) are expected to hit two surviving
multipliers. Weighting each such hit by \(q^{1/256}-1\) gives an
expectation below **11,221**. Both bounds hold under either uniform
sampling from all residues or uniform sampling from the nonzero
residues. Dependence between distinct trial primes is allowed.
[Offline replay](grid_heritage_lattice.py) · [Measured strikes for the fixed coefficient](grid_heritage_bands.md)

Fix \(L=2^{27},\ N=7189692\). Use any fixed set of at most N integers
\(1\le v<L\) coprime to six and outside \(3,5,12,14\bmod17\). These
four classes are excluded by the [original quartic screen](grid_heritage_supply.md).
At q use a single common random residue a for all labels and strike v
when \(1+(av)^4=0\bmod q\). The uniformity assumption applies after
fixing the multiplier set. For the original, fixed Mersenne coefficient
the actual strikes can be counted by the separate direct sieve.

## Counting pairs

Only primes \(q=1\bmod8\) can strike. For \(q>L\), the two opposite
residues in each sign pair have opposite parity, so at most two
multipliers are hit. Two distinct allowed v and w cannot be negatives
of each other modulo q. Thus they can share q exactly when
\(q\mid(v^2+w^2)/2\). This also gives \(q<L^2\). Four nonzero
coefficients strike any such pair. Write \(d_q\) for the number of
unordered pairs satisfying this equation. The two sums to bound are
\[
 \sum_{L<q<L^2}\frac{4d_q}{q-1},\qquad
 \sum_{L<q<L^2}(q^{1/256}-1)\frac{4d_q}{q-1},
\]
where q always denotes a prime congruent to one modulo eight.
For coefficients uniform over the entire field the denominator is q.

Replace v by the unique signed representative \(x=\pm v\) congruent to
one modulo six. Write \(x=1+6j\). The possible j form the centered
interval of \(X=(L+1)/3=44739243\) integers. Let S be the chosen indices.
For the two roots \(r^2=-1\bmod q\), the oriented equations
\[
            1+6l=r(1+6j)\pmod q,\qquad j,l\in S
\]
have \(2d_q\) solutions in all. Each pair gives two orientations.
At \(L=128\) the replay checks all 29 small pair incidences against
direct enumeration of every nonzero coefficient.

### The additional interval \(L/2<q\le L\)

Keep the same fixed set and size cap. In this interval count pairs of
distinct units modulo q for which \(v^2+w^2=0\bmod q\), weighting each
pair by \(4/(q-1)\). This bounds the expected count of struck pairs
of this type, including every pair when one q hits several. The
additional contribution is **below 113,090.017**, or **8,577.187**
with the extra \(q^{1/256}-1\) weight. These figures are separate
from the sums above L.

The same signed equations still give two orientations per such pair.
Any diagonal solution \(v=w\) requires \(q\mid v\), so here it requires
\(v=w=q\). The Fourier bound counts these solutions as well. This
overcount is safe since q cannot strike a multiple of itself. The
extra interval also permits two opposite units with \(v+w=2q\).
Those pairs require a separate count. Equal residues of two positive
odd multipliers would require their difference to be at least \(2q>L\).

## A separated set of Fourier samples

Work on \(Q/2<q\le Q\). For nonzero residues k the sample points
\[
              (k/q,rk/q)\pmod1
\]
on the two-dimensional torus have pairwise distance at least \(1/Q\).
For distinct q and \(q'\), write a wrapped difference as
\((u,v)/(qq')\). Then \(u^2+v^2\) is divisible by both primes, and
u is nonzero modulo q. The squared distance is at least \(1/(qq')\).
At equal moduli distinct points are separated by the grid spacing.

Here is the sampling estimate used below. Let \(P(t,z)\) be a
trigonometric polynomial whose two frequency intervals contain
w and X consecutive integers. For samples with the separation above,
\[
 \sum_i |P(t_i,z_i)|^2
 \le \frac{4Q^2}{\pi D^2}\sum_{a,b}|P_{a,b}|^2,\qquad
 D=1-\frac{\pi^2(w^2+X^2)}{32Q^2}>0.
\]
Center the frequency intervals by integer shifts. Average over a disk
of radius \(1/(2Q)\) using normalized area. At frequency \((a,b)\)
the multiplier is at least \(1-\pi^2(a^2+b^2)/(8Q^2)\) by
\(\cos u\ge1-u^2/2\) and disk coordinate variance \(1/(16Q^2)\).
This is at least D since \(|a|\le w/2,\ |b|\le X/2\). Divide the
coefficients by their multipliers before averaging. Cauchy–Schwarz
on the disjoint disks followed by Parseval gives the bound.

## Majorizing the second endpoint

Write \(e(t)=\exp(2\pi i t)\),
\(K_b(t)=|\sum_{j=0}^{b-1}e(jt)|^2/b\) and
\(D_m(t)=\sum_{j=-d}^d e(jt)\), where \(m=2d+1\).
Choose b as the smallest multiple of 17 with \((m-1)b\ge X\).
Use the Fourier coefficients of
\[
                     F(t)=K_b(t)D_m(bt)
\]
as weights on l. They are nonnegative sums of translates of the
triangle \((1-|l|/b)_+\), and equal one for \(|l|\le db\).
Multiply those weights by the indicator that \(1+6l\) avoids the
four forbidden classes modulo 17. This still covers every l in S.
The indicator has mean \(13/17\) and sum of absolute Fourier
coefficients \(C<2.126416\), evaluated over the 17 residues. Since b
is a multiple of 17, \(K_b(h/17)=0\) for every nonzero h modulo 17.

Apply additive orthogonality to the oriented equations after dividing
by six modulo q. The zero frequency therefore contributes at most
\[
               4N(13/17)mb\sum_q\frac1{q(q-1)}.
\]
Each other term, up to a phase, has the form
\[
  \frac{2}{q(q-1)} F(k/q+h/17)\,
                  \sum_{j\in S} e(-jrk/q)
\]
times the indicator's Fourier coefficient at h.

To bound \(|F|\), take \(n>d,\ J=n+d\) and form the polynomial
\[
 B(t)=\sqrt{\frac2{n+1}}\sum_{j=1}^n\sin(j\theta)e((j-1)t),
                 \qquad \theta=\pi/(n+1).
\]
The coefficients of \(|B|^2\) at frequencies \(\pm j\) are
\[
 c_j=\frac{(n-j)\cos(j\theta)+\sin((j+1)\theta)/\sin\theta}{n+1}
               \quad(0\le j<n)
\]
by the product-to-sum identity. They are positive by autocorrelation,
and \(c_0=1\). For \(0\le u<J\) put
\[
 A_u=\sum_{j=-d}^d e(ju/J)/c_{|j|},\qquad
 T=J^{-1}\sum_u |A_u|.
\]
Discrete orthogonality gives
\(D_m(t)=J^{-1}\sum_u A_u |B(t-u/J)|^2\).
No other frequency survives since \(n-1+d<J\).
Thus \(|F(t)|\) is bounded by a positive combination of
\[
           K_b(t)|B(bt-u/J)|^2=|G_u(t)|^2
\]
of total weight T. Each \(G_u\) has \(w=nb\) consecutive coefficients
of squared norm one, since their indices are the unique sums of
a multiple of b and a digit below b.

For each u and h apply Cauchy–Schwarz, separating
\(2|G_u|/[q(q-1)]\) from
\(|G_u|\cdot|\sum_{j\in S} e(-jrk/q)|\).
In the first square sum, including \(k=0\) gives
\(\sum_k|G_u(k/q+h/17)|^2=q\) since \(w<q\).
There are two roots r. In the second square sum the sampling
estimate applies to the product, of squared coefficient norm at most N.
The total nonzero-frequency contribution is at most
\[
                  CT\,\frac{2Q}{\sqrt\pi D}
                   \sqrt{8N\sum_q\frac{1}{q(q-1)^2}}.
\]

## Constants and the tail

The replay sieves \(8j+1\) directly, striking from each odd prime's
square. It rounds the two reciprocal sums upward in bins of 8,192
successive j, using each bin's first possible q and rounding to
multiples of \(2^{-120}\). For the weighted estimate multiply each
interval bound by \(Q^{1/256}-1\). The table rounds components up.

| \(\log_2 Q\) | m | n | Primes | Zero frequency | Other frequencies | Weighted total |
|---:|---:|---:|---:|---:|---:|---:|
| 27 (additional) | 71 | 104 | 911,650 | 101,521 | 11,570 | 8,578 |
| 28 | 41 | 103 | 1,756,523 | 49,389 | 7,296 | 4,465 |
| 29 | 23 | 81 | 3,390,156 | 24,298 | 6,033 | 2,478 |
| 30 | 13 | 59 | 6,551,387 | 12,163 | 5,155 | 1,466 |
| 31 | 7 | 39 | 12,673,576 | 6,334 | 4,379 | 938 |
| 32 | 5 | 28 | 24,545,135 | 3,286 | 3,958 | 656 |
| 33 | 3 | 17 | 47,583,812 | 1,911 | 3,397 | 497 |

Above \(2^{33}\) take either one of the two roots r. The equation
\(y=rx\bmod q\) in signed coordinates counts each pair once, because
reversal changes r to \(-r\). Its integer solutions form an index-q
lattice invariant under a quarter turn. This is an ideal in the
Gaussian integers, hence a rotated square lattice of spacing
\(\sqrt q\). Each fixed pair of signed residues modulo 102 cuts out
a translate of the lattice scaled by 102. There are \(13^2\) allowed
residue pairs. The disjoint fundamental squares centered at these
points fit inside a square of side \(2L+102\sqrt{2q}\) for each
residue pair. Thus
\[
 d_q\le \left(\frac{13L}{51\sqrt q}+13\sqrt2\right)^2.
\]

Partition the tail into intervals \((x,y]\) with \(y=\lfloor1.01x\rfloor\)
capped at \(L^2\). Use the last display and \(4/(q-1)\) at x,
and the extra weight at y. For \(x\ge2^{33}\) the count of primes
in the interval is at most
\[
 \frac{(y-x)/4+(y/\log y+x/\log x)/840}{\log x}
\]
by the explicit estimate for the sum of log primes in the class
1 modulo 8. [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

The tail contributes less than 7,328.942 and 724.015 respectively.
Using 160-bit interval arithmetic on the unrounded components gives
upper endpoints below **134,920.156** and **11,220.698** in 1.67
low-priority CPU seconds on one replay.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_lattice.py
~~~
