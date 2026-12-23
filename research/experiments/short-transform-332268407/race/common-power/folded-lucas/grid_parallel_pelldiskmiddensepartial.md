# How much can sampled bands and shifted boundaries recover?

The [104-bit read](grid_parallel_pelldiskmiddenseprobe.md#four-classes-on-a-shorter-prefix)
is exactly constant on a large family of translated, padded ellipses.
Each individual vertical residue sample can be evaluated using fewer
than 4,096 signed rows. But even taking \(2^{80}\) such samples uniformly,
the chance of seeing **any** contributing point on the prize grid is
less than \(2^{-145072101}\). This bound includes composites. It uses
only the geometry and a divisor estimate, with no prime-density model.

A fixed choice of promising residues learned on three reduced grids
captured 80 of 1,300 primes on three fresh grids at a sampling fraction
of 1/16. The uniform expectation was 81.25. The [replay](grid_parallel_pelldiskmiddensepartial.py)
also checks a shortened congruence and 27 translated clips.

## A plateau for the whole read

Use \(q=332192812,\ m=q/2,\ Q=2^q,\ H=2^{27}\) and
\(N_j=1+Q(1+30j)\). Let \(W\le H\) be the number of labels.
For each representation \(5x^2+12y^2=N_j\), choose signs so
\(x=1\bmod 6,\ y=1+10v\) with v integral. These signs are unique
since \(N_j=17\bmod120\). Set \(A(x,y)=5x^2+12y^2\).

Clip the signed lattice by
\[
 A(x,y)\le B,\qquad N_{W-1}+11Q\le B\le N_{W-1}+19Q.
\]
For offsets a divisible by six and c divisible by ten, use
\(A(x+a,y+c)\) for the norm test and label. If
\(|a|,|c|\le 2^{m-16}\), every such sum covers **exactly the same
signed points after translation**. This applies to every label weight
and to the [entire row](grid_parallel_pelldiskmiddense.md).

In fact \(N_W<2^{q+32}\) and \(d=\sqrt{A(a,c)}<5\cdot2^{m-16}\).
Between a point of norm at most \(N_W\) and its image or preimage the
norm changes by at most \(2d\sqrt{N_W}+d^2<11Q\). Hence every target
point has its preimage inside, and every point inside maps strictly
below \(N_W\). Adjacent allowed norms are \(30Q\) apart. All differences
of these full sums vanish, including if the unknown sum is nonzero.
This uses signed coordinates and padding at the upper end. The
[positive unpadded translation](grid_parallel_pelldiskmiddensechirp.md#the-translated-sum)
is a different sequence.

## Uniform samples of exact or shortened bands

For a cheaper individual query, keep a single residue of v modulo
\(2^b\) in the translated coordinates. At \(b=m\), since
\(|y|<2^{m+16}/\sqrt{12}\), each class has fewer than 4,096 rows.
For each such y, solve
\[
 x^2=(1+Q-12y^2)/5\bmod 2^{q+1}.
\]
The right side is one modulo eight. Two opposite classes modulo Q
suffice by square root lifting. Check sizes, the residue modulo three
and the exact label. This is polynomial work in q for one band.

More generally drop r dyadic bits, \(0\le r\le q-3\), and allow
every positive norm below \(N_H\) congruent to \(1+Q\bmod 30\cdot2^{q-r}\).
This allows fewer than \(2^{28+r}\) norms including any extra ones below
\(N_0\). All are 17 modulo 120. The following bound covers any
subregion of these norms.

For a norm n group positive representations by \(s=\gcd(x,y)\).
For \(u=x/s,\ w=y/s,\ n'=n/s^2\), w is invertible modulo \(n'\) since
\(5\nmid n'\). The ratio \(u/w\) solves \(5z^2+12=0\bmod n'\).
Two pairs with the same ratio have determinant divisible by \(n'\)
and magnitude at most \(n'/\sqrt{60}\). Zero determinant forces
equality. There are at most \(2^{\omega(n')}\) roots by lifting at
each prime, as \(n'\) is coprime to 30. Thus the total point count
at n is bounded by
\[
 \sum_{s^2\mid n}2^{\omega(n/s^2)}=\tau(n).
\]
The identity follows at each prime power and by multiplicativity.

For \(p\ge 2^{16}\) one has \(e+1\le p^{e/16}\). For smaller primes
dividing n one has \(p\ge7\) and
\[
 (e+1)p^{-e/16}\le\sum_{i=0}^{e}p^{-i/16}<16.
\]
Overcount the smaller primes by \(2^{16}\) and use \(n<2^{q+32}\).
Then \(\tau(n)<2^{21024197}\). Across all labels and aliases there
are fewer than \(2^{21024225+r}\) occupied bands, even if each
representation landed on its own residue.

Consequently, for at most \(2^{80}\) uniform band queries, the
probability of seeing any point is below
\[
 2^{21024305+r-b}.
\]
At \(b=q/4\) this is \(2^{r-62023898}\), and at \(b=m\) it is
\(2^{r-145072101}\). A finite family of nearby offsets or cutoffs
can share the same random starting band. The union bound needs only
uniform marginals for the queried residues after translation along the
all-empty transcript. A procedure using these samples can be coupled
to one given all zero responses until the first hit. The same bound
therefore limits the change in its probability of proposing a prime.
It permits arbitrary computation on the public inputs in both cases.
An arithmetic rule that deliberately targets occupied bands lies
outside this uniform sampling argument.

## Held-out measurements

On each grid use 4,096 labels. Score each residue \(v\bmod256\)
by its total number of prime points at \(q=20,24,28\). Keep the
top 16, breaking ties by smaller residue. They contain 202 of the
1,688 training primes. Independently factor every label to check
the [prime-times-square parity](grid_parallel_pelldiskmiddense.md#one-series-spanning-the-whole-row)
and check that every prime contributes exactly one point.

| Held-out q | Points | Marks | Primes | Primes in selected residues | Occupied bands for \(b=q/2\) | All bands |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 3,379 | 503 | 477 | 31 | 3,327 | 65,536 |
| 36 | 3,369 | 429 | 409 | 31 | 3,354 | 262,144 |
| 40 | 3,198 | 432 | 414 | 18 | 3,195 | 1,048,576 |

The exact 104-bit weighted read was nonzero at each held-out depth.
Zero of 1,376,256 individual band reads reproduced it. The complete
bands were tabulated by one exhaustive sweep per grid. On a separate
width-16 control at \(q=20\), all combinations of offsets from
\(\{-30,0,30\}\) and padding from \(\{11Q,15Q,19Q\}\) gave the
same ten signed points.

For a separate test of r = 4, XOR the shortened representation
counts across all 16 norms in each bin \([N_j,N_{j+1})\). Compare
the odd-bin frequency on primes and on other labels surviving
trial division through 97. This test uses all bands.

| q | Shortened points | Odd on primes | Odd on other survivors |
|---:|---:|---:|---:|
| 32 | 52,961 | 254 / 477 | 729 / 1,364 |
| 36 | 53,143 | 206 / 409 | 697 / 1,437 |
| 40 | 52,979 | 202 / 414 | 700 / 1,436 |

These observed frequencies concern the small grids only. At prize
depth even a four-bit shortening still leaves the uniform sampler
with overwhelmingly empty responses.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensepartial.py
~~~
