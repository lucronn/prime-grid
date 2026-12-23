# Cross-checking the two Proth lists

The [replay](proth_cm58wraplogcross.py) verified divisors of **6,068
additional quadratic candidates** and **189 additional wide candidates**.
Seven more wide entries have identical integers already excluded by the
quadratic sieve. Both lists contain 71 of the same unresolved integers,
leaving **33,395,106 distinct unresolved integers**.

| List | Previous survivors | Fresh labels with divisors | Prior exclusions by identity | Survivors | Composite |
|---|---:|---:|---:|---:|---:|
| [Quadratic](proth_cm58wrapkernel.md) | 11,186,716 | 6,068 | 0 | 11,180,648 | 55,928,216 |
| [Wide](proth_cm58wraplogarchive.md) | 22,214,725 | 189 | 7 | 22,214,529 | 246,220,927 |

Divisor reuse removed 0.05424% of the quadratic survivors. Including
identity checks, the wide reduction was 0.0008823%. For a uniform draw
from the respective pools, the ratios of old to new pool sizes are about
1.000543 and 1.00000882. All hits came from arithmetic. In particular,
the archived diffusion experiment supplied its **entire** tested divisor
pool, including training and control rows. Its 162 wide hits measure
reuse across lists. The original predictive results are reported in
[the selection experiment](proth_cm58wrapguide.md).

## Common coefficient

Set \(M=332192807\). The families are
\[
 n_t=1+(2+3t)2^M,\quad 0\le t<2^{28},\qquad
 N_i=1+29s_i^2 2^M,\quad s_i=3073+6i,\quad 0\le i<2^{26}.
\]
For every retained witness the replay checks primality of q with FLINT
and powers 2 to the positive exponent M modulo q, checking divisibility
of the target directly. All these q are proper divisors. It also checks
each successful source divisibility, including the original GIMPS exponent
or paired source progression for those archives.

A known wide factor gives \(h=2+3t\equiv-2^{-M}\pmod q\).
A quadratic match requires \((29s_i)^2\equiv29h\pmod q\). Because M
is odd, the square character of the right side is \((-58/q)\), found
by a lookup modulo 232. Take one modular square root and add the unique
multiple of q between 0 and \(28q\) making it divisible by 29. Divide by
29 and take the smaller of the two signed representatives. Each q
tested in this direction exceeds the previous quadratic trial bound
948,967,414 and therefore twice the largest \(s_i=402656251\). Only
the smaller representative can occur. Test the progression, index bounds
and original survivor bit.

For the reverse transfer take \(h=[29s_i^2]_q\). Then
\[
 j=[(2-h)q]_3,\qquad t=(h+jq-2)/3.
\]
Since \(q^2\equiv1\bmod3\), this gives the unique representative
\(0\le t<q\). Test \(t<2^{28}\) and the wide survivor bit. The wide
sieve has already exhausted primes through \(2^{28}\).

| Source | Wide t | Quadratic i | q | \(2^M\bmod q\) |
|---|---:|---:|---:|---:|
| Wide | 43,762,018 | 5,096 | 991,033,781 | 665,664,114 |
| Quadratic | 67,502,456 | 17,009,610 | 274,325,503 | 173,916,428 |

## Divisors applied to the quadratic list

Counts use the frozen quadratic mask for each source. The last two
columns assign each pair and each label to its earliest matching row.
Input counts include overlaps across rows. The first six rows are
historical divisors of the wide family. For the following rows the
source archives also include q never recorded against a wide survivor.
For these, reconstruct \(h\) from the paired progression or the
[modular halving computation](proth_cm58wraplogarchive.md).

| Source | Records above 948,967,414 | Matches | Fresh pairs | Fresh labels |
|---|---:|---:|---:|---:|
| Prefix through 30 bits | 34,951 | 393 | 393 | 393 |
| 31-bit prefix | 178,659 | 1,362 | 1,362 | 1,362 |
| 32–34-bit prefix | 485,599 | 1,063 | 1,063 | 1,062 |
| Other prefix factors | 95 | 0 | 0 | 0 |
| Paired factors in wide extension | 2,841 | 34 | 34 | 34 |
| Previously projected onto wide list | 3,295 | 18 | 18 | 18 |
| Full paired source | 120,706 | 1,303 | 1,260 | 1,260 |
| Saved GIMPS, through 44 bits | 1,297,184 | 1,971 | 1,940 | 1,939 |
| Generalized Fermat quartets | 128,202 | 0 | 0 | 0 |
| Tenth cyclotomic | 124,973 | 0 | 0 | 0 |
| Twelfth cyclotomic | 126,832 | 0 | 0 | 0 |
| Keller tables | 404 | 0 | 0 | 0 |

The 705,440 wide records provided 2,869 fresh labels. The wider source
archives provided another 3,199. In total 6,070 distinct pairs covered
6,068 labels.

## Divisors applied to the wide list

The reverse pass reads explicit witnesses and replays earlier bounded
experiments against recorded digests. Some large sweeps stored only
masks and checksums. The table covers the witnesses recovered here.

| Quadratic source | Original rows | Rows above \(2^{28}\) | Distinct q in row | Fresh wide labels |
|---|---:|---:|---:|---:|
| Published examples in the local notes | 13 | 13 | 12 | 0 |
| [Small odd part](proth_cm58wrapplus.md) | 865 | 165 | 161 | 3 |
| [Diffusion, all tested arms](proth_cm58wrapguide.md) | 4,701 | 4,701 | 4,701 | 162 |
| [Height and phase](proth_cm58wrapheight.md) | 852 | 434 | 434 | 13 |
| [After the torus snapshot](proth_cm58wrapkernel.md) | 728 | 728 | 728 | 11 |

The last 728 include 2 radix examples, 14 chirp examples, 119 range
witnesses and 593 kernel witnesses. Applying those records to the
[torus mask](proth_cm58wraptorus.md) reproduces the previous quadratic
mask. All 189 transferred pairs in this direction hit distinct labels.

Exactly 367 indices satisfy \(29s_i^2<3\cdot2^{28}\). These represent
the identical integer at \(t=(29s_i^2-2)/3\). After the two transfers,
the following seven wide survivors were already excluded on the
quadratic side. Their exclusion here uses the earlier mask bits. The
189-pair checksum covers just the explicit transfers.

| Quadratic i | Wide t |
|---:|---:|
| 28 | 101,539,449 |
| 62 | 114,724,241 |
| 66 | 116,328,289 |
| 129 | 143,060,953 |
| 186 | 169,627,969 |
| 234 | 193,754,113 |
| 265 | 210,187,833 |

## Replay

Run from this directory. The measured run took 5.275 internal CPU
seconds and 5.87 elapsed, with 450,215,936 maximum resident bytes.
The wide checkpoint used 1.098 CPU seconds, reverse sparse replays 1.052,
the quadratic checkpoint 1.205 and forward projections 1.812.
All inputs were local. The script returns the two survivor arrays
in memory via **wide, live = cross_masks()**. Wide is packed low bit
first and live has one byte per quadratic index.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogcross.py
~~~

SHA-256 values follow. Each pair stream is sorted lexicographically by
target index then prime, two unsigned little-endian 64-bit words per
pair. All packed masks use low bit first.

~~~text
Quadratic pairs    0eb38d3eebb7946f3a88edd4ecb848c53f5733e2e387205448b2e4cc8cf37d4f
Quadratic unpacked 65862bf8e99f2170682ea2b8e4c94012a0eddc89582c426a649970f070eac1bc
Quadratic packed   6c1fb091824bc49e7ace7d8fcdfd5630a83e50b5ec441e5510b5b0a47e597899
Wide pairs         f57c5c01cae93297f178a0df8cb94592ee36533b5f3f9b8f0e2e0536e3610296
Wide after 189     b2faada8d239bc3176f02e9251880149a9a93431d840a3676195a7980edf4fe2
Wide after 189 + 7 b2efcfed5bce4511294cfdb91913eafce13f0cb201a8348b0ee77dc678528176
~~~
