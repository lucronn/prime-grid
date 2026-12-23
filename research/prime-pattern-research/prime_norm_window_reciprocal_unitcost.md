# Full-square cost of the rolling inverse

At the [paired driver's](prime_norm_window_reciprocal_unitbench.hpp)
64-column setting the rolling inverse removes **367,988,300 logical
bytes per square** compared with the staged inverse on exactly the
same aligned input. It spends **54,769,728 additional full modular
products** through reconstruction. Charging each source reference
to a root table reduces the traffic saving from 27.21% to 6.37%.
These counts leave the direction of the device timing result open.

## Matched alternatives

The [count replay](prime_norm_window_reciprocal_unitcost.py) follows the
[16M accounting](prime_norm_window_reciprocal_sixteencost.md) for three
fields and one complete square. The first two rows use \(D=16\),
\(m=4,152,410\), \(n=2m+1\). The aligned rows use
[\(D=1\)](prime_norm_window_reciprocal_aligned.md),
\(m=1014\cdot4096=4,153,344\), \(n=2m\). All have width \(W=4096\)
and padded length \(P=W^2\). All aligned paths use one shared entry,
the same height passes, digits, thresholds, taps and multiplier.

| Path | Garner lifts | Short tap products | Logical bytes | 32-bit root references | Bytes including roots |
|---|---:|---:|---:|---:|---:|
| Separate 16M entries | 17,193,597 | 75,619,629 | 1,485,134,884 | 629,489,664 | 4,003,093,540 |
| Shared 16M entry | 17,193,597 | 75,619,629 | 1,352,257,748 | 623,984,640 | 3,848,196,308 |
| Aligned staged | 17,197,440 | 75,636,576 | 1,352,289,740 | 623,984,640 | 3,848,228,300 |
| Strip 32 | 21,285,888 | 81,769,248 | 1,026,234,240 | 685,331,328 | 3,767,559,552 |
| Strip 64 | 18,949,632 | 78,264,864 | 984,301,440 | 654,657,984 | 3,602,933,376 |
| Strip 128 | 17,781,504 | 76,512,672 | 963,335,040 | 639,321,312 | 3,520,620,288 |
| Strip 256 | 17,197,440 | 75,636,576 | 952,851,840 | 631,652,976 | 3,479,463,744 |

| Path | Transform products | Transform add/sub | Products through Garner | Add/sub through Garner |
|---|---:|---:|---:|---:|
| Both conventional 16M entries | 1,101,201,408 | 2,516,582,400 | 1,187,169,393 | 2,550,969,594 |
| Aligned staged | 1,101,201,408 | 2,516,582,400 | 1,187,188,608 | 2,550,977,280 |
| Strip 32 | 1,193,218,944 | 2,782,396,416 | 1,299,648,384 | 2,824,968,192 |
| Strip 64 | 1,147,210,176 | 2,649,489,408 | 1,241,958,336 | 2,687,388,672 |
| Strip 128 | 1,124,205,792 | 2,583,035,904 | 1,213,113,312 | 2,618,598,912 |
| Strip 256 | 1,112,703,600 | 2,549,809,152 | 1,198,690,800 | 2,584,204,032 |

Sharing the conventional entry avoids two signed 64-bit reads per
digit, saving 132,877,136 bytes (8.947%). It also saves 5,505,024
source root references. The combined reduction is 154,897,232 bytes
(3.869%). Moving from that shared path to aligned staged adds 31,992
logical bytes and 3,843 lifts. The following changes all use aligned
staged as the denominator.

| Strip | Logical bytes saved | Including roots | Extra products through Garner | Repeated columns | Groups | Barriers per group |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 24.11% | 2.10% | 9.47% | 1,664 | 128 | 1,112 |
| 64 | 27.21% | 6.37% | 4.61% | 832 | 64 | 1,912 |
| 128 | 28.76% | 8.51% | 2.18% | 416 | 32 | 3,512 |
| 256 | 29.54% | 9.58% | 0.97% | 208 | 16 | 6,712 |

## Derivation

Count triples of full modular products, explicit modular adds or
subtracts, and 32-bit device root references. In the
[transform](prime_norm_window_reciprocal_slab.metal), one 512-point
direction takes \(3\cdot64\) octets at \((4,26,1)\) and
\((63+56)7\) rotations at \((1,0,1)\). A width inverse takes eight
such transforms, 512 ordinary octets and \(511\cdot7\) rotations,
giving \((18433,53248,12289)\) per column. An entry uses 16 adds
per padded octet. The [shared entry](prime_norm_window_reciprocal_sharedentry.metal)
reads one quarter root for eight padded octets, reducing references
by 448 per column per field. Counting one reference per padded octet
in every variant would add 22,020,096 bytes to each shared path.
Compiler reuse, broadcasts and cache hits can change physical loads.

Per width frequency and height direction, use the same eight binary
transforms and rotations, 512 twisted octets at \((18,24,4)\) and six
phase setups at \((1,0,2)\). For each of 512 centers replace two
ordinary octets by one \((11,50,0)\) cyclic square. Both directions
together give \((52750,103424,26650)\). Summing entry, height and
exit over \(W\) gives the [prior per-field counts](prime_norm_window_reciprocal_sixteenpass.md).
Each extra inverse over three fields costs \((55299,159744,36867)\)
and 49,152 slab bytes.

The [Garner lift](prime_norm_window_reciprocal_sixteen.metal) adds
five full products and two explicit modular subtractions per triple.
The counts exclude operations internal to Montgomery reductions,
the signed encoder, the extra two-field reduction, integer assembly
and centering. Track the short tap products separately, including
zero terms at the ends. Logical bytes omit on-chip operations, fixed
tap and argument constants and status handling.

**Staged.** Let \(t=n-2m\), \(J=\lceil m/256\rceil\) and
\(Z=P-(2n-1)\). Each group requests 13, 5, 5 and 13 predecessors in
the four blocks. The [boundary pass](prime_norm_window_reciprocal_unitstage.metal)
replaces exactly the 36 clipped at the origin. The resulting
\(A=4m+36J+t\) lifts include the checked zero at \(4m-1\) for
\(D=1\). There are \(m+3(J-1)\) main pairs, 13 boundary pairs,
12 scalar corrections and \(27t\) signed top products. The total
tap count is \(18(m+3J+10)+108+27t\). With \(d=4\) digit transfers
for separate entries and \(d=2\) for shared, logical bytes are
\[
 60P+8dn+12(A+Z)+2J\cdot34\cdot4+1472+4t.
\]
The 23 four-long corrections are each written and read once.

**Rolling.** For strip width \(s\), \(G=W/s\) groups process
\(V=1014G\) row strips. The [column kernel](prime_norm_window_reciprocal_unitcolumn.metal)
repeats all three inverse transforms for \(13G\) predecessor columns.
Only the outer blocks require lifts at offsets \(-13\) through
\(-6\). All four need the last five. Hence \(A=4m+36V\).
The three required predecessor pairs and ten additional
[seam pairs](prime_norm_window_reciprocal_unitroll.metal) give
\(18(m+3V+10)+108\) short products. Check padding in the inverse
planes of owned columns. The logical bytes are
\[
 48P+16n+12W\cdot13G+8V(2+s/8)+1920.
\]
The first term covers slab entry writes, height reads and writes
and inverse reads. The table term charges 1,014 active lanes per
1,024 allocated. The seam writes ten temporary vectors, reads them
back, writes 20 final vectors and reads those back. This charges 60
transfers of 32 bytes for 20 reused slots.

## Device comparison

Both final inverse layouts load four complete 32-byte sectors per
32 words in the [sector model](prime_norm_window_reciprocal_swizzle.md).
The staged path varies eight frequencies by four columns per warp.
The rolling path varies 32 frequencies at fixed column. Staged tile
output writes adjacent logical columns at a stride of four 64-bit
words, touching 32 sectors for a full warp. Rolling stores exchange
the upper digits to fill 507 sectors per column. Logical bytes count
the same output size in both.

The direct first octet removes the initial shared staging pass.
Each inverse now uses five binary barriers and two final exchange
barriers. Cross-field and cross-column barriers protect scratch reuse.
Three additional barriers apply to every column, plus one for each
owned output, giving \(24(s+13)+s\) per group. All 1,024 lanes
participate while 512 perform the binary arithmetic. A group uses
32 KiB of scratch. Each active lane carries 33 words of rolling
state and saves four second-field residues before temporary values.
Large strips reduce repeated work but leave fewer independent groups.
Spills, barriers, occupancy and cache reuse can outweigh the logical
saving.

Compare both complete dispatch sequences on the same device, including
padding, seam and output work. Check full endpoints against GMP and
each other, time GPU and wall intervals in alternating order and
replicate with reversed order and a second seed. The paired driver
uses strip 64. The remaining widths here are counts for alternate
compile-time settings.

## Sensitivity at equal modeled discovery odds

The [aligned calendar](prime_norm_window_reciprocal_aligned.py) uses
the same conditional prime law, 2,219 releases, 2.2 million attempt
cap, launch allowances, independent replay and reserve as the
[earlier comparison](prime_norm_window_reciprocal_sixteencost.md).
Use its historical 50% reference at 50,171,470 days to price the
exponent change. The old exponent takes 332,192,807 squares per
attempt and the aligned exponent takes 332,267,519. At 0.1 ns
resolution their largest passing square times are 6.5969052 ms
(1,978,052 launches) and 6.5939396 ms (1,978,497 launches).
The aligned path needs a 0.044954% shorter complete square to tie
that reference. The aligned staged and rolling paths share this price.

| Assumed aligned time relative to old | ms per square | Modeled days | Years | Launches | Time saved | Old / aligned |
|---:|---:|---:|---:|---:|---:|---:|
| 101% | 6.6628743 | 50,683,897 | 138,764.95 | 1,978,026 | −1.0214% | 0.989890 |
| 100% | 6.5969052 | 50,193,520 | 137,422.37 | 1,978,477 | −0.0439% | 0.999561 |
| 99% | 6.5309362 | 49,703,041 | 136,079.51 | 1,978,933 | 0.9337% | 1.009425 |
| 97% | 6.3989981 | 48,721,781 | 133,392.97 | 1,979,861 | 2.8895% | 1.029754 |
| 95% | 6.2670600 | 47,740,086 | 130,705.23 | 1,980,810 | 4.8461% | 1.050930 |

These hypothetical times are independent of the traffic counts. A
revised discovery forecast requires measured throughput and evidence
for the assumed candidate yield. The count and price replay took
1.04 CPU seconds, 1.09 wall seconds and 43,040,768 bytes peak RSS
on the M4, entirely on the CPU.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_unitcost.py
~~~
