# Three products in a 512-point quartic row

## Protocol · December 20, 2026

The [device transform](prime_norm_window_wheel_quarticdevicefft.cuh)
uses two sets of seven general rotations per lane and 64 lanes per
row. Each of the 896 rotations currently takes four field products.
Try Gauss multiplication in the actual radix-eight factorization with
the [six-product field reduction](prime_norm_window_wheel_quarticlimb.md).
A table of three constants can share one product across both outputs.
Check that both directions can use the same entry. Pack the table by
keeping the first four columns at their original exponent addresses
and remapping the tails of the remaining three. Require at most 8 KiB
per field for the packed version with no extra indirect lookup or
pass. Compare the smallest table in this prefix and tail layout.
Report table size and the additional logical word reads separately.

Compare the ordinary four-product pair, the three-product pair with
online sums, the uncompressed precomputed triple and the packed
triple. The primary contrast is packed against ordinary. Use both
directions on the first limb field of each of the two T4 inputs.
Take 12 visits per arm and field with a balanced four-arm order and
its reverse. Keep every sample after one warmup. Use fixed-seed
dense residues, the same row layout and the same butterfly in every
arm. Require every output to match an independent radix-two transform
and direct inverse scaling checks. Verify all four fields on random
rows with edge residues, all table addresses and a wrong sign control.
Check a sanitizer build as well. Retain a local gain only if pooled
time, paired median, each half and both relative positions all favor
the change on each field. Report alternative arms separately.

Count actual row launches, including duplicated fixed rows in the
[two-row center](prime_norm_window_wheel_quarticinner.cuh). Reprice
the eight deliveries at specified hypothetical whole-square changes
of 0%, 1%, 5%, 10% and 20% on the measured limb calendar, including
all setup, corrections, fallbacks, proof and reserve. Keep any
unmeasured setup and per-square overhead explicit. A local M4
result earns no T4 credit. Use one low-priority CPU thread, no GPU,
cloud, new labels or full target powers.

## First trial

For a forward multiplier \(c+id\) use a triple
\((c,d-c,d+c)\) in Montgomery form. Put \(L=y(d-c)\)
and \(R=x(d+c)\). In the forward direction let \(A=c(x-y)\)
and return \((A-L,R-A)\). In the inverse direction take
\(A=c(x+y)\) and return \((A+L,A-R)\). Expansion gives the
two exact products of \(x+iy\) with \(c\pm id\). This takes
three products and three additions or subtractions, compared
to four and two. Computing the two sums online adds two more.
The [host driver](prime_norm_window_wheel_quarticrotation.py)
takes the ordinary control, field reduction and radix-eight
butterflies from production. The [row replay](prime_norm_window_wheel_quarticrotation.cpp)
uses the same stages and natural output order with a local
array for the transposes.

For step \(u\) from 0 to 63 and column \(j=1,\ldots,7\),
the exponent \(ju\) is at most 441. A direct triple table
takes 10,608 bytes. Keep \(ju\le252\) at the original
address. For larger exponents the three columns 5,6,7 use
addresses \(202+u,223+u,250+u\) respectively. Their tails
start at 253,266,287 and end at 265,286,313, so no distinct
phases collide. The resulting 314 slots take 7,536 bytes.
The exact count for direct prefix through \(m\) with disjoint
unit-stride tails is
\[
 m+1+\sum_{j=1}^7\max(0,63-\lfloor m/j\rfloor).
\]
Its minimum is 300 at \(m=180,186,189,190,192\).
Keeping five columns entirely direct costs at least 345,
too many for 8 KiB. With the chosen prefix 251 slots are
read. Both triple paths read an extra word per rotation.

The two directions on two fields require 24,576 outer rows
and 24,608 inner rows since the inner kernel duplicates
two fixed rows per 1,536. Each row uses 768 scalar products
inside the three sets of 64 radix-eight butterflies, plus
896 general rotations. The row total falls from 4,352 to
3,456 field products, **20.5882%**. Over a square this saves
44,068,864 field products or 264,413,184 short products in
the six-product reduction, adding 44,068,864 modular sums
or differences and 336.21875 MiB of logical root reads.
These reads can hit the cache. The count excludes the
bridge, the center operation and all non-row stages.

### Measurements

The undefined-behavior sanitizer and optimized build both
passed 21,504 scalar rotation comparisons per field pair
across two directions and two builds. The four fields each
detected 2,646 of 2,688 reversed sign controls per build.
Both builds used independent radix-two transforms with
ordinary 128-bit remainders. All 4,718,592 timed output pairs
matched, as did the scaled return after every inverse and
the untimed warmups. The first fields of the two pairs
are 18446732060686024703 and 18446720090612170751.
The generator seed is 20261220408 plus the zero-based field
index in the two consecutive pairs. Visit orders are
cyclic relabelings of 0,1,3,2 reversed in the middle block
and reversed again on the second pair.

| Field index | Arm | Total ms | Pooled saving | Paired median | Half savings | Arm first / last | Wins |
|---:|---|---:|---:|---:|---|---|---:|
| 0 | Four | 9.089040 | | | | | |
| 0 | Online | 9.809293 | −7.924% | −7.613% | −7.534%, −8.308% | −11.266%, −4.635% | 1 |
| 0 | Expanded | 8.494458 | 6.542% | 6.659% | 7.528%, 5.572% | 5.999%, 7.076% | 11 |
| 0 | Packed | 8.959834 | 1.422% | 4.221% | −1.726%, 4.515% | −.301%, 3.149% | 9 |
| 2 | Four | 9.279251 | | | | | |
| 2 | Online | 9.548042 | −2.897% | −5.549% | −4.265%, −1.544% | .268%, −6.239% | 2 |
| 2 | Expanded | 8.421998 | 9.238% | 7.143% | 8.705%, 9.766% | 11.915%, 6.412% | 12 |
| 2 | Packed | 8.789294 | 5.280% | 4.537% | 4.535%, 6.017% | −.031%, 10.151% | 9 |

The packed primary failed the directional gate. The expanded
secondary passed on these two M4 fields. Each visit included
48 forward and inverse rows. No observation was discarded.
Including compilation, instrumented controls and the calendar
took 3.45 M4 CPU and 3.95 wall seconds, peak 149,176,320 bytes.

### Discovery sensitivity

Replaying both archived T4 trials, the slower baseline is
12.629118549 ms per dependent square. Here the hypothetical
change applies to the entire primary square, with all 40
possible fallbacks still charged at the original control
price. The [eight-release model](prime_norm_window_wheel_quarticlimb.md)
keeps the 26-bin, 2,181,282-slot queue and conditional
.500083251 score, with the full original compilation, setup,
independent proof, reserve, corrections and delivery costs.

| Whole-square reduction | Critical release | Years | Saved | Factor |
|---:|---:|---:|---:|---:|
| 0% | 4 | 290,324.77 | 0% | 1 |
| 1% | 6 | 288,643.41 | .5791% | 1.00583 |
| 5% | 8 | 286,385.40 | 1.3569% | 1.01376 |
| 10% | 8 | 284,869.73 | 1.8789% | 1.01915 |
| 20% | 8 | 281,838.39 | 2.9231% | 1.03011 |

The CPU screen at 1.6 ns per phase takes 257,574.80 years
concurrently. A second of additional setup per slot would
add .069121 years and an extra square cost must be included
before applying the table. No calendar gain is credited from
the local timings. The discovery odds and sustained rates
remain projections.

## Follow-up protocol before the paired-digit test

Use centered radix-eight digits for the two low coordinates.
The opposite column pairs should be able to use one triple
for two rotations, dropping the number of logical words per
seven rotations from 14 on the ordinary path and 21 on the
first packed path to 12. Require an exact ordinary transform
without any extra field operation for the change of coordinates.
Count input addresses, aligned sectors and transpose conflicts
under the device layout. Include a missing shift control.

Compare ordinary, expanded, centered four-product and centered
three-product rows. Use the two remaining fields for timing,
new seed 20261221408 plus field index, 96 dense rows per visit,
12 visits, the same order design and acceptance gates. The
primary contrast is centered three against ordinary. Keep the
expanded version as a secondary comparison against ordinary and
compare centered three to expanded and to centered four. Use
all entries of independent 512-point matrix columns as a
separate position and phase check on at least one field.
Keep all previous arithmetic, proof and price qualifications.

## Centered columns

Write \(n=x+8y+64z\bmod512\) with \(x,y\) from −4 through
3 and \(z\) from 0 through 7. This is a bijection by successive
reduction modulo eight. For \(k=a+8b+64c\),
\[
 nk=64(za+yb+xc)+8ay+(a+8b)x \pmod{512}.
\]
Thus the same three radix-eight passes work. The first read
uses \(n=(\mathrm{lane}+64z-36)\bmod512\). For the second
and third passes send slot \(j\) to \(j\mathbin{\rm xor}4\)
before the rotations, putting each signed digit into its
ordinary class modulo eight. Columns \(1,2,3\) and their
negatives use opposite directions of the same triple. Slot
four uses the negative direction. Each seven-rotation layer
needs four triples with maximum address \(4\cdot63=252\),
or 6,072 bytes of relevant constants. The host harness also
holds the other arms' tables. The logical read count drops
from 14 to 12 words per layer when the coefficient is loaded
once per pair. This saves 96.0625 MiB per square before cache
effects, retaining the product count of the expanded table.

The [replay](prime_norm_window_wheel_quarticrotation.cpp)
checked 524,288 direct matrix entries in the two directions
and rejected all 512 shifted basis vectors. All 9,437,184
timed pairs matched the independent butterfly reference.
The two fields here were 18446694720240353279 and
18446717797099634687. The last two columns express savings
relative to the specified comparison, with all 12 visits
retained.

| Field | Method | Total ms | Saving vs four | Median vs four |
|---:|---|---:|---:|---:|
| 1 | Four | 18.354916 | | |
| 1 | Expanded | 17.196501 | 6.311% | 6.667% |
| 1 | Centered four | 18.488124 | −.726% | −1.578% |
| 1 | Centered three | 17.739543 | 3.353% | 4.220% |
| 3 | Four | 18.757957 | | |
| 3 | Expanded | 17.318043 | 7.676% | 7.071% |
| 3 | Centered four | 18.805208 | −.252% | −2.545% |
| 3 | Centered three | 17.573040 | 6.317% | 5.616% |

Centered three won 8 and 11 of 12 against ordinary. The
second half on field 1 lost .382%, failing the primary gate.
Against centered four it passed all directions at 4.049%
and 6.552% pooled. It lost 3.158% and 1.472% against expanded.
Expanded passed all comparisons with ordinary again, winning
10 and 12 pairs. Across the first two studies it won 45 of
48, on four fields with the same host compiler. This second
build and run used 4.31 M4 CPU and 4.92 wall seconds, peak
150,585,344 bytes.

The prime-researcher agent independently checked the centered
transform and an aligned variant over \(\mathbb F_{8191}[i]\)
against both direct matrices. A 36-position offset preserves
16 aligned 32-byte sectors per warp but touches five 128-byte
lines instead of four. With offset 32 let \(X,Y\) be the low
and high base-eight digits of the lane and \(b=[X\ge4]\).
Use \(x=X-8b,\ y=Y-4+b\). Then \(x+8y=\mathrm{lane}-32\).
Slot four in the middle layer now represents **both** signs
depending on \(b\). An incorrect fixed sign broke 448 outputs
per direction. Every shared group retained eight distinct
banks of 16 bytes in the checked transposes. The independent
run used .15 M4 CPU and .16 wall seconds, peak 16,187,392
bytes. These are address counts, not measured transactions.

## Quarter-turn protocol before new timings

Keep the original digit coordinates. For the root \(w\)
with \(w^{128}=i\), store \(c_j=\Re(w^j)\) and
\(b_j=\Im(w^j)-c_j\). The third coefficient is \(b_{j+128}\).
Test a contiguous table with 442 real parts and 570 differences,
and a 512-entry pair table with a wrap mask on the last lookup.
Both should fit in the control footprint and use no conditional
tail indexing. Keep the two prior controls, ordinary and expanded.
Check every phase and both directions, including a wrong quarter
turn, dense matrix agreement and the two earlier signed address
maps. Count table storage together with the outer bridge and
diagonal center if all use three products. Charge all logical
word loads for this extension.

Use fresh random inputs on all four fields, seed 20261222408
plus field index. Keep the balanced 12 visits per arm with
96 rows per visit. The primary contrast is the contiguous
version against ordinary. Test the masked and expanded versions
against ordinary independently. Report packed alternatives
against expanded too. Apply the same directional gate on every
field. A failure on one field rejects a uniform local gain
for that arm. Maintain the previous device and calendar limits.

## Quarter-turn result

Since \(w^{128}=i\), at \(j+128\) the components are
\((-d_j,c_j)\). The difference is \(c_j+d_j\) as required.
All rotations in either direction can use
\[
 (c_e,b_e,b_{e+128}),\qquad 0\le e\le441.
\]
These arrays take **8,096 bytes** including the 58 copied
difference entries beyond the end of the period. The separate
masked version uses pairs \((c_j,b_j)\) at all 512 indices,
reading the last word from \((e+128)\bmod512\). This costs
8,192 bytes. Both schemes keep the original 512-point row
order. Table size here measures the live constants for one
arm. The comparison program allocates all arms together.

Across 48 matched M4 visits the contiguous version won **46**.
Its paired median reduction was **6.831%**. Timing all rows
together gave 68.505496 versus 75.800258 ms, down 9.624%
or 1.1065×. The slowest ordinary visit on the last field took
3.378 ms and enlarged this difference. Dropping just that
pair would reduce the last field's saving from 16.136% to
8.393%. The reported results include it.

| Field | Ordinary ms | Expanded ms | Contiguous ms | Masked ms | Contiguous pooled saving | Median | Wins |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 18.365502 | 16.921833 | 16.719750 | 17.426666 | 8.961% | 8.387% | 12 |
| 1 | 18.153626 | 17.053834 | 17.063999 | 17.099708 | 6.002% | 6.517% | 11 |
| 2 | 18.375668 | 17.388874 | 17.189665 | 18.994667 | 6.454% | 6.662% | 11 |
| 3 | 20.905462 | 19.442125 | 17.532082 | 17.756083 | 16.136% | 6.705% | 12 |

The smallest half saving was 4.592% and the smallest relative
order saving was 5.452%. On each field, removing any one
pair still leaves a saving of at least 5.536%. Expanded also
passed against ordinary. The masked version failed on field
2 with a 3.369% pooled loss, including a 3.199 ms visit.
Against expanded the contiguous variant's pooled savings
were 1.194%, −.060%, 1.146% and 9.824%. The evidence favors
the three-product operation and the smaller footprint.
It does not establish a separate speed gain from compression.

All 18,874,368 timed output pairs agreed with the radix-two
reference. Both directions on field 1 also passed every
matrix entry, 524,288 total. Reversing the quarter turn
corrupted 510 of the 512 sum coefficients on each field,
as the two zeros stay fixed. Both signed input maps visited
all 512 positions and the warp counts reproduced the
independent address check. This trial including both builds
used 5.05 M4 CPU and 5.61 wall seconds, peak 151,994,368 bytes.

### Extension to other constants

The two-row kernel reads the center phase at its first row
only, so store the 257 rows of component zero through 256
and all 512 rows of component one. The negative partner
map covers all remaining rows, intersecting the first set
only at rows 0 and 256. This requires a compact group
address rather than multiplying the old physical row by
512. The two directions of the bridge can use the same
triple. Replacing the bridge and center pairs by triples
would require \(24(512^2+769\cdot512)\) bytes per field.
With the contiguous table, these three arrays fall from
16,785,408 to 15,749,024 bytes per field. This proposal
applies to the selected two-row path only.

The extra 15,732,736 rotations bring the total possible
saving to **59,801,600 field products** per primary square,
or 358,809,600 short products. With one extra word read
for each, logical reads rise by 456.25 MiB. Using centered
columns with pair reuse instead gives a 23.96875 MiB increase.
The counts assume no spills or redundant loads. The larger
tables have different cache exposure from the row constants.
This is an operation and storage estimate. The two additional
stages have no timing credit.

The first device comparison should change only the row
table and rotations, checking the existing GMP digests and
complete dependent squares. The 1.6 ns schedule above starts
to wait for the last screen even at a 5% whole-square gain.
Test which of these waits could be avoided by sharing across
more delivery boundaries before extrapolating a device result.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrotation.py
~~~

Append `--centered` or `--quarter` for the two subsequent trials.
Use `--rows-only` to omit the separate archived calendar or
`--replay` to reproduce the statistics from the 48 saved visits
below. The statistical replay and signed address checks consumed
.39 additional CPU and .54 wall seconds with peak 42,958,848
bytes. Independent integer arithmetic from the original four
field generators checked all 2,048 sums and 14,144 signed
rotation products. The agent found no discrepancy, including
the 510 bad turns per field. Agent interpreter cost unmeasured.
The [driver](prime_norm_window_wheel_quarticrotation.py)
uses the same offline receipts as the limb calendar, compiles
in a temporary directory and prints every paired time. Parent
total for the three experiments was 12.81 CPU and 14.48 wall
seconds, peak 151,994,368 bytes. One low-priority Apple M4
thread, no new GPU, cloud, full-size power or candidate label.

### Recorded quarter-turn visits

Elapsed nanoseconds by field and zero-based visit, then ordinary,
expanded, contiguous and masked. Each number covers 96 paired rows.

~~~text
0 0 1521834 1387166 1381125 1400125
0 1 1500167 1549917 1402166 1663542
0 2 1498792 1409625 1407750 1419167
0 3 1541875 1382958 1381459 1461250
0 4 1537042 1383000 1384792 1389833
0 5 1484750 1388791 1385708 1419625
0 6 1640500 1388125 1383333 1442041
0 7 1509917 1402667 1381583 1411083
0 8 1573542 1439083 1383417 1402375
0 9 1513875 1413209 1404334 1397375
0 10 1507000 1383042 1415000 1405250
0 11 1536208 1394250 1409083 1615000
1 0 1558459 1433208 1387625 1441458
1 1 1587208 1411000 1468708 1422208
1 2 1515084 1389792 1383667 1403500
1 3 1522333 1400250 1421416 1420625
1 4 1489084 1408792 1393708 1405792
1 5 1498458 1403625 1438333 1447292
1 6 1508042 1384333 1391458 1479500
1 7 1479458 1422958 1402333 1394917
1 8 1512208 1428458 1439292 1461792
1 9 1499834 1395292 1399083 1394375
1 10 1495292 1410834 1524209 1410041
1 11 1488166 1565292 1414167 1418208
2 0 1517333 1431167 1429500 1429833
2 1 1486792 1408500 1383541 1464291
2 2 1562459 1449250 1387291 1435959
2 3 1677917 1468792 1418833 1424167
2 4 1547542 1394166 1426917 1390667
2 5 1485250 1427541 1473125 1413084
2 6 1488458 1414750 1416458 1466333
2 7 1535750 1429166 1425792 3198958
2 8 1545542 1661833 1555041 1406625
2 9 1512750 1435125 1416250 1455833
2 10 1521250 1471917 1469750 1473459
2 11 1494625 1396667 1387167 1435458
3 0 2042084 1403125 1392666 1455042
3 1 1500208 1393250 1379833 1401625
3 2 1522875 1408917 1402416 1436667
3 3 1504084 1408916 1396500 1832666
3 4 1533959 1629625 1475792 1431541
3 5 1525959 1777042 1515917 1452333
3 6 1547417 1445833 1485625 1436500
3 7 1741708 1430166 1632709 1459292
3 8 1563958 1655709 1481333 1502541
3 9 1523459 1427709 1406167 1465542
3 10 1521959 1449666 1487583 1437125
3 11 3377792 3012167 1475541 1445209
~~~
