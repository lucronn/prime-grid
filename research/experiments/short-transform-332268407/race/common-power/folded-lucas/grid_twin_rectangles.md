# Two matching 4×4 rectangles of primes

Open **Matching rectangles** in the menu next to **Trace ×5 ray** and choose **4×4 · 16 matching prime pairs**. The tour alternates between A and B. **Match** jumps to the partner and **Next pair** advances to the next cell. All 32 stops and reverse navigation were checked in the combined, upper and lower views in Chromium and WebKit. [Prime Grid](<../../../../../../Explore Prime Grid.html>) · [Magnified overlay](<../../../../../figures/Two matching prime rectangles.png>)

![Sixteen aligned prime pairs and their original grid positions](<../../../../../figures/Two matching prime rectangles.png>)

## Search and independent check

The upper half uses zero-based coordinates and the label \(536838145-x-32767y\). Search all 16,383 complete rows, omitting the shared center row. Try horizontal steps divisible by \(2310=2\cdot3\cdot5\cdot7\cdot11\) so every horizontal group shares the same residues at five small primes. Four columns must fit, leaving exactly four positive choices. The installed viewer's sieve finds every horizontal quartet. At fixed starting column x and horizontal step, take two matching rows and check for two further equally spaced rows. Allow every positive vertical step that fits. Count each number once across the mirrored halves.

| Horizontal step | Prime quartets | All-prime 4×4 rectangles | Vertical steps |
|---:|---:|---:|---|
| 2,310 | 313,021 | 1 | 1,464 |
| 4,620 | 228,824 | 4 | 2,886 twice, 1,320 and 3,630 |
| 6,930 | 145,342 | 2 | 1,170 and 1,740 |
| 9,240 | 60,957 | 0 | |

Exactly one spacing repeats in this family. Rectangle A starts at \((3190,7436)\) and B starts at \((14878,6982)\). The labels at row j and column i for \(0\le i,j<4\) are
\[
 A_{ji}=293179543-4620i-94565562j,\qquad B_{ji}=A_{ji}+14864530.
\]
Moving 11,688 pixels right and 454 up adds \(454\cdot32767-11688=14864530\). In the lower half both directions reverse. Of 169 offsets inside the aligned 13×13 windows, only the center has 16 matched prime pairs. The other offsets have at most two matches apiece. Both coordinate maps and independent FLINT checks agreed at all 5,408 distinct values. [Viewer scan](grid_twin_rectangles.py) · [Chart replay](grid_twin_rectangles_view.py)

A second enumeration used the Chinese remainder theorem to generate translations surviving small primes, then fully sieved and checked the remaining labels. For a fixed pattern, shifting by \((x,y)\) subtracts \(a=x+32767y\) from every initial label. One operation per small prime p can reject all shifts with a in the set of forbidden remainders modulo p. A value equal to p itself is allowed.

| Filter through | Single rectangle, fixed spacing | Both rectangles at fixed displacement |
|---|---:|---:|
| All legal placements | 146,056,575 | 52,489,349 |
| 23 | 291,183 | 3,413 |
| 47 | 37,054 | 146 |
| 97 | 2,906 | 2 |
| 251 | 137 | 1 |
| 997 | 7 | 1 |
| 23,170 | 2 | 1 |

For the joint shape the first cutoff giving a unique placement is **101**, which divides 235,320,809 at the other placement. This is a retrieval result for a shape discovered in the same picture. [Independent enumeration](grid_twin_rectangles_check.py)

## Prediction beyond the picture

Freeze the two rectangles and translate their labels together by \(600000000+18480b+t\) with \(0\le b<800\), \(0\le t<4620\). All 118,272,000 resulting labels are distinct. At a fixed row, the four columns fill adjacent disjoint intervals. Their total width 14,784,000 is smaller than the A-to-B displacement, and that width plus the displacement is smaller than the vertical gap. The smallest label is greater than the grid maximum.

Use a prime in A to select the corresponding B. For each of 12,800 groups defined by b, row and column, compare with randomly pairing the eligible labels in that group. With n eligible pairs, s source primes and t target primes, the reference has mean \(st/n\) and variance \((st/n)(1-s/n)(n-t)/(n-1)\). Add the means and variances for independent permutations. Two independent sieves, one with odd labels only, agree.

| Pool | Eligible pairs | Prime sources | Prime overlaps | Reference mean | Observed / mean | Standard deviations |
|---|---:|---:|---:|---:|---:|---:|
| All | 59,136,000 | 2,892,934 | 258,806 | 141,446.03 | 1.82972 | +328.10 |
| B screened through 251 | 5,930,676 | 529,954 | 258,806 | 258,375.60 | 1.00167 | +1.24 |
| Both screened through 251 | 1,086,436 | 529,954 | 258,806 | 258,607.91 | 1.00077 | +0.76 |

The displacement is divisible by 2, 5 and 29. A prime in A automatically avoids those divisors in B. After the small-divisor controls, the observed difference is consistent with random pairing under this reference.

A second exploratory test uses information from the shape. Reveal the first three rows, keep translations with at least two matches there, and predict B in the fourth row where A is prime and B survives through 251. Of 133,930 eligible pairs, 10,139 were selected. They gave **4,978 primes** against **4,995.34** expected, or **−0.36** standard deviations. Both sieves reproduced the counts.

## Replication on a disjoint range

I repeated the test with the translation starting at 1,200,000,000. The same 16 positions, displacement, screening cutoff and fourth-row rule apply. The smallest new label exceeds the largest label of the first experiment. The independent odd-only and full-width sieves agreed on the counts. All 32 original tour labels also passed trial division through their square roots.

| Pool | Eligible pairs | Prime overlaps | Reference mean | Observed / mean | Standard deviations |
|---|---:|---:|---:|---:|---:|
| New range, all | 59,136,000 | 242,919 | 133,666.16 | 1.81736 | +313.75 |
| New range, both screened through 251 | 1,086,803 | 242,919 | 243,299.59 | 0.99844 | −1.47 |
| Both ranges, all | 118,272,000 | 501,725 | 275,112.19 | 1.82371 | +453.95 |
| Both ranges, odd only | 59,136,000 | 501,725 | 550,224.38 | 0.91186 | −72.37 |
| Both ranges, B screened through 251 | 11,862,883 | 501,725 | 502,108.59 | 0.99924 | −0.79 |
| Both ranges, both screened through 251 | 2,173,239 | 501,725 | 501,907.49 | 0.99964 | −0.50 |

The even displacement keeps both labels at the same parity. That alone doubles the expected overlap compared with independently pairing all integers. At each prime p the pair excludes one residue when p divides the displacement and two otherwise. Over a complete period the Chinese remainder theorem gives the exact ratio for the small-prime screens
\[
  \prod_{p\le251}\frac{p(p-\#\{0,14864530\bmod p\})}{(p-1)^2}
  = 1.82672889\ldots
\]
The observed raw prime overlap of 1.82371× closely tracks this screen effect. After both screens the measured advantage changed sign between runs. The fourth-row rule gave 4,122 hits against 4,108.35 expected in the second range and 9,100 against 9,103.70 pooled. These comparisons use the within-group permutation reference throughout. For candidate selection, use the small-prime exclusions directly. The rectangle supplied no reproducible extra ranking benefit. [Replication](grid_twin_rectangles_check.py) · [Full-width sieve](grid_twin_rectangles.py)

## Third test on fresh numbers

Translating the same pattern by 1,800,000,000 gives 59,136,000 more
pairs. The two sieves agreed on the match counts. The raw rate was
1.82472 times its reference. Among the 1,087,336 pairs where both
numbers passed trial division through 251, the observed **235,689**
overlaps were 0.67 standard deviations below the expected 235,863.13.
The fourth-row rule picked 8,149 positions, yielding 3,832 hits
against 3,796.37 expected.

| All three ranges | Eligible pairs | Hits | Reference mean | Observed / mean | Standard deviations |
|---|---:|---:|---:|---:|---:|
| All | 177,408,000 | 737,414 | 404,277.00 | 1.82403 | +550.23 |
| B screened through 251 | 17,795,877 | 737,414 | 738,094.64 | 0.99908 | −1.15 |
| Both screened through 251 | 3,260,575 | 737,414 | 737,770.63 | 0.99952 | −0.80 |
| Fourth-row rule | 389,963 | 12,932 | 12,900.07 | 1.00248 | +0.41 |

In the last row, the eligible count covers every source prime with
a screened target in the fourth row. Hits count target primes among
the 26,969 positions picked by the first three rows. Neither rule
showed a repeatable gain after the small-prime screen.
[Independent replay](grid_twin_rectangles_check.py) · [Full-width sieve](grid_twin_rectangles.py)

## Fourth test and pooled sanity check

With the same spacing, displacement and selection rules, the next
translation started at 2,400,000,000. Both sieves found 230,344
matches among 59,136,000 new pairs. Of these pairs, 1,087,702
passed both small-prime screens. Random pairing within the screened
groups predicts 230,463.06 matches, a difference of −0.46 standard
deviations. The fourth-row rule picked 7,816 positions, with 3,582
hits against 3,596.83 expected.

| All four disjoint ranges | Eligible pairs | Hits | Reference mean | Observed / mean | Standard deviations |
|---|---:|---:|---:|---:|---:|
| All | 236,544,000 | 967,758 | 530,316.04 | 1.82487 | +630.58 |
| B screened through 251 | 23,729,421 | 967,758 | 968,388.67 | 0.99935 | −0.92 |
| Both screened through 251 | 4,348,277 | 967,758 | 968,233.69 | 0.99951 | −0.92 |
| Fourth-row rule | 515,486 | 16,514 | 16,496.90 | 1.00104 | +0.19 |

The fourth-row rule selected 34,785 of the eligible pairs. The
standard deviations use the within-group permutation model above.
The measurements apply to these translations of the two rectangles.
They give no measurable improvement in selection after screening.

## Which part transfers

The [large candidate screen](grid_reciprocal_strip_sieve.md) uses the same idea of striking a whole set of translations at once. Its 50,000 decisions agreed with direct checks. The expensive step is determining which remaining labels are prime. The screen alone has an exact symmetry that prevents ranking the surviving rows by their individual chances in the randomized construction.
