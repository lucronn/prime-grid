# Eight primes in the Prime Grid mirror

The [visualizer](<../../../../../../Explore Prime Grid.html>) has a placement with **61,356 four-prime matches**. The reference placement has 7,431. That is **8.26× as many matches**. Both associated 100-million-digit candidates passed trial division in 2,494 of the new matches. Only one of those 2,494 repeats six pixels to the right with both new candidates passing too.

[Zoomed view](<../../../../../figures/Eight primes in a mirror.png>) · [2,494 matches with coordinates](<../../../../../figures/Prime Grid mirror matches.csv>) · [Grid replay](grid_record_overlay.py) · [Full candidate strip](grid_record_strip.md) · [Bounds on further gains](grid_record_affine.md)

The [next interval of trial division](grid_record_height.md) left **2,493 matches** with both candidates surviving through 1,076,446,807. The original CSV records the earlier cutoff. Line 1,324 has \(v=-18051762\), whose candidate is divisible by 1,076,446,807. Both matches in the six-pixel repeat still pass.

## Reproduce the repeat

Use both directions, counting coordinates from zero at the upper left. Align the four starting pixels, then move all four six columns right. Each indicated number is prime. The upper labels decrease as the lower ones increase.

| Half | Start \(x,y\) | First label | Six pixels right |
|---|---|---:|---:|
| Upper | 8326, 7738 | 283,278,773 | 283,278,767 |
| Upper | 8332, 10612 | 189,106,409 | 189,106,403 |
| Lower | 2535, 19875 | 114,408,517 | 114,408,523 |
| Lower | 2541, 22749 | 208,580,881 | 208,580,887 |

Within each half, move **6 right and 2,874 down**. Across halves, pair row 1 with row 3 and row 2 with row 4. Each cross-half pair sums to **397,687,290** throughout these strips. That sum is divisible by every prime through 19. If either member of a pair avoids one of those factors, its reflection also avoids it.

The four large numbers use shifts \(-19050657,18298289\) in the first column and \(-19050654,18298286\) in the second. Each has 100,000,016 digits. All four passed trial division through 1,073,676,289. Their primality remains open.

## How the rows were found

Start with one of the [six surviving runs](grid_record_extension.md), at midpoint \(a=26442399\). Its first pair of primes is 18,246,611 and 34,638,187. The [signed strip](grid_record_strip.md) at this midpoint gives a candidate \(N(v)\) for every integer \(-37395199\le v\le37395199\).

For this whole interval seek pixel labels \(X(v)=x+2v,\ Y(v)=y+2v\) with \(x<y\), both odd, both above 71 and within the grid. For every prime \(q\le47\) that can divide \(N(v)\), choose the constant terms so each root \(r\) of \(N(v)=0\bmod q\) hits one label, by assigning \(-2r\bmod q\) to its constant term. At 3 assign the single root to both labels. The remaining relevant primes are 7, 17, 23, 31, 41 and 47. Try both assignments at each and combine by the Chinese remainder theorem. Ten placements fit. Adding 71 leaves zero in this two-label family.

The smallest absolute horizontal displacement gives
\[
 X(v)=152509831+2v,\qquad Y(v)=246682195+2v.
\]
Their difference is \(94172364=2874\cdot32767+6\). Exclude positions crossing the row boundary. When both pixels are prime the large candidate passes every prime through 47. For example \(v=-252\) gives two prime pixels, 152,509,327 and 246,681,691, while 71 divides the large candidate.

The replay used the HTML's own primeProgression and numberAt functions, checked both mirrored coordinates and counted each label once. There are 1,320,143 such pairs. For the four-pixel comparison put \(v<w,\ v+w=k\). Take the lower pair at \(v\) and the upper pair at \(w\). Then \(X(v)+Y(w)=Y(v)+X(w)=399192026+2k\). The reference \(k=0\) pairs opposite shifts.

| \(k\) | Mirror sum | Four prime labels | Both large candidates passed | Fraction |
|---:|---:|---:|---:|---:|
| 0 | 399,192,026 | 7,431 | 296 | 3.98% |
| −752,369 | 397,687,288 | 3,767 | 158 | 4.19% |
| **−752,368** | **397,687,290** | **61,356** | **2,494** | **4.06%** |
| −752,367 | 397,687,292 | 3,819 | 197 | 5.16% |

For the highlighted sum 210 four-prime matches recur at \(v+3,w-3\). Only the example at the top has all four large numbers still in the list. The replay and a separate direct sieve agreed on the highlighted counts.

## Why this is the unique optimum through 19

This optimization counts pairs clearing the small factors of the four **grid labels** through 19, for this fixed \(X,Y\). The table gives actual prime counts at the four indicated centers.

Modulo each odd prime \(q\le19\), the set of forbidden \(v\) residues has one or two elements. Reflection \(v\mapsto k-v\) preserves the set exactly when \(2k=-x-y\bmod q\). This follows by exchanging its two elements or fixing its single element. Each failed alignment removes at least one of the allowed residues at that prime, a loss of at least \(1/17\).

The joint period is \(Q=4849845\) and the allowed count per period is \(2\cdot3\cdot5\cdot10\cdot12\cdot15\cdot17=918000\). The smaller member of an unordered pair ranges over an interval of at most 37,395,199 integers, coverable by eight blocks of length \(Q\). A failed alignment therefore gives at most \(8\cdot918000\cdot16/17=6912000\) pairs before removing row crossings.

All other possibilities have \(k=-752368\bmod Q\). Counting complete periods and the remainder for each gives 7,007,119 at \(k=-752368\) and at most 6,690,538 elsewhere. Removing row crossings leaves **7,004,721** at the winning shift, above both competing bounds.

## Does this help choose the large numbers?

The first overlay screens out small factors by construction. A second placement was chosen from the ten using only root counts. At each split prime above 47 up to the square root of the largest pixel label, let \(h\) count residues forbidden by the two labels and \(c\) count those shared with the two roots of \(N(v)\). The local survival ratio is
\[
 \frac{q(q-h-2+c)}{(q-h)(q-2)} .
\]
The product estimates the effect of requiring two prime pixels over full residue periods. It gives 0.99341 for the six-column offset and at most 1.00969 for the best of the ten. The latter uses \(x=106539193,\ y=292652833\), a move of 2,920 left and 5,680 down. It shares additional roots at 73, 673 and 2,689.

| Selection | Positions | Through \(2^{20}\) | Through 1,073,676,289 | Fraction of positions | Fraction of prior survivors |
|---|---:|---:|---:|---:|---:|
| All positions fitting the six-column offset | 74,776,704 | 7,470,335 | 4,981,404 | 6.662% | 66.682% |
| Direct factor check through 47 | 24,440,647 | 7,470,335 | 4,981,404 | 20.382% | 66.682% |
| Six-column prime overlap | 1,320,143 | 401,400 | 267,702 | 20.278% | 66.692% |
| Highest modeled prime overlap | 1,341,963 | 413,430 | 275,996 | 20.567% | 66.758% |

The last row has its own row boundaries. Its negative and positive halves passed the full screen at 20.572% and 20.561%. The effect largely disappears after the initial sieve. The exact root alignment through 47 can be reused directly while retaining every candidate with a chance of being prime. Requiring prime grid labels discards many of those candidates.

At any prime above the trial cutoff every nonconstant arithmetic progression fitting two positions in this strip permutes the same residues. The [local factor calculation](grid_record_affine.md) bounds even the modeled improvement from moving both the midpoint and the shift linearly to less than 0.98%. These comparisons measure screening and local densities. The full primality tests remain outstanding.

## Replay

Run from this directory with the saved strip mask. The script uses the viewer's JavaScript via Node and also checks the unique optimum, both signs of the strip and the repeated match.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_overlay.py --export
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_record_overlay_picture.py
~~~
