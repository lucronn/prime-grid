# Thirteen positions with a verified label at the center

## Follow-up protocol · December 23, 2026

The [13-cell transfer](gfn_family_four_sign_transfer.md)
used survival in a later screening window. The
[eight-sign experiment](gfn_family_four_sign_octants.md)
has now supplied 942 and 495 proved prime labels in two
smaller panels. Their overall results and sign scores
are known. No comparison to density on these panels
has been run. Use a single score with no fitting on
either panel. Treat this as exploratory.

Keep centers in the same signed population, passing
the same screen through 4,095. Require room on the
original three-weight grid for six scales on each
side along the same primitive direction. Here a is
even and the scale stride is one. The neighbors use
the center's m and sign and may have any scale in the
grid. Count how many of those twelve **other** norms
survive the same screen. No neighbor prime labels
enter the score. Check sample counts by direct norm
evaluation and comparison against all small primes.

Rank denser neighborhoods first. Select half the
eligible centers rounded down, taking a uniform
fraction at the last tied count. Report expected
primes compared with uniformly selecting that many
eligible centers, and how many complete lines occur.
Use the squarefree blocks of the earlier study, 9,999
resamples of entire blocks with the selected fractions
fixed, and 9,999 shuffles within blocks. Use seeds
2026122392 and 2026122393. Require at least 1% lift,
a positive lower 95% limit and one-sided permutation
tail below .025 on both panels to merit replication.
Use no reserved labels. Grant free neighborhood
computation and report the actual scorer time.

## Result

Ranking the denser half gave **+1.84%** prime yield
on the first panel and **−1.39%** on the second.
Neither interval clears zero. Across both panels just
nine eligible centers had twelve surviving neighbors.
One of those nine centers was prime. A complete line
here records passage of a small screen at 13 positions.
The [original line at step 30,030](prime_line_13.md)
contains thirteen proved primes.

| m | Eligible centers | Proved primes | Picks | Expected primes with score | Uniform | Recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 12,004 | 780 | 6,002 | 397.17 | 390.00 | 50.9194% |
| 8 | 12,411 | 398 | 6,205 | 196.23 | 198.98 | 49.3028% |

| m | Relative lift | Block interval | Shuffle tail | Complete lines | Prime centers on complete lines |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | +1.8389% | −3.7939% to +8.0537% | .2542 | 5 | 0 |
| 8 | −1.3865% | −9.5649% to +7.0389% | .6283 | 4 | 1 |

On both panels the cutoff fell at six live neighbors.
The selected fractions of ties were 405/932 and
1243/2790. Uniformly sampling within the last count
gives the fractional expectations shown. The interval
holds those fractions fixed. The shuffle is conditional
on exchangeable labels within the 24 blocks of each
panel. Neighboring windows can overlap and paired
signs can be dependent. The comparison is descriptive.

This direct check of prime yield agrees with the
[earlier large-grid comparison](gfn_family_four_sign_transfer.md#what-transferred)
in giving no reproducible advantage. In that separate
study, ranking 3,537,256 selections gained the equivalent
of 7.87 additional **screen survivors**. Their final
primality is unresolved. Keep the existing selection
policy and retire this neighborhood score.

## Reproduction

The [replay](gfn_family_four_sign_centers.py) constructs
the two labeled panels from scratch. For each primitive
direction it raises the direction once, then scales
the two coordinates to evaluate all twelve surrounding
norms. All 3,024 direct norm and small-prime comparisons
agreed. Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_centers.py
~~~

Scoring and direct checks took .2233 and .2287 CPU
seconds. The full replay with both certification
panels took 8.61 CPU / 8.80 wall seconds on one
low-priority M4 thread, peak RSS 246,562,816 bytes.

## Publication replay

All density counts, tie allocations, block intervals
and shuffle tails repeated from the published code in
8.32 CPU / 8.52 wall seconds including the eight-sign
study. Peak RSS was 245,366,784 bytes.
