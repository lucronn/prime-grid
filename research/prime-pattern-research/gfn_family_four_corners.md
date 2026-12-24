# Can three corners of a square predict the fourth?

## Protocol · December 23, 2026

On the [product grid](gfn_family_four_lines.md), $z_{ij}=x_i y_j$.
For two distinct rows and two distinct columns,

$$
z_{ij}z_{kl}=z_{il}z_{kj}.
$$

Write $P(z)=(4z^4)^{2^{21}}+1$. Modulo any odd prime, a
hit requires $z^{2^{23}}=-4^{-2^{21}}$. All three known
corners hitting that **same prime** forces the fourth to hit
it as well. This does not depend on how far apart the corners
are. It gives no immediate information about a different prime.
Test whether a residual interaction persists between two
disjoint sets of screening primes. This is exploratory since
the 40-bit cut has already been studied.

* Use the [line replay](gfn_family_four_lines.py) to assign the
  5,051,947 distinct 32-bit candidates to their first addresses.
  For each occupied cell define $R$ as the indicator of survival
  to 36 bits minus the global ratio $4,542,689/5,051,947$.
* For each 36-bit survivor use the 24 squares with row and
  column offsets of equal absolute size 1 through 6 and either
  sign, inside its 13 by 13 neighborhood. Disallow wrapping.
  Require all three other cells occupied. Sum the products of
  their three R values and divide by the square root of the
  number of usable squares, scoring zero when there are none.
  Check integer counts by scalar evaluation on a sample and
  separately check the same-prime identity on small fields.
* Select the top half within each of the 343 previous height
  and 2-adic strata, breaking ties with seed 20261223406.
  Record the mask digest before loading the public 40-bit list.
  Test both the selection and its complement with the same
  19,999 matched randomizations and 9,999 height-block resamples
  used for the lines. Include a random ranking. Require at
  least 1% relative enrichment, lower 95% block limit above
  one and one-sided p below .025. Compare with direct screening.
  No use of later outcomes, no accelerator work.

### Same-prime saving to test separately

Across each public band, 32 to 36 and 36 to 40 bits, count
redundant hits within one screening prime on the **full** grid.
Include repeated products and already screened cells here.
The graph of row and column hits is a union of complete
bipartite components, since each eligible row power determines
a unique column power and conversely. In each component keep
the lowest row and the lowest column as a connected tree.
Regenerate every omitted edge from the three retained corners.
Compare independent component counts from degrees. Measure how
many positives and how many actual removals would disappear if
we simply discarded the redundant contacts without reconstruction.
Fit no parameters to those counts. A reduction in reported
edges is only a bound on the work removed by that shortcut.

## Results

The [replay](gfn_family_four_corners.py) found a sharp change
in same-prime redundancy between the two bands. A positive
edge is a row and column pair hit by a particular screening
prime. A candidate may have many addresses and many hits.

| Screening band | Raw positive edges | Components | Components with cycles | Largest component, edges | Edges implied by the tree | Share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32–36 bits | 760,010 | 252,025 | 45,542 | 112 | 195,495 | 25.722688% |
| 36–40 bits | 745,428 | 670,790 | 2,646 | 9 | 3,046 | 0.408624% |

In a component with $a$ rows and $b$ columns, one row and one
column use $a+b-1$ edges, leaving $(a-1)(b-1)$ implied edges.
The replay verified each path through the two stars, checked
component sizes against the degree products, and reproduced
the two published hit digests. It also checked 343,040 root
triples on small analogues. Discarding the implied edges
without completing their squares would lose 115,103 of the
first 509,258 composite eliminations and 1,521 of the next
449,336. The second count starts after full reconstruction
in the first band. The existing [screen](gfn_family_four_even_census.md)
already shares the powers and joins equal residues. This count
describes redundancy in the output. Constructing the trees from
the full edge list spends the original search cost.

### Across different screening primes

The 4,542,689 centers supplied 44,175,360 center–square pairs.
One geometric square may contribute at up to four centers.
23,926 centers had none. The other three cells had zero, one,
two or three survivors in 45,373, 1,208,594, 10,801,473 and
32,119,920 cases. Overlapping squares share observations.
The random and ranked masks together had SHA-256
`0bd2394c86b53a85fcfab3f6a952f3550ed33d21799f15a23f126450b1e02a6c`.

| Ranking | 40-bit hits | Matched ratio | Pointwise 95% block interval | One-sided p |
| --- | ---: | ---: | ---: | ---: |
| Random | 2,046,875 | 1.000135 | .999840–1.000409 | .1982 |
| Three-corner score, high | 2,046,470 | .999938 | .999649–1.000231 | .6550 |
| Complement | 2,046,883 | 1.000062 | .999769–1.000350 | .3459 |

The high half fell 127.70 short of its matched expectation
of 2,046,597.70. It retained 224,787 known composites and
49.995% of the next-cut survivors. A direct screen could fill
the entire 2,271,257 quota with survivors in the same strata.
The 49 height blocks and conditional shuffles follow the
[earlier comparison](gfn_family_four_lines.md). Shuffling
assumes exchangeability within strata. Shared rows and columns
can connect different height blocks. Neither
direction met the threshold. These labels measure screening
survival. They do not establish the primality of any survivor.

### How much can still be inferred deep in the search?

After the trial, consider a live edge at a single new prime
$q=1+2^{24}t$. Condition on it being hit. Under the
[uniform generator model](gfn_family_four_twist.md#inventory-and-independence-checks)
fix the quadratic signs and the coordinate for 2. The remaining
coordinates are independent uniform residues modulo t. A live
product's odd valuation vector v is primitive because the
inventory excludes odd parts that are perfect powers.

Any other product in that row has odd valuation vector u
independent of v over the rationals. Otherwise u is a positive
integer multiple of v by primitivity. Multiplier one would
make the products differ by a power of two, impossible within
the open factor-of-two span. A higher multiplier is excluded
because even the square of the smallest possible odd part
exceeds the largest grid product. These bounds hold on the
whole grid, including cells outside the eligible inventory.

The two congruences have Smith factors 1 and $\Delta$, the
gcd of their two-row minors. Each entry is at most 16 because
the odd primes start at five and every product is below $5^{17}$.
Consequently $1\le\Delta\le256$. Given the first congruence,
the second holds with probability at most $\gcd(t,\Delta)/t$.
This statement includes inconsistent second congruences.
The replay checked 77,880 right-hand sides in small two-variable
systems. Any edge implied by three others needs a second hit
in its own row. The union bound over the 2,674 other columns
gives

$$
\Pr(\text{implied}\mid\text{live edge hit})\le
\min(1,2674\cdot256/t).
$$

For $q\ge2^{54},2^{64},2^{74},2^{84}$ the respective bounds
are .000638, $6.23\,10^{-7}$, $6.08\,10^{-10}$ and
$5.94\,10^{-13}$, rounded up. This is conditional on the
model and applies to a particular live address. It needs no
independence between neighboring hits. It gives no bound on
the actual prime yield or on other ways of sharing the work.
Retire this completion rule for the expensive end of the screen.

### Reproduction

Generate the public input using the [census replay](gfn_family_four_even_census.md#replay).
One low-priority M4 thread used 10.26 CPU seconds, 10.36
elapsed seconds and 683,311,104 peak resident bytes. Ranking
itself used 1.00 CPU second. Pilots and repeats are extra.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_family_four_corners.py live.bin
~~~
