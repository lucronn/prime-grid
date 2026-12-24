# Identifying a bucket from a joint message

## Scope · December 24, 2026

Test whether two indistinguishable singleton substitutions per
gate still limit discovery if one answer can read **all** gates
together. A singleton at gate t means exactly one row is struck.
Fixing all other outcomes, require each possible reply to occur
on at least two different active singleton symbols whenever it
occurs on any. Compare one test to the paired local-message
stop-loss bound. The input is a finite incidence table. This
ideal detector reads that table, including the very information
a useful algorithm would have to obtain cheaply.

### A homogeneous counterexample

Three independent gates each strike one uniformly chosen row of
four. There are no other losses. Index records by $16x+4y+z$
using symbols 0 through 3. The four disjoint 64-bit masks in
[the checker](gfn_family_four_bucketalert24.py) select the row
to test. Every mask has 16 entries, omits its own symbol, and
intersects each axis line in 0, 2 or 4 entries. Thus one test
wins with probability one at zero isolated singletons. At
threshold 1/2 the local formula would allow only
$1/2+4(1/2)^4=3/4$. The nonlocal fibers need not be rectangles.

I found the masks by enumerating the 256 binary arrays of even
line parity on each three-symbol cube. The eight Cartesian
products of the two pairs {0,2} and {1,2} on each axis span
the arrays. Embed the cube excluding the output symbol. Keep
weight 16 and all six permutations of the other symbols.
Six masks per row remain and a disjoint cover exists. The
search took .02 CPU / .04 wall seconds, 14,548,992 bytes peak
resident memory, on one low-priority M4 thread.

## Any sufficiently large compatible sets

Take n eligible rows and B = ceil(n/k) fixed buckets of at most
k rows. At each visible gate t fix an ordering of its feasible
active singleton letters. Let their number be at least A, with
$A\ge2B$. These alphabets can differ. Any padding rows must
have actual possible singleton events and be part of the
allowed input to the oracle. Fix a shift u modulo A.

1. Sum u and the zero-based ranks at all visible singleton
   gates modulo A. Give nonsingleton outcomes zero weight.
2. On residue $j<2B$ answer bucket $\lfloor j/2\rfloor$.
   Otherwise choose a row free of **visible** strikes and
   return its bucket. Choose any default if all are struck.
3. Try all members of the returned bucket, stopping at a
   proved success. Only the bucket number is public. Revealing
   the checksum or the override bit could separate the pairs.

In any visible one-gate slice the first A letters traverse every
residue, so every possible bucket appears at least twice. A gate
ignored by the oracle has a constant reply. If it has exactly one
active letter, the no-isolation premise already fails at the root
for that gate. Empty or one-letter gates require explicit treatment
before applying this premise to a whole model.

For any fixed visible record a uniform shift keeps the preferred
answer on at least $1-2B/A$ of shifts. For a visibly clear row i
let $r_i$ be the conditional probability of a genuine success
after the hidden gates and terminal coin. Choose a free row
maximizing this probability. In the independent-gate model with
private coin probability $c_i$ this is
$r_i=c_i\prod_{t\ {\rm hidden}}(1-p_{it})$. Set the maximum
over an empty list to zero. With independent public shift, success
is at least

$$
 (1-2B/A)\ E\max_{i\ {\rm visibly\ clear}}r_i .
$$

A fixed shift attains at least this average. The maximum equals
the indicator of any vacancy only if clearing the visible gates
suffices for certain success. Small terminal probabilities can
erase the benefit. The incidence table gives no access to a
hidden terminal coin. Testing a full bucket can improve the
lower bound. No assumption about independence of rows is needed.

### Illustrative scale and open requirements

The [prior conditional stock ceiling](gfn_family_four_prefixfloor24.md)
gives n at most 2,270,713 on its stated event. If A were at
least 1,637,341 (about 40% of the 4,093,353 public rows),
1,287 guesses would require 1,765 buckets and keep above
99.78% of the preference probability. Sixteen guesses need
141,920 buckets and keep above 82.66%. The 1,287 count prices
the earlier ideal decision, including one winning proof and
one independent replay. Actual full tests require their own
bill. None of these assumptions provides a cheap query or a
physical inventory of visible late strikes.

An exploratory census used the [original axes](gfn_family_four_even.md).
For each axis entry x let d(x) be its odd squarefree kernel.
The kernel of xy is $d(x)d(y)/\gcd(d(x),d(y))^2$. Across all
7,155,625 addresses there were 4,575,677 distinct kernels,
maximum multiplicity 694 and 32,714,699 ordered equal-kernel
pairs, including the diagonal. Since every public product has
an address, the equal-kernel fraction in the 40-bit census is
below $1.953\cdot10^{-6}$. The raw calculation took 1.40 CPU /
1.42 wall seconds and 265,142,272 bytes peak, plus 1.01 CPU /
1.02 wall for axis inspection.

For the [compatibility test](gfn_family_four_even.md#arithmetic-and-inventory)
write $y_t$ for the active fraction and $u_t=1-2y_t$.
The mean lost exposure from ignoring gates with $y_t<b<1/2$
is at most $b\sum_t u_t^2/t\, /(1-2b)^2$. Expanding the
square cancels the common twist, leaving pairwise quadratic
characters of products. The equal-kernel count only addresses
the constant terms. Bounding all remaining character sums,
checking any required field GRH assumptions and quantifying
the hidden terminal losses are open here.

The small examples are synthetic checks across every input,
with no training, ranking on private labels or new device work.
The result places a limit on transferring a local theorem to
arbitrary joint observations. It earns zero campaign savings.
A physical construction would have to price obtaining the
joint answer as well as selection, discarded rows, proof and
independent replay.

## Reproduction

Use the standard library for the finite checks and the
[pinned environment](gfn_family_four_crowd24.md#replay-and-cost)
for the optional raw census.

~~~sh
nice -n 19 python3 -B gfn_family_four_bucketalert24.py
nice -n 19 python -B gfn_family_four_bucketalert24.py --raw
~~~

The assembled replay also checked every one of the 64
homogeneous inputs, 955 varying-activation slices and 504
shift averages. The full raw check reproduced the digest
d4e269f97b4e34f11acb550448bece2b6e3b27458f8f85db8605fed3fb9fcdd1.
This final replay including the census took 1.43 CPU /
1.44 wall seconds with 267,157,504 bytes peak resident
memory. Even for a joint answer the [support bound](gfn_family_four_parityhint24.md#any-signal-reading-r-distinct-positions)
still applies when the identities of all consulted
positions are chosen from prior observations.
