# A common seed table can reveal survival, but covering the rows is expensive

## Construction and test

The [separate-seed calculation](gfn_discovery_rank_adaptive.md)
lets a sender read only its own future sequence and earlier public
answers. Give chosen odd primes, called hubs, a different role.
Disclose their entire raw sequences to the remaining senders.
For every row supported on the hubs and one additional seed,
that seed can now report **one bit** saying whether the row
survives any fixed extension. A row supported entirely on hubs
is computed directly. This is a star with the hubs in common.
For the physical grid one would have to calculate the sequence
of residues, or produce its effect some other way.

Indeed, for \(N=(16D)^{2^{23}}+1\), at each progression prime
multiply the public power of two, the appropriate powers of the
hub residues and any power of the last seed, all raised to
\(2^{23}\). Test equality to −1. This works also with repeated
factors and with the equivalent prescribed-sign table. Send the
conjunction of all passes. There are at most 3,600,000 bits
per sender even with no compression or credit for sparsity.
This counts the reply only. It gives the sender free access to
a potentially enormous common input. A pass leaves the target
unresolved. For an actual exclusion verify a proper divisor.

The initial question was whether a modest hub list covers 1%
of the actual rows and whether a further octave of screening
could pay for itself under a linear charge for the keys touched.
After the first coverage calculation, count forced keys using
unique representations and allow all intermediate depths.
Also relax the pricing calculation to any sublist, with a
different depth per row. These sensitivity calculations use
no new primality labels.

## Actual group sizes

Use the [original axes and screen](gfn_shift_four.md#inventory-and-the-shared-calculation)
and the first 3,600,000 primitive products in ascending order
after all 4,882 progression primes through 40 bits. Order
odd seeds by decreasing number of keys containing them,
ties by smaller prime. The first eight are 5, 7, 11, 13,
17, 19, 23, 29. For a row with support S its minimum number
of hubs is the **second largest distinct rank** in S. Full
coverage with no outsider needs the largest rank. Count each
product once. An axis key is compulsory for a fixed native
screen of these rows if any qualifying product has only one
presentation and uses that key. This lower bound discards all
other products when computing the charge.

| Hubs | All hubs | Exactly one outsider | Total covered | Compulsory x | Compulsory y |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0 | 149 | 149 | 15 | 98 |
| 3 | 0 | 536 | 536 | 75 | 224 |
| 4 | 20 | 2,413 | 2,433 | 314 | 344 |
| 5 | 64 | 5,903 | 5,967 | 435 | 477 |
| 6 | 179 | 12,768 | 12,947 | 560 | 604 |
| 7 | 349 | 21,160 | 21,509 | 691 | 727 |
| 8 | 610 | 32,772 | 33,382 | 788 | 841 |
| 9 | 1,116 | 48,816 | 49,932 | 893 | 946 |
| 16 | 12,314 | 230,738 | 243,052 | 1,411 | 1,442 |
| 32 | 123,827 | 831,254 | 955,081 | 1,891 | 1,942 |
| 46 | 289,163 | 1,262,976 | 1,552,139 | 2,130 | 2,163 |
| 47 | 302,503 | 1,287,411 | 1,589,914 | 2,141 | 2,174 |
| 53 | 385,357 | 1,423,166 | 1,808,523 | 2,202 | 2,232 |
| 64 | 544,009 | 1,612,604 | 2,156,613 | 2,289 | 2,311 |
| 94 | 1,024,299 | 1,810,093 | 2,834,392 | 2,400 | 2,400 |
| 128 | 1,639,228 | 1,594,360 | 3,233,588 | 2,400 | 2,400 |

Nine hubs suffice for 1%, 53 for half, 254 for all rows.
Even 94 force both full axes on this fixed list. There are
3,875,219 presentations of the 3.6 million products and
3,343,618 products with a unique presentation. The [driver](gfn_discovery_star.py)
checks that every presentation gives the same second rank
and verifies both ranks by direct divisibility every 14,217
positions. Little-endian uint16 SHA-256 digests for the second
and first ranks follow in that order.

~~~text
2e90f62d1eeb035bfb07fca5f06da524c17a71b2e05eaaf73b2442f727560982
3dd8f925c1e42a62229012645ba0a389c766607eea457f0cc606b50bd248e82a
~~~

## Restricted price of an exact extension

Now price a physical two-axis screen. It has to generate the
information in the bit. Its only observations are exact
extension survival or failure per row and binary primary outcomes.
The raw common table is no longer a free input. This illustration
assumes independent rows, even when they share factors.
It addresses the narrower question of screening cost if this
particular information can be computed at a scaled existing
tariff. It does not set a bound on other joint observations,
a cheaper kernel, or real prime probabilities.

Use the [bounded-retry budgets](gfn_wave_grant_limit.md#result)
\(B=112535.807783,113653.136004\) T4-years at
\(Q=1562424,1578221\) primary jobs. Start from any fixed subset
of the 3,129,803 survivors through 46 bits that remains after
the wider cut \(b=83+\log_2(13/8)\), assuming enough for Q.
The earlier modeled wider mean floor is 1,673,666.78. For
the illustration set the prime probability \(p=1-2^{-1/Q}\)
so Q independent jobs hit with gross probability exactly 1/2.
Grant perfect delivery. Price each primary at B/Q, reducing
*all* earlier charges in proportion to the number of tests
saved, including setup, screened inputs, recovery, retries,
deterministic proof, independent verification and audit.
Grant free choice of the list and zero training, inference,
transmission and extra verification charges. The controller
itself has a different full invoice.

For depth \(0\le d\le18\) above b, take survival \(b/(b+d)\)
with nested passes and every prime surviving. An extra octave
costs \(C=(428.915212+8.912963)13/3=1897.255425\) T4-years
at full width, scaling the [three-eighths invoice](gfn_wave_extend.md#matched-discovery-and-proof-budgets)
by the position count. Assume that in a layer from d to d+dd
each distinct native key used costs
\(C(\log 2)2^d\,\mathrm{d}d/4800\), even with arbitrary reuse
for every possible partner. This linear transfer lacks a device
measurement. Both axes together for one row through depth 18
already cost more than B, so a cheaper schedule ends earlier.

Run a finite policy on the branch where every primary misses.
It may base subsequent choices on all previously seen screen
outcomes. Stop collecting observations on a row when it is tested.
Conditional on this branch's generated **screen transcript**,
including fixed algorithm coins, the nominated unstruck rows
have independent prime probabilities \(p(1+d_i/b)\) at their
respective tested depths. Indeed the policy's choices are
then fixed and its screen conditions separate by row. Generating
the branch does not condition actual primary labels on misses.
Already eliminated rows and duplicates cannot improve the chance.
The probability of all actual misses is the average of the
conditional failure products.

To achieve at least half, some such path must have
\(\sum_i g(d_i)\ge Q\), where
\[
 g(d)=\frac{-\log(1-p(1+d/b))}{-\log(1-p)},\qquad
 g(0)=1,\qquad g'(d)\le\frac1{b-(b+d)p}
       <L=\frac1{b-.000102}.
\]
Here \(b+18<102\) and \(p<10^{-6}\). A worst-case cap T
below B allows at most Q tests on every path. On this particular
path, \(B-T\) is at most \(BL\sum_i d_i/Q\) minus the extension
price. All bounds below concern this cap, including the all-miss
path. Expected expenditure under early stopping is different.

### Fixed screen

Freeze the key lists for every covered 40-bit product. Use
one depth for all eligible covered rows, chosen before the
extension. For a hub count h let \(R_h\) count covered products
and \(F_h\) count the compulsory keys from the table. Then
\[
 B-T\le BL\min(1,R_h/Q)d-C(F_h/4800)(2^d-1).
\]
All hub counts 2 through 304 lose at \(d=1\). The two smaller
counts cover zero rows. At 32 hubs, nominal gross savings are at
most 821.874 T4-years against at least 1,515.037. Maximizing
\(ad-c(2^d-1)\) gives \(d=\max(0,\log_2(a/(c\log 2)))\)
for positive coefficients. The largest allowance occurs at
47 hubs at both prices.

### Arbitrary sublists and individual depths

Drop every constraint on the hubs. Allow any screened rows
and representations among the native keys, adaptive depths,
and free pruning of every unused key at each layer. Let m
count the eventually nominated rows reaching that layer.
The active keys must satisfy \(xy\ge m\), since each final
distinct product needs a presentation. Hence \(x+y\ge2\sqrt m\).
This lower price drops even the work spent on rejected rows.
The contribution to the savings bound per unit depth is at most
\[
 BLm/Q-C(\log 2)2^d\sqrt m/2400.
\]
This is convex on \(0\le m\le Q\), so it is bounded by the
larger value at zero and Q. Integrating the positive part
gives the same one-dimensional maximum with \(a=BL\) and
\(c=C\sqrt Q/2400\). No assumption about independent axis
choices enters this counting argument.

| Model | Q | Maximizing extra depth in bound | Saving ceiling, T4-years | Percent ceiling |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 1,562,424 | .185605 | 15.386 | .013672% |
| Fixed | 1,578,221 | .199858 | 17.959 | .015802% |
| Adaptive | 1,562,424 | .973073 | 356.719 | .316983% |
| Adaptive | 1,578,221 | .980069 | 364.933 | .321094% |

The adaptive speedups are bounded by 1.003180× and
1.003222× under this tariff. The proof requires the surviving
row's posterior to depend only on its own exposed depth. Raw
hub observations producing extra information about other
rows would change that assumption. The test suggests measuring
a scheme that obtains the extra bits without charging each
touched key at the present rate.

## Reproduction

Run gfn_discovery_star.py with the
[one-thread offline prefix](gfn_direct_sass.md#reproduction).
All prices use 192-bit balls. The small control compared 56
joint replies with direct fourth powers at five primes. It
found 20 rejections and 36 retained. The final M4 run took
3.75 CPU and 3.85 elapsed seconds including the common census.
The coverage and checks used .3464 CPU seconds after that
census. Two earlier pilots add 7.62 CPU / 7.84 elapsed seconds.
Peak RSS 338,083,840 bytes. No cloud use, GPU work, training,
target labels or claimed campaign savings.
