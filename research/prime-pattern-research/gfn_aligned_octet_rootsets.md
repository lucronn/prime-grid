# Column root traffic in the eight-run FIFO

## Protocol before replay

Test the tile-first [eight-run FIFO](gfn_aligned_octet_reuse.md#physical-result)
at the same three capacities, maps and data issue orders. Predict the
shortened [octet bank](gfn_aligned_octet_transform.md#root-order-and-bank-layout)
can be used directly after the 88 MiB work image and 4 MiB of draws.
Keep the middle charge at 176 MiB in both arms. Charge the trial for
every column root sector and its interference. Give the three-slot
control its roots for free. Require agreement with the published
data-only margins to rounding and a positive worst margin after the
122.9312 µs diagnostic at both bandwidth conversions. Also report the
smallest saving before that charge against the 160.308 µs historical
threshold. A failed bound leaves the actual issue order unresolved.
Consider a packed copy only if the direct bank fails.

## Bounding arbitrary root order

Use 32-byte sectors and initially empty write-back LRU sets. Full
sector stores allocate without a fill. In each set let W be the
number of ways, R the number of distinct read-only column root
sectors and n the number of work and draw contacts. Assume R < W.

* Replay only the data with W−R ways. Every hit survives with W
  ways under any interleaving of the root requests, since at most R
  distinct tags can be added to a data reuse distance. This bounds
  read fills. It also bounds dirty drains including the last flush.
  Two writes to one tag share a dirty residency if every consecutive
  contact from the first write through the second is a hit after
  the first. Preserving all those hits can only merge residencies.
* For a given root to miss twice there must be W distinct other
  tags between those references. At most R−1 are roots. The
  intervening gaps are disjoint for that root, giving at most
  1 + floor(n/(W−R+1)) fills. Multiply by R and sum across sets.

Both bounds apply simultaneously even with repeated reads and
adversarial root timing. They concern one internal boundary at
fixed data order and set placement. They omit middle-pass root
traffic, cross-boundary cache state, coordination, spills and
any effects of additional instructions or occupancy on issue order.

## Sector results

The [column enumeration](gfn_ring_stream.py) includes the field
modulus. The 410 first and 102 inverse records touch 130 sectors per
field, or 1,430 across eleven fields. For first record i in field f
the sector is 3,014,656 + 88,476 f + floor(i/4). The inverse starts
32,768 sectors later. The pitch is 2,831,232 bytes. Using these
addresses directly avoids a packing pass. Among 8,192 sets, peak R
was six for low bits, three for XOR and three for multiplication.

The [replay](gfn_aligned_octet_rootsets.py) uses the published sector
traces and hashes with a separate LRU implementation. In each set it
keeps the 16 newest data tags. A read contributes one transfer for
each capacity at most its stack distance. For a write use the maximum
distance since its preceding write, counting a transfer at the start
of each dirty residency. Cap missing tags and first writes at distance
16. The 12 minimum margins over issue order reproduced the original
data-only results to rounding. For fully associative LRU use the
[compressed replay](gfn_aligned_octet_lru.py), rounding the remaining
capacity down to a multiple of 512 sectors after reserving the roots.

Minimum remaining margin in µs over phase and striped order at full
conversion, with all root charges and the 122.9312 µs diagnostic.

| Index | 3 MiB | 3.5 MiB | 4 MiB |
| --- | ---: | ---: | ---: |
| Fully associative | 315.876 | 114.118 | 206.128 |
| Low bits | 90.086 | 207.097 | 222.473 |
| XOR | 490.961 | 388.076 | 257.745 |
| Multiplicative | 459.376 | 291.798 | 219.990 |

All 24 cases passed at both conversions. The worst case used low
bits, 12 ways and phase order. Its data-only 387.118896 MiB grew
by at most 11.767761 MiB of data transfers and 9.081848 MiB of root
fills. This gives at most 407.968506 MiB against 369.414032 MiB for
the control with free roots. At 3.2768 µs/MiB this takes 126.335300
µs from the 339.352597 µs work estimate. The modeled saving is at
least **213.017297 µs** in this panel, 52.709297 µs above the
historical threshold. The minimum margin after the diagnostic was
90.086131 µs at full conversion and 184.837606 µs at one quarter.

As a separate sensitivity, the largest trial upper bound was
415.039490 MiB at fully associative 3 MiB in phase order. Even
granting the control only 356 MiB for two image transfers, draws
and the middle would leave 145.891997 µs before the diagnostic.
That weaker comparison clears the diagnostic by 22.960831 µs and
falls short of the historical threshold. The matched comparisons
depend on the specified replacement and issue models. Hardware
validation is open.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_rootsets.py
~~~

The host run used 3.54 CPU / 3.89 wall seconds on one low-priority
M4 thread, including compilation, with 113,917,952 bytes peak RSS.
No device run.
