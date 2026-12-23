# Late screening for the square grid

Operation counts on the [frozen geometry](gfn_family_square_supply.py)
and a timing sensitivity, December 23, 2026. The square-grid device
kernel and its elapsed cost remain untested.

## Reusing the powers

Set N = 2²¹, P to the product of the 58 variable primes and
M = lcm(m) = 1,853,301,049,600 over the nine row multipliers.
For x = m(pq)² and y = ℓd² choose the largest divisor a of d with
a² ≤ d and put b = d/a. At each passing modulus r = 1 + 2²³t,
insert X and probe for −Y, using the bracketed operands for reuse.

    X = (P/q)^(2N) [(P/p)^(2N) (M/m)^N]
    Y = b^(2N) [P^(4N) M^N ℓ^N a^(2N)]

The integer identity X(xy)^N = Y preserves every strike even at
composite r. Apply the unique ownership mask and confirm (xy)^N = −1
mod r directly. A collision alone never eliminates a candidate.

To reproduce the counts, call geometry() with defaults and decompose
each y using decomposition(). The 3,000 columns give 260 pairs (ℓ,a),
145 distinct a and 408 distinct b with 31 in common. Their union
with the 305 prime factors of the d has 528 elements, maximum 2,017.
Add 4, 8 and 16. Assign primes depth zero. In ascending order give
each composite v the minimum of 1 + max(depth(i), depth(j)) over
available i,j > 1 with ij = v. All composites resolve in three
layers of 142, 66 and 18 products.

| Modular calls per passing position | Count |
| --- | ---: |
| Convert 305 fourth powers, then 20 squares each. Start 2 at 2² to retain 2ᴺ and square once more | 6,406 |
| Convert 58 squared fields, then 21 squares each | 1,276 |
| Product tree for P^(2N) and all omissions, 57 upward and 112 downward | 169 |
| Distinct (m,p) brackets for 2,675 rows | 178 |
| Composite layers above | 226 |
| M and nine M/m powers | 46 |
| Two column scales and 260 column brackets | 263 |
| **Total** | **8,564** |

For each multiplier power, multiply one seed per odd prime square.
For a factor 2ᵉ use the entry for 2^floor(e/2) when e ≥ 2 and
include 2ᴺ when e is odd. The entries for 2, 4, 8 and 16 supply
the even part in one lookup. Powering all 528 components
directly instead costs 8,564 + 223 × 21 − 226 + 3 = 13,024 calls,
including the three extra powers of two for the multiplier stage.
The [incumbent](gfn_discovery_fingerprint.md) uses 3,578 full calls,
170 transformed operands and 5,350 six-product tags. The proposed
split reserves 318 transforms and needs 5,675 tags. The
[matched host implementation](gfn_family_square_host.md) uses
317 transforms since only 57 fields occur as the second prime
on a row. Removing 105 low-use seeds leaves 308 transforms.

## Device gate

Try the [direct table](gfn_fourth_wave.cuh) first. With 1,024 heads,
1,024 bitmap words and 2,675 links, 3,469 words remain in 32 KiB.
The 986 three-word intermediates and 58 four-word transforms use
3,190 words before probing. Retain the 408 b values, 145 a values
and two scales at the end. Stage the 260 brackets before reusing
storage and synchronize. The 408 raw and 260 transformed operands
then use 2,264 words. Even the packed variant leaves 2,445 words
before inverse and padding.

For n = 2,675 uniform independent inserted tags and H heads, expected
links visited across 3,000 probes are approximately
3,000(n/H)[1 − (31/32)(1 − 1/(32H))^(n−1)], ignoring rare bitmap
boundary crossings. This gives 840 for H = 1,024 versus 274 for
H = 2,048 plus 2,675 visits rebuilding the packed bitmap. Measure
actual visits, atomic contention and confirmations. The direct
two-bit drop needs the cyclic interval [−tag−12, −tag].

Check four-word x storage, the 23-bit progression shift, 22 final
Euler squares and reduction bounds through 84 bits. Verify serialized
output against direct powers on small controls and synthetic 5y
columns outside the strip, including planted collisions and wrap.
Check spills, shared bytes and two-block occupancy at 384 threads
and at most 80 registers per thread. Time complete 2²²-position
windows, including mask, Euler, joins and confirmation, in both
orders on disjoint synthetic bands. Replicate on a second T4.

## Conditional price

The [old T4 comparison](gfn_discovery_grid_t4.md#t4-measurements)
saved 1.048110127 seconds over 2 × (2,513,925 + 2,512,065) joins
and 4,491 fewer products per join. Applying its 23.217 ps per
product to the excess calls above the 70.374079 ms incumbent peak
gives the following sensitivity. This mixes the old memory and
barrier changes and omits any new tag, setup or serial-square penalty.

| Joins per window | Reused powers | Direct powers |
| ---: | ---: | ---: |
| 157,120 (old trial mean) | 88.56 ms | 104.83 ms |
| 180,000 (stress case) | 91.21 ms | 109.85 ms |

The [nominal price calculation](gfn_family_square_cost.py) scales
the entire late charge by h, including 353.919623 ms setup per 64
windows. With setup scaling by h, the raw tie time is h × 70.374079
ms. With fixed setup, add (h−1) × 353.919623/(64 × 1.25²) ms for
full batches. Each extra 100 ms per batch costs 1 ms of raw time.

| Cutoff | h | Proportional setup | Fixed setup |
| --- | ---: | ---: | ---: |
| 82.6875 bits | 1.7764167 | 125.014 ms | 127.762 ms |
| 83.6875 bits | 1.5653521 | 110.160 ms | 112.161 ms |

These ceilings assume the transferred arithmetic rate, yield and
proof costs. Reprice with measured setup and whole-window peaks
before assigning any campaign saving.
