# Folding four q inputs inside a forward column

## Protocol · December 23, 2026

The [carry-side reduction](gfn_discovery_lift_ports.md) exhausted
the peak allowance in four wide shuffles. Move all quartet
arithmetic to the beginning of the compact q forward. Keep a
full signed input available for replay. Preserve the 132-round
schedule's 128 rows by 64 columns per compact job, its two-slot
return and its single opposite-root check. Keep the independent
endpoint check, since the alarm has a weight-five miss.

* Assign each lane 16 retained positions in one column at
  row stride eight. Form the retained and sibling words and
  two eight-product signed sibling partials, then run the
  first four retained binary layers locally. Use the actual
  32-column tile pitch. Verify that a 128-row outer pass and
  all 64 packets partition the whole signed input and both
  outputs. Check alignment, issued sectors, register-index
  exchanges and reuse of sibling weights within a warp.
* Compare original signed emissions with preweighting the
  three q emission constants by the quartet root power.
  Test a corrected two-pair combination with biased folds and
  a direct combination without correction. Prove 32-bit bounds
  through the next four layers and 64-bit bounds on the partials
  and their merge. Check endpoints, random signed words and
  a deliberately incorrect root or wrap. Use seed 20261223125.
* Test both fields A and B on the 484 and 538 plans, multipliers
  1 and 3, at physical length. Check every retained output by
  direct evaluation and every sibling against the full signed
  projection. Square both projections and compare to a complete
  q square. On the 538 B coherent input and its first successor,
  require agreement after recovery with the complete field.
  Confirm access to the original q via the immutable full input.
* Compile the two proposed forward entries and an already-folded
  control against the same virtual sm_75 target. Count instructions,
  requests and dynamic index costs, and check for local storage.
  Count the carry-side price of preweighting separately. Compare
  to the [priority schedule](gfn_discovery_lift_priority.md).
  Require positive aggregate and peak margins before considering
  a native device test. Treat virtual counts as sensitivities.
  Charge for extra array traffic, lookup tables and unfinished
  integration. One low-priority CPU thread, no new labels or GPU.

## Arithmetic result

The [packet](gfn_discovery_lift_column.cuh) combines the four
words and computes the first four compact layers in registers.
The [CPU replay](gfn_discovery_lift_column.py) checked the
result against direct polynomial evaluation, then used those
values as actual inputs to the remaining branch squares. The
preweighted version removes 246 virtual instructions relative
to the ordinary signed version. Its projected saving depends
on the [end of the column schedule](gfn_discovery_lift_priority.md).

### Signed inputs

For four scaled q residues $x_i$, let $\rho^4=-1$. The two
desired words are

$$
(x_0+\rho^2 x_2)\ \pm\ \rho(x_1+\rho^2 x_3).
$$

Mode 1 multiplies by the two roots in the packet. In mode 2
the [three-term carry emission](gfn_discovery_lift_ports.md)
already includes $\rho^i$ in its weights. Carry out the direct
three-product dot in signed 64 bits, with Montgomery reduction.
For a corrected coefficient bound V, carry bound D = 10,800,829
and centered weights A, B, C, the absolute emitted word is at most

$$
\left\lfloor(V|A|+D(|B|+|C|)+2^{31}q)/2^{32}\right\rfloor .
$$

The replay computes V from the [predictor](gfn_discovery_lift_recode.py)
and quartic correction. The entire numerator fits signed 64 bits.
Both mode 2 pair sums fit signed 32 bits. Center the initial
or restored input if forming it from canonical residues. Two
canonical words close to q could already overflow at addition.

Even the four bounded signed emissions can sum to **2,445,768,706**.
At 484 A, scalar one, take zero carries and corrected inputs
(1026820329, −1142442993, 872757352, −987593718). Their four
representatives are (638275843, 609464491, 577651788, 620376584).
This is an interval counterexample to unchecked direct addition.
Whether such a quartet occurs on a real trajectory is immaterial
to that range proof.

Use $B(x)=x-q\lfloor x/2^{30}\rfloor$ on each mode 2 pair.
Writing $d=q-2^{30}>0$, the signed range maps inside
$[-d,q+d]$. If E and O denote these two reductions, use
$(E-q)+O$ and $E-O$, each of magnitude at most $q+2d$.
The ordinary path uses the [alternating centered and biased
recurrence](gfn_skip_layers.py) through two layers. Its first
arm has the rounded multiplier and its second arm the truncated
multiplier. Both modes enter the same bound at layer two.
Four more layers end at depth six. The table lists maxima
across the two plans and both scalars. All wide bounds
are rounded upward in units of $10^{18}$.

| Field | Emission | Mode 1 first pair | Merge bound | After four further layers | Eight products | Merged partials |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A, 1,102,053,377 | 673,096,732 | 1,794,468,993 | 1,360,587,942 | 1,403,429,694 | 5.998 | 5.061 |
| B, 1,092,616,193 | 694,090,709 | 1,777,902,081 | 1,337,634,846 | 1,377,801,539 | 5.847 | 6.577 |

For the sibling width w of 1,024 or 2,048 use the root t with
$t^{w/4}=-\rho$. Bound eight products by
$G=8\,\text{merge bound}\lfloor q/2\rfloor$. Split each signed
partial at $R=2^{32}$ and replace the high-word multiplier
by the centered residue of R. The merge bound is
$(w/32)(R-1+|[R]_q|\lceil G/R\rceil)$, below $2^{63}$.
These two q values are arithmetic channels of a test, separate
from the screening primes in the [grid study](gfn_family_four_corners.md).

### Physical checks

The retained modulus is $X^{N/4}-\rho$ with $N=2^{21}$.
Evaluate the degree-15 split polynomial at all 16 roots of
$Y^{16}=\rho$ independently of the packet. Square the resulting
sections modulo $X^{N/64}-Y$ for each Y, then recover coefficient
i by summing the results with weights $Y^{-i}/16$. Compare
this reconstruction and the independently squared sibling with
projections of a full negacyclic q square. Both plans, both
fields and scalars 1 and 3 passed. Every case checked 524,288
retained words and either 2,048 or 1,024 alarm words. Changing
the sign of the first split root damaged every retained word
in both dense controls. Mode 2 also passed the 16 sign patterns
of the extremal pair test.

The host branch returns normalized values. A native inverse
with gain $(N/(8m))R^{-1}$ for a section of length $N/m$ needs
$m$ times the old conversion factor $k/2$. The algebraic check
covers $m=4,64,w$. For the compact inverse and the two-slot
spread the two multipliers combine into k and $k/\rho$.
An actual narrow inverse, its final scaling and the remaining
GPU column layers still require implementation.

On the coherent wave and its first successor, run the other
ten fields with the q input removed. Compute the two-slot return,
the integer correction and the opposite-root alarm. On a trigger
undo the four scales in the saved signed q plane and recompute
the q square. Verify the resulting output against the ordinary
field and feed the actual next emission into the next packet.

| 538 B control | Wrong predictions | Active groups of 1,024 | Level offsets | Output words matched |
| --- | ---: | ---: | ---: | ---: |
| Wave, ×1 | 126,035 | 991 | 0 | 23,068,672 |
| Successor, ×3 | 0 | 0 | 525,717 | 23,068,672 |

The comparison also checks the parity, carries, level adjustment
and the [known undetectable error of weight five](gfn_discovery_lift_alarm.md).
Keep the independent endpoint check and deterministic primality
proof. The two controls exercise recovery and clean propagation.
They provide no production failure rate. The host retains
the ten other transfers and original draws. If a device consumes
or overwrites them before deciding, recovery must also restore
those inputs or replay a checkpoint. Saving q alone addresses
only the missing field.

### Data layout and virtual instruction counts

Use dedicated contiguous q tiles in 32-column order. Each
512-lane packet addresses 64 columns, with lane offset modulo
64 selecting the column. Its row is the lane quotient by 64 plus
eight times the register index from 0 through 15. The four
quarters start 4,096 physical words apart within a tile.
The replay checked all 2,097,152 input positions, 524,288
retained positions and 65,536 signed partials. Each scalar
input instruction uses four 32-byte sectors per warp and each
wide partial store uses eight. Sixteen sibling weights per
warp are broadcasts, totaling 16,384 requested sectors or
0.5 MiB. A global 16-byte aligned carry vector per quarter
uses two sectors per four-strip warp, 4 MiB over the sweep.
This vector holds three direct weights. A paired product with
an additional 64-bit cross would need a different record.

| Clang virtual sm_75 packet | Sites | Increase | 32-bit global loads | 64-bit global loads | 32-bit stores | 64-bit stores |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Already compact | 423 | 0 | 16 | 15 | 16 | 0 |
| Ordinary | 1,006 | 583 | 80 | 17 | 16 | 2 |
| Preweighted | 760 | 337 | 80 | 15 | 16 | 2 |

The compiled packet contains no branch, call, local storage,
barrier or shuffle site. The virtual counts include address
arithmetic. Native T4 allocation, spills, instruction expansion,
register pressure and mixed dispatch are unmeasured. Use the
scheduled pair and lower lane inside a mixed block. The
standalone entry instead takes a consecutive grid of 64 blocks.

### Reproduction

The [compiler harness](gfn_dither_columns_ptx.py) uses the
Homebrew LLVM 22 toolchain. The host path runs with undefined
behavior traps. One low-priority M4 thread took 6.05 CPU and
6.20 elapsed seconds with 1,196,343,296 peak resident bytes.
Pilot and repeat costs are additional.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_column.py
~~~
