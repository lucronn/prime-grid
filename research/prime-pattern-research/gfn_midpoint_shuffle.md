# Connected arithmetic with packed 13-bit draws and 32-bit slopes

## Scope · December 21, 2026

The [warp predecessor](gfn_ring_arithmetic.md) has absolute
projection error below \(4/65536\) at both ends of the
scalar interval. This fits the
[midpoint theorem](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit).
The [replay](gfn_midpoint_shuffle.py) feeds one 16-bit
seed per pair to the modified path and fully expanded
midpoint values to the ordinary comparison path. Use
the modified carry and packed draws throughout each
slice, including the exit, with a fresh table on each
subsequent refresh. Require signed range and export
validation on each square. Compare mathematical
residues under the signed radix after every refresh
and multiply. The new quantizer can change particular
floor decisions.

## Comparison with the generated trial

The [device generator](gfn_midpoint_t4.py) uses exactly the
same private plan and signed arithmetic. The cooperative
body matched the independent generator after substituting
the namespace and both lookup calls. The short segment
exits through its private carry and its two-halo exit
also decodes the packed table. The regular signed refresh
on the device uses the fully expanded equivalent thresholds.
The control arms, setup and comparison also require that
expanded storage. The 2 MiB figure describes the source
table and inner lookup footprint. Both arrays coexist
during a matched timing trial.

The initial host build used an independent decoder.
The second build inserted the actual generated header,
checking every returned threshold against the independent
formula. For shortened rings it maps corresponding
coordinates to the lower and upper halves of the physical
index space. The packed input reaches the refresh
accessor too, so each refresh checks equivalence to the
expanded thresholds. Both runs reproduced the table below.

## Independent checks

The full-address test uses \(n=2^{21}\) positions and
exactly \(2^{20}\) seed words (2 MiB). For independent
coverage of both half tables, populate the lower
half with sixteen shifted permutations of all 16-bit
words. Read the paired word with its bytes swapped
before replacing the low three bits by 4. All
2,097,152 reads matched the arithmetic reference.
Omitting the swap damaged 1,044,480 positions.

The compiled host fixture runs the production signed
lift, quotient, emission and exponent scales under
undefined-behavior checks. It compares two evaluations
of every modified output. One uses two predecessor
positions for each 254-word payload. The other models
the 32-lane shuffle and preceding tile's retained slope
and quotient. A physical row of 64 positions at the
256-position test length checks both between-tile
and between-row dependencies. A row of 32 positions
checks the negacyclic sign with one tile. Direct
convolution replaces the GPU transform.

Use the [connected cases](gfn_projection_chain.py) with
Random(20261221639) for the input vectors, covering
the 16 monomials, signs of inverse representatives,
both multipliers, the prior ten overwide probes and
the 33 and 32 step continuations. Add a singleton
first slice and fresh two-step continuation for each
monomial. Run each panel with the original initial
draws quantized to paired midpoints, then with fresh
first draws. All subsequent draws are fresh independent
seed words generated from Random(20261221653).

At every step the signed image passed the compiled
export test and a separate check of all eleven residues
and digit magnitudes at most C. The
[integer verifier](gfn_midpoint_chain.py) matched the
full mathematical remainder, the six-field split at
each endpoint and the incoming refresh. It also
validated ternary carry differences. Each exit feeds
its own path's next restart.

| Shift | Initial draws | Inputs | Steps per path | Equal field words between modified evaluations | Different steps across paths | Different exits |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4 | Prescribed | 75 | 589 | 687,808 | 12 | 6 |
| 4 | Fresh | 75 | 589 | 687,808 | 0 | 0 |
| 1 | Prescribed | 77 | 599 | 691,328 | 3 | 2 |
| 1 | Fresh | 77 | 599 | 691,328 | 1 | 0 |

The 304 paired tests include 272 singleton slice pairs.
All 4,752 steps, 1,488 redraws and 2,976 endpoint exports
matched the mathematical checks. All 2,758,272 modified
field words matched between the two communications
models. The eight unequal exits had equivalent
residues. The case mix deliberately probes rounding
boundaries and cannot estimate their incidence in a
campaign.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_midpoint_shuffle.py
~~~

The independent M4 replay used 12.41 CPU / 15.17
wall seconds, peak RSS 143,982,592 bytes. The generated
headers took 10.74 CPU / 12.52 wall seconds, peak RSS
144,130,048 bytes. Including three header inspections,
total 25.67 CPU / 30.69 wall seconds. No cloud
or GPU work. Native timing, spill checks and connected
full-length arithmetic require device evidence. Keep
the earlier [matched prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
