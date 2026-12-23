# Fourth-slot traffic in the flat ring

Flat allocates **704 KiB more scratch** than raw. Both request
538.21875 MiB of 32-byte sectors per cooperative step in this
model. The six fully associative cases at 3–4 MiB show **zero
change** in read fills plus dirty drains. Twelve set-associative
cases range from −243.469 to +501.125 KiB. The cache index function
and the order in which the device serves requests remain unknown.

## Lifetime and reuse distance

One tile T is 512 rows × 11 fields × four sectors, or 22,528 sectors.
The [generated flat mapping](gfn_skip_rotor.py) exchanges slots
1 and 2 for tiles 0 through 126 and sends tile 127 to slot 3. This
raises scratch allocation from 2,112 to 2,816 KiB. Exchanging two
slot labels preserves all reuse distances in a fully associative
cache. For the proof below, name the slots in raw order.

| Epoch | Operation on tile 127 | Raw | Flat |
| ---: | --- | --- | --- |
| 0 | Inverse input | Wide 127 | Wide 127 |
| 0 | Inverse output | Wide 127 | Slot 3 |
| 1 | Predecessor reads | Wide 127 | Slot 3 |
| 128 | Carry input | Wide 127 | Slot 3 |
| 128 | Carry output | Slot 1 | Slot 3 |
| 129 | Forward input | Slot 1 | Slot 3 |
| 129 | Forward output | Wide 127 | Wide 127 |

In physical flat order the old slot 1 is slot 2. The wide row pitch
is 16 KiB and the compact pitch is 128 bytes. Either layout needs one
32-byte sector for the predecessor pair in each field and row. The
44 KiB of logical predecessor words touch 176 KiB of sectors. The
[port replay](gfn_skip_held_map.md) checks the four-slot lifetimes.

Start with a cold cache and allocate each full-sector store without
reading its old contents. The epoch-zero held write reuses clean
input sectors in raw and allocates fresh sectors in flat. Any extra
clean lines left by flat are older than every output and have no
further read. Both traces have the same dirty outputs and subsequent
reuse distances up to a relabeling through the reads in epoch 128.
The held data have long since drained and must be read again.

The remaining possible saving for raw comes from overwriting dirty
sectors left in slot 1 by tile 124. That tile's forward reads in epoch
126 and tile 127's carry writes in epoch 128 visit their sectors in
the same order in each replay. Between the two visits to a given
slot-1 sector, count the suffix of the first pass and prefix of the
second, totaling T−1 sectors. Five other complete tiles intervene.

* Epoch 126 writes scratch 0, scratch 2 and wide 124.
* Epoch 127 writes wide 125.
* Epoch 128 reads wide 127 before it begins any writes.

The minimum reuse distance is 6T−1 = 135,167 sectors, even before
draws and parity. A 4 MiB cache holds 131,072 sectors. Thus every
old dirty sector has drained at the time of overwrite under fully
associative least-recently-used replacement. Both versions write
one full tile and read it warm in the last forward. Only that tile,
one wide output and the last parity output have to fit from the
write phase of epoch 128 through the reads of 129. The last wide
output overwrites clean or absent data in both arms.

An intentionally larger 4.5 MiB phase-order control retained all
22,528 old dirty sectors until raw overwrote them. The read miss
counts still agreed. Flat paid exactly 704 KiB more in dirty drains.
This also tests the simulator's sensitivity to the proposed effect.

## Cache replay

The [script](gfn_skip_rotor_cache.py) pins both generators at both
radices. It extends the [sector simulator](gfn_warp_ring.cpp) in
memory and checks the two original 4 MiB fully associative totals
with parity disabled. It retains the simulator's cold start, complete
sector writes, dirty eviction and final drain. Every epoch completes
all reads before writes. Phase order completes one role at a time
within each pass. Striped order interleaves roles by row.

The common requests include 528 MiB of coefficient loads and stores,
176 KiB of predecessor loads, 4 MiB plus 16 KiB of draws, 4 MiB
plus 32 KiB of parity reads and 2 MiB of parity stores. Exclude
the separate middle kernel, roots, instructions, synchronization
and shared memory. The arrays for draws and both parity vectors
follow four scratch tiles at fixed addresses in both arms.

For 8,192 sets, use 16 ways at 4 MiB and 12 ways at 3 MiB. The
three synthetic index functions select the low 13 bits, fold in
the next 13 bits by XOR or take the high 13 bits of a 32-bit
multiplication. A control with three scratch slots and the new
periodic order isolates the permutation. The fourth-slot column
compares flat with that control. All entries are changes in KiB
of fills plus drains, including the final dirty contents.

| Mapping | MiB | Order | Permutation | Fourth slot | Total |
| --- | ---: | --- | ---: | ---: | ---: |
| Fully associative | 3, 3.5, 4 | Both | 0 | 0 | 0 |
| Low | 4 | Phase | −0.406 | 480.281 | 479.875 |
| Low | 4 | Striped | −0.844 | 479.219 | 478.375 |
| XOR | 4 | Phase | −0.500 | 220 | 219.500 |
| XOR | 4 | Striped | −40 | 220 | 180 |
| Multiply | 4 | Phase | 20.156 | 260.531 | 280.688 |
| Multiply | 4 | Striped | 17.219 | 5.938 | 23.156 |
| Low | 3 | Phase | 0.813 | 490.656 | 491.469 |
| Low | 3 | Striped | 0.688 | 500.438 | 501.125 |
| XOR | 3 | Phase | 0 | 182.500 | 182.500 |
| XOR | 3 | Striped | −105.125 | 199 | 93.875 |
| Multiply | 3 | Phase | 209.563 | −7.969 | 201.594 |
| Multiply | 3 | Striped | −243.719 | 0.250 | −243.469 |

The largest reduction comes from the periodic permutation. The
fourth slot alone changes that case by +256 bytes. The simulated
range describes only these access orders, array bases and policies.
It supplies no hardware bound or elapsed-time credit.

Run `python -B gfn_skip_rotor_cache.py` in the
[offline environment](gfn_skip_divide8_native.md#reproduction). The
December 21, 2026 replay on one low-priority M4 thread used 6.00 CPU
seconds, 6.27 elapsed seconds and 106,758,144 bytes peak RSS. The
smaller pilot used 3.70 CPU seconds. Both ran locally.
