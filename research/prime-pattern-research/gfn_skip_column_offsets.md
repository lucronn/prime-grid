# Word offsets for the cooperative column images

## Experiment · December 21, 2026

The [packed](gfn_skip_bank.md) sm_75 forward loop uses thirteen
address instructions at PCs 1542, 1544 and 1546–1556 before the
first narrow load. The inverse loop uses seven near 2545–2565
for narrow stores. One fewer instruction per regular warp in both
directions would remove 45,056 + 44,704 = 89,760 visits. Saving
six forward and three inverse would cut 404,448 visits, .297639%
of the 135,885,544-visit internal square at fixed other costs.

The [generator](gfn_skip_column_offsets.py) tests three changes
to the two regular loops and the held inverse. The first assembles
the field, half and slot in an unsigned word index before adding
the scratch pointer. The second also folds in the lane and register
group before pointer addition. The third uses the same technique
on the full-pitch image. All three keep the same arithmetic, array
allocation, tile assignments, barriers, handoffs and memory order.
The ordinary boundary uses separate columns.

## Bounds and equivalence

Let f range over fields 0 through 10, h over 0 or 16 for the two
half tiles, and t over 0 through 127. The [slot permutation](gfn_skip_rotor.md)
has s = 2t modulo 3 for t below 127, then s = 3 on the held tile.
The algorithm uses that last location in both held inverse and
final forward. The two origins in words are

\[
 u=(11s+f)\,16384+h,\qquad v=f\,2097152+32t+h .
\]

Add the register's row times 32 to u or times 4096 to v, then the
lane's low four bits. The [row permutation](gfn_skip_weave_map.py)
only toggles bits 5 and 7, so every row is in 0 through 511.
The largest narrow index is 720,895. The first of the 96 counters
is at 720,896. The largest wide index is 23,068,671. Every partial
word index is nonnegative and fits even in signed 32 bits. The
pointer bases retain their full width. Each scalar displacement
and each grouped load or store reaches exactly the same word by
associativity, including when a device address crosses a 4 GiB
boundary.

## Host replay

The checker compiles the emitted slot function, dispatch loops,
lane expressions and actual global lvalues under Clang C++20 and
UBSan. Arithmetic and synchronization are elided for this address
test. The oracle uses the independent row permutation and modular
slot formula. Both shifts emitted identical address programs for
each alternative. Each of the original and three revisions matched
**46,137,344 narrow and wide address pairs**. Removing the half
term damaged 23,068,672 narrow addresses. Sending the held tile
to slot two damaged 180,224 narrow addresses. Reading wide tile
126 for the held input damaged 180,224 wide addresses.

Use the [one-thread offline environment](gfn_direct_sass.md#reproduction)
in the project directory.

~~~sh
python -B gfn_skip_column_offsets.py
~~~

The final M4 replay took 2.17 CPU seconds, 2.37 elapsed and
75,956,224 bytes peak RSS. Earlier versions used 1.75 and 1.94
CPU seconds. The coroutine hook passed Clang syntax checks for
both new signatures at 1.28 and 1.24 CPU seconds, with peak RSS
137,920,512 bytes. Full joined arithmetic requires the [packed
replay](gfn_skip_signal_join.py) with host_hook applied to the
column task for variants that pass lane offsets.

The [compact generator](gfn_skip_compact.py) calls the
[offset generator](gfn_skip_column_offsets.py) with compact
disabled for origin, the defaults for lane and wide enabled for
wide. Stage these inputs for the [native workflow](gfn_skip_bank.md#reproduction).

~~~sh
python -B gfn_skip_compact.py --stage /tmp/compact origin lane wide
~~~

## Native results

Both multipliers agreed in the [independent block replay](gfn_skip_compact_path.md).
The packed step costs 135,885,544 visits with an independent
path of 1,062,541. All three revisions improve all 352 matched
placement types at equal issue cost and immediate poll success.

| Arm | Regular F tile | Regular I tile | Step visits | Step reduction | Path reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packed | 8089 | 8181 | 135885544 | 0% | 0% |
| origin | 8009 | 8181 | 135659560 | .166305% | .018070% |
| lane | 7881 | 8053 | 134943240 | .693454% | 1.561540% |
| wide | 7897 | 8101 | 135119592 | .563674% | .993844% |

Lane saves 13 forward and eight inverse sites per regular
warp, more than the initial six and three estimate. Compiler
changes extend beyond the explicit address operations. For
example the forward loop drops BMOV.32.CLEAR, BSSY and BSYNC.
The per-block setup changes by −32 visits on forward and +80
on inverse. Thus the total saving is
13 × 45,056 + 8 × 44,704 − 22 × 48 = 942,304 visits.
The carry contributes the same visit total. Mixing these
changes with the butterfly and root layouts alters the compiler
schedule again, so the combination needs its own count.

In each revised build the held narrow origin is folded into
the pointer base. All sixteen store displacements there are
multiples of 4,096 bytes from 0 through 61,440. The wide arm
also folds the held input tile into the pointer, leaving
sixteen displacements spaced by 524,288 bytes from zero.
The other two use the 16,256-byte initial displacement.
The full address checks above cover both the bases and the
relative displacements at source level. Elapsed gains require
paired device timing.
