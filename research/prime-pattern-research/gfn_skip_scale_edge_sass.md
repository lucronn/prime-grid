# Native cost of keeping the carry edge in shared memory

The [edge generator](gfn_skip_scale_edge.py) removes the last stack
allocation from the [packed kernels](gfn_skip_scale_packed_sass.md).
The scaled kernel saves about 3.7% of aggregate warp instruction visits
against its matched 40-block control. Against the earlier 76-block
wings implementation it **adds 4.85–4.91%** on the direct path. Its
direct SM peak also increases for every placement tested. This audit
gives no basis for reducing the campaign estimate.

## Native checks

The [offline replay](gfn_skip_scale_edge_sass.py) compares all seven
generated files and the ordinary exit source with their staged copies,
matches cuobjdump and nvdisasm, then checks the machine words against
the cubins. The combined SHA-256 for the two radices, both 40-block
engines and their eight cubins is
`5d35d872f25b057a872a92d93e58bf45270ce756b4b5e8d1ff982d9b13c7171b`.
The [earlier pin](gfn_skip_scale_sass.py) covers the 76-block controls.

Both multipliers of each 40-block engine use 64 registers per thread,
four barriers, zero static shared memory and zero stack, spills and
local memory. At 1,024 threads with 65,536 dynamic shared bytes per
block, the T4 resource model permits one block per SM. The ordinary
columns fit two 512-thread blocks and the middle fits three 256-thread
blocks. Actual occupancy and grid synchronization cost require device
execution with the dynamic shared-memory opt-in.

The replay charges the full prologue, both loop-entry instructions,
the complete role dispatch through the final join and three iteration
controls for each of 130 epochs. The first 129 transitions also pay
the five convergence instructions. For wings this restores 2,246,976
aggregate sites per launch to the earlier arithmetic-only counts,
including the carry-only tests. The model excludes the body of
`grid.sync()`, polling, stalls and launch latency. Each warp pays for
each instruction site on its path, including predicated instructions.
The first carry warp traverses both halves of initialization. Initial
synchronization stays converged. The helper scenario takes all regular
out-of-line barrier and shuffle paths, following actual return links.

The [column placement](gfn_skip_scale_balance.md) has 22 inverse and
ten T forward groups paired with carry. The last eight groups pair
one full S with one narrow S and eight idle warps. The SM proxy charges
40 times the largest resident sum at each epoch. For wings, each launch
retains one of the 352 possible sets of resident pairs over all epochs.
The interval bounds allow placement to change between launches. Both
models charge the ordinary middle once per internal step. At the final
bit both charge the ordinary forward, middle, inverse and exit carry.

## Instruction counts

Steady direct warp paths include dispatch, excluding uniform iteration
controls. The 40-block scaled inverse, T, S and narrow S paths take
775, 764, 789 and 788 sites. Carry takes 592. The 76-block inverse
and forward cost 671 and 643, with 654 or 657 for carry. The extra
column work outweighs the shorter carry.

| Internal step | Direct aggregate | Direct SM peak | Helper aggregate | Helper SM peak | Ordinary exit |
| --- | ---: | ---: | ---: | ---: | ---: |
| 40 control ×1 | 184,265,504 | 191,853,592 | 192,920,416 | 200,211,032 | 163,641,204 |
| 40 control ×3 | 184,462,208 | 192,099,472 | 193,117,120 | 200,456,912 | 163,839,372 |
| 40 scaled ×1 or ×3 | 177,450,208 | 182,044,296 | 185,949,472 | 190,156,616 | 158,038,725 |
| 76 wings ×1 | 169,134,720 | 176,055,152–178,702,192 | 177,105,536 | 187,270,072–191,798,272 | 163,641,204 |
| 76 wings ×3 | 169,331,424 | 176,066,912–178,713,952 | 177,236,704 | 187,271,472–191,798,272 | 163,839,372 |

Mixed one uses 800 ×1 and 784 ×3 steps, ending in ×3. Mixed four
uses 788 ×1 and 796 ×3 steps, ending in ×1. Plain uses 1,537 ×1
steps. The last step in each count takes the ordinary exit.

| Direct interval | 40 scaled aggregate | 76 wings aggregate | 40 scaled SM peak | 76 wings SM peak |
| --- | ---: | ---: | ---: | ---: |
| Mixed one | 281,061,717,989 | 268,058,120,364 | 288,334,159,293 | 278,868,353,068–283,058,617,388 |
| Mixed four | 281,061,717,989 | 268,060,479,348 | 288,334,159,293 | 278,868,307,780–283,058,572,100 |
| Plain | 272,721,558,213 | 259,954,571,124 | 279,778,077,381 | 270,584,354,676–274,650,208,116 |

Savings below are percentages of the comparison engine's costs.
Negative savings indicate additional work in scaled edge.

| Comparison across intervals | Direct aggregate | Direct SM peak | Helpers aggregate | Helpers SM peak |
| --- | ---: | ---: | ---: | ---: |
| 40 control | 3.698 to 3.750 | 5.112 to 5.173 | 3.613 to 3.663 | 5.021 to 5.080 |
| 76 wings | −4.911 to −4.850 | −3.398 to −1.864 | −4.989 to −4.950 | −1.539 to 0.857 |

Even taking all helpers on wings and direct execution on scaled edge,
scaled edge adds 0.155–0.192% aggregate work. With the paths reversed
it adds 9.869–9.933%. For a uniform reduction confined to active column
warps, each internal step provides 2 × 128 × 352 = 90,112 opportunities.
A strict direct aggregate win over wings needs at least 92 fewer sites
per active column warp in either mixed interval and 93 in plain.

## Reproduction

Run the replay in the existing project Python environment with the
edge and archived wings build roots. It uses assertion checks.
The final single-thread replay used 1.30 CPU seconds and 1.42 seconds
wall time, with about 85 MiB peak resident memory. All results are
static work estimates from existing sm_75 builds.

```sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B gfn_skip_scale_edge_sass.py \
  /tmp/gfn-front.h3g7pqfm/edgebuilt /tmp/gfn-scaled.ZDVPN3Ot/native
```
