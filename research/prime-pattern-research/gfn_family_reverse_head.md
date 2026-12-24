# A 32-bit high word for the guarded carry

## Protocol before running the arithmetic check

Use both multipliers of the known d = 484 composite in the
[confirmed B dispatch](gfn_family_column_middle.md). Reconstruct its
two plans independently and compare every initializer with the pinned
confirmation source. Check the arithmetic on one CPU thread using
exact integers, with no candidate data. Compare the existing split,
the new split and an unsplit floor oracle. Exercise extrema, both
signs, cancellation at quotient boundaries, valid midpoint draws
bracketing the next carry, and pseudorandom words. Require cases where
the estimate changes, where dropping the low row changes the result,
and where the wrong parity changes the lift. Bound both predictors
over the [parity grid](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
using its existing guard. This check measures arithmetic equivalence.
Device timing and campaign repricing require separate evidence.

## Change of representation

The archived column link includes the skipped direct ring. Both its
bootstrap and regular step call the same projection as the standalone
exit. Each plan has scaled input and no centering flags. Only the
two projection rows, their cross constants, the fractional coefficient
and the shifts inside that projection need changing.

Let $R=2^{32}$, $C=2^{16}$, $B=2^{24}$ and $F=RC=B^2$. Write $D=dS$
for the radix, $T$ for the product of the six fixed primes, and
$c_i=k_iT/q_i$ for their odd cofactors. Use the deployed coefficients

$$
 W_i=[Fa c_i/D],\quad \mu=aT/D,\quad r=[F/\mu],\quad
 m=[\mu],\quad f=[B(\mu-m)].
$$

Brackets round to nearest with ties toward positive infinity. Split
$W_i=C H_i+L_i$ with $H_i=2\lfloor W_i/(2C)\rfloor+1$. Thus
$-C\le L_i<C$ and the low bit of $t=H\cdot v$ is the XOR of the
six word parities. Set $u=L\cdot v$. For incoming parity $b$ compute

$$
 z=\left\lfloor\lfloor t/R\rfloor r/F\right\rfloor,\qquad
 j=-z-((z+b+t)\bmod 2).
$$

For draw $d_0$ use

$$
 h=jm+\left\lfloor
 \frac{t+\lfloor(u+R d_0)/C\rfloor+j(256f)}{R}
 \right\rfloor.
$$

Multiplying the numerator by $C$ and absorbing the inner floor gives
$jm+\lfloor(W\cdot v+R d_0+jBf)/F\rfloor$, also for negative inputs.
If $f=B/2$, replace $(m,f)$ by $(m+1,-B/2)$ before packing $256f$
in a signed word. This preserves $mB+f$. The extra term after
division by $C$ still needs signed 64-bit storage.

Both divisions by $R$ can read the signed high word. The comparable
[odd-high experiment](gfn_discovery_parity_folds.md) kept both
divisions at 24 bits and lost on internal issue spacing. The new
split still performs both six-word dots and the reciprocal product.

## Lift and integer bounds

Put $Y=\sum_i v_i c_i/T$. On the existing guard the true integer
level satisfies $|Y+j|\le G=.9951$. Indeed the original bound .995
increases by at most $65(D+1)/T$ from the five variable contributions,
using $|x_i|<q_i$ and $k_i\le13$. Even if the two incoming words
of a fixed-field reduction take arbitrary signed 32-bit values, its
output satisfies $|v_i|\le\lfloor(q_i+|[D]_{q_i}|+1)/2\rfloor$,
where $[D]_{q_i}$ is the centered residue. This follows by bounding
the numerator and the signed Montgomery correction before dividing by R.

For either split let $P$ be the low radix, $U$ the low coefficient
bound and $X=\lfloor t/(F/P)\rfloor$. The old pair $(P,U)$ is
$(B,B/2)$ and the new one is $(C,C)$. For $M=\sum_i |v_i|$,

$$
 |X-\mu Y|\le E=1+M(U+1/2)/F,\qquad
 |Xr/F-Y|\le E/\mu+(\mu|Y|+E)/(2F).
$$

The [integer check](gfn_family_reverse_head.py) requires the second
bound plus G to be below one. Then $-1<Xr/F+j<1$ gives precisely
the two possible levels $-z,-z-1$ before parity. The parity of
$\sum v_i c_i+jT$ chooses the true level on either split. The same
level and floor leave every emitted word, parity and wrap sign
identical on guarded inputs. This argument allows different provisional
quotients and makes no equality claim outside the guard.

## Implementation protocol before compilation

Use the [same virtual instruction harness](gfn_discovery_parity_folds.py)
as for the odd high 24-bit split. Keep d = 484 and the
published d = 538 arithmetic control. Require unchanged
control and memory signatures and a strict reduction in
some role with no larger role on both inputs before
considering native scheduling. Also check nearest high
32-bit weights with the old separate XOR, since dependencies
on t may offset any savings from odd weights. Use Clang
22 offline targeting SM75. Compare all seven roles,
including both standalone exits and pipeline steps.

For the odd high version, test two full-size d = 484
squares on one CPU thread with the [existing tiled and
serial replay](gfn_discovery_parity_chain.cpp), its UBSan
build, restart across the wrap and altered parity words.
Adapt the diagnostic that estimates a nearest-only lift
to the new position of the high word. Check the original
miss threshold. Compare the exact coefficient and parity
oracles at every position. Neither a PTX count nor a host
replay estimates device throughput.

## Coefficient and floor audit

The pinned d = 484 confirmation source is indexed by the
[packet replay](gfn_family_packet_stream.py). The
[arithmetic verifier](gfn_family_reverse_head.py)
reconstructed both initializers including all output
rows and compared every field to that source. It also
runs from the eleven published predecessor coefficients
alone. The old and new guard-plus-error bounds were
.995158121 and .995101955. The largest allowed high
weight increased from 2,169,933 to 555,502,410 under
the uniform strip estimate.

| Multiplier | Vectors | Changed preliminary estimates | Guarded levels | Matched draw floors | Omitting low row changed result |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,899 | 24 | 8,989 | 35,956 | 10,088 |
| 3 | 4,899 | 19 | 8,989 | 35,956 | 10,662 |

All 71,912 draw floors agreed with direct evaluation of
the unsplit integer numerator. All 17,978 valid lift
choices changed when the selecting parity bit was
inverted. The near-boundary cases deliberately stress
the low coefficients. Those fault counts do not give
a frequency estimate for ordinary inputs. The M4
verification including the archive comparison used
.17 CPU seconds and .20 elapsed seconds with
25,673,728 bytes peak RSS.

## Virtual instructions and a full-width host check

The [compile and replay script](gfn_family_reverse_compile.py)
gave the following instruction sites for each role. N uses
nearest 32-bit high coefficients, R forces their low bits to
one. Both keep the same 48-bit coefficients before splitting.
Rows for the new methods give changes relative to the
corresponding control. Both retained all seven control
and memory signatures.

| d | Version | Exit 1 | Exit 3 | Forward | Inverse | Middle | Pipeline 1 | Pipeline 3 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 484 | Reference | 536 | 537 | 912 | 936 | 1,945 | 2,606 | 2,606 |
| 484 | N | 0 | −1 | 0 | 0 | 0 | −2 | −2 |
| 484 | R | −4 | −5 | 0 | 0 | 0 | −10 | −10 |
| 538 | Reference | 537 | 537 | 912 | 936 | 1,945 | 2,608 | 2,608 |
| 538 | N | −1 | −1 | 0 | 0 | 0 | −2 | −2 |
| 538 | R | −5 | −5 | 0 | 0 | 0 | −10 | −10 |

The R path on the 484 control matched the full-width
integer oracle at both inverse and output for two
consecutive steps. A restart matched the second output
again, giving 115,343,360 field-word comparisons total.
The tiled first step matched the serial path across
142 epochs. A nearest-only level had 636,291 errors.
All five changes that preserved the field residue and
flipped the transmitted bit produced errors. Restart
detected the injected parity faults and reproduced the
signed wrap transition for draws 1,212 and 1,220. The
offline compilation and UBSan replay cost 17.70 CPU /
18.56 elapsed seconds with peak RSS 350,814,208 bytes.

## Native protocol before linking

Both variants passed the virtual instruction criterion.
Compile all six cases in the [paired parity harness](gfn_discovery_parity_folds_native.py).
Use the same linked controls with verified reference
code images on both d values. Check native resources,
shared memory, spills, both disassemblies and the
instruction schedule over the existing dispatch.
For a candidate to advance require fewer visits with
no increase in encoded spacing or wait sites on both
32- and 33-step slices under both summed and peak
accounting on both inputs. Treat any sub-percent result
as a candidate for combination only. This checks
portability to a linked kernel. The priced B layout and
actual device performance require separate comparison.
Use a single-core temporary guest with 1 GiB memory and
the previously cached NVIDIA toolkit. No GPU launches.

## Linked result

**Both variants failed the schedule test.** The [six linked
builds](gfn_family_reverse_native.py) passed the source, code
image, disassembly, barrier, register, spill and shared-memory
checks. Both controls reproduced the archived normalized binary
digests. An instruction visit counts a warp executing one site.
Spacing sums encoded issue intervals. Waits count sites with a
wait mask. These are static costs in the earlier linked parity
harness, which uses the same carry equations as B. They give no
elapsed time on the priced B dispatch.

| d | Version | Carry visits | Spacing ×1 | Spacing ×3 | Waits |
| ---: | --- | ---: | ---: | ---: | ---: |
| 484 | Reference | 410 | 861 | 861 | 16 |
| 484 | N | 408 | 860 | 860 | 16 |
| 484 | R | 406 | 864 | 869 | 16 |
| 538 | Reference | 410 | 861 | 861 | 16 |
| 538 | N | 408 | 855 | 860 | 16 |
| 538 | R | 406 | 864 | 869 | 16 |

The [path counter](gfn_discovery_parity_work.py) originally
required both multipliers to cost the same. That assertion
caught a difference during the R audit. The common-price entry
point still checks equality. The separate entry point now selects
the matching pipeline and standalone exit by multiplier. Both
methods agree on both controls.

Count each full slice with one independent exit and 31 or 32
internal boundaries. The original model sums one cost per
boundary, using the peak of that boundary's schedule in peak
mode. For each exit, start with all internal multipliers one.
Each internal multiplier three adds the same difference to
each price. Check the all-three endpoint directly. The table
covers every possible count for each length, including mixed
words, and both exit choices. Positive values are savings.
Wait counts were unchanged throughout.

| d | Version | Visits, summed | Visits, peak | Spacing, summed | Spacing, peak |
| ---: | --- | ---: | ---: | ---: | ---: |
| 484 | N | +.0860% | +.1016 to +.1017% | −.0409 to −.0407% | −.0981 to −.0978% |
| 538 | N | +.0860% | +.1016 to +.1017% | −.0434 to +.0842% | −.1005 to +.0704% |
| Both | R | +.1720% | +.2033% | −.2638 to −.1383% | −.4043 to −.2353% |

Only 538N had any passing counts. It passed at zero through
twelve internal triples for either exit and length. At length
33 with a triple on exit it also passed at thirteen. Even the
best spacing reduction was below .085%. Retire both as
standalone changes. No T4 time is credited.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with the additional uv argument `--with sympy==1.14.0`
before `--python`. The first command uses the pinned public
coefficients. Its optional `--source` argument takes an archived
B source directory to verify the source manifest and compare
each parsed initializer to the reconstructed fields.

~~~sh
probe gfn_family_reverse_head.py
probe gfn_family_reverse_compile.py
probe gfn_family_reverse_native.py stage trials
~~~

Copy the new trials directory, the native script,
[gfn_discovery_parity_native.py](gfn_discovery_parity_native.py)
and [gfn_direct_sass.py](gfn_direct_sass.py) to /var/tmp on
the one-core ARM64 Linux guest. Use the [pinned toolkit](gfn_direct_sass.md#reproduction)
at /var/tmp/gfn-cuda. From /var/tmp run

~~~sh
env LIBRARY_PATH=/var/tmp/gfn-cuda/lib nice -n 19 python3 -B -u gfn_family_reverse_native.py build /var/tmp/trials
~~~

Return the populated trials directory to the host and run

~~~sh
probe gfn_family_reverse_native.py audit trials
~~~

The Debian 13 guest with g++ 13.3.0 and NVCC 13.0.88 used
17.92 compiler CPU seconds across the six cases, 18.12
elapsed seconds and peak 352,528 KiB. Host staging took
.89 CPU / 1.05 elapsed seconds. The final mixed audit took
1.54 / 1.56 seconds, peak RSS 94,781,440 bytes. Setup,
transfer, development and repeated audits are additional.
The temporary guest was removed after returning the builds.
