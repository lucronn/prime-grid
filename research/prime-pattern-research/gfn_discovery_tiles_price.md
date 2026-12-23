# Scalar costs at the column boundary

## Matched comparison · December 21, 2026

The [byte tile](gfn_discovery_tiles.md) uses an unscaled forward
transform and a single inverse multiplier
\(A=R^5/((n/8)(Q/q))\), with \(R=2^{32}\),
\(n=2^{21}\) and Q the product of the eleven fields.
The [unconditional exchange](gfn_skip_wings.md) uses that same
[carry interface](gfn_skip_root_lift.md). Its first three forward and
last three inverse levels cost **20 sites per field position together**,
or **23.5 units** pricing IMAD.HI twice. The [tile arithmetic](gfn_discovery_tiles.py)
alone costs **28 or 30** in the additive model below. The measured
elapsed saving credited here is zero.

A site denotes one SASS instruction on the direct warp path. Count
16 results per lane, 512 per warp, at each end of the column.
Divide the warp site count by 16 for scalar comparisons with lane
arithmetic, including loads, shuffles and stores on the same basis.
The two retained scalar levels enter once per direction. The five
levels stop at the shared transpose. The other four column levels,
middle, carry, dispatch, address calculations, barriers, polling,
helper routes and ordinary entry or exit are outside this slice.

### Measured instructions

In execution order, each entry gives data instructions with the
IMAD.HI subset in parentheses. Include adds, folded corrections,
shifts, moves of data and products. Separate table and data traffic.
Both timing shifts, multipliers 1 and 3, and the held and regular
inverse agree. Each last inverse pair computes the sum and oriented
difference and multiplies them by \(A\) and \(A(-1)^h w_0\),
where h is the lane half and \(w_0^2=-1\).

| Matched scalar | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Forward | 40 (8) | 56 (8) | 40 (8) | 56 (8) | 42 (8) |
| Inverse | 56 (8) | 40 (8) | 56 (8) | 40 (8) | 64 (16) |

| Slice | Data | High subset | XOR 16 shuffles | Root loads | Sites / result | High twice |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| First three forward | 136 | 24 | 8 | 3 | 9.1875 | 10.6875 |
| Last two forward | 98 | 16 | 0 | 6 | 6.5 | 7.5 |
| First two inverse | 96 | 16 | 0 | 6 | 6.375 | 7.375 |
| Last three inverse | 160 | 32 | 8 | 5 | 10.8125 | 12.8125 |
| Total | 490 | 88 | 16 | 20 | 32.875 | 38.375 |

The forward three use two 64-bit loads and one 128-bit load.
The inverse three use a 64-bit load, a 128-bit load and the
scaled pair split into two 32-bit loads and one 64-bit load.
Each two-level portion uses six 128-bit loads. The shared modulus
costs two more scalar loads forward and one inverse. The inverse
already has q from the other side of the transpose. Charge these
three sites separately since scalar work still uses the modulus.
Each direction also has 16 external data accesses and 16 shared
transpose accesses. Adding those 67 sites gives 285 forward and
308 inverse, or 37.0625 per field position combined, 42.5625
with double-priced high products.

For the three-level slices, the encoded distance sums on multiplier
3 are 288 forward, 351 held inverse and 359 regular inverse. On
multiplier 1 they are 290, 353 and 361. These come from bits 41–44
of the upper instruction word. They describe compiler scheduling.
Converting them into a duration requires a hardware measurement.

### Tile comparison

The tile takes eight warp m8n8k16 products for 64 results. That
is four matrix instructions per lane result or 128 byte MACs.
At [16 byte MACs per integer unit](gfn_byte_carry.md#work-per-digit)
charge eight units. The signed reconstruction adds one input XOR,
two chunk LEAs, one rounded high product, one shifted add and
one low multiply-add for the modulus correction. This gives ten
issue sites, or 14 and 15 additive units per direction with the
two high-product prices. The two retained scalar portions add
12.875 or 14.875 units across both directions on the matched
build. Even with free coefficient and bias loads, this direct
replacement costs 40.875 or 44.875 versus 32.875 or 38.375.

The weights occupy 1,024 bytes per field per direction.
An ideal packed layout needs eight 32-bit coefficient words per
lane and four nonzero 32-bit bias entries per lane. With two
128-bit coefficient loads and one 128-bit bias load, the charge
for one tile is 1.5 sites per result. Holding all twelve words
over eight uses brings that to .1875 sites per result. This assumes
packed addresses and efficient initialization of the accumulator
partners with zero. Register moves, lifetime, cache and spills need
a compiled kernel. The matched columns already use 64 registers
per thread at 512 threads and 32 KiB shared per block.

An optimistic independent-pipe model with two issue slots per unit
prices one direction at max(8, 6 + L, (10 + L)/2), adding one to
the second argument when pricing high products twice. L is the
assumed load cost per result above. This can move scalar work
under the matrix throughput limit. It requires independent ready
work, including across the retained levels. The actual dependencies,
address and transpose work, coefficient scheduling and competition
for issue bandwidth enter any hardware comparison. These proxies
supply no change to a campaign estimate.

### Why the newer carry needs a separate comparison

The [centered cooperative build](gfn_carry_join_native.md) moves
both outer scales into carry. For the first six fields with product
S its front pair has factor \(C^i\) and its back pair
\(R^5 C^{-i-1}/((n/8)(S/q))\), where i is the low three column
bits and C the radix. For the last five the factors are 1 and
\(RA\). Each pair includes the signed fourth root on its second
member. All eleven base constants differ from the matched A at both
shifts. The [two-way conversion](gfn_skip_divide8_native.md#physical-factors)
also changes the middle. An unscaled forward tile and inverse tile
with factor A cannot claim savings for removing these carry products.

| Centered build | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Forward | 16 (0) | 48 (16) | 32 (8) | 56 (16) | 32 (8) |
| Inverse | 56 (16) | 32 (8) | 48 (16) | 36 (8) | 16 (0) |

With a preweighted input and deferred output scale the three levels
cost (96 + 8 shuffles + 2 root loads)/16 = 6.625 forward and
(100 + 8 + 2)/16 = 6.875 inverse. The remaining two levels cost
(88 + 6)/16 = 5.875 each. Add 1.5 to each of these four prices
when doubling high products. All eight root loads per direction
read [128-bit planes](gfn_skip_stripe.md#layout) including the
modulus in plane zero. A single MOV of 4 occurs outside the data
slice in regular forward and inverse. Some inverse products already
accumulate the parent sum, so cutting a level can change this cost.

In the centered carry, 11 outputs per lane incur 11 high and 22
low products plus seven 64-bit and two 128-bit shared root loads
per direction. This gives 42/11 sites or 53/11 weighted units per
output on the regular loop. The [held inverse](gfn_skip_held.md)
also emits the raw pair. Separate bootstrap products use the roots
of the actual predecessor. Table staging and bootstrap are outside
the regular loop count.

For a sensitivity test using the original A, substitute the centered
four-level runs, a 32-site first forward split without a correction
(16 low products, 8 high products and 8 LEAs), and the measured
64-site last inverse. Assume one 64-bit first root and one packed
128-bit last root pair in addition to the centered planes. This
would cost (112 + 8 + 3)/16 forward and (148 + 8 + 3)/16 inverse
for the three levels, totaling 17.625 or 22.125 units. This hybrid
requires its own signed bounds and compiled comparison.

## Reproduction

Use the returned [matched scalar kernels](gfn_skip_scale_native.md#reproduction-and-resources)
and [centered kernels](gfn_carry_join_native.md#reproduction), CUDA
13.0.88 sm_75. Change the temporary directories below if restaging.
The [reader](gfn_carry_mid_cost.py) checks every 16-byte instruction
against the cubin. The replay below used .16 CPU and .26 elapsed
seconds, peak resident memory 32,407,552 bytes, single thread on M4.

Indices count 16-byte words from each pipeline entry. For multiplier
3 the matched three-level root loads occur at 1230, 1303 and 1305
forward, 2108, 2111 and 2354–2356 held, 2753, 2757 and 3011–3013
regular inverse. For multiplier 1 subtract five, except that 2753
and 2757 become 2749 and 2753. The shared modulus loads are 1235,
1304 and either 2103 or 2746 on multiplier 3, and 1230, 1299 and
either 2098 or 2740 on multiplier 1. In the centered build the
three-level roots are 1565–1566, 1221 and 1228, 2256 and 2263.

Tag each input by lane and position. On each overwrite take the
union of the source tags, treating constants and table data as
empty. Forward products start before merging their two branches,
so use the smallest tagged operand to assign their level. Inverse
arithmetic uses the output support except for centered products,
where the next sum can fuse into the product. The shuffle toggles
the partner tag. All 16 stores must see all 32 inputs. Run the
following from the project root with assertions enabled.

~~~python
from collections import defaultdict
from math import prod
from pathlib import Path
import re
from gfn_carry_mid_cost import kernels, opcode


def trace(code, begin, end, forward, image, centered):
    # Tags 0..15 are this lane's inputs. Tags 16..31 are the partner's.
    sources = defaultdict(set)
    visits = defaultdict(list)
    for pc in range(begin, end):
        line = code[pc]
        op = opcode(line)
        registers = [int(x) for x in re.findall(r'\bR(\d+)\b', line)]
        if not registers or op.startswith(('ISETP', 'BRA', 'BAR')):
            continue
        dst = registers[0]
        if op.startswith('LD'):
            if (forward and pc in image) or (not forward and op == 'LDS.U'):
                sources[dst] = {len(visits['input'])}
                visits['input'].append(pc)
            else:
                width = 4 if '.128' in op else 2 if '.64' in op else 1
                for r in range(dst, dst + width):
                    sources[r] = set()
                visits['table'].append(pc)
        elif op.startswith('ST'):
            assert len(sources[registers[-1]]) == 32, (pc, line)
            visits['output'].append(pc)
        elif op == 'SHFL.BFLY':
            assert line.endswith('0x10, 0x1f')
            sources[dst] = {t ^ 16 for t in sources[registers[-1]]}
            visits['shuffle'].append(pc)
        else:
            inputs = [sources[r] for r in registers[1:] if sources[r]]
            sources[dst] = set().union(*inputs)
            if '.WIDE' in op:
                sources[dst+1] = set()
            if not inputs:
                continue
            depth = len(sources[dst]).bit_length() - 1
            small = min(map(len, inputs)).bit_length()
            if forward:
                depth = small
            elif centered and op.startswith('IMAD'):
                depth = small - 1
            assert 1 <= depth <= 5, (pc, line, depth)
            visits[depth].append(pc)
    assert [len(visits[k]) for k in ('input','output','shuffle')] == [16,16,8]
    return visits


def scan(folder, centered):
    header = (folder/'gfn_pair_transform.cuh').read_text()
    pairs = [(int(q), int(a)) for q,a in re.findall(r'case (\d+)u: a = (\d+)u;', header)]
    assert len(pairs) == 11
    Q = prod(q for q,a in pairs)
    S = prod(q for q,a in pairs[:6])
    for j,(q,a) in enumerate(pairs):
        A = (1<<160)*pow((1<<18)*(Q//q), -1, q) % q
        B = (1<<160)*pow((1<<18)*(S//q), -1, q) % q if j<6 else (A<<32)%q
        assert A != B and a == (B if centered else A)
    for name,code,_ in kernels(folder):
        if '8pipeline' not in name:
            continue
        offset = 0 if centered or 'Li3E' in name else -5
        ranges = ((1524,1761),(1221,1478),(2256,2500)) if centered else (
                  (1230,1551),(2101,2464),(2744,3121))
        image = range(1524,1540) if centered else {p+offset for p in range(1233,1250) if p!=1235}
        for role,(start,end) in zip(('F','held','I'),ranges):
            seen = trace(code,start+offset,end+offset,role=='F',image,centered)
            levels = [seen[i] for i in range(1,6)]
            summary = [(len(v),sum(opcode(code[i])=='IMAD.HI' for i in v)) for v in levels]
            print(folder.name, 3 if 'Li3E' in name else 1, role, summary, len(seen['table']))
        if centered:
            for a,b in ((555,735),(860,951)):
                ops = code[a:b]
                shared = [x for x in ops if x.startswith('LDS.U.') and '0x3' in x]
                high = [x for x in ops if x.startswith('IMAD.HI ') and 'c[0x2]' in x]
                negq = [x for x in ops if re.search(r'^IMAD .*, -0x[34][0-9a-f]{3}0001, RZ',x)]
                low = [x for x in ops if x.startswith('IMAD ') and '0x' not in x and 'RZ' not in x]
                assert list(map(len,(shared,high,negq,low))) == [9,11,11,11]
                assert sum('.128' in x for x in shared) == 2


wings = Path('/tmp/gfn-scaled.ZDVPN3Ot/matched')
joined = Path('/tmp/gfn-joined.dDqWWiFy')
for point in ('one','four'):
    scan(wings/('wings_'+point), False)
scan(joined/'native/both_one', True)
scan(joined/'replica/both_four', True)
~~~
