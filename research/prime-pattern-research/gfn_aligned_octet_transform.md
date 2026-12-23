# Varying fields in the eight-term transform

## Protocol before compiling · December 21, 2026

For the [five-factor axes](gfn_aligned_octet_supply.md), test
whether shorter roots and signed floor corrections cost at
most .1% extra virtual instructions per step relative to the
[alternating implementation](gfn_warp_floor.md#host-checks-and-compiler-measurements).
Use its three kernels, fixed charge of 770 instructions per
carry thread and identical dispatch. Separately report the
transform alone so different carry costs can be substituted.
Also rebuild the [original octet](gfn_warp_octet.py) as a
control. Both use the generated Clang sm_75 code. No native
timing or speedup credit.

* Test a host bank using order \(2^{19}\) with three terminal
  rows of length \(2^{17}\). Check the exact indices needed by
  every run against bit-reversed roots independent of table
  generation, including mirrored indices and signs. Verify
  all fields in both clipped endpoint radices and the first
  product using the smallest available field. Reject a bad
  natural or inverse root and require a negative control.
* On the alternating path store the nearest integer to
  \(2^{32}/q\) with the modulus in the unused header word.
  Replace every 30-bit fold shift with a signed high product.
  Require the full signed range proof, arithmetic checks on
  short generated terminals, no additional barriers or local
  operations and at most one additional global word read per
  kernel thread. Count changes in multiply types separately.
  Use low-priority single-threaded host work only.

## Follow-up before the header change

The initial kernel read the factor through the table pointer
at each fold. It added 7 virtual instructions across the
three kernels, exceeding the .1% gate at .125631%, with
extra loads after barriers. Keep the same arithmetic and
gates. Pass the header word by value from the first load
in each thread, even across barriers. Require the generated
test to validate the same factor used by the device.

## Separate dispatch protocol

The hoisted header removed the seven extra instructions
but replaced 144 shifts per three threads by high products.
The first three variable primes and all six fixed primes
always round to four. Test whether ordering the fields by
fold type at setup and separately launching contiguous
subsets keeps the instruction counts unchanged. Require the
ordinary and eightfold shift variants to retain their shift
counts, and the high-product variant to apply on no more
than two fields. Charge any additional dispatches separately.
Count each case over the full clipped axes before screening.

## Root order and bank layout

The old host table requests an order-\(2^{21}\) root,
even in the direct octet. That request can fail on the
new primes. The [generator](gfn_aligned_octet_transform.py)
uses \(n=2^{21},\,m=n/8=2^{18},\,h=m/2\), order \(2m\),
and stops the root loop at span h. The order-\(2m\) root
is the fourth power of the old root when the same
quadratic nonresidue is used and the old root exists.
In any active level the ratio \(m/(2\,\mathrm{span})\)
of the root exponent shrinks by four. All used powers
on the old fields therefore agree.

Store the oriented split, natural and reciprocal rows at
the last level, each with h signed quotients. Omit the
unused deep inverse output from the host construction.
For lane offset t the split uses \(w\) or \(w^{-1}\)
according to bit one of t. The terminal uses w, then
\(w^{-1}\), independently of that orientation. The old
first and short inverse grids retain 131,072 and 26,224
two-word records. The bank falls from 6,501,248 to
2,831,232 bytes per field, 71,513,728 to 31,143,552 per
eleven-field job. Caching the entire 145-field grid
would occupy 410,528,640 bytes for these bank images.
No such cache is required by this check.

For a run at base b and width d, the logical node with
offset j in that span uses start \(b+\lfloor j/d\rfloor\),
group \(j\bmod d\), and physical slot
\(\mathrm{start}+(d-1+\mathrm{group})b\).
The mirror accesses offset \(bd-1-j\). Negating its root
gives the reciprocal because the 18-bit exponent reversals
of the two indices sum to m. Direct shallow rows fold in the
orientation bits before lookup. The oracle walked consecutive
powers modulo q and independently reversed the exponent bits.
For every fetch it required the right residue and
\(2|qt-2^{32}w|<q\) for the signed quotient t and root w.

The two clipped endpoints and the first cell at the smallest
field use 21 distinct primes, spanning 564,658,177 through
1,226,309,633. The UBSan host check validated 13,762,518
root fetches, including all terminal rows. It ran the
generated one-level split and both octet squares on 672
signed inputs including magnitudes just below \(7q/4\).
Direct integer convolution modulo \(X^{16}-w^2\) matched
after accounting for the factor \(2/2^{32}\) and the
extra \(w^{-2}\) in the reversed orientation. Replacing the
natural or inverse terminal entry with zero damaged all
1,008 selected cases. This verifies the root tables and
short terminals. Full-width device recurrence, checkpoint
conversion, resource usage and timing require separate tests.

## Signed range

Write \(R=2^{32}\) and \(k=\operatorname{round}(R/q)\).
Use the second signed word of the first record for k.
For any signed x,
\[
 \frac{x-q\lfloor kx/R\rfloor}{q}
 = \{kx/R\}+x(1/q-k/R)\in(-1/4,5/4).
\]
The same interval holds for a floor product with any
encoded root. Both use unsigned low differences before
signed interpretation. The first level's cheap fold
\(A(x)=x+[x<0]q\) sends \(|x|\le q\) into \([0,q]\).
A general fold and weighted product give forward outputs
strictly below \(3q/2\) in magnitude. A subsequent A
therefore lies in \((-q/2,3q/2)\), giving outputs below
\(7q/4<2^{31}\). The last split uses a general fold,
so one centering correction suffices. The
[terminal bounds](gfn_warp_floor.md#range-proof) require
only \(7q<2R\) and the resulting half-q input bound.
The alternating inverse always pairs A with a weighted
output on the next level. Shifted sums and differences
stay below \(7q/4\) and the final symmetric reduction
returns magnitude at most q. The Montgomery identity
\(q(2-q)\equiv1\bmod R\) follows from \(2^{19}\mid q-1\).
The unnormalized inverse length entering the carry is m.

## Compiler comparison

The kernels read the field from the bank at runtime.
Using the same compiled device bodies for all panels,
multiply each count by \(11\cdot2^{17}\) and sum. The
last column adds \(770\cdot8257\cdot256\) for the old
carry. For a changed carry insert its per-lane count
in place of 770.

| Transform | Forward | Middle | Inverse | Transform only | Whole step |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rounded octet, old or compact bank | 1,128 | 2,762 | 1,111 | 7,210,401,792 | 8,838,021,632 |
| Alternating, original | 1,039 | 2,382 | 1,022 | 6,405,881,856 | 8,033,501,696 |
| Alternating, repeated header reads | 1,041 | 2,386 | 1,023 | 6,415,974,400 | 8,043,594,240 |
| Alternating, hoisted header | 1,039 | 2,382 | 1,022 | 6,405,881,856 | 8,033,501,696 |

Hoisting changed the scalar header read to one two-word
read in each kernel. The virtual instruction surcharge
fell to zero. In the three kernel bodies 32, 80 and 32
shifts changed to signed high products, 207,618,048
changes per square. Shared operations, barriers and
shuffles agree. There are no virtual local accesses or
calls. Native multiplies, register allocation and cache
behavior can change elapsed time considerably.

### Splitting the field batches

When k is 4 or 8, arithmetic right shift by 30 or 29 is
exact. The six fixed and three triple primes always have
k equal to 4. Of 6,229,021 clipped cells before screening,
2,468 have a right pair with k values 4 and 8. Another
2,358,325 have one k equal to 4 and one in 5 through 7.
The remaining 3,868,228 use two factors in 5 through 7.
Thus only two contiguous batches are needed if the
carry, root and checkpoint field orders are coordinated
when creating the plan. Group all 4s first and use the
8 specialization or the generic version for the rest.
The three subset variants compiled with exactly the
full-batch instruction histograms for their respective
shifts or generic high product. The launch wrapper applies
pointer offsets before the three kernels, so there is
no per-lane field remapping.

There are zero, 18,874,368 or 37,748,736 additional high
products in these cases. The upper endpoint is 2/11 of
the generic change. The simple pre-screen mean is
30,587,890.4. The split replaces three launches with six
and can increase partially occupied waves. This test
does not establish how the split affects the cooperative
grid, which shares a launch across phases. A native
comparison would need at least the single-batch and
two-batch versions with the same carry, charging table
construction or transfer, extra launches and checking
register use and every state. Keep the
[matched price](gfn_aligned_octet_price.md#matched-cost-thresholds)
as a conditional threshold. No measured speedup or
change to discovery odds.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_transform.py
~~~

The initial reload variant is available from
\(\texttt{variable\_floor(hoist=False)}\). The M4 final
run used 6.53 CPU / 7.40 wall seconds, peak RSS
155,844,608 bytes. All probes and runs together used
18.30 CPU / 20.99 wall seconds including one rejected
C++ build from an oversized test seed, fixed by
specifying the in-range seed 2026122192. No GPU or
cloud allocation.
