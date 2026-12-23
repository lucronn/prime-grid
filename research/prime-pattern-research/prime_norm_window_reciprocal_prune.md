# Sharing phase products in the 18M scalar transforms

## Result · December 20, 2026

On the [three-pass scalar schedule](prime_norm_window_reciprocal_scalar.md),
factoring the mixed phase and omitting unity twiddles removes
**26,017,792 modular products per field** (5.11%) at equal modular
addition count. A four-product octet raises the saving to
**59,047,936 products** (11.59%) and adds 42,467,328 modular
additions or subtractions. These are source-level counts for the two
optional [kernel branches](prime_norm_window_reciprocal_slab.metal).
The [CPU replay](prime_norm_window_reciprocal_prune.py) checks
the substitutions in the actual three prime fields. Device timing
and a complete arithmetic comparison remain open.

## Mixed phase

Let \(N=4096\cdot4608\), \(\omega\) have order \(N\), and \(u\)
be the width frequency. Write the height index and the low frequency
digit as
\[
b=e+512(i+3t),\quad k=j+3h,\qquad
0\le e<512,\quad 0\le i,t,j,h<3.
\]
For each fixed \(u,e\) the matrix from the incoming slab to the
inputs of the nine length-512 transforms has entries
\(\omega^{b(u+4096k)}\). With \(z=\omega^{N/3}\), expand one entry as
\[
\omega^{u(e+1536t)}\,
 z^{jt}\,
\omega^{512i(u+4096j)}\,
 z^{hi}\,
\omega^{4096ke}.
\]
The omitted term in the exponent is \(Nth\). This gives the following
evaluation order for the [height pass](prime_norm_window_reciprocal_slab.metal).

1. Form three first factors, one for each \(t\), using the existing
   low-12-bit and high-part power tables. Apply each to all three
   values of \(i\). This costs three compositions and nine applications.
2. Transform \(t\) to \(j\) at each \(i\) using the existing three-point
   butterflies. Multiply the six entries with \(i=1,2\) by the middle
   factors. Transform \(i\) to \(h\) at each \(j\). The six butterflies
   cost one multiplication each.
3. Apply the eight final phases with \(k>0\). Run the binary transforms
   and pointwise squares as before. On return, traverse these three
   steps **in reverse order** using negated exponents. This applies
   the transpose with reciprocal entries. The factor of nine from
   the two unnormalized ternary transforms is preserved.

The six middle factors depend only on \(u\). A height group handles
four width frequencies and every \(e\). Store both signs for each,
using \(2\cdot4\cdot6=48\) additional shared words for a total of
24,768 bytes. One group-wide barrier makes the table available to all
threads. The existing split lookup forms each middle factor with a
single multiplication. The 1,024 groups cost 49,152 such products.

The old cost for one direction was 18 mixed products, 10 radix-nine
products and eight final phases. The new cost is \(12+6+6+8=32\).
Across \(2N/9\) rows this saves 16,728,064 products after setup.
Charge six shared reads per row-direction and 49,152 shared writes.
Each direction uses 15 device-table references (six first, one cube
root, eight final), down from 30, plus two references per setup entry.

## Identity phases and the octet

In each binary exchange, \(d=0,\ldots,63\) and
\(c=d-(d\bmod s)\) for \(s=1,8\). The phase index is
\(8ck\bmod4096\) for \(k=1,\ldots,7\). Since \(63\cdot7<512\),
the factor equals one exactly at \(c=0\). Skipping these columns
saves \(7(1+8)=63\) products per binary pass. Restricting the skip
to step eight saves 56 and aligns the inactive prefix to 128 or 96
threads, each a whole number of 32-thread SIMD groups. The step-one
skip only empties 16 or 12 lanes and could cost more in branching
than it saves. All lanes must still reach every barrier.

For the optional octet change write \(w=\omega^{\pm N/8}\),
\(I=w^2\), \(s_j=x_j+x_{j+4}\), \(d_j=x_j-x_{j+4}\)
for \(0\le j<4\). The even outputs are the four-point transform
of \(s\) with root \(I\), costing one product. Form
\[
 A=\tfrac{w+w^3}{2}(d_1+d_3),\qquad
 B=\tfrac{w-w^3}{2}(d_1-d_3),\qquad C=I d_2.
\]
Then \(y_1,y_5=d_0+C\pm(A+B)\), while
\(y_3,y_7=d_0-C\pm(A-B)\). This follows by expansion and
\(w^4=-1\). The quarter root already exists in both directions.
Negating the exponent negates the first coefficient and preserves
the second. The kernel forms the negative constant at compile time.

The general case costs four products and 26 additions. The first
width butterfly has \(x_4,\ldots,x_7=0\) because \(9,227,578<N/2\).
Here \(s=d\) and \(d_1\pm d_3\) are already available in the even
transform. The addition count falls to 16 for these \(N/8\) octets.
A compiler could already remove eight of the original 24 additions
at the padded entrance. Against that adjusted baseline the net
addition increase would be 61,341,696.

## Counts and verification

Charge \(4N/512\) binary passes and \(3\cdot64\) octets per pass,
plus \(2N/8\) outer width octets. Retain the existing encoding,
pointwise squares, global buffers, lift and fold. The counts below
cover one field through its scaled inverse, excluding the lift
and fold. Table references count syntactic accesses before caching
or compiler hoisting.

| Schedule | Products | Add/sub | Device table references |
|---|---:|---:|---:|
| Current scalar | 509,398,330 | 968,884,224 | 390,070,272 |
| Phase sharing and unity skips | 483,380,538 | 968,884,224 | 317,964,288 |
| Four-product octets alone | 476,368,186 | 1,011,351,552 | 324,009,984 |
| Both substitutions | 450,350,394 | 1,011,351,552 | 251,904,000 |

The [host](prime_norm_window_reciprocal_scalar.hpp) passes the two
Montgomery constants as compiler literals. Only the quarter root
uses the device table in the four-product octet. This removes two
references for each of 33,030,144 octets. The host's octet mode
selects both substitutions. Defining just `PRUNE_OCTET` and its two
constants isolates that change. The `PRUNE_PHASE` flag controls
the mixed phases and both unity skips.

The octet change trades one multiplication for two additions in
the dense case. Its value depends on instruction costs and register
pressure. The mixed-phase change introduces a barrier and shared
loads. The physical buffer traffic and the three-launch schedule per
field have the same specification in each case.

Run `rtk python3 -B prime_norm_window_reciprocal_prune.py`. The
independent direct-frequency matrices matched all 312 octet checks
and 216 twisted forward and inverse pairs. The latter also recovered
nine times the input in each round trip. The replay tested both
exchange steps over all columns and nonzero octal indices. It used
0.11 CPU and 0.13 wall seconds on one low-priority M4 thread with
17,235,968 bytes peak RSS. No GPU or cloud computation.

A temporary C++20 harness serialized the barrier-separated work of
the actual Metal bodies with all four flag combinations and all
three Montgomery fields. The first harness used a macro that
shadowed a local variable. Qualifying the harness variable fixed
that failure. Independent sparse sums then matched 27,264 sampled
width frequencies and all 786,432 inverse entries on 192 width
lines. Direct twisted cyclic squares matched all 663,552 entries
on 144 height lines, including groups 0, 401 and 1023. The passing
run took 0.513 CPU seconds with compilation. This test covers
indexing and signs. Device synchronization and elapsed time require
hardware validation.
