# Cost of screening only the decoded addresses

## Shared reductions · 2026-12-19

For the [secondary sieve](prime_project_sieve.md) price
\(L=4,8,16\) distinct proposed **labels**, charging every
prime at every address even when all survive. Use the
[23-shift setup](prime_cube_certificate.md) with the
[full wheel](prime_cube_compact.md) through \(2^{20}\),
\(H=332192808,\ d=164585019,\ D=2^d,\ m=2DW,\ C=2048\).
Retain the anchor \(a\), odd wheel \(W\), representative
\(c_0\) with the changed residue at five, denominator
product \(P=\prod r_j\), and the two small remainders
already used in constructing the mask. Write
\[
 t=2^{H-d-2},\qquad 16t=CWY+R',\quad 0\le R'<CW .
\]
Specifically, reducing \(16t\) modulo \(CWP\) and
dividing the result by \(CW\) gives \(Y\bmod P\)
and \(R'\). The original setup charges this powering,
wheel construction, sampling and the dense product
\(Wa\). The extra sieve itself needs only the factors
of that last product.

Set \(\kappa=c_0+(-3R'/16\bmod 2W)\), using the least
nonnegative remainder inside the sum. Indeed \(16\mid R'\)
and \(t=R'/16\bmod 2W\), since \(C/16=128\). The
progression origin gives
\[
 c_A=(A+1)/D=3t+\kappa+2Wa .
\]
For each decoded binary address \(e\) precompute
\[
 h_e=\sum_j e_j(P/r_j)b_j,\qquad
 g_e=\sum_j e_j(P/r_j)(CYb_j\bmod r_j).
\]
Both use the exact sampled numerators. Since
\(\Delta_j=\lfloor CY b_j/r_j\rfloor\),
\(P\sum e_j\Delta_j=CYh_e-g_e\). Hence the full
332,192,808-bit label obeys
\[
 \boxed{PN_e=D\{P(3t+\kappa+2Wa)
             +(32t-2R')h_e-2Wg_e\}-P.}
\]
For every prime \(2^{20}<p\le2^{26}\) a zero right
side modulo \(p\) means precisely \(p\mid N_e\),
since every \(r_j>2^{102}\). The subtraction of \(P\)
and the rounded residual \(g_e\) are both essential.
This reduction uses no information from other labels
about which marks are true.

## Two all-survive implementations

The common inputs \(a,W,\kappa,R'\) fit respectively
in 166,096,854, 1,510,927, 1,510,929 and 1,510,938
bits. In radix \(2^{31}\) this is at most 5,357,964
digits plus three times 48,740 digits. Also \(h_e<P\)
since \(23/C<1\), and \(g_e<23P<2^{2374}\), so \(P\)
and each short input fit in 77 digits.

* An elementary control streams those four common
  integers most significant digit first, updating
  \(s\gets(2^{31}s+x)\bmod p\) per prime in a batch.
  Each numerator is below \(2^{57}\). At 10 ns per
  modular step and with the padded batch counts below,
  just the common streams cost about 112,000 or 216,000
  seconds at depths 25 and 26. Even this control avoids
  repeating the dense part for each proposal.
* The faster projection uses the [GMP pilot](quadratic_line_radius_strip_singular_grid_cmbatch.c)
  with all secondary primes, removing the pilot's
  residue-class filter. Use batches of 65,536 with
  32-prime leaves. For each 7,000,000-bit chunk build
  products up a balanced tree, reduce at the root,
  descend by remainders, then reduce the leaf residues
  by each individual prime. The anchor needs 24 chunks.
  Horner-combine these residues using \(2^{7000000}\bmod p\).
  The other three inputs take one chunk each. Rebuilding
  the tree is included on each of the 27 passes.

After the tree passes, allow 350 common modular steps
per prime. Binary powering of \(D,t,2^{7000000}\) costs
at most \(3\cdot56\) steps, reducing \(P\) costs 77,
and joining anchor chunks at most 24. The remaining
81 cover the constant coefficient and two slopes of
the boxed formula as a function of \(h_e,g_e\). Allow
160 steps per proposal, including \(2\cdot77\) Horner
digits, two products, two additions and a zero test.
Reduce signed coefficients before forming products.
Keep a failed-address bitmap and apply the required
single or double survival check to each support.

The [prime counts](relations.md) and [depth-25 count](quadratic_line_interchange.md)
give 1,981,664 and 3,875,784 primes after subtracting
82,025. Pad the last batch by distinct earlier primes
if necessary and discard the extra results. Charge
\(n=31\cdot65536\) or \(60\cdot65536\) prime positions.
For a cutoff \(2^b\) the time model in seconds is
\[
 T=n\{27u+(350+160L)v\}+2^{b-1}g+f .
\]
The [M4 tree measurements](quadratic_line_radius_strip_singular_grid_cmdeep.md)
for larger primes and inputs up to seven million bits
were .7669–1.2126 microseconds per prime per chunk.
Use \(u=2\) microseconds here, \(v=10\) ns per modular
step, \(g=10\) ns per odd integer generated and \(f=5\)
seconds for compact proposal formation, chunk preparation
and list handling. The stress case uses 4 microseconds,
50 ns, 50 ns and 10 seconds. These are transfers and
assumptions. The worst case concerns the survivor
count, with conditional rates for elapsed time.

| Cutoff | Labels | Screen seconds, rounded up | Stress seconds, rounded up |
| ---: | ---: | ---: | ---: |
| \(2^{25}\) | 4 | 135 | 331 |
| \(2^{25}\) | 8 | 148 | 396 |
| \(2^{25}\) | 16 | 174 | 526 |
| \(2^{26}\) | 4 | 257 | 631 |
| \(2^{26}\) | 8 | 282 | 757 |
| \(2^{26}\) | 16 | 333 | 1,009 |

For example a 360-second serialized supplement covers
the first price column. At 1,020 seconds it covers the
stress column. Debit it in addition to the usual setup,
acquisition, primary tests and independent replay.

## Forming the actual proof inputs

The sieve can return flags without expanding any
candidate. To send a survivor to the proof routine,
reuse \(c_A\) and form
\[
 c_e=c_A+\frac{32t h_e-2(R'h_e+W g_e)}P,\qquad
 N_e=2^d c_e-1 .
\]
The numerator is nonnegative and exactly divisible by
\(P\). Its bit length is at most \(H-d+2369=167610158\).
The only dense new products have at most \(48,740\)
by 77 radix digits. The \(32t\) multiplication is a
shift. Subtract the small products from the shifted
one in a single pass, including borrow.

For exact division, at column \(j\) sum the carry
and \(P_i q_{j-i}\) for \(1\le i\le76\), with earlier
quotient digits \(q\) and zero padding, obtaining \(s\).
For numerator digit \(x_j\) take
\(q_j=(x_j-s)P_0^{-1}\bmod 2^{31}\) and carry
\(\lfloor(s+P_0 q_j)/2^{31}\rfloor\). This works
because \(P\) is odd. The column sum fits in 128 bits.
Check that all high quotient digits and the terminal
carry vanish beyond the known length. Add \(c_A\),
check the certificate distance, and emit \(c_e-1\)
followed by \(d\) one bits. An independent replay
reconstructs its own input from the retained draw.

Allow \(6\cdot10^8\) word steps per expanded label.
There are at most 5,406,780 columns at 77 multiply-adds
each, fewer than eight million short-product multiply-adds,
and room for 30 more word steps per column for carries,
subtraction, input checks and packing. At 10 or 50 ns
per step this is a further **6 or 30 seconds** per
expansion. Even expanding all 16 and one replay costs
102 or 510 seconds beyond the screen, assuming the
common cube setup is available. Charge this once if
formation was already included in setup. The full
primary and proof-replay arithmetic is separate.

## Memory and limits

At depth 26 an odd-only generation bitmap takes 4 MiB.
The 12 tree levels each hold at most \(65536\cdot26\)
product bits before limb rounding, under 2.5 MiB total.
A depth-first path of child remainders needs under
another 0.5 MiB of payload. Eight 64-bit batch arrays
take 4 MiB. Packed common inputs use under 21 MiB and
a chunk under 1 MiB. Allow 64 MiB for the screening
stage including tree metadata and temporary storage,
with allocator and GMP scratch to verify on hardware.
The retained \(c_A\) takes under 21 MiB in 31-bit
digits. A packed full candidate takes 41,524,101 bytes.
Using one at a time and streaming the exact quotient
avoids an \(L\)-fold memory charge. Acquisition, proof
workspace and checkpoints require their own budgets.

No new timing or prime search was run for these counts.
The next hardware check is one partial and one full
batch near each new cutoff, with direct modular checks
on the reconstructed labels. A cheaper secondary sieve
does not supply the original projected coefficient.
