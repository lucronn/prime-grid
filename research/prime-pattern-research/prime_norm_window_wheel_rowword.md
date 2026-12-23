# An entire panel in one binary word from a descending sweep

## Protocol · December 20, 2026

The [complete-class construction](prime_norm_window_wheel_dissect.md)
achieves one quotient row per raw position, but each of
163 initial congruences per panel uses a different target,
and subsequent probes must be rebuilt or retained. Try to
use **one common residue match per panel**, all \(H\) ranks
together, and one forward stream of horizontal rows with
one backward stream of vertical rows. Require a single
39-bit reply with no recovery calls, no list of individual
representations and no field multiplication per entry.
Compare to the parity dissection, direct individual counts,
a single unweighted parity and overhead of naive independent
binary replays.

1. Work on \(0\le i<H\) with \(N_0<J\), no early mask,
   the same 16 panels, proof, independent replay and
   debits. For an irreducible binary polynomial \(f\)
   of degree 19 with a root of order 524,287, use
   \(G=(z+1)f(z)z^{19}f(1/z)\). Try
   \(f=z^{19}+z^5+z^2+z+1\), checking it independently.
   Compute the parity-weighted rank polynomial modulo
   \(G\) from one insertion of a common row tag per
   triangular term, ordinary XOR lookup per vertical
   term and one shift with feedback per row. No recoding
   of the entire accumulated vector as rows move. Test
   whether any smaller binary shift register can reproduce
   this exact word orbit and give a lower bound for any
   linear response recovering one or two hits and safely
   continuing at three.
2. Recover a singleton or both positions of a pair by
   two opposite field shifts per trial rank and constant
   storage. Use no index table. Require full verification
   of the proposed word, including invalid inputs.
   Check every support of weights zero through three on
   shortened alphabets, noncanonical and out-of-range
   responses, a triple control with the parity bit omitted,
   an overfill collision, and a wrong reciprocal. Test
   several actual 19-bit endpoints with sparse and dense
   synthetic words. Compare against direct positive
   counts on two separated ranges, with carries, repeated
   hits, partial last rows and empty ranks. Attempt to
   break the single-pass rule by omitting a row shift,
   tagging with the final rank, using OR, and reversing
   the stream incorrectly.
3. Use the two-hit continuation score on every panel and
   a first absolute moment transfer for that bounded score.
   Test the minimum \(H\) in 315,000 through 360,000 and
   its predecessor in high precision. At .01, 1, 10 and
   100 seconds per panel reply compare with the dissection
   after all charges. Pay the original one microsecond
   each per raw visit and row, one more each for recurrence
   and decoding at every rank, eight bytes per row and
   per reply, and 18 seconds added setup and proof. Price
   the required residue service also per binary plane,
   and quantify the allowed overhead for a single shared
   scan versus many independent class sweeps. Do not
   equate the price of a 39-bit inner product to the
   price of parity without sensitivity.
4. Use single-thread low-priority Python for reduced
   checks and exact thresholds. For physical register
   length use C11 with assertions, a deterministic
   synthetic stream and two independent checks of each
   decoded word. Time all steps on supplied row words
   with construction charged separately. Check two
   held-out seed ranges, planted positions at both ends
   and two independent ordering controls. Keep under
   two CPU seconds combined, no physical candidate
   sampling, training, accelerator or cloud work.

## Result

Each panel needs **one 39-bit word**, computed with a single
residue modulus, a descending sweep and no recovery queries.
The word recovers both ranks on two odd marks, recovers a
singleton and rejects every triple. At **325,176 ranks per
panel**, the conditional net floor is .500000606020 versus
.499999539049 one rank earlier. On supplied row words a
full-length synthetic sweep and decode took under a millisecond
per panel on average. Producing those row words at the
required size remains open.

### A binary shift for both the rank and the carry

Use the [complete line](prime_norm_window_wheel_dissect.md)
with \(X<N_0<J,\ N_i=N_0+iJ=17+72(F+iL)\), \(F<L\).
For \(x=6j+3\) and \(y\equiv\pm2\bmod18\) positive, divide
\[
 T_j=j(j+1)/2=qL+t,\qquad
 F-U_y=F-(y^2-4)/36=-bL+t',\qquad 0\le t,t'<L.
\]
Each hit requires \(t=t'\) and \(0\le q+b<H\), with
rank \(i=q+b\). This incorporates the carry from \(U_y\).
Use the actual last energy \(F+(H-1)L\) as the upper clip.

Over the binary field use
\[
 f=z^{19}+z^5+z^2+z+1,\qquad
 G=(z+1)f(z)z^{19}f(1/z).
\]
The [replay](prime_norm_window_wheel_rowword.py) verifies
\(z^{524287}=1\bmod f\), \(f(1)\ne0\) and primality
of 524287 by trial division. Thus \(f\) divides
\(z^{2^{19}}-z\), a squarefree polynomial whose factors
have degree one or 19. It has no linear factor, so \(f\)
is irreducible and its root \(\alpha\) has order 524287.
Its reciprocal is distinct. Including the high term, \(G\)
is hex 96023c4069. An advance shifts a register left and
conditionally XORs this constant to clear the high bit.

Start the scalar answer and all residue buckets at zero.
For \(b=H-1,\ldots,0\), insert row \(q=H-1-b\) by XORing
the same tag \(z^q\bmod G\) into each residue in that row.
Let \(R_b\) be the XOR of current bucket words at all
vertical keys in row \(b\), counted with multiplicity.
Update the scalar by \(S\leftarrow zS+R_b\bmod G\).
The tag advances once per inserted row. The scalar is
advanced before incorporating the current row, including
the last one. Consequently
\[
 S=\sum_{b=0}^{H-1} z^b R_b
   =\sum_{i=0}^{H-1}(C_i\bmod2) z^i\bmod G ,
\]
where \(C_i\) is the full number of positive representations.
No bucket is reweighted when the search moves to a new row.
An inner product between a word vector and a binary vector
can answer each step without reporting individual matches.

### Decoding without a lookup table

Read \(S\) at \(1,\alpha,\alpha^{-1}\) as \((p,A,B)\).
The first bit is the XOR of the word bits. On one mark,
the projections are \(1,u,1/u\) for \(u=\alpha^i\).
On two distinct marks \(u,v\) they are
\(0,u+v,(u+v)/(uv)\). Their roots are exactly the two
solutions of \(B t^2+ABt+A=0\). Scan all \(i<H\) with
a forward shift of \(B\alpha^i\) and a backward shift
of \(A\alpha^{-i}\), testing whether their XOR equals
the fixed \(AB\). On an odd word check the full tag
directly. Require exactly the specified number of roots
and equality of the reconstructed word. Reject invalid
words and rank sets. A pair nominates only one member
for the single proof and replay.

No three distinct tags can imitate a singleton. For
\(u,v,w\) the identity
\(AB+1=(u+v)(u+w)(v+w)/(uvw)\ne0\) proves this, and
parity separates triples from pairs and blank. Four
or more marks can mislead the decoder. For a binary
linear register with linear readout reproducing this
orbit, the first 39 output vectors are independent, so
the state requires at least 39 bits. More generally,
any binary linear answer distinguishing the supports
through two and rejecting triples cannot have a nonempty
zero sum of at most five columns. For weight five,
split the support into a triple and a pair. All syndromes
of size at most two and all triples through a fixed
position are then mutually distinct, since two of these
triples differ in at most four places. Thus \(H^2-H+2\)
states are necessary, requiring at least 37 bits here.
The lower bound concerns the stated detection contract.

### Conditional calendar

On the [two-offset law](prime_norm_window_wheel_twooffsets.md)
use the unsieved extended slope, wheel through \(2^{25}\),
all prior setup and over \(2^{173058861}\) prime lifts per
fixed rank and slope under Dirichlet GRH. For \(j\) primes
on a panel, the bounded continuation score
\[
 1_{1\le j\le2}-2\,1_{j\ge4}\ge j-\binom j2
\]
pays even for a false nomination at four. A triple can
continue. With a later chance target \(d\le2/3\), the
gain from one or two is \(1-d\) and a false nomination
costs at most \(d\le2(1-d)\). Therefore the reference
score floor \(a=(p_- -2^{-60})H-(1+2^{-59})p_+^2\binom H2\)
gives \(1-(1-a)^{16}\). This is below two thirds on
the whole search grid. Retain all earlier execution,
full raw false-parity, guard, proof digit and sampling
debits and the spare centered loss. For this signed
score also charge the earlier first absolute moment
transfer of \(16\cdot4\delta\sqrt{(1+2^{-80})(1+2^{-88})}\)
with \(\delta=3.644638\cdot10^{-11}\), about
\(2.333\cdot10^{-9}\). No distributional assumption
on hit counts above two enters the calculation.

Start with the same 19,919,554.706349 seconds after the
T4 proof and replay, M4 preparation, reserve, tape and
raw production costs. Apply 18 seconds of extended setup
and proof, four microseconds and eight bytes per row,
and the per-panel price and eight bytes per response,
with transfers at 320 GB/s. There are 5,202,816 rows.
The one-second case leaves 19,919,499.894955 seconds.
All residue operations and retries must fit this remainder.

| s/reply | s/word row | s/binary plane | Ratio to class rate | Saved s at class rate |
|---:|---:|---:|---:|---:|
| .01 | 3.828603 | .098169 | 1.000025 | 492.78 |
| 1 | 3.828600 | .098169 | 1.000269 | 5,348.45 |
| 10 | 3.828572 | .098169 | 1.000853 | 16,984.67 |
| 100 | 3.828295 | .098161 | 1.002708 | 53,784.77 |

At a matched price per row, the primary saving would be
.01695% of a year or 1.00017×. The word can cost only
.02686% more per row than the 163-class dissection, or
2.39% more than a single initial parity with recovery.
If pass setup dominates instead, the available time
per full-panel scan is 163.02 times the average allowance
per initial class, or 163.71 times per blank-path reply
including the final peel. The latter comparisons account
for the different panel lengths. A reader with 39
separate bit probes, a reader sharing a single scan
and a reader charging by actual matches have different
workloads. None of these thresholds supplies the missing
implicit inner product.

### Reproduction and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_rowword.py
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -Wall -Wextra -Werror -O3 prime_norm_window_wheel_rowword.c -o /tmp/prime_norm_window_wheel_rowword_parent
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_wheel_rowword_parent
~~~

Three smaller registers passed three blanks, 69 singletons,
951 pairs, 9,025 triples and 2,048 possible shortened words.
Dropping parity let 2,250 triples collide with smaller
supports. Using the forward projection twice changed
933 pair decodings. There were 13,350 four-to-two
collisions. With \(F=0,\ldots,12\) or \(1067,\ldots,1079\)
and \(L=F+1,F+2,2F+5\), the direct counts for 31 ranks
agreed with 234 queries of lengths 5, 16 and 31. Missing
shifts, OR, reversed order and a final extra rank tag
changed 223, 90, 225 and 220 answers respectively.

The [native check](prime_norm_window_wheel_rowword.c)
used 325,176 rows with pairs of planted contributions
at two independently drawn splits of the same rank,
plus a fixed support of size zero through three. The two
seeds vary the splits, so the expected digest is the same.
The tag fixture took .425 ms. For eight cases per seed,
building row inputs took 4.116 and 3.488 ms, stream updates
3.159 and 2.877 ms and decoding 2.141 and 1.948 ms.
Both digests were 394f3c2c39 and both ordering controls
failed all 16 cases. Each word was checked against direct
rank parity and each returned set against the planted
positions. The fixture uses arrays to check the constant
state decoder. Timing excludes physical residue acquisition.
Two Python runs, one compilation and one native run took
.75 CPU and .78 wall seconds on M4. Peak RSS was 50,774,016
bytes compiling, 22,429,696 in Python and 7,012,352 in C.
An independent review reproduced the decoder, 37-bit
lower bound, transfer and price adjustments. No GPU,
cloud, physical candidate draw or fitted labels.
