# Audit of projective parity probes

## Protocol before the explicit field checks · December 21, 2026

Keep the [147,862,208 raw positions](gfn_theta_raw_square.md#exact-coverage),
the [.99 whole-list hit floor](gfn_theta_full_mean.md#repricing-the-signed-gates)
and the conservative square and execution charges. Compare three
independent masks of field dimension b = 6 and 7, then a fourth
mask at six. Predict that only the first panel misses the previous
net target. Count all draws and one deterministic proof and replay.
No candidate rate assumption for the additional raw positions.

* Use the binary linear maps underlying projective contractions.
  Predict that the worst support is already attained by a singleton.
  Check all two-scalar inputs and all nonzero projections at both
  dimensions. Include a support losing every probe when the low
  encoding is dependent and compare with repeated use of the
  same random probe. Reject any failed count or threshold.
* Verify on all nonempty eight-position supports that a successful
  binary probe can be reduced to a single marked input by querying
  masks of its original form. Include simultaneous successes,
  zero scalars, low-coordinate deletion, and a failing control
  dropping the old scalar when a bit is fixed. Use small fields
  for the exhaustive extraction test. Require each split to
  reproduce the restricted original mask, including the padded
  indices. No speed credit without a physical aggregate evaluator.

## A binary linear map for every split

Set \(q=2^b\). Pad the raw index list with zeros to length
\(2^{28}\). Encode each group of four bits as their four basis
coordinates in a b-dimensional binary vector. A nonempty group
has nonzero encoding. For each higher bit independently use
one of the \(q+1\) maps
\[
 (x,y)\longmapsto x+ty\quad(t\in\mathbb F_q),\qquad
 (x,y)\longmapsto y.
\]
Multiplication by each nonzero scalar is an invertible binary
matrix. The kernels of these maps partition all nonzero pairs
because a pair with \(y\ne0\) has exactly one cancelling t
and a pair with \(y=0,x\ne0\) vanishes only under the last map.
When the current array is nonzero, fix any nonzero pair in
it before the next independent draw. Its survival suffices to
leave a nonzero array. This argument works even with the same
map applied to every pair in that layer.

After 26 layers, apply an independent uniformly chosen nonzero
binary functional. Exactly \(q/2\) of the \(q-1\) choices accept
any particular nonzero vector. Thus the minimum odd probability
of a probe is
\[
 s=\left(\frac{q}{q+1}\right)^{26}\frac{q}{2(q-1)}.
\]
This is exact for a single marked position. For m independently
drawn probes the worst detection probability is \(1-(1-s)^m\)
on every fixed nonempty support. Repeating identical coins
retains only s. Independent projections of one shared field
output would also leave every prior cancellation in place.

For an odd answer, keep its mask fixed in the following sense.
To test the left child of a high bit with coefficients \((a,b')\),
replace that pair by \((1,0)\) and precompose the final functional
with multiplication by a. This gives exactly the restriction of
the old mask. If the child is even, similarly fix \((0,1)\) and
use the old functional precomposed with multiplication by \(b'\)
for subsequent queries. An already zero coefficient gives a free
split. Every retained branch has odd parity so its scalar is
nonzero. A discarded scalar cannot simply be omitted from the
functional. Once only the four basis coordinates remain, zero
the entries of the current functional outside the tested half.
Skip an all-zero query whose answer is known. Repeating twice
suffices to retain a single marked index. Padding can never be
selected. No additional interval mask or larger field is needed.

## Cost and failure conditions

Condition on the entire support before all detector draws.
The event of a genuine hit and no square on the raw band has
probability at least
\(G-R=.647153921898836-.002837903847\) under the two cited
models. On this event all marked positions are genuine primes.
Multiply this lower bound by the detection guarantee. Draw
each projective point by rejection from \(b+1\) bits and each
functional from b bits, for at most 64 attempts per draw.
Each rejection probability is at most one half. Charge
\(27m/2^{64}\) for exhaustion by coupling to unlimited draws.
Subtract .0040042001 for [execution and verification](gfn_theta_occupancy.md#thresholds-including-independent-replay).

| b | m | Detection floor | Net floor | Max calls | Slower seconds per call |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 3 | .711749533978 | .454587425483 | 31 | 841,152.018 |
| 7 | 3 | .796314550649 | .509074020291 | 31 | 841,152.018 |
| 6 | 4 | .809588419682 | .517626586730 | 32 | 814,866.018 |

The historical caps are 850,543.644 and 823,964.155 seconds
per call at 31 and 32 queries respectively. These divide
31,557,600 seconds less the fixed 5,190,747.013 or
5,481,887.417 seconds for setup, proof, retries and independent
replay. All extra work including preparation, draws, logging
and adaptive selection must fit the caps. The model requires
exact query responses or separate charges for any new failure
events. No measured saving follows from the oracle reduction.

## Independent checks

The [binary-matrix driver](gfn_theta_mask_audit.py) checks
all 20,478 nonzero scalar pairs and 20,098 projection-input
combinations across the two physical dimensions. Using
\(\mathbb F_{16}\) for extraction, all 65,025 combinations
of one high map, one projection and one nonempty eight-bit
support gave matching field and binary results. All 32,640
odd answers identified a marked row, including 15,144 with
several active marks and 3,840 with a free high split. Omitting
the retained scalar lost odd parity in 6,720 cases. Duplicating
the first two low labels hides the corresponding pair completely.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_mask_audit.py
~~~

One low-priority M4 run took .07 CPU / .09 elapsed seconds,
peak RSS 17,235,968 bytes. No GPU, cloud or physical labels.
