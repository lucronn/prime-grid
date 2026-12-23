# Reusing Prime Grid divisor records across six archives

The archived calculations removed **5,733 more composites** from the
[134,733 previous survivors](grid_parallel_traces.md), leaving **129,000**.
Each elimination has a verified prime divisor. This saves 4.255% of the
remaining tests if the whole grid is tested. Every prime originally on
the grid stays in the surviving set.

[Survivor mask](grid_parallel_identities.bits) · [Native projection](grid_parallel_identities.cpp) · [Independent checks and replay](grid_parallel_identities.py)

| Reused information | All grid hits | Hits on entering survivors | New distinct exclusions | Left |
|---|---:|---:|---:|---:|
| Five affine archives | 8,141 | 1,055 | 1,050 | 133,683 |
| Two distinct norm roots | 8,266 | 1,084 | 1,083 | 132,600 |
| One distinct norm root | 28,784 | 3,644 | 3,600 | 129,000 |

Each stage counts repeated divisors of a label separately in the hits
columns. Across all stages 5,911 incidences on the original survivors
involved 5,847 distinct primes. The mask stores bit \(1024x+y\), low
bit first, one for unresolved. Its SHA-256 is
a30ff888f29533e215cba71cb8aa48808b56ecfd1f2e63b21d3c9c6fec28d511.

## What one pixel transfers

Take \(m=332192810,\ V=402653185,\ h=(1+6x)(V+6y)\),
\(n=1+2^m h,\ 0\le x,y<1024\).
The [norm archive](grid_record_normscan.md) records pixels q dividing
\(2^{332192841}-(1+2^{166096393}j)^2\). Thus at a reported prime
\[
   (j+z)^2=2^{55},\qquad z=2^{-166096393}\pmod q.
\]
Two records at the same pixel with \(j\ne j'\bmod q\) give
\(z=-(j+j')/2\bmod q\) by subtraction. The new grid requires
\(h=-2^{-24}z^2\bmod q\). For example, pixel **38,537,881** has
records −152,144,773 and −159,153,033. They give \(z=1497379\) and
the required multiplier residue 10,799,042. The entry at
\((x,y)=(94,254)\) has that residue, proving it composite.

There were 282,183 such paired pixels. For the 2,124,866 remaining
pixels with just one distinct j residue, the [existing tree](grid_record_normtree.h)
visits the archived primes in order and gives \(w^2=2\bmod q\).
Test both choices \(z=-j\pm 2^{27}w\). Direct modular powering checked
the 57,223 provisional hits and retained 28,784 distinct true hits.

For an earlier divisor of \(1+2^a b\) use
\(h=2^{a-m}b\bmod q\). For a divisor of \(2^a b-1\) reverse the sign.
The five original affine files cover the [earlier Proth pool](../aggregate-collision/result.json),
[paired Riesel and Proth bands](paired_band.md), and three later
[30-bit](proth_eta_band.md), [31-bit](proth_eta_band31.md) and
[34-bit](proth_eta_band34.md) intervals. The powers \(2^{a-m}\) use
58, two or three modular halvings. There were 3,212,147 records and
3,182,161 distinct primes. Every duplicate agreed.

## Projecting a curved grid through thin strips

Write \(C=(h_q-V)/6\bmod q\), where \(h_q\) is the supplied challenge
residue. The point condition becomes
\[
   Vx+d=C\bmod q,\qquad d=(1+6x)y,\quad 0\le d\le(1+6x)1023.
\]
Every archive prime exceeds the maximum d. A row walk increments the
residue by \(-V\) at each x. To skip most rows, choose an integer
\(1\le c<1024\) with a small signed remainder \(r=cV\bmod q\).
The Euclidean algorithm starts with \((q,0),(V\bmod q,1)\) and
updates remainders and their signed coefficients together. At each
step use the absolute coefficient c and adjust the remainder sign.
For the preceding unsigned remainder R and signed coefficient b the
determinant identity is \(rb-cR=-q\), since signs alternate. Minimize
the projection width among these choices.

The projected value \(t=rx+cd\) runs through
\[
  t=cC+kq,\qquad \min(0,1023r)\le t\le
  \max(1023c,1023r+6139\cdot1023c).
\]
For each k it suffices to consider \(x=-bk\bmod c\), because
\(rx=kq\bmod c\), \(rb=-q\bmod c\) and r is invertible modulo c
when \(c>1\). Check \(y=(t-rx)/(c(1+6x))\) for exact divisibility and
range. Conversely the quotient produces a correct point since c is
invertible modulo q. Each point determines its own strip uniquely for
a given challenge.

One low-priority CPU run took 0.4333 seconds to load, transform and
deduplicate the affine records, 0.6657 seconds to project them, and
6.7303 seconds for the ordinary row comparison. Recomputing all
3,182,161 affine residues directly took another 2.3085 seconds for
validation. Norm lookup, projection and confirmation together took
5.3181 seconds against 7.2083 for recalculating all norm offsets
and walking the rows. The two controls matched every incidence.
Python also checked primality and divisibility independently for
each of the 45,191 rows. Compilation, writing results and Python
validation are outside the native timings.

## How much can other tests help select a fresh prime?

In the **random-translation sieve model** below, even the first
unscreened divisor or complete survival status of each of the other
134,732 labels multiplies the chance of survival for an unqueried label
by **less than 1.076678**. This holds for every possible transcript,
including adaptive choices. This model concerns extra information
from other tests. The finite-grid exclusion counts above are direct
calculations.

For any finite set of primes \(q>B=2000000\), assign a common translation
\(T_q\) uniform modulo q and independent across primes. Label i is
struck when \(1+2^m(h_i+6T_q)=0\bmod q\). Equivalently choose a single
T uniformly over a full Chinese remainder period. Primes through B
can be held fixed by requiring \(T=0\) there. Use a fixed candidate
list such as the 134,733 indices as the domain of this experiment.
The actual large integers correspond to T zero, so the model itself
makes no unconditional claim about their prime content.

Each oracle call selects another label and reveals its first strike
in increasing order, or that it survived the entire set. Restrict
calls to the other labels. Given a transcript and fixed algorithm
randomness, a first strike forces one local equality and all earlier
inequalities. A survivor forces only inequalities. These restrictions
still separate over q. A coarser response such as survival alone
averages over the refined transcripts. The final target can depend
on the reports, provided the algorithm has yet to query it.

At a prime without any positive report, if none of the inequalities
excludes the target's forbidden residue, the target has at least its
original \(1/q\) risk. Improvement at q therefore requires either a
reported strike there or a collision \(q\mid h_i-h_j\). Each nonzero
difference has magnitude below \(B^2\), so at most one prime above B
can collide for each queried label. At most \(2\cdot134732=269464\)
primes can help. At these, grant full survival. The maximal ratio
is bounded by the product of \(q/(q-1)\) over the first 269,464 primes
above B, ending at 6,086,989. Summing the upper log bound \(1/(q-1)\)
with upward rounding gives 1.076678 as a strict upper bound on the ratio.
The replay checked conditional counts at every one of 209 transcripts
on all 17,017 translations modulo \(7\cdot11\cdot13\cdot17\).

### Larger polynomial archives

The same count works if other labels are arbitrary integer polynomials
\(G(T)\), with initial lists of several strikes allowed. For target
\(A T+C\), require the integer \(D=A^{\deg G}G(-C/A)\) to be nonzero.
At any q not dividing A, a target collision implies \(q\mid D\). Charge
the number of positive reports plus \(\lfloor\log_2|D|/20\rfloor\)
for each query. If the total charge is at most \(2^d\), grant full
survival through \(Y=2^{d+7}\). Beyond Y the extra log ratio is at most
\(1/128\). Using the [explicit Mertens bound](https://arxiv.org/pdf/1002.0442#page=11)
and the direct initial product gives the following ceilings.

| d | Ratio ceiling | Modeled chance in 14 final attempts |
|---:|---:|---:|
| 128 | 6.50 | <0.001022% |
| 4,096 | 197.55 | <0.03104% |
| 1,000,000 | 48,147.38 | <7.306% |

The final column **additionally assumes** that the local ratio bounds
the conditional uplift over the [rough prime estimate](grid_parallel_sanity.md)
of one in 8,910,156, including conditioning on past failed attempts.
It uses \(1-(1-p)^{14}\) with the boosted upper probability p.
Other information, including modular primality-test residues or
polynomials containing the target as a factor, requires separate
analysis. The measured transfers leave the cost of primality testing
the remaining candidates open.

## Replay

Run from this directory. The replay reads the six archives and the
previous mask, verifies their digests and checks the new mask if present.
Append --export to create the new mask if absent.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_identities.py
~~~
