# Sharing one Proth power with changing groups

## Protocol · 2026-12-16

Before small controls, fix \(h=166096402, m=2h, J=2^{27}\), and
\(u=30j+3,\ y=2^h u,\ N_j=1+3y^2=1+k2^m\), \(0\le j<J\).
Try one shared power \(x_t=5^{2^t}\) through \(t=m-1\), then the
small exponent k. The potential gain is millions of tests per power.
Test exact storage of each state as any partition of the active indices
into groups, each with one common integer or rational residue. Permit
different partitions at every step. Reject modes whose write traffic
alone exceeds one T4-year at 320 GB/s, allowing free preparation,
reductions, reads, terminal powers and verification.

Check the congruence and the proposed absence of trivial states for
every j below 256 at h = 2, 6, 10, 14. Use trial division where
convenient and an independent deterministic strong test below 2^64.
Check the Proth equivalence only where the Proth size condition holds.
Test the bound on overlapping moduli on these entire blocks. Compute
the count after sieving through 97 at target size by finite CRT, compare
the small counts to direct sieving, and model supply with Bateman–Horn
and independent trials. The first binary study's ranges stay reserved.
This is an arithmetic test of a representation, with no trained model.

## Why the common chain could work

The [earlier batch calculation](../eff-prime-search/README.md#one-exact-test-for-8697880-candidates)
uses a common multiple of all odd multipliers before the squarings.
Here the odd powers move to the end. Once the common residue is available,
each terminal exponent k has at most 66 bits. Since \(h=2\bmod4\),
\(y=2\bmod5\) and \(N=3\bmod5\). Quadratic reciprocity gives
\((5/N)=-1\). All target k are odd and less than \(2^m\), so

\[
 N_j\text{ prime}\iff x_{m-1}^{k}=-1\pmod {N_j}.
\]

Necessity follows from Euler's criterion. For sufficiency any prime
factor would have multiplicative order of 5 divisible by \(2^m\), hence
would exceed \(\sqrt{N_j}\). A prime test therefore doubles as a proof.
The proposed test uses the same starting value 5 on every input, with no
requirement that k be smooth. Its cost depends on how the common chain
is represented and read out.

## Why the power never becomes a unit of the number ring

Use the Eisenstein integers \(\mathcal O=\mathbf Z[\omega]\) with
\(\omega=(-1+\sqrt{-3})/2\). Write \(\pi=1+y\sqrt{-3}\), of norm N.
The quotient by \((\pi)\) is \(\mathbf Z/N\mathbf Z\), since
\(\sqrt{-3}=3y\) in the quotient, 2 is invertible, and its order is N.
For all t the residue \(x_t\) differs from zero and from each of the six
global units modulo \(\pi\). This conclusion holds for **composites** too.

Indeed 5 is inert, and \(3\mid y\) ensures that \(-\pi\) and 5 are
primary (both 2 modulo 3). The cubic reciprocity theorem in \(\mathcal O\)
gives

\[
 (5/\pi)_3=(-\pi/5)_3=(1+2\sqrt{-3})^8
    = 2+2\sqrt{-3}\ne 1\pmod 5 .
\]

Here the exponent is \((25-1)/3\). Raising this nontrivial cubic symbol
to a power of 2 keeps it nontrivial. In contrast,
\((\omega/\pi)_3=\omega^{(N-1)/3}=1\) since \(N=1\bmod9\).
For a composite denominator this formula follows by multiplying the
local symbols, as the norms of the prime factors are 1 modulo 3 and
\((ab-1)/3=(a-1)/3+(b-1)/3\bmod3\) for such a,b. Also \(-1\)
is a cube. The result concerns global units, allowing unrelated local
sixth roots to have other symbols. See Ireland and Rosen, *A Classical
Introduction to Modern Number Theory*, chapter 9, for cubic reciprocity.

## Overlap between moduli

For any partition of any subset of indices into disjoint sets S,

\[
 \sum_S \log_2\operatorname{lcm}_{j\in S}N_j\ge
    m\sum_S|S|-\Delta,\qquad \Delta=261724569600.
\]

It suffices to bound the full product's loss relative to its lcm.
If \(p^e\) divides two different values, \(p\notin\{2,3,5\}\) and
\(p^e\mid(i-j)(5(i+j)+1)\). The prime cannot divide both factors,
as it would then divide \(10i+1\) and \(N_i\). Thus \(p^e<10J\).
There are at most two roots modulo each such prime power since
the roots are simple. At most \(2(J/p^e+1)\) indices can contribute
to the loss at that power. In \(2^b\le p^e<2^{b+1}\) use at most
\(2^b\) distinct integers and charge \(b+1\) bits per occurrence.
Summing \(2(J+2^b)(b+1)\) for b = 1…30 gives the stated bound.
This holds even before sieving.

## Lower bound with changing groups

Consider B candidates carried through all m states. At time t one
group g shares a reduced fraction \(a_g/b_g\) representing \(x_t\) modulo
each member, with denominator invertible there. Allow arbitrary
partitions at each time, with at most r outgoing and r incoming
nonempty intersections per group. Fixed partitions have r = 1.
Charge the literal binary magnitudes of coefficients written once per
group per state. For ordinary rationals put \(H_g=\log_2\max(|a_g|,|b_g|)\),
s = 1. For Eisenstein fractions use \(H_g=\log_2\max(\mathrm{Norm}(a_g),
\mathrm{Norm}(b_g))\), s = 2. The Eisenstein ring is Euclidean, so
reduction is available. In either case \(H_g\ge1\) by the unit argument.
Storage is at least \(H_g/s\) bits, even if the original pair was
unreduced. For \(a=c+d\omega\), the sum of the literal bit lengths
of c,d is at least \(\log_2(|c|+|d|)\) when a is nonzero.

For an edge \(g\to f\), let \(D=a_g^2 b_f-a_f b_g^2\).
If \(D=0\), unique factorization gives \(H_f=2H_g\). Otherwise
the lcm of the moduli in the intersection divides \(|D|\) in the
rational case or \(\mathrm{Norm}(D)\) in the Eisenstein case.
Its bit logarithm is at most \(2H_g+H_f+s\) by the triangle inequality.

Take any window of w transitions. Charge each candidate once to its
first nonzero D. Over these disjoint sets the previous lcm bound applies.
The height charge is at most \(3r\sum H_g\) over the window. If any
candidate took only exact edges, some final height is at least \(2^w\).
Thus the number of such candidates is at most \(B\sum H_g/2^w\).
Combining these bounds gives

\[
 \sum H_g\ge\frac{(m-s)B-\Delta}{3r+mB/2^w}.
\]

Use \(\lfloor m/(w+1)\rfloor\) disjoint windows and optimize over
1 ≤ w ≤ 100. The [earlier cyclotomic height argument](<../experiments/short-transform-332268407/race/common-power/witness-height/proof.md>)
treated fixed batches. This bound permits adaptive regrouping, varying
width and noncoprime inputs. It charges writes to the specified memory
tier. A compressed expression, fused steps without such writes, early
exclusion by other evidence, and unbounded regrouping require separate
cost models. The bound applies to any subset that reaches all m states.

**Polynomial alternative.** In one group suppose each state uses
\(U(u)/V(u)\) of degree at most d, integer coefficients of magnitude
below \(2^{64}\), and invertible denominators. Put \(T=-2^h\sqrt{-3}\).
Then \(u=1/T\bmod\pi\). The cleared pair \(T^dU(1/T),T^dV(1/T)\)
has height at most \(130+(m+2)d\) by a geometric series. One nonzero
edge therefore requires \(3(130+(m+2)d)+2\ge mB-\Delta\).
If all edges were exact, the final height would be at least \(2^{m-1}\),
an even stronger requirement. At the optimistic median this gives
**d ≥ 6,288,368**. This is a degree bound only. Sparse formulas of
higher degree could still have short descriptions.

## Supply, measured checks and decision

Run **python3 -B shared.py**. The [recorded run](shared.json) on an
Apple M4 used Python 3.14.6, 0.95 s wall, 0.26 s CPU and 19.7 MiB peak
RSS including an independent target bitmap. Trial division at h = 2
agreed with the first twelve strong bases (deterministic throughout the
control range, see [Sorenson and Webster](https://arxiv.org/abs/1509.00864)).
All 16,384 small states avoided zero and the six units. Both power
implementations agreed on all 278 Proth-eligible inputs, including
28 primes. No prime was missed. These small checks test the identities.

The target has 100,000,000–100,000,019 digits. CRT inclusion-exclusion
and a block bitmap both counted **53,352,670** survivors through 97
out of 134,217,728. For the raw Bateman–Horn constant, 2, 3 and 5 have
zero roots. Other primes have \(1+\chi_{-3}(p)\) roots. Remove the
conditionally convergent product via \(L(1,\chi_{-3})=\pi/(3\sqrt3)\),
where \(\pi\) here denotes the circle constant. This L-value follows by
integrating \(1/(1+x+x^2)\) from 0 to 1. The constant becomes

\[
 \frac{15/4}{(1+1/2)(1+1/5)L(1,\chi_{-3})}
 \prod_{p>5}\frac{1-\chi_{-3}(p)/(p-1)}{1-\chi_{-3}(p)/p}.
\]

The log-tail after 10,000 is bounded by
\(\sum_{n>10000}2/(n-1)^2\le2/9999\), giving approximately 3.3615–3.3629.
Divide by \(\log N\) and by the observed survival fraction. With equal
conditional odds and independence this gives 18,865,889–18,873,442
tests for 50% and a full-pool chance near 85.9%. The range measures
truncation and size sensitivity only. Bateman–Horn for this finite
pool with an enormous coefficient, equal odds and independence remain
unverified. At 26.11 days per Proth test including its proof plus one
replay the optimistic estimate is 1,348,634 T4-years before other costs.
This is a parity scenario without measured Proth throughput here.

At B = 18,865,889, the write floor at 320 GB/s is **146.44 years**
for fixed rational groups and **73.22 years** for fixed Eisenstein
groups, rounded down. Even with up to 64-way splits and merges per
step the floors are 2.55 and 1.27 years. Retire these literal formats.
There is no demonstrated gain in prime yield or discovery time.
The next test is to allow fused chains: for a gap g replace D by the
cross-product of the \(2^g\)-th power and the next fraction. Compare
the falling write bound against the minimum live arithmetic needed
to carry those g steps without storing the intermediate residues.
