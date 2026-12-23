# A cubic trace certificate at the cube-root threshold

## Protocol · 2026-12-18

Use \(X=3^{209590328},\ a=69863443,\ D=3^a\), so \(D^3=3X\).
Consider \(X/2\le N<X\) with \(N=1\bmod D,\ N=5\bmod8,\ N=2\bmod7\).
Allow arbitrary unit classes at the other wheel primes. Test whether
the [seventh-root trace](quadratic_line_radius_strip_cubic_proof.md)
and one centered nonsquare certificate suffice. Require correctness
for both signs at every prime divisor and a deterministic replay.

* At \(a=1,\ldots,6\), take every \(1<N<D^3\) in these three
  classes. Compare a sum-of-traces ladder, a sign-reversed
  difference ladder and the earlier reverse-order implementation
  with exact trial primality. Use independent quadratic-ring
  powers through \(a=4\) and every 257th position thereafter.
* Seek counterexamples to the trace alone, to retaining only
  one sign, and to dropping a zero-quotient exception. Include
  both extremes of the centered interval, zero remainder,
  negative discriminants and extra powers of three. Reject the
  proposed criterion on any disagreement.
* Count full-width squares and products, extra linear operations,
  integer certificates and independent verification. Compare
  the two replay choices at general product costs of 1, 1.5 and
  2 modular squares. Keep all tests on one low-priority thread,
  with no production powers, GPU, cloud or fitting.

## Exact test

The following criterion covers \(a\ge1,\ D=3^a,\ 1<N<D^3\)
with the three indicated congruences. Write
\[
 K=\frac{N-1}{4D},\qquad K=Dc+t,\qquad -D/2<t<D/2 .
\]
The integer \(K\) is positive and odd. As \(D\) is odd there
is exactly one such representative and \(c\ge0\). With
\(x=(3N-13)/7\), use \(V_0=2,V_1=x,V_{i+1}=xV_i-V_{i-1}\)
modulo \(N\). Certify primality exactly when **both** checks pass.

1. \(V_{(N-1)/3}=-1\bmod N\).
2. Either \(c=0\), or \(\delta=t^2-c\) is negative or a nonsquare.

For the second check at positive \(\delta\), record a nonnegative
integer \(w\) with \(w^2<\delta<w^2+2w+1\). The verifier computes
one square for this strict gap. In particular when
\(0<c<2|t|-1\), the immediate witness is \(w=|t|-1\).

### Why one centered check covers both signs

The [seventh-root calculation](quadratic_line_radius_strip_cubic_proof.md)
uses \(N=2\bmod7\) and \(N=1\bmod3\). It gives the necessary
trace for every prime. On any trace pass, at each prime divisor
\(r\) the element \(\alpha=(-5+3\omega)/7\), with
\(\omega^2+\omega+1=0\), satisfies
\(\alpha^{(N-1)/3}\) of exact order three. Its order is
divisible by \(3^{a+v_3(K)}\), and divides \(r-1\) or \(r+1\)
according as \(r=1\) or \(2\bmod3\). The argument up to this
point does not use an upper bound on \(N\).

Put \(F=2D\). Oddness now gives \(r=\varepsilon\bmod F\)
for \(\varepsilon=1\) or \(-1\). If \(N\) is composite its
complement \(s=N/r>1\) has the same residue, since
\(N=1\bmod F\). Write \(r=Fu+\varepsilon,\ s=Fv+\varepsilon\)
with \(u,v\ge1\). Thus
\[
 2K=Fuv+\varepsilon(u+v),\qquad
 (F-1)(u+v)\le 2K+F,
\]
where the inequality uses \(uv\ge u+v-1\). Since
\(2K<F^2/8\) and \(F\ge6\), the sum \(u+v\) is strictly
less than \(F/2=D\). The sum is even. Centering therefore
forces \(t=\varepsilon(u+v)/2\) and \(c=uv>0\), giving
\(\delta=((u-v)/2)^2\). The composite fails check 2. This
reasoning uses only one prime divisor and permits multiplicity.

Conversely, if \(c>0\) and \(\delta=w^2\ge0\), then
\(|t|>w\) and
\[
 N=(2D(|t|+w)+\operatorname{sgn}t)
    (2D(|t|-w)+\operatorname{sgn}t).
\]
Both terms are greater than one, so this rejection never
discards a prime. With \(c=0\) the displayed argument would
lose strict positivity of \(|t|-w\). For example
\(a=2,\ N=37\) is prime with \(K=t=1,c=0\). If \(t=0\),
positivity of \(K\) forces \(c>0\) and \(\delta<0\).
A zero discriminant is excluded because
\(\delta\equiv t+c\equiv K\equiv1\bmod2\).

## Squaring ladders for the two paths

For a trace starting at \(x\), expansion in the quadratic
ring gives
\[
 (V_i+V_{i+1})^2=(x+2)(V_{2i+1}+2),\qquad
 (V_{i+1}-V_i)^2=(x-2)(V_{2i+1}-2).
\]
Use \(V_{2i}=V_i^2-2\) in each ladder. The ordinary input is
\(-13/7\bmod N\), so
\[
              V_{2i+1}=7(V_i+V_{i+1})^2-2 .
\]
On adjacent traces a binary step uses this odd trace and the
appropriate even trace. For an odd \(b\)-bit index, omit the
unused even trace on the final bit. Including initialization
of \(V_2\) the count is \(2b-2\) squares, also valid at index
one by returning \(V_1\). Apply this to \(K\), double twice,
then use \(V_{3i}=V_i(V_i^2-3)\) exactly \(a-1\) times.
The resulting index is \(4K3^{a-1}=(N-1)/3\).

For an independent binary replay take \(x'=(4N+13)/7\),
representing \(+13/7\bmod N\). The even final index removes
the input sign. Here the difference identity gives
\[
             V'_{2i+1}=2-7(V'_{i+1}-V'_i)^2 .
\]
Compute the odd index \((N-1)/12\) directly and then double
twice. This path requires no full-width general modular products.
The alternative [reverse-order replay](quadratic_line_radius_strip_cubic_proof.py)
performs the triplings first and uses ordinary products for the
mixed traces, since the initial trace has changed by then.

## Cost at the target height

The [replay](quadratic_line_radius_strip_third.py) bounds logs
by partial sums of the inverse hyperbolic tangent with a geometric
tail. It checks \(X/2>10^{99999999}\), and bit caps \(b=221461872\)
for \(K\) and \(f=332192807\) for \((N-1)/12\).

| Path | Modular squares | General modular products | Separate linear operations |
| --- | ---: | ---: | ---: |
| Sum ladder then triples | 512,787,186 | 69,863,442 | 955,710,928 |
| Reverse order | 291,325,316 | 291,325,313 | 512,787,187 |
| Difference, all binary | 664,385,614 | 0 | 1,328,771,226 |

The first row uses \(2b+a-1\) squares and \(a-1\) products,
the last uses \(2f\) squares. The last column counts each
addition, subtraction or modular scaling by seven once. Each
unfused millisecond per such operation adds respectively
11.062, 5.936 or 15.380 days per path, rounded up.

For initialization use exact small division by seven, a quotient
by \(4D\) and a centered division by \(D\). A verifier may check
the two division identities by multiplication and range checks.
The extra gap uses a square of at most 110,730,937 bits of input
and \(\delta<2^{221461873}\). For the witness the integer
Newton loop needs at most 29 divisions even at this height.
Start with \(u=2^{\lceil\operatorname{bits}(\delta)/2\rceil}\)
for positive \(\delta\), replacing it by
\(\lfloor(u+\lfloor\delta/u\rfloor)/2\rfloor\) while decreasing.
The relative excess over the root starts at most one and at
each step still above the root is at most half its previous
square. After 27 steps the absolute excess is below one since
\(2^{27}>110730938\). A further step from a strict upper
integer decreases it, and no step drops below the floor root.
One final division tests termination. The replay verifies
the gap using the supplied witness.

Use the [T4 projection](quadratic_line_radius_strip_cubic_proof.md)
of 6.6899224 ms per square and fused linear operations. Price
one sum path and the cheaper independent replay. Include
the [eleven-group schedule](quadratic_line_radius_strip_dense.md)
at 1 ms per 8,384,512 planned slots and a 75-day reserve for
generation, initialization, gap arithmetic, output, validation
and retries. The last two columns divide the same remaining
annual time by 23 replies or 2,059 interval visits.

| Product / square | Sum days | Reverse days | Difference days | Two paths, days | Seconds / reply | Seconds / interval |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 45.1144 | 45.1144 | 51.4432 | 90.2289 | 750,080 | 8,378 |
| 1.5 | 47.8192 | 56.3930 | 51.4432 | 99.2623 | 716,145 | 7,999 |
| 2 | 50.5239 | 67.6717 | 51.4432 | 101.9671 | 705,985 | 7,886 |

The count certifies a decoded label. Candidate density, false
marker probability on the new population, accelerator timings,
reserve adequacy and interval acquisition need their own estimates.

## Counterexamples and replay

All three trace paths and the centered test agreed with trial
primality on 10,676 small inputs, including 1,779 in the
analogous band \(D^3/6\le N<D^3/3\). There were 2,089 primes,
699 with \(3\mid K\), 13 prime zero-quotient cases, 19 zero
remainders, 288 negative gaps and 18 and 19 occurrences of
the two extreme centered remainders. The 174 independent
quadratic-ring checks passed. No composite in this first
census passed the trace alone.

To stress that last observation, plant composite labels
\((2Du+\varepsilon)(6Du+\varepsilon)\) for both signs,
\(2\le a\le18\) and positive odd \(u\le\lfloor\sqrt{D/12}\rfloor+1\).
Keep \(N<D^3,\ N=2\bmod7\). They have
\(t=2\varepsilon u,\ c=3u^2,\ \delta=u^2\).
Across 1,921 cases with 1,552 distinct labels, **23 cases
passed the trace alone**, 15 negative and eight positive,
covering 18 distinct labels. Direct ring powering and the
reverse-order trace confirmed each such pass. Every one
escaped a check using only the opposite sign. The centered
check rejected all. The two trace-only passes in the target
band were

* \(a=14,\ N=26211588256529074261\) with positive remainder,
* \(a=16,\ N=16331385895889420928133\) with negative remainder.

These are constructed tests of the certificate without any
prime-density inference or extra wheel filters.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_third.py
~~~

The small census, planted search and combined replay used
.22, .05 and .29 M4 CPU seconds and .23, .07 and .30 wall
seconds, respectively. Totals were .56 CPU and .60 summed
wall seconds with 18,432,000 bytes peak RSS per process.
