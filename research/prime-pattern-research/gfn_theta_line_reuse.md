# Sharing a reduced lattice row across different residues

## Protocol before tests · December 21, 2026

The [dyadic split](gfn_theta_line_dyadic.md) still
needs one reduced basis per band and residue if used
literally. For \(J=CV,\ C=2^j,\ V\) odd, split d into
its residues modulo C and V. Test the following
predictions before pricing the shared calculation.

* Each band admits exactly \(2^{j-3}\) distinct slopes
  and every slope serves \(4\varphi(V)\) groups.
  A low inverse computed once, plus the two odd residues
  and a constant modular correction, should give the
  affine intercept without computing an inverse at
  the product modulus. Check the effect of omitting
  the carry or treating either odd residue as zero.
* Over one low coordinate, derive a formula for all
  induced intercepts as a projection of the inverse
  permutation modulo V. Test whether an exact end
  count can replace the clipped lattice calculation
  by using only the two uniform marginals. Compare
  a reversed pairing and all small endpoint cuts,
  even when the two individual marginal lists match.
* Check every unit of three small fixed splits,
  including a composite V and a higher transfer shift.
  Compare the original short rows with the results
  of the shared bases on each group. Charge per-group
  projection, storage, endpoint work and the unresolved
  odd-coordinate sum. Budget .6 CPU seconds, no GPU,
  cloud or production labels.

## Separating the two coordinates

Put \(J=CV,\ C=2^j,\ j\ge3\) as in the [binary
bands](gfn_theta_line_dyadic.md). Use the two unit
coordinates \(D\bmod C,\ r\bmod V\) of d. Put
\(E=D^{-1}\bmod C,\ s=r^{-1}\bmod V\), with
canonical representatives. Reconstruct d and its
inverse e modulo J by
\[
 z=(r-D)C^{-1}\bmod V,\quad
 u=(s-E)C^{-1}\bmod V,\quad
 d=D+Cz,\quad e=E+Cu .
\]
For the central branch \(A=d+Jx,\ B=e+Jy\).
Modulo JC, solving \(AB=1\) is equivalent to
\(y=ax+b\bmod C\) with
\[
 a=-E^2\bmod C,\qquad
 b=V^{-1}(-E\gamma+az-u)\bmod C,\qquad
 \gamma=(DE-1)/C.
\]
Indeed \((de-1)/C=\gamma+Ez+Du+Czu\) is divisible
by V. Divide by V modulo C and multiply by \(-E\)
to obtain b. In particular \(d^{-1}\bmod JC=e+Jb\).
The carry \(\gamma\) and both high digits are needed.

The square map on the odd units modulo \(2^j\) has
kernel of size four. The two factors of \(E^2-1\)
are consecutive even integers, the smaller valuation
is one and the other at least \(j-1\) for a kernel
element. Conversely both lifts of each of the two
signs modulo \(2^{j-1}\) work. Inversion permutes the
units, so the number of distinct a is exactly
\(2^{j-3}\). Each a serves four D values and every
one of the \(\varphi(V)\) choices of r. The grouped
[implementation](gfn_theta_line_rays.py) separates
basis reduction from clipping to an individual
translate. For a band starting at w, use
\(b+a(w-1)\bmod C\) before clipping.

For the 1,562-band choice \(h=127096404,\ j=78025000\),
there are \(2^{78024997}\) slope classes per band.
Here \(V>2^{49071404}\); even the [full wheel product](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
gives \(\varphi(V)/V>.031\). Thus each reduced basis
serves more than \(2^{49071400}\) residue groups.
This ratio counts saved repetitions of the reduction
only. One can stream a basis at a time by grouping
the four odd residues related by sign and addition
of \(C/2\), then iterating r. A materialized V
permutation alone would require exponentially many
entries. Streaming instead charges recomputation
or a separate enumeration of the inverse pairs on V.
The unbalanced branch still needs its full partner
test. Even with free modular inverses there remain
\(2^{j-1}\varphi(V)\) translations per band.

### Which part of the permutation matters?

At a fixed D and box the unknown count is a sum
over paired \((z,u)\) from the two odd coordinates.
For a prefix of x the summand is the number of
clipped points in that prefix, or its parity, at
the specified b. Reversing the list of s while r
runs through increasing units leaves both marginal
lists unchanged. Already at \(C=256,\ V=7,\ D=3\),
width three, height 16, the actual first two x
positions have one point over the six units.
The reversed pairing has zero. Thus separate
uniform lists cannot be substituted for their
joint relation on each box. This witnesses an
error before applying the higher binary and
physical endpoint tests.

## Results

The [checker](gfn_theta_line_reuse.py) verified
the complete high inverse and each clipped row
against independent literal inversions.

| C | V | Bases | Groups | Points | Changed prefix parities with reversed pairing |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 7 | 32 | 768 | 165 | 173 / 384 |
| 512 | 35 | 64 | 6,144 | 978 | 502 / 1,024 |
| 1,024 | 11 | 128 | 5,120 | 1,034 | 1,595 / 3,584 |

Removing the carry changed 3,776 rows. Removing
z or u changed 3,582 and 3,618. These are counts
of different sets of clipped positions. The last
board was held for transfer. Every basis had exactly
the predicted multiplicity. The [odd-prime checks](gfn_theta_line_rays.md#odds-costs-and-controls),
[binary checks](gfn_theta_line_dyadic.md#controls-and-falsification)
and [independent binary audit](gfn_theta_line_dyadic_audit.md)
passed after separating reduction and clipping.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_reuse.py
~~~

The direct checks used .10 M4 CPU / .12 elapsed
seconds, peak 18,759,680 bytes. The three replays
used .47 CPU / .51 elapsed seconds together, peak
20,987,904 bytes. No target labels, GPU or cloud.
All final construction, proof, recovery and replay
costs are those of the [binary designs](gfn_theta_line_dyadic.md#physical-support-and-annual-prices).
No credit at matched campaign odds. The next test
is to sum the translated rows over the **joint**
permutation by pairing r and its inverse, while
retaining the orientation, band endpoints and
higher binary checks.

## Follow-up protocol after the marginal comparison

The marginal control failed on 2,270 of 4,992 prefixes.
Test whether the pair of odd residues r and its inverse s
nevertheless gives an identical translate, allowing
cancellation before clipping. Swapping r,s changes
the two high digits by opposite amounts modulo V.
Predict that matching translates forces
\(D^2=1\bmod 2^{j-\lfloor\log_2 V\rfloor}\) for
every distinct pair related by this swap. Try to
extend this to a bound on the number of *all*
collisions at each fixed D, summed over D. Require a
fraction below \(2^{-28000000}\) on the 1,562-band
design. Check the exact collision histogram on the
three boards and two additional shifts with \(C>4V\).
Look for equality near the dyadic cutoff and for a
failure on retaining too few intercept bits. Test
distinct initial positions before inferring anything
about aggregate parity. Keep the remaining CPU cost
of the new checks under .5 local seconds.

## A bound on every possible matching translate

Let \(\ell=\lfloor\log_2 V\rfloor\), with \(j-\ell\ge3\).
For fixed D two distinct odd units give the same b
exactly when
\[
                        a\Delta z=\Delta u\bmod C.
\]
For the swap \(r\leftrightarrow r^{-1}\) the two
differences satisfy
\(\Delta z+\Delta u=qV,\ q\in\{-1,0,1\}\),
since the two input differences have opposite signs
modulo V. The left side is even because a is odd,
so \(q=0\). Therefore \((a+1)\Delta z=0\bmod C\),
forcing \(D^2=1\bmod2^{j-\ell}\) since
\(0<|\Delta z|<V\). This confines such swaps to
four low classes, a fraction \(2^{3+\ell-j}\) of
the odd D. The fixed points of the inverse map
are single entries, so cannot furnish distinct pairs.

For arbitrary distinct \(r_1,r_2\), vary D. The
residues of \(\Delta z,\Delta u\) **modulo V** are
fixed. Each has just two possible integer
representatives of magnitude below V. For one choice
of both representatives the condition reads
\[
              \Delta z+D^2\Delta u=0\bmod C .
\]
The two valuations must agree. Write m for the
valuation of \(\Delta z\). Dividing by \(2^m\)
leaves a square equation on the odd units modulo
\(2^{j-m}\). It has at most four roots there and
at most \(4\cdot2^m\) choices of D.

Fixing \(r_1\), the canonical nonzero residues of
\(\Delta z\) run through distinct members of
\(1,\ldots,V-1\) as \(r_2\) varies. Include both
representatives for each, and at most two choices
of \(\Delta u\). Across all odd D, the number of
ordered collisions at the same D is bounded by
\[
  16\varphi(V)\sum_{i=1}^{V-1}2^{\nu_2(i)}
  \ \le\ 16\varphi(V)(V-1)(1+\ell/2).
\]
The sum estimate follows by writing the weight as
one plus \(2^{k-1}\) for every \(2^k\) dividing i.
Dividing by \(C\varphi(V)/2\) bounds the fraction
of records having *any* duplicate at their own D.
In the 1,562-band case \(j=78025000,\ell=49071404\)
and \(16(2+\ell)<2^{30}\). Thus this fraction is
below **\(2^{-28953565}\)**. For a distinct inverse
swap the bound on the eligible fraction of D is
\(2^{-28953593}\). The argument sums over D.
It does not give a uniform bound at a chosen D.

Distinct b at one fixed slope gives disjoint sets
of positions \((x,y)\). This rules out substantial
savings by exact deduplication of translates within
each D. Empty translates, equality of clipped
parities, comparisons across D, all later filters
and implicit summation remain separate questions.

The [full inverse check](gfn_theta_line_translate.py)
used \(C,V\) equal to \(256,7\), \(512,35\),
\(1024,11\), \(4096,65\) and \(8192,35\). The 208,640
records had 1,792 ordered collisions and 828 excess
copies. There were 340 unordered matching swaps.
Comparing four bits of b admitted 40,400 additional
false swaps. At \(C=256,\ V=7,\ D=225,\ r=2,\ s=4\)
a true match attains the valuation boundary, since
\(D^2=1\bmod64\) but the equality fails modulo 128.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_translate.py
~~~

M4 .11 CPU / .13 elapsed seconds, peak 16,580,608
bytes. The next calculation should use the exact
weight of *nonempty* clipped segments, rather than
assuming an equal-translate saving extends to that
population.
