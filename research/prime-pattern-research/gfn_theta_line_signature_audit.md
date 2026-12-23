# Independent character audit of bounded lift differences

## Protocol before computation · December 21, 2026

In the [two-digit congruence](gfn_theta_line_lift.md),
keep \(K=16259998\). Assume the common modulus contains
the full powers through K of all primes 5 through 4,096,
one extra copy of each odd test prime 5 through 401, and
the earlier sufficient binary precision. After removing
the shared powers from two nonzero differences, their
positive magnitudes have the form \(3^a r,3^b s\) with
r and s either one or a prime between 4,097 and K.
Try to separate all these r by their square characters
modulo the span of minus one and three.

* Independently sieve every integer through K. Construct
  the first 64 character bits in ascending odd prime
  order beginning at five by enumerating all squares
  in each field. Cross-check every table on every
  nonzero residue with Euler's criterion. Use five
  and seven as pivots to remove the two sign directions.
  Predict injectivity even before reaching 401.
* Sort exact words and find the **shortest passing initial
  prime list**, verifying a pair with a matching
  signature at the preceding cutoff by trial primality
  and direct powers. Treat any repeated full word as
  failure of the 64-test experiment. Require aliases
  if the list is shortened to 16. Check independently
  the variant where the modulo-eight equation fixes both
  signs and all odd characters remain available.
  Verify that the last matching pair really permits
  the corresponding sign product in the short list.
* Budget 1.5 CPU seconds, one low-priority local M4
  thread, below 70 MB runtime memory. No GPU, cloud,
  candidate labels, physical powers or giant moduli.

### Rectangular extension requested before its replay

After the two full signature checks, the primary
investigator supplied targets for independent replay.
When the first difference has magnitude at most L
and every prime through L except three is represented
to full precision, the first residual is always one.
Compare each other residual only to normalized one.
For \(L=4096,\ Y=16259998\) check the reported longest
agreement of 16 characters at 8,687,197. For
\(L=8192,\ Y=2^{26}\) check 19 at 54,291,163. Reject
if either witness or either upper bound fails. Use
an odd-only segmented sieve and stop each comparison
on the first nonsquare. These are deterministic checks
of known values. The larger rectangle requires extending
the powers in C through Y and the binary size inequality
with the new digit bounds.

## Why the finite character check suffices

Let \(C\mid J\), \(2^t\Vert C\), and take digits
\(0\le x\le X\le Y,\ 0\le y\le Y\). Suppose
\[
  2^t>8Y,\qquad
  2^{2t-2-\lfloor\log_2Y\rfloor}>2JY(Y+1)+2Y.
\]
Use \((X,Y,L)=(K,K,4096)\) for the square and
\((L,Y,L)\) for each rectangle. In all three cases
\(Y<(L+1)^2\). For primes \(5\le p\le L\), require
\(p^{\lfloor\log_p Y\rfloor}\mid C\), with one
additional copy of p for each character used.

In the [lift notation](gfn_theta_line_lift_audit.md),
two solutions have positive \(A=D+Jx,\ B=E+Jy\)
with \(AB\equiv1\bmod C^2\). Their differences u
and v satisfy \(uB+vA\equiv0\bmod C\). A zero
difference gives equality of both digits, so assume
both are nonzero. The unit conditions give
\(g=\gcd(|u|,C)=\gcd(|v|,C)\). Then
\[
 |u|/g=3^a r,\qquad |v|/g=3^b s,
\]
where r and s are one or primes greater than L.
Indeed, every prime power through Y at primes up
to L except three has been stripped, and even two
primes above L would exceed Y. In each rectangle
\(r=1\) since \(|u|\le L\).

Divide the difference congruence by g and multiply
by A. Writing \(u'=u/g,\ v'=v/g\) gives
\[
 u' + v'A^2\equiv0\bmod C/g,\qquad
 -u'v'\equiv(v'A)^2\bmod C/g.
\]
The modulus still contains eight and every queried
odd prime, where the square is a unit. Thus the
character bits of rs differ from all zeros by at
most a product of the characters of minus one and
three. Equivalently the character words of r and s
agree after quotienting out those two words. The
alternative normalization multiplies each r by the
unique \(\delta(r)\in\{1,3,-3,-1\}\) making
\(\delta(r)r=1\bmod8\). The four twists have distinct
odd residues modulo eight. Since
\(-u'v'=1\bmod8\), their product for r and s must
match the required sign and power of three up to
a rational square. Thus the normalized words of r
and s also agree.

Separation in the square, or separation from one
in each rectangle, forces \(r=s\). Modulo eight now
forces opposite signs and even \(a+b\). In particular
\(-uv=R^2\) for an integer \(R>0\). With
\(Z=uB-vA,\ m=\nu_2(g)\) we have
\[
 Z^2\equiv4R^2\bmod 2^{2t},\qquad
 \min\{\nu_2(Z-2R),\nu_2(Z+2R)\}\le m+2.
\]
One factor vanishes modulo \(2^{2t-m-2}\) and has
absolute value at most \(2JY(Y+1)+2Y\), so vanishes
over the integers. Yet
\(|Z|=|u|B+|v|A\ge2R\sqrt{AB}\), forcing \(A=B=1\).
Both original digits would be zero, incompatible with
opposite changes in a nonnegative box. This proves
uniqueness. At \(t=117000000,\ Y=2^{26}\) the binary
left side of the second bound is \(2^{233999972}\).
For \(J<2^{166096405}\) the right side is below
\(2^{166096460}\).

## Exhaustive results

The [checker](gfn_theta_line_signature_audit.cpp)
uses exact 64-bit character words at primes 5 through
317, with a nonsquare encoded by one. At five and
seven the pivot bits for minus one and three are
01 and 11. XOR with three to clear the first bit
when needed, then with minus one to clear the
second. The remaining word represents the quotient
without any hashing. The maximum common initial
length of two different sorted words is attained
on adjacent entries, since all keys with a given
prefix form a contiguous interval. Recovering the
two omitted bits from residues at five and seven
and undoing the corresponding XORs permits a second
sort after the modulo-eight normalization.

All **1,046,197** entries including one separated.
The shortest passing ascending prime prefixes were

* **40 through 181** for the odd-prime quotient.
  Through 179 the product \(3(2066081)(3264433)\)
  was a square at every tested odd prime.
* **38 through 173** with modulo-eight normalization.
  Through 167 the product \(-(9873817)(10182023)\)
  was a square at every tested odd prime and one
  modulo eight.

The first alias in each bullet also survives the
16-character negative control. The checker verifies
each witness by trial division and direct modular
exponentiation, including failure at the next prime.
These witnesses certify minimality among initial
prime lists for the stated character checks alone.
They need not come from actual pairs of lift digits.

For the rectangles a separate segmented sieve over
odd integers confirmed both prescribed longest
matches against one, each uniquely.

* Of **1,046,196** primes \(4096<r\le16259998\),
  \(-3(8687197)\) agrees through 61. The 17th
  character at **67** completes separation.
* Of **3,956,781** primes \(8192<r\le2^{26}\),
  \(3(54291163)\) agrees through 73. The 20th
  character at **79** completes separation.

These finite assertions exhaust the stated ranges.
There is no training or ranking and no holdout
extrapolation. The rectangular results independently
reproduce the [primary check](gfn_theta_line_signature.md).
They leave the cost of summing over the large
residue space open. Credit 0% for campaign savings,
including proof and independent replay.

## Local reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra gfn_theta_line_signature_audit.cpp -o /tmp/gfn-signature-audit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn-signature-audit
~~~

The final single-threaded M4 replay used .29 CPU /
.31 elapsed seconds with peak RSS 34,537,472 bytes.
Compilation used .24 CPU / .24 elapsed seconds and
peak RSS 87,064,576 bytes. The initial square-only
run used .16 CPU / .17 elapsed seconds and its build
.22 CPU / .22 elapsed seconds. Combined use was .91
CPU / .94 elapsed seconds. No GPU or cloud use.
