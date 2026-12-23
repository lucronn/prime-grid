# Removing early strikes from the shift-44 rectangle aggregate

## Protocol · December 21, 2026

Use all 2,766 by 2,766 distinct products in the
[original rectangle](gfn_rectangle.md#census-and-proof).
Before inspecting any square hits, predict none at the 44
progression primes below \(2^{32}\). Check that a single
axis join modulo \(q^2\), grouped by residue modulo q,
reproduces the archived 1,050,846 divisor hits and the
entire multiplicity histogram. Keep every repeated key
and check every matched pair by direct multiplication of
the two positive modular powers. Reject automatic omission
of all 32-bit strikes if the census differs or any square
appears. Check the negative Pell obstruction on the actual
height \(44\cdot2^{21}\).

For controls take \(x,y=1,\ldots,16\), using
\((q,a)=(17,2),(41,2),(97,3),(193,4)\) with
\(N=(2^{44}xy)^{2^a}+1\). Reserve the last column as a
transfer check. Require exact agreement against direct
powers for all pairs at both depths, a nonzero square
count and a discrepancy if one equal key is retained
per residue class. In the physical panel check the
first 128-by-128 hit count. Use at most one M4 CPU
second, no orbit scans or physical prime tests.

## Exact first and second powers

With \(L=2^{22}\), take each prime x in [409237,444557]
and every y coprime to six in [96509,104803]. The factor x
is the unique largest prime of xy and occurs once, so all
7,650,756 rows are distinct and primitive. Every prime q
dividing \(N=(2^{44}xy)^L+1\) is \(1+2Lk\) by the order
of the base. Trial division leaves 44 primes at \(1\le k<512\).

The [join](gfn_theta_rectangle_square.cpp) computes
\(a_x=(2^{44}x)^L,\ b_y=y^L\bmod q^2\). All axis entries
are units. Recover the negative inverses of the right
powers by prefix products and one inverse of the total
using exponent \(q^2-q-1\). Sort both lists by residue
modulo q and take **all** matches. Then
\[
 q\mid N\iff a_x=-1/b_y\bmod q,\qquad
 q^2\mid N\iff a_x=-1/b_y\bmod q^2 .
\]
Every match was checked by multiplying the unreversed
powers modulo \(q^2\), using 128-bit intermediate products.

There were **1,050,846 hits at q and zero at its square**.
The small physical subrectangle reproduced 2,251 hits.
Rows with 0 through 4 prime hits numbered 6,664,809,
923,607, 59,855, 2,411 and 74, matching the original census.
Keeping only one right key per residue would miss 931,229
hits. On 1,024 small controls direct powering matched all
128 hits, including five square hits. The lossy version
missed 71. This is an exhaustive square check at the
specified depth.

## Consequence for the ordinary parity

Set \(X=(2^{44}xy)^{L/2}\). Since x and y are odd,
\(\nu_2(X)=44\cdot2^{21}=92274688\). Suppose a row
with an early strike q has positive ordinary parity
\(O=\tau(N)/2\bmod2=1\). The strike has multiplicity one
by this census. All other prime exponents would be even,
so \(N=qY^2\). By the [negative Pell argument](gfn_theta_raw_tail.md#prime-core-and-pell-depth),
the fundamental unit \(\epsilon=A+B\sqrt q\) would satisfy
\[
  92274688=\nu_2(A)<\log_2\epsilon
          < 2^{15}(32+2/\log 2)<1179648 .
\]
Independently, the [44 continued fractions](gfn_theta_raw_tail.md#independent-check)
already give \(\nu_2(A)\le7\) on these same moduli.
Thus **all 985,947 first-strike rows have O zero**.
A linear combination of ordinary parities over any part
of the full rectangle equals the same weighted combination
on its 32-bit survivors. This identity uses no square-tail
assumption on first-strike rows. Further risk estimates on
survivors and the cost of an aggregate evaluator require
separate arguments. No proof or replay saving is credited.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O2 -std=c++17 -Wall -Wextra gfn_theta_rectangle_square.cpp -o /tmp/gfn_theta_rectangle_square
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn_theta_rectangle_square
~~~

One low-priority M4 thread used .22 CPU and .25 wall seconds
for compilation and execution, peak 55,869,440 bytes in the
compiler. The executable used .11 CPU and .12 wall seconds,
peak 9,338,880 bytes. No GPU or cloud use.
