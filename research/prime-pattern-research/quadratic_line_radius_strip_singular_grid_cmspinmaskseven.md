# One unrestricted square and a single exclusion at seven

## Protocol · 2026-12-19

On the [two-coordinate family](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
try reducing the error-control mask to **one prime**.
Keep selection at five, discard \(7\mid N\) and keep every
other position for the ordered four-factor parity.
Keep the physical TF40 sieve on the reached terminal bin.
Reduce \(W\) to 42,000,000 and replace the factorial by
the product of odd primes through \(B=2^{17}\). Bound
all remaining extra marks over all five starts by .00098.
Keep the 5% adverse genuine prime moments as explicit
assumptions on the new populations. Test \(\delta=672\)
and 1024, including the earlier inflation for large
wheel collisions. Charge .002 for acquisition, one
hour setup, the new two-coordinate terminal sieve,
proof and replay and 75 reserve days.

Use the whole-label criterion \(N=P^a b^4\).
Separate \(p^4\mid N\) for \(p>B\), intermediate
divisors of smooth \(b>B\), small cores at \(1<b\le B\),
and the upper sieve for the remaining \(P^a\).
For the last case average the lost prime factors of the
second coordinate over its uniform parameter. Check
the estimate with rational bounds, including endpoint
effects. Compare to dropping the seven exclusion in the
same bound. On toy two-coordinate boxes test all local
root counts, including inert and common primes and the
slope of the residual at a dividing prime. Test an
invalid selector and the fixed-second-coordinate sieve
as controls. Reject an identity if any comparison fails.
Do not enumerate production primes or build target powers.

## Removing the larger mask

Use \(N_i=2y^2-x_i^2\) as in the
[two-coordinate proof](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md),
with \(W=42000000,\ d=K-W,\ M=W-75,\ U=M-2B=41737781\).
Replace the factorial by \(C=\prod_{3\le p\le B}p\).
The primes in each interval \((2^{j-1},2^j]\)
divide its central binomial coefficient. Multiplying the
bounds \(2^{2^j}\) gives \(C<2^{2B}\).
Hence \(Cu<2^M\). The end conditions, disjointness,
selection, sparse proof, proper-power exclusion and
complete-wheel transfer are unchanged. \(Y=2^{W+1}-Cu\)
may be even. At odd primes through \(B\), it is a unit.
Every parity question uses only the five selector and
\(7\nmid N_i\). The terminal bin still pays for TF40.

By the [ordered-product rule](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
a false mark requires \(N=P^a b^4,\ P\) prime, \(P\nmid b\),
\(a\) odd, \(\lfloor a/4\rfloor\) even and \(b>1\).
For the upper bound we may drop the last exponent test.
There are four sources of error.

1. Some prime \(p>B\) divides \(b\). The earlier five
   lattices apply with \(4(U-128)>2M+14\) and
   \(\lceil H/4\rceil-M-U=-492382\).
   The total across all slots is below \(6.33\cdot10^{-8}\).
2. All prime factors of \(b>B\) are at most \(B\).
   Multiply them in succession to first cross \(B\),
   obtaining \(B<c\le B^2\) with \(c^4\mid N\).
   Every factor is active, meaning \(p=\pm1\bmod8\).
   Conditional on any \(u\), there are \(a(c)=2^{\omega(c)}\)
   roots in \(v\) modulo \(c^4\). Set \(a=0\) off active
   support. Partial summation using
   \(\sum_{c\le X}a(c)\le X\) from the
   [root estimate](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
   gives at most \(4/(3B^3)+B^2 2^{-M}\) per slot.
3. For \(1<b\le B,\ P<2^{M-128}\), condition on \(u\).
   At a lag there are at most \(BH2^{M-128}\) possible
   values. Each determines at most one signed position
   and \(v\), so charge \(BH2^{-128}\) per group.
4. Otherwise \(1<b\le B\) and \(P^a\) avoids every prime
   up to \(2^J,\ J=\lfloor M/2\rfloor-512=20999450\).
   In each root progression modulo \(b^4\), at \(p\mid b\)
   the quotient has one simple root since the derivative
   of \(N\) in \(v\) is a unit there. Other active primes
   give two roots, or one when dividing \(Y\).

In the last case the [odd ideal sieve](quadratic_line_radius_strip_singular_grid_cmdebris.md)
therefore gives denominator at least \(I/(1.463 C_Y)\),
where
\[
 I=.6232\cdot.6931(J-20)/2=4535246.0571228,\qquad
 C_Y=\prod_{p\mid Y,\ p>B}\frac p{p-1}.
\]
Indeed \(17\cdot23\cdot31\cdot41>B\), so at most three
distinct active primes other than seven divide \(b\).
The product of \(4/\pi\) with the three largest possible
loss factors is below 1.463. At the additional active
primes of \(Y\) remove one split ideal factor each.
The classes and endpoints cost less than \(2^{-920}\)
per slot since \(2J-M+46+2\cdot26+1\le-920\).

Write \(S=\sum_{p\mid Y,\ p>B}1/(p-1)\).
There are at most \(h=\lfloor(W+1)/17\rfloor\)
distinct such primes. Bounding by consecutive integers
gives \(S\le1/B+\log(1+h/B)<3\).
For each prime \(p>B\), \(C\) is invertible, so
\[
 \mathbb E S\le\sum_{n>B}\frac{1}{n(n-1)}
        +2^{-U}\sum_{B<n\le2^{W+1}}\frac1{n-1}
        \le1/B+(W+2)2^{-U}.
\]
The convex chord gives \(C_Y\le e^S\le1+7S\)
since \(e^3<22\). Thus \(\mathbb E C_Y<1.000054\).
All errors are averaged over the original draws.

For the remaining mass use the full Euler product
over active primes at least 17. Put
\(t=\sum 2/(p^4-1)\) there. Sum through 1024, then use
\(2/(3\cdot1024^3(1-1025^{-4}))\) for the tail by
integration. Then
\[
 \sum_{\substack{1<b\le B\\7\nmid b}}\frac{a(b)}{b^4}
 \le e^t-1\le t/(1-t)<.0000347.
\]
Multiply by \(1.463\cdot1.000054/I\) and charge the
endpoints. Over all 85,415,635 selected slots this
part is below .000956168. All four charges together
are below **.000957**. With seven included, even the
single term \(2/(7^4 I)\) in this upper-bound method
would cost .015688 across the slots. This comparison
concerns the bound only.

### Price and checks

The two long inputs to TF40 are \(27+90v\) and \(Cu\),
at most \(M+7\) and \(M\) bits. Both fit six chunks of
seven million bits. Add \(2^{W+1}\) and the bin shifts
by modular powers of two at recombination. The assumed
two microseconds per chunk, one per input recombination
and two for both shifted roots include these operations.
At 28 microseconds per active prime this gives **10.22745
M4-days**. With the original height-adjusted rates,
proof and independent replay take 97.32434–123.56661
T4-days. Allow an hour for starts, masking and decoding,
75 reserve days, .002 acquisition loss and .000957
for marks. On the [24-answer plan](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
with the earlier 1.0023 wheel factor, the conditional
floors at 672 and 1024 are **.50003547 and .50207426**.
Each answer may use **6.50684–7.60027 T4-days**.
Using seven chunks per input instead gives
6.44656–7.53998 days. Neither the required evaluator
nor the adverse prime moments on these starts are verified.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinmaskseven.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinmaskseven.py)
checked 110 local root counts, 330 cases with common
factors, 148 residual permutations and 5,440 toy labels.
It retained 2,330 after both filters. Always assuming
a unit second coordinate failed eight times. Omitting
the seven mask added 950 positions and the wrong five
selector changed 4,320. Independent paper review
checked the charges, wheel and alternate seven-chunk
price. Timed .06 M4 CPU seconds, .08 wall, peak
20,250,624 bytes.
