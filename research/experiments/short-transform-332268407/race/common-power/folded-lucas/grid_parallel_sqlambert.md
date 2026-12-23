# Two coefficients for the entire prime mask

The 6,830,674 [current positions](grid_parallel_sqprune.md) fit in an
853,835-byte answer. The difference of two coefficients of a single
Lambert series gives that answer exactly, including every prime location.
I verified the formula on 1,050 reduced labels. An early coefficient
whose index has 100,181,436 decimal digits took 2.49 CPU seconds across
the 52,397,582 original positions. The early coefficient is zero.
The terminal indices are much larger and the first approximation used
by the early scan is integral at every position at the final index.
This rules out that approximation as a way to prioritize the prime tests.

[Replay](grid_parallel_sqlambert.py) · [Shared digit windows](grid_parallel_sqcross.cpp)

## Encoding

Select any k labels in order of increasing r, numbered j from zero.
Write \(n_j=1+T_j,\ T_j=2^{a_j}3^{b_j}\) with the
[balanced exponents and global cutoffs](grid_parallel_sqcross.md).
Use the following series over the integers modulo \(2^k\).
\[
 Q(X)=\prod_j(1-X^{n_j})^{2^j},\qquad
 F(X)=-XQ'(X)/Q(X)
     =\sum_j 2^j n_j\frac{X^{n_j}}{1-X^{n_j}} .
\]
The identity uses a unit denominator at zero. The \(a_j\) decrease by
at least four per position, ending at six or above. Thus \(j+a_j\ge k\)
and \(2^j n_j=2^j\bmod 2^k\). For every \(m>0\),
\[
        C(m)=[X^m]F(X)=\sum_j 2^j [n_j\mid m].
\]
Take \(s=166096510,\ t=104795194,\ A=\max(s,\max a_j)\) and
\(B=\max(t,\max b_j)\). Put \(E_0=2^{s-1}3^{t-1}, E=2^A3^B\).
Then
\[
        C(5^E-1)-C(5^{E_0}-1)=\sum_j 2^j [n_j\text{ prime}].
\]
The smaller set of bits is contained in the larger one since \(E_0\mid E\).
For a composite label, each prime divisor has order at five with both
valuations below the cutoffs, and lifting to its prime powers can only
add factors above three. If the complete label divides \(5^E-1\), its
order therefore divides \(E_0\). For a prime label five generates the
units and the 21 positions outside both cutoffs are proven composite.
This proves the identity.

Direct truncated polynomial multiplication verified 3,986 coefficients.
The two coefficient references used modular powering on 39 smaller rows
with 35 primes in 23 rows. Every bit agreed with FLINT. No composite set
the lower bit on those controls. The synthetic selection 746497, 1417,
2917 checks cancellation, since \(1417=13\cdot109\) divides both powers
minus one for \(E_0=2^5 3^4,\ E=2^{10}3^6\). The two words were 7 and 2,
leaving 5, the two outer positions.

## Full grid evaluation at the first possible smooth step

For \(e=2^i3^j\) the first e for which \(5^e-1\) can reach even one
label is \(e=2^{16}3^7=143327232\). The preceding 254 such exponents
end at 136048896, whose index has only 95,094,098 digits.
Set \(m=5^{143327232}-1,\ L=332192817\). We have
\(2^L<T_r<2^{L+9}\) and \(m<2^{L+602710}\), so
\[
 0<\frac{m}{T_r}-\frac{m}{1+T_r}=\frac{m}{T_r(1+T_r)}
       <2^{602710-L}.
\]
A true divisor forces the first quotient to be extremely close to an integer.

Use interval arithmetic at 603,000 bits for the single exact floor
\(\lfloor 2^{64}m/T_R\rfloor\). It has 602,772 bits. Walk **backwards**
in r. From r to \(r-d\) the quotient is multiplied by
\(3^{4d}/2^{a_{r-d}-a_r}\). Shift down after the multiplication,
discarding less than one unit. Every later quotient differs in scale
by a factor below 256 from each earlier one. Thus 800 block starts,
at most 16 binary splits per block, and at most 16 final steps per
leaf give a total downward error below \(832\cdot256=212992\)
in scaled units. The block width is 65,536. Within each block retain
only 64 bits plus the remaining change in a. Any discarded high bit
remains above the low word after all remaining shifts. This is the
same truncation argument as the [forward scans](grid_parallel_sqcross.md).

| Minimum over the original grid | Recorded word | Position | Independent exact word |
|---|---:|---:|---:|
| Fractional word | 245,378,689,576 | 47,335,583 | 245,378,689,707 |
| One's complement of fractional word | 361,730,123,488 | 2,931,070 | 361,730,107,272 |

Both measured distances exceed \(2^{37}+212992\), so even after
restoring the floor error there is no wrap and every true fractional
part is more than \(2^{-27}\) from an integer. This also proves
\(C(m+\delta)=0\) for **all integer offsets**
\(|\delta|\le2^{L-28}\). The offset changes the quotient by less
than \(2^{-28}\). This verifies an interval of coefficients, with no
prime or composite decision about any individual label.

The seed took 0.010 CPU seconds and the scan 2.493 seconds on a single
low-priority thread. The native process reported a peak of 4,227,072
bytes on macOS. Timings exclude compilation. Independent interval
division reproduced the two extrema within the error bound. The
smaller tests checked 12,747 positions including twelve supplied hits.

A full-size positive control used \(m'=2^{602706}N_9\). The reciprocal
filter flagged positions 1 through 9, since \(T_r\mid 2^{602706}T_9\)
at all nine. Every label is odd, so a true hit must divide \(N_9\).
The ratio of any two labels is less than 256 and direct tests exclude
every prime through 256 from \(N_9\). Only position 9 qualifies.
The coefficient is 256. The scan took 2.517 CPU seconds. This test
illustrates the need to validate every approximate match.

## Why the final indices are different

The first terminal exponent already satisfies
\(\log_2 E_0>332192960\). Materializing the scaled starting quotient
would require more than \(2^{332192960}\) bits. Even if the necessary
low words were free, lifting the exponent gives
\[
 v_2(5^E-1)=A+2,\qquad v_3(5^E-1)=B+1.
\]
Thus \(T_r\mid5^E-1\) for every selected r. Every position passes the
integrality filter, and the approximation error bound for the early
coefficient no longer holds.

## Testing the linear recurrence alternative

For the whole coefficient sequence the minimum monic linear recurrence
degree modulo \(2^k\) is exactly the degree of the polynomial LCM of
\(X^{n_j}-1\) over the integers. This is the size of the union of the
\(n_j\)-th roots of unity. The polynomial LCM annihilates every summand.
For the converse set \(J=\operatorname{lcm}_j n_j\). On a period, the
word polynomial is
\[
 W(X)=\sum_j 2^j (X^J-1)/(X^{n_j}-1).
\]
Cyclic shifts correspond to multiplication by X, so a recurrence H
gives \(H W=0\bmod(X^J-1,2^k)\), reversing H if necessary.
For each \(d\mid n_j\) for some j, reduction modulo \(\Phi_d\)
gives the constant \(\sum_{i:d\mid n_i}2^i J/n_i\). Every ratio is odd
and the least i contributes uniquely at its valuation. The constant
is nonzero modulo \(2^k\), forcing \(\Phi_d\mid H\bmod 2\).
All those factors are coprime modulo two since J is odd.

For the current k, a pair of distinct labels has gcd at most
\(\min(n_i,n_j)/70000000\). Neither can divide the other by the size
ratio and the trial cutoff. Subtracting pair intersections therefore
gives degree at least
\[
       \left(1-\frac{k-1}{140000000}\right)\sum n_i
       >0.9512\sum n_i .
\]

Even sampling only \(C(5^e-1)\) leaves a large degree if a prime exists.
It is a sum of pulses \(2^j[d_j\mid e]\) where \(d_j=\operatorname{ord}_{n_j}(5)\).
At a prime with \(d=2^a3^b\), take \(u=v=4\), decreasing u to
\(\min(4,a-s+1)\) on the binary side or v to \(\min(4,b-t+1)\)
on the ternary side. Every other period has two-valuation at most
\(a-u\) or three-valuation at most \(b-v\). This follows from the
spacing for other primes and the global cutoffs for composites.

Use a first difference with shift the LCM of \(d/2^u\) and all periods
meeting the binary condition. Use a second with shift the LCM of
\(d/3^v\) and all periods meeting the ternary condition. These kill
every other pulse. Divide out the isolated weight and reduce modulo
two. The shifts have gcds \(d/2^u\) and \(d/3^v\) with d. The remaining
period polynomial is the product of the two shift differences modulo
\(X^d-1\). Its minimal recurrence is
\[
 \left(\frac{X^{3^b}-1}{X^{3^{b-v}}-1}\right)^{2^a-2^{a-u}}
 \quad\text{over }\mathbb F_2 .
\]
Indeed each root of \(X^{3^b}-1\) starts with multiplicity \(2^a\).
The first difference removes \(2^{a-u}\) and the second removes all
remaining multiplicity at the \(3^{b-v}\)-th roots. The required
factors for distinct prime positions are coprime by b-spacing.
Interior positions each contribute \(25d/27\) to the degree, and
even a cutoff position contributes at least \(40d/81\).
Small period controls verified the ordinary recurrence, the
two filters and the combined degree 116,400 for periods 20,736 and
104,976. The bounds concern fixed linear recurrences over the output
ring, leaving nonlinear or special-index evaluation open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqlambert.py --full
~~~
