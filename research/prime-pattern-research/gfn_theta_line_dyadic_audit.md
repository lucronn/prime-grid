# Independent checks on the binary bands

## Protocol before enumeration · December 21, 2026

Audit [the binary row implementation](gfn_theta_line_dyadic.py)
on new signed coefficients, including both parities of the
linear coefficient, powers shared by all three coefficients,
different powers in the leading coefficient, repeated roots,
nearby roots and vanishing low digits. Use literal substitution
at every position in the allowed range as the reference.
Keep a longer precision for transfer. Reject on an extra or
missed root, any count over two under the size hypothesis,
or an incorrect adjacent band count. Check the full integer
sizes by exponents only. Target .6 M4 CPU seconds including
an optional check for two survivors on a scaled row.

For this last test take scaled \(L=4,8,16\), \(C=2^j\),
\(D=2\log_2 L,\ J=mC\), m odd. Try the neighboring
lift changes \(+1,-1\). Put
\[
 A=1+(C/2)(Cn/4-m-gL^2),\qquad
 B=1+(C/2)(Cn/4+m+gL^2).
\]
The first product must be one modulo \(JCL^2\). The second
then is also one since \(J(B-A-J)=JCgL^2\). Check a small
range of m, n and g algebraically, insisting on positive,
ordered digits in a single band with both products below
\(J^2L^2\). If it works, verify both points by literal
substitution in the full band. This would exhibit two
possible answers before the final odd multiplier and slot
checks. It need not give actual primes or even actual slots.

### Second control after the first double row

The first example had a common factor five in its first
pair. Search the same small ranges for a row with both
pairs coprime and with both products two modulo three.
Count the oriented and coprime examples even if the
modulo-three condition fails. For a distinct panel take
\(j=8,\ L=4,\ D=4,\ m=13,\ w=1\) and coefficients
1 and 4. Construct the reference table by multiplying
the full geometric sums for the prime exponents of the
two small integers. Compare both branches and the
unitary parity on this panel, including the empty cut.

## Independent checks and limits

For each row of the [protocol](gfn_theta_line_dyadic.md),
put \(\ell=a+12\), b the log band ratio and \(D=t-j\).
The smallest number of bands is the first integer r
with \(rb\ge\ell\). The three resulting counts are
13, 750,001 and 1,562. The margins in \(j-2\ell-b-2\)
are 49,942, 2 and 4. The margins in \(D-2\ell\)
are 40, 8 and 8. The log start bounds are strictly
above 693,423, 693,343 and 668,423 respectively using
\(J<2^{h+1}\), \(\log_2 P_{25}<48402919\) and
the mod-six sampler. Rounding down the number of
starts costs less than the slack from \(1/6>1/8\).

For three distinct positions on one row, divide the
two polynomial differences from the first position by
the corresponding index differences. Subtract these
relations. If the step components both have valuation
s, the leading coefficient has valuation \(2s\). Each
index difference has magnitude below \(2^{\ell-s}\)
by the first coordinate. The two divisions together
with this last subtraction would require
\(D\le 2s+2(\ell-s-1)\), impossible. This argument
does not require a simple derivative.

The [audit](gfn_theta_line_dyadic_audit.py) checked
5,040 signed polynomial cases at precisions 5 through
11 with gaps, then 2,016 at 13 and 17, before any
additional common shift. Literal substitution matched
the implementation throughout, including 54 and eight
two-root cases respectively. The first ordered example
uses \(L=4,j=10,m=649,n=17,g=66,d=26113\).
The coprime example uses \(L=8,j=11,m=1047,n=17,
g=54,d=13313\). Its two pairs are
\((4301825,13523969)\) and \((6446081,11379713)\).
Here \(3\mid m\). Neither row satisfies all the final
slots' conditions. The two-hit bound is sharp at the
binary filter stage. On the separate panel direct
divisor generation agreed on five outer and two
central pairs, one prime and all three prefixes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_dyadic_audit.py
~~~

Two M4 runs took .14 CPU / .18 elapsed seconds in
total with peak RSS 20,496,384 bytes. No device or cloud
work. This check adds no time savings to the campaign.
Evaluating all physical residue groups remains open.
