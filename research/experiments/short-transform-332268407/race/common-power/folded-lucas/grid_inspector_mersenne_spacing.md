# Which Mersenne lines can be skipped in bulk?

A single 299,999,968-bit square root gives a spacing test for
the [line sweep](grid_inspector_mersenne_lines.md). At the top level
consider directions of norm \(15d^2\). For exponents through
447,902,731 the test eliminates a fraction exceeding
\(1-2^{-524135}\) of that family. It applies to 2,287,039 of the
2,328,329 reconstructed candidates below 450 million. A direction
is a part of a calculation. This eliminates **zero candidates**.
The family itself is too small to make an appreciable difference
to the running time.

A separate optimization applies to the entire grid. Reading the
complete prime vector lets the sweep stop at **435,043,069** under
the baseline probability model. This saves 4,985,626 bits in the
exponent of the grid size while leaving \(2^{145014356}\) iterations.
[Offline replay](grid_inspector_mersenne_spacing.py)

## One root, all scales

Keep the common grid for \(P=449999947\) with
\(m=\lceil P/6\rceil=74999992\), and write \(B=2^m\).
The top level consists of odd coprime \(1\le u,v<B\) with
\(\max(u,v)>B/2\). Its projection must satisfy
\[
  D=u^2+6v^2,\quad C^2=-D\bmod 2^{4m+1},\quad
                 0<C<\sqrt D\,2^{p/2}.
\]
Suppose \(D=15d^2\). The positive d is odd and smaller than B.
Put \(J=4m\) and compute \(0<r<2^J\) with
\(r^2=-15\bmod 2^{J+1}\). There are only the two opposite root
classes modulo \(2^J\). Hence \(C=\pm dr\bmod 2^J\).
Set \(\alpha=r/2^J,\ T=1048576,\ P_0=P-2(T+32)=447902731\).
For any \(p\le P_0\), a hit requires
\[
              \|d\alpha\|< 2^{m+2+\lceil P_0/2\rceil-J}
                              =2^{-T-32},
\]
where the bars denote distance to the nearest integer.

The replay used the [dyadic lift](grid_inspector_mersenne_fixed.py)
for \(15y^2=-1\), taking \(r=15y\bmod2^J\). It verified the
square modulo \(2^{J+1}\) independently, dropping the high square
in a two-block product. A complete square in a separate run gave
the same root. Its SHA-256 in little-endian order is
~~~text
9657d497a62b97e06388d13646603fc76a6686e33ca1bdf3f09ef5b3cbe05d75
~~~

Round \(\alpha\,2^{2T+24}\) to a nearest even integer. Use
[FLINT's interval calculation](principal_trace_dyadic.py) within
one unit of this rounded numerator, scaled back by \(2^{2T+24}\),
to obtain a rational f/g. Only these checked conditions matter:
\[
 \gcd(f,g)=1,\quad 2^T<g<2^{T+20},\quad
               2^T|g\alpha-f|<2^{-10}.
\]
Both f and g have 1,048,589 bits. The final inequality uses the
exact integer residual. For \(1\le j\le2^T\), any integer k has
\[
       g|j\alpha-k|\ge |jf-gk|-j|g\alpha-f|>1-2^{-10}.
\]
This contradicts \(\|j\alpha\|<2^{-T-31}\). Taking differences
of two possible d shows there is at most one in any \(2^T\)
consecutive positions. At most \(2^{m-T}\) scales survive.

There is also a specific interval with no survivors. Take
\(a=2^{m/2-1}+3\). The replay verified
\[
 \|ga^2\alpha\|\ge 2^{-3}>
                2^T|g\alpha-f|+g\,2^{-T-32}.
\]
For \(d=a^2+j,\ 0\le j\le2^T\), the required approximation
would give the reverse inequality by subtracting \(jf\).
This excludes the entire interval without testing its entries.

## From scales to directions

The number of positive solutions of \(u^2+6v^2=15d^2\) is at most
\(\tau(15d^2)\). A principal ideal has only two generators, differing
by sign, and each rational prime power gives at most one plus its
exponent in choices of ideal. Also \(\tau(15d^2)\le4\tau(d^2)\).
The ninth divisor function bounds \(\tau(d^2)^2\), by
\((2e+1)^2\le {e+8\choose8}\) on prime powers. This inequality
starts at equality for e = 0 and 1 and follows by ratios.
Counting ordered nine-tuples by first fixing eight entries gives
\[
  \sum_{d\le B}\tau(d^2)^2\le B(1+\log B)^8< B2^{208}.
\]
Cauchy–Schwarz bounds the total number of surviving directions by
\(2^{m-T/2+106}\).

For a lower bound on the original family put \(H=2^{m/2}\).
With \(s=\sqrt{-6}\), use
\[
 u+vs=(3+s)(a+bs)^2,\quad
 H/2\le a\le17H/32,\quad a=1\bmod30,\quad
 b=5q,\quad 5<q\le H/1024\text{ prime},\quad q\nmid a .
\]
Now \(d=a^2+6b^2\). Substitution gives
\(u=3a^2-18b^2-12ab,\ v=a^2-6b^2+6ab\).
The inequalities imply \(B/2<u<B,\ 0<v<B\). Both are odd.
Neither three nor five divides d, so neither can divide both
coordinates. At any other odd prime, multiplication by \(3+s\)
is invertible. Vanishing of \(a^2-6b^2\) and \(2ab\) would then
contradict coprimality of a and b. The directions are distinct by
injectivity of squaring up to sign.

There are more than \(H/2^{36}\) available q by the central
binomial estimate \(\pi(x)\ge(x-\log_2(x+1))/\log_2 x\) at
\(x=H/1024\). For each q the progression for a gives more than
\(H/2^{11}\) choices after removing one in q up to rounding.
Thus the original family has over \(2^{m-47}\) directions.
The surviving fraction is less than \(2^{-T/2+153}=2^{-524135}\).
Applying the same second-moment estimate to all d gives fewer
than \(2^{m+106}\) directions in this family before filtering.
The full grid has \(2^{2m-2}\) pairs. Other norm classes dominate.

The small verification compared both lift formulas and tested
all 20,480 nonzero multiplier cases at five precisions. On a
low-priority M4 thread the full-size lift and square check took
3.27 CPU seconds. Including the rational and phase checks took
4.15 seconds with 615,202,816 bytes peak resident size. These
measurements precede reconstruction of the candidate list.

## Pricing the interval that gives every output

There are 2,287,039 candidates through the spacing cutoff.
The largest is 447,902,569 and the next is 447,902,821.
Using [22 group questions](grid_inspector_mersenne_packet.md#which-groups-to-ask-about)
with the first two groups reduced to 619,232 each gives a
modeled probability of 50.38954% if those parities can be obtained.

The full sweep provides every output directly. To minimize the
largest exponent P, accumulate the [December 20 model](grid_inspector_mersenne_budget.md#selection-for-a-uniform-screening-cost)
in increasing exponent order from 332,237,683. For each prefix
the probability of at least one hit is \(1-\prod_p(1-u_p)\).
No subset with a smaller upper endpoint can exceed the full prefix.
The chance at 435,042,887 is 0.499999962180 and the next exponent
gives 0.500000111515. Direct summation of the log probabilities
checked both sides. Uniform scaling illustrates the sensitivity.

| Probability multiplier | Candidates | Last exponent P | Grid size as a power of two |
|---:|---:|---:|---:|
| 1.00 | 2,032,631 | 435,043,069 | 145,014,356 |
| 0.99 | 2,056,104 | 436,226,047 | 145,408,682 |
| 0.95 | 2,155,641 | 441,221,663 | 147,073,886 |
| 0.90 | 2,294,367 | 448,281,073 | 149,427,024 |

The shorter sweep changes m to 72,507,179, so the earlier spacing
certificate is specific to the original grid. The baseline leaves
25,617,991 seconds after 27 hours overhead and two extrapolated
Lucas–Lehmer runs at the largest exponent. Even at \(10^{18}\)
direction visits per second with every other operation free,
the loop exceeds this budget by a factor above \(2^{145014271}\).
This closes the explicit sweep as a route to the award.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_spacing.py
~~~
