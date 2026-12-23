# Independent reconstruction of both signs through 2⁴⁴

The second implementation reproduced **all 1,022,593 bytes** of
the [saved mask](grid_parallel_pelldiskmiddenserectsignsample.bits).
At 61,861 eligible primes it counted 6,592,162 incidences, eliminating
**4,614,027** of 8,180,738 candidates and leaving **3,566,711**.
The native scan took 7.78 CPU seconds on one low-priority thread,
including the grid and prime progression. Compilation, Python
startup, hashing and file comparison are extra.

[Independent scan](grid_parallel_pelldiskmiddenserectsignsamplecheck.cpp) ·
[Replay](grid_parallel_pelldiskmiddenserectsignsamplecheck.py) ·
[First implementation](grid_parallel_pelldiskmiddenserectsignsample.cpp)

## Reconstructing the inputs

Let \(D=3^{14}=4782969\), \(Y=(3sq)^D\).
The 1,451 columns are odd \(35000\le s<50000\) using only primes
below 193. The 2,819 rows are \(270760\le q\le380000\) equal to
the product of two different primes between 193 and 1,999 inclusive.
The second implementation enumerates the integers in each range
and checks their least prime divisors using its own Eratosthenes
table. Column products share subexpressions obtained by removing
the least prime at each step.

At any prime p dividing \(Y^2+Y+1\) or \(Y^2-Y+1\), Y has order
three or six respectively, since p exceeds three.
Then \(3sq\) has order \(3D\) or \(6D\). As p is odd,
\(p=1+6Dk\). The replay sieves k directly by solving the linear
congruence at each prime through \(2^{22}\) except two and three.
Every progression entry exceeds this bound, so the sieve marks
exactly the composite entries through \(2^{44}\).

## Matching two primitive roots and their negatives

Compute \(q^D\bmod p\) for each row and index by the smaller of
the ordinary residue and its negative, retaining the original sign.
Compute \(a^{p-1-D}\) for each small prime base a, then obtain
\((3s)^{-D}\) by products. Find a nonidentity cube root of unity
\(\rho\) by raising successive bases to \((p-1)/3\) and verify
its quadratic equation by ordinary division. For each column probe
the folded table at
\[
                   \rho(3s)^{-D},\qquad
                   \rho^2(3s)^{-D}.
\]
An exact match excludes the plus candidate and a negated match
excludes the minus candidate. The two probes and the two signs
give four distinct residues. The program clears the corresponding
bit directly in row-major order, with plus in the low bit of each
pair. The last byte has six padding bits set to zero.

The implementation uses ordinary residues. For multiplication set
\(t=xy,\ c=\lfloor2^{88}/p\rfloor\), and estimate the quotient by
\[
                   \left\lfloor
               \frac{\lfloor t/2^{24}\rfloor c}{2^{64}}
                   \right\rfloor .
\]
Both factors fit in 64 bits for \(2^{24}<p<2^{44}\). Before
final truncation the underestimate is less than
\(2^{24}/p+t/2^{88}<2\). Thus at most two subtractions of p
normalize the remainder. Unsigned low-word subtraction gives the
same result since the pre-normalized remainder lies in \([0,3p)\).

The wrapper compares the bytes directly to the saved mask and
checks the expected SHA-256 and population. The native hard cap
is 13 CPU seconds. From this directory run

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_parallel_pelldiskmiddenserectsignsamplecheck.py
~~~

~~~text
bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e
~~~
