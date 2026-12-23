# How much does the next screen remove?

The [saved 62 rows](grid_radial_seed.md) leave **11,220,215** positions.
Given those exact residues and any fixed certified step q in the stated
range, extending the screen to 100,000,000 gives an expected
**6,756,906.53268 to 6,756,906.53270** survivors. For the original
independent row completions, the standard deviation is below 3,767.01.
With probability above 99% the count lies between **6,719,237 and
6,794,576** inclusive.

Every position in the saved mask has the same chance of surviving the
new primes, to within the error below. In particular the 1,557,230
positions with \(231\mid a\) have an expected 937,776.82155 to
937,776.82156 survivors. This also holds for any subset selected from
the saved mask, with its own size in place of 1,557,230. These are
forecasts of small-factor exclusions. The prime-existence lower bound
in the seed calculation averages over the draw of q and the rows.

The means extend to correlated completions with the same individual row
laws. The variance and selection bounds below use independent row
completions. A joint walk needs its own dependence calculation.

## Remaining randomness under the saved screen

Use \(P_x=\prod_{p\le x}p\), \(P=P_{65536}\), \(Q=P_{10^8}\),
\(N=332192810\), \(u=110948864\), and the seed sampler's shortened
interval of length \(R'\). It has \(R'\ge2^{N-u+6}=2^{221243952}\)
since the original length exceeds \(255\cdot2^{N-u-1}\) and the trimming
loses less than \(qP<2^{u+94027}\).

Fix the even row residues \(2qk_i\bmod P\). Before imposing the unit
condition this leaves a uniform progression of length \(2R'/P\)
and step \(P/2\) per row. Excluding nonunits modulo q costs at most
\(216697\cdot2^{-511}\) in total variation per row since \(qP\mid R'\).
The progression traverses complete cycles modulo \(Q/P\), with at most
one partial cycle. Thus replacing all future coefficients by independent
uniforms modulo their respective primes costs at most
\[
 \delta=62\big(216697\cdot2^{-511}+2^{144251803-221243952}\big)<2^{-486}
\]
in joint total variation. The 144,251,803 bits are the length of Q.
This argument only needs the original interval to cover the new
primorial, because we charge the unit exclusion separately.

Every scale divides \(\operatorname{lcm}(1,\ldots,70)\). For each new p
the single coefficient \(-a^{-1}\bmod p\) strikes that scale. Hence in
the independent model the survival rate is
\[
 r=\prod_{65536<p\le10^8}(1-1/p),\qquad
 0.60220829393044<r<0.60220829393157 .
\]
The [replay](grid_radial_forecast.py) sieves the 5,754,913 new primes in
blocks. It sums the floors of \(2^{63}/(jp^j)\) for \(j=1,2,3\) using
integer division, checking each block for overflow. Dividing by
\(2^{63}\) gives a lower bound on \(-\log r\). Add \(3\cdot5754913/2^{63}\)
for rounding and \(1/(4\cdot65536^3)\) for the tail. The latter follows
from \(\sum_{j\ge4}1/(jp^j)\le1/(4p^3(p-1))\) and telescoping
\(\sum_{m>65536}1/(m(m-1))\).

## Which pairs can share two strikes?

For distinct scales a and b in a row, at each p the forbidden coefficients
coincide exactly when \(p\mid a-b\). Relative to \(r^2\), pair survival is
\[
 D\prod_{p\mid a-b}\left(1+\frac1{p-2}\right),\qquad
 D=\prod_p\left(1-\frac1{(p-1)^2}\right)<0.999998731578 ,
\]
where products use only the new primes. Use \(D\le\exp(-\sum_p p^{-2})\)
and round each reciprocal square down at the same integer precision.

Since \(0<|a-b|<2^{35}\), there are at most two common strike primes.
Two require \(|a-b|=dpp'\) with \(1\le d\le7\), hence
\(\gcd(a-b,840)=d\). Partition the scales into eight bins of length
\(2^{32}\), starting at 1. A pair with two strikes has bin separation
at least d. For each d the replay counts these necessary conditions
by inclusion-exclusion over divisors of \(840/d\), using histograms of
the saved rows by bin and residue. Of \(A=2,058,506,402,054\) ordered
distinct same-row pairs, at most \(B=191,205,195,124\) can share two
new strike primes.

For \(n=11220215\), \(e=1/65535\), and survivor count L this gives
\[
 \operatorname{Var}(L)\le nr(1-r)+r^2\{A[D(1+e)-1]+BD(1+e)e\}
                          +n^2\delta .
\]
The last term bounds the change in the expected squared deviation about
the independent-model mean. Chebyshev's inequality gives the interval above.

## Limits of selecting from additional remainders

Fix q, the saved screen, and the selector's random seed. Allow adaptive
queries of individual \(k_i\) modulo integers with lcm \(T_i\le2^b\)
per row, including its initial \(P/2\). For any consistent transcript
of those answers, the Chinese remainder theorem leaves one progression
per row. Conditional on the answers, the rows remain independent since
each query choice follows from preceding answers. For a selector that
also tests proposals, simulate the path answering failure to every test
until the proposal budget. Condition only on the congruence answers on
this simulated path. Every possible first success occurs on its list.

Each progression has \(\ell\ge2^{221243952-b}\) lifts before conditioning
on units modulo q. Any factor of q dividing \(T_i\) already fixes an
allowed residue. The other factors together remove less than
\(216697(2^{-511}+1/\ell)<2^{-493}\) of the lifts. A proposed label has
stride \(S=2qaT_i<2^N\). A nonreduced class consists of composites here.
In a reduced class apply Brun–Titchmarsh on the interval of length
\(\ell S\) starting one below its first label. With
\(C(m)=m/\varphi(m)\), \(C(S)\le C(q)C(2T_i)\) because all prime
divisors of a already divide P. The upper bound per proposal is
\[
 \rho=\frac{2V(1+2^{-492})}{(221243952-b)\log 2\,(1-2^{-493})},
 \qquad V\ge C(2T_i).
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For the first two rows below use \(T_i=P/2,Q/2\), respectively. For
arbitrary extra congruences, compare the prime factors of \(2T_i\)
with those of Q. Match each missing prime to a distinct extra prime
above \(10^8\) while possible. Each exchange decreases C and increases
the product. Any unpaired extras have total product at most
\(2^{150000001}/Q\). Thus
\[
 V=C(Q)\exp\!\left(\frac{5748199\log2}{(10^8-1)\log(10^8)}\right)
\]
suffices. This also covers the case of leftover missing primes.

| Remainders | b | Upper bound per proposal | Minimum proposals by union bound | Minimum using row sizes |
|---|---:|---:|---:|---:|
| Saved through 65,536 | 94,026 | \(2.577826\cdot10^{-7}\) | 1,939,620 | 2,614,733 |
| All through 100 million | 144,251,802 | \(1.229553\cdot10^{-6}\) | 406,653 | 477,288 |
| Any allowed congruences | 150,000,000 | \(1.331635\cdot10^{-6}\) | 375,479 | 439,171 |

The minima are necessary for a 50% chance, calculated with unrounded
bounds. The saved rows have 158,534 to 239,281 viable scales each.
For \(s_i\) distinct surviving proposals per row, the hit chance is at
most \(1-\prod_i(1-\rho s_i)\), by independence across rows and a
union bound within each. Concentrating proposals on the largest rows
first maximizes this bound. Indeed moving one proposal from a smaller
nonempty row to a larger unfilled row decreases the product. Sorting
the capacities and filling in order gives the most concentrated feasible
allocation. Subsequent exclusions can only reduce these capacities.

## Replay

Run in this folder. The script recomputes the saved mask, checks the
two recorded hashes and obtains the forecast without drawing new rows.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_forecast.py
~~~
