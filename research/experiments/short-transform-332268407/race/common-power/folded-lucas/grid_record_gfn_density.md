# Can the brightest Prime Grid overlaps guide the search?

In the original quartic list, **54.22%** of the four-way overlaps passed the next two screens, compared with **54.03%** of all eligible positions. The lead reversed between the two stages. In a separate check of the Mersenne list, 7,181 crossed positions appeared in the unassigned census against 7,157 expected. These differences give little reason to move the marked positions ahead of other candidates.

[Installed viewer](<../../../../../../Explore Prime Grid.html>) · [Grid replay](grid_record_gfn_grid.py) · [Independent sieve counts](grid_record_gfn_sieve.md) · [Arithmetic and small examples](grid_record_gfn_density.py)

## Testing the four-way overlap

At grid width 32,767, move 2,310 columns left and right and 330 rows up and down. Require all four neighbors of a prime center to be prime. The diagonal band translations in this layout use the same horizontal displacement. Count each center once, using the upper half. This uses the [previously chosen offsets](grid_shift_transfer.md). The [90,176,000-pair viewer control](grid_scan_sanity.md) found 1,160,099 overlaps against 1,160,334 expected after matching for position and small divisors.

For a prime pixel w use the candidate \(1+(2Rw)^4\) with the [23 listed Proth inputs](grid_record_gfn.md) forming R. Use the positions where the full cross fits, with \(w>330\cdot32767+\lfloor\sqrt{536838145}\rfloor\) for the segmented prime sieve. The first cross surviving the final screen is at **x = 23,812 and y = 16,052**, counting from zero at the upper left.

| Pixel | Center | Left | Up | Right | Down |
|---|---:|---:|---:|---:|---:|
| Prime value | 10,838,449 | 10,840,759 | 21,651,559 | 10,836,139 | 25,339 |

The replay checks every four-way cross and every 997th eligible center in each block, including all four neighbors, with the installed viewer and FLINT. It compares the crosses to random subsets of the same size in each interval of \(2^{24}\) consecutive multiplier values. Within each interval let \(n\) count eligible centers, \(a\) count crosses and \(k\) count later survivors. The expected count is \(ak/n\) and the reference variance is \(ak(n-a)(n-k)/(n^2(n-1))\). Add the expectations and variances across intervals.

| Trial prime limits | All at start | All retained | Crosses at start | Crosses retained | Matched expectation | Reference SDs |
|---|---:|---:|---:|---:|---:|---:|
| 16,381 to \(2^{24}\) | 6,972,178 | 4,080,355 | 34,314 | 20,215 | 20,080.72 | +1.48 |
| \(2^{24}\) to \(2^{26}\) | 4,080,355 | 3,767,090 | 20,215 | 18,605 | 18,663.66 | −1.55 |
| 16,381 to \(2^{26}\) | 6,972,178 | 3,767,090 | 34,314 | 18,605 | 18,539.64 | +0.71 |

The last row combines the first two. The endpoint measures survival of trial division. The primality of the surviving large numbers is open.

For Mersenne exponents use primes from 332,192,807 through 449,999,999 and require the cross to fit. Of 5,116,196 interior positions, 2,000,059 belonged to the [December 19 UTC census](grid_census.md). Among 18,309 crosses the count was 7,181, against 7,157.36 expected by matching within each million-wide interval and residue modulo 24. The difference was +0.36 reference standard deviations. Census membership reflects trial division, prior work and assignments. The best 14 crosses give 0.000585% modeled discovery odds, compared with 0.000623% for the best 14 overall.

## Updated cost of screening the original quartics

Across the entire multiplier range, two independent sieves agree on **8,855,345** unresolved candidates with 100,000,010 to 100,000,043 digits. The separate \(w=1\) candidate has 100,000,007 digits. A local model that distributes prime multipliers over nonzero classes gives \(54400027\prod_{q\le 2^{26},\,q\equiv1\bmod8}(1-4/(q-1))\approx8,853,480\) survivors. This comparison checks the observed attrition only.

The [earlier heuristic](grid_record_gfn_supply.md) gives the following per-survivor rate at the new cutoff \(L=2^{26}\).

\[
 p=\frac{\prod_{q\le L,\ q\ {\rm prime}} q/(q-1)}{332192900\log 2}
   \simeq1.39401476\cdot10^{-7}.
\]

With independent outcomes this gives 1.234 expected hits and 70.90% odds across the full list. Reaching 50% takes **4,972,309 tests**, down from 9,225,781. A year allows 6.342 seconds each. Fourteen tests give 0.000195% modeled odds. The true density and dependence at this size are unknown.

Charging the [fastest T4 Mersenne step](../../broad-screen/cuda/summary.json) of 6.689922 ms for each of 332,193,376 modular products gives **350,400 T4-years** at 50%. This optimistic proxy omits up to 232 multiplier products per screen, memory handling, retries and proof. A successful [eight-factor proof](grid_record_gfn_stream.md) needs 85,948 extra products and one gcd when the witnesses work. The T4 timing came from a different modulus. The corresponding [direct Mersenne projection](grid_census.md) is 165,479 T4-years.

## Keeping the same visible sieve while changing primality

For a controlled comparison we can preserve the quartic shape, every trial-prime decision through L, the low two million bits and every prime pixel. Let S be the product of the eight selected inputs and B the product of the other 15, as in the eight-factor proof. Define

\[
 M=2^{2000000}\prod_{q\le L,\ q\equiv1\bmod8,\ q\ {\rm prime}}q,\quad
 N_w(t)=1+\big(2Sw(B+Mt)\big)^4,\quad 0\le t<2^{27000000}.
\]

The actual list is \(t=0\). Any prime divisor has to be 1 modulo 8 because the base of the fourth power has order eight. For every such prime through L, the whole residue stays fixed. Therefore all 8,855,345 positions survive for every t. Divisibility by higher prime powers can change. The extra term can make the exponent denser and increase the cost of powering.

In the small replay \(S=7340033,\ B=998244353,\ L=73,\ M=32\cdot17\cdot41\cdot73\). For all odd primes w below 128 and all \(0\le t<256\), the small-prime decisions were identical. All **16** surviving positions gave both prime and composite values. At \(w=23,83\), changing t from 0 to 1 changed both composites into primes. FLINT and the order test with the split check agreed on all 4,096 survivors, including 206 primes.

### Selection bound for a uniform hidden t

Draw one t uniformly for the entire list. A selector may use the full visible grid, all the trial-prime decisions, private randomness and previous yes/no primality answers. With this information alone, **14 choices have success probability below 0.004822%**. At least 145,174 choices are necessary for a 50% chance. This is an upper bound on success for a random t. The original fixed list and selectors reading arbitrary information from the full numbers fall outside this probability claim.

The selector can also observe information about t that leaves a single arithmetic progression \(t=a+dj,\ 0\le j<H\), of size \(H\ge2^{3000}\) before each choice. Examples include exact congruences and contiguous interval cells. In this case 14 choices still have success probability below **48%**. The length condition must hold on the simulated path with every primality query answered negatively. To see this, fix the private randomness. At each index partition the original uniform t by this simulated observation history. Within each cell the chosen w is fixed and t is uniform. Up to a first hit the simulated and actual choices agree. A union bound over choices therefore suffices, even if the actual failures leave irregular subsets.

### Arithmetic behind the bound

Use \(Z=2^{13499900}\) for the full interval and \(Z=2^{1450}\) for the shorter progressions. For primes \(q>L,\ q\equiv1\bmod8,\ q\nmid Swd\), the candidate polynomial in j has exactly four roots. On squarefree products of those primes let \(g(q)=4/(q-4)\) multiplicatively and \(G=\sum_{m\le Z}g(m)\), including 1. All candidates exceed Z. The [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes) with local density \(4/q\) gives a prime fraction at most

\[
 \frac1G+\frac{Z^2(1+\log Z)^6}{H}.
\]

Indeed the weights have absolute value at most 1. Counting a pair of divisibility conditions costs at most \(4^{\omega([m,n])}\le\tau_4(m)\tau_4(n)\) in rounding error. Here \(\tau_4\) counts ordered quadruples with given product and sums to at most \(Z(1+\log Z)^3\) by summing over the first three entries. The error is below \(10^{-12}\) in both cases.

Use the convolution \(a=1*\chi_{-4}*\chi_8*\chi_{-8}\). Its reciprocal Euler factors at 2, at odd primes congruent to 1 modulo 8, and at other odd primes are respectively \(2,\ (1-1/q)^{-4},\ (1-1/q^2)^{-2}\), with nonnegative coefficients. At a usable prime \((1-1/q)^{-4}-1\le4/(q-4)\). Grouping all powers by squarefree support then gives
\[
 \sum_{n\le Z}a(n)/n\le G\,C.
\]
The factor C allows all powers at every omitted prime. Through L the replay bounds the Euler product by 17.48, evaluating the factors through 16,384 with interval arithmetic. For larger split primes it sums \(4/(q-1)\) rounded up in units of \(2^{-40}\) in the logarithm. The other terms beyond 16,384 total at most \(2/16384\) by telescoping \(2/(n^2-1)\). For \(q>L\) the same tail is at most \(2/L\). Each exceptional split prime dividing Swd adds at most \(4/L\) to the logarithm. There are at most nine from Sw and at most \(\lfloor27000000/26\rfloor\) additional ones from d, since \(d<2^{27000000}\). This gives \(C<17.5\) for \(d=1\) and \(C<18.7\) in general.

For the lower bound, truncate each character variable at \(J=2^{100}\). Each character sums to at most 2 in absolute value on any interval. By partial summation the total discarded error is at most \(6(1+\log Z)^3/J\), bounding each other variable by a harmonic sum. For the remaining three indices with product b, use \(H_{\lfloor Z/b\rfloor}=\log(Z/b)+\gamma+O(2b/Z)\) with absolute error at most \(2b/Z\). The integrated error is at most \(2J^3/Z\). Both errors are below \(10^{-7}\).

For each character put \(A_\chi=\sum_{n\le J}\chi(n)/n\) and \(E_\chi=-\sum_{n\le J}\chi(n)\log(n)/n\). Summing the harmonic approximation gives
\[
 \left(\prod A_\chi\right)\left(\log Z+\gamma+\sum E_\chi/A_\chi\right).
\]
The replay encloses A through 16,384 with error \(2/16384\) and E through 512 with error \(2\log(512)/512\). It verifies \(\prod A_\chi>0.543\) and \((\prod A_\chi)\sum E_\chi/A_\chi>0.4\). Thus the harmonic sum exceeds \(0.543\log Z\). Substituting into the square gives the stated bounds.

### Proof availability under the shift

Put \(D=S^4,\ f(t)=(2w(B+Mt))^4\). As in the [split argument](grid_record_gfn_stream.md), a proper divisor greater than one congruent to 1 modulo D requires \(f(t)\bmod D\le\lfloor f(t)/D\rfloor+1\). This necessary condition fails for all w on the actual list. For a shifted input, checking the opposite strict inequality lets the same order proof apply. A failed inequality leaves that proof inconclusive.

Interval logarithms give \(115377725<\log_2D<115377726\), \(54203775<\log_2 B<54203775.2\) and \(26100000<\log_2 M<26300000\). The replay bounds the last product using 4,096-wide prime bins. Hence \(Mt/B<2^{-900000}\), and any remainder allowing a split is at most \(2^{101437500}\).

Fix \(1\le w<2^{30}\). If five such remainders occurred within a block of \(2^{1000000}\) consecutive shifts, order the five shifts as \(t_i\). Set \(\Delta=\prod_{i<j}(t_j-t_i)\) and let C be the Vandermonde determinant with its fourth-power column replaced by those remainders. Reduction modulo D and polynomial interpolation give
\[
 C\equiv\Delta(2wM)^4\pmod D,\qquad |C|/\Delta\le5\cdot2^{101437500}.
\]
The leading coefficient exceeds \(2^{104400000}\), while \(\Delta<2^{10000000}\). Consequently \(0<\Delta(2wM)^4-C<2^{115200125}<D\), impossible. There are at most four exceptions per block. Summing over all w bounds the probability of any failed split check by \(2^{-999968}\). The selection bounds above use the full distribution including all exceptional shifts.

## Replay

Run from the lab folder. The first script uses the installed viewer through Node, compiles the existing C++ sieve in a temporary directory and reads its masks through a pipe. The second uses interval arithmetic for the bounds and floating point for the empirical model.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_gfn_grid.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_gfn_density.py
~~~
