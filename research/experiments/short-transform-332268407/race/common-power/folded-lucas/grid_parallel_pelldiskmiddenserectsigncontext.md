# Predicting a hidden cell from contacts across the grid

On smaller grids, observing seven other columns identified **7,786
certain composites** among 44,839 surviving targets. After every
target got equal trial coverage, the highest-scoring tenth held 55
primes against 55.88 expected. An apparent advantage on the first
299 grids reversed on the next 543.

On the [original full-size mask](grid_parallel_pelldiskmiddenserectsign.md)
a separate arithmetic transfer across rows gave **43 verified
exclusions** at primes above \(2^{43}\). Of those, 27 came from the
probe columns and 16 from transferring observed hits to other columns.
This is selective trial division and uses the actual row powers.
[Replay](grid_parallel_pelldiskmiddenserectsigncontext.py)

For prediction alone, the [shared-factor model](grid_parallel_pelldiskmiddenserectsignyield.md)
allows giving a target's predictor **all the other cells' strike
tables** for any fixed finite set of unseen trial primes in the model.
With probability above 0.999999, every such full-context prediction
is below 1.024 times its starting rate. The proof below specifies
what information can go into a selection. This bound depends on
randomized residues and assumed marginal rates.

## Transferring a real hit across rows

Write \(X=A^Ds^Mq^M\), \(N=X^2-X+1\). Use the first 64 primes
\(p=Mk+1>2^{43}\) admitting a single primitive sixth root r with
\(r^k=A^{Dk}\bmod p\). Here \(3\nmid k\), and the last prime tested
is 8,800,989,645,313. Number the 5,977 eligible columns in ascending
order from zero. Use the even indices as probes and look up
\(s^M=rA^{-D}q^{-M}\) for each row, including positions previously
excluded at smaller primes.

At 28 of the 64 primes at least one probe hit occurred. For each
such prime take one hit \((s_0,q_0)\). Find **all** odd-index columns
and rows with
\[
                  s^M=s_0^M q_0^M q^{-M}\pmod p.
\]
Both cells have the same X value. The 37 probe hits yielded 19
transferred hits. Recomputing X from \(A(sq)^6\) verified all 56
by direct substitution. GMP also checked \(X^3=-1\) and \(X\ne-1\)
independently for all 43 open cells at 25 trial primes.
Of the 43 distinct cells still open through
\(2^{40}\), one example at \(p=8796753653761\) is the probe
\((7584,28597)\) and its transfers \((10593,19051)\) and
\((9579,28087)\). The replay function **actual_contacts()** returns
all 43 pairs grouped by trial prime.

Here \(s_0^M q_0^M=rA^{-D}\), the same value available by solving
for the root first. A direct table could use it also at the 36
primes with no probe hits. This transfer demonstrates simultaneous
exclusions and gives up coverage at those primes. Any later complete
screen needs to count only distinct surviving positions.

## Predicting with the other columns alone

At p, let \(H=(\mathbf F_p^\times)^M\), of order k, and let R be
the primitive sixth roots in \(A^D H\), numbering \(h\le2\). The
unknown row shift is \(u=A^D q^M\in A^D H\). Column s is struck
precisely for shifts in
\[
                      D_s=\{r s^{-M}:r\in R\}.
\]
Give the predictor every column power and the exact set of struck
probe columns in the row. The compatible shifts C have membership
in the probe sets \(D_s\) matching all those bits. For a uniform
row shift the new strike probability at a hidden target is
\[
      b_p=\frac{|D_s\cap C|}{|C|},\qquad
      a_p=\frac hk,\qquad L=\prod_p\frac{1-b_p}{1-a_p}.
\]
A zero score L certifies a divisor for the actual cell because every
compatible shift gives a hit. A positive score ranks the remaining
cells by the modeled change in prime rate. Its magnitude depends
on how the uniform-shift assumption fits actual inputs.

### Reduced test and replication

Use \(D=2,M=12,A=2^e c\), with c prime in \([8192,16384)\) at
\(e=164\) and in \([16384,32768)\) at \(e=168\). Keep \(A^2=-1\bmod5\)
and \(A^4-A^2+1\ne0\bmod13\). The second condition rules out a
strike at 13 for all the columns and rows below. Use the 14 values
\(18\le s<36\) coprime to five and nine prime rows \(36<q<72\).
The alternating columns starting at 18 give seven probes and seven
targets. Across both panels, each \(c(sq)^6\) has a unique largest
prime factor c and the row q is the largest remaining prime factor.

Screen targets through 71. For eligible primes from 72 to 2,048
enumerate the k possible shifts of each active coset, tabulate
the seven-bit probe patterns and count target hits per pattern.
Independent checks using the two roots recovered each column's
strike sets. Score actual targets by reading the seven probe bits
at each prime. Break ties by increasing c and then increasing sq.

After scoring, test all targets directly through 2,048 and apply
the exact base-five sign test to survivors. Indeed \(X=-1\bmod5\),
and \(2(c(sq)^6)^2<2^e\) gives the [single-divisor proof](grid_parallel_pelldiskmiddenserectsign.md#why-a-single-sign-proves-primality).
A second sign with a different nonsquare and Python's integer
powering verified every prime.

| Measurement | Initial | Replication |
|---|---:|---:|
| Coefficients | 299 | 543 |
| Targets through 71 | 16,002 | 28,837 |
| Certified from the probes alone | 2,697 | 5,089 |
| Positive scores | 13,305 | 23,748 |
| Primes in leading tenth of positive scores | 30 / 1,330 | 26 / 2,374 |
| Starting expected count there | 15.63 | 27.33 |
| Score forecast there | 28.07 | 49.64 |
| Targets through 2,048 | 9,383 | 16,835 |
| All primes | 206 | 353 |
| Primes in leading tenth after equal coverage | 29 / 938 | 26 / 1,683 |
| Matched expectation after equal coverage | 20.59 | 35.29 |

The starting estimate divides the inverse Mertens product through
71 by \(\log N\). The forecast multiplies it by L. The replication
revealed substantial overprediction among the highest scores.
For the equal-coverage control the expectation is the observed
total number of primes times the fraction selected within each
panel. The pooled 55 primes are consistent with ordinary variation.

## Granting the full strike table except the target

Use the original \(2^{40}\) screen and the
[shared-factor probability space](grid_parallel_pelldiskmiddenserectsignyield.md#shared-factors-and-independent-residual-choices).
At each unseen p in the model, grant all column assignments and
all row shifts except the target row's. Also grant every other
cell's strike bit, including those in the target row. Conditioned
on these observations the hidden row shift is uniform on C, since
q occurs only in that row and occurs exactly once per address.
The model makes residual success draws independent after all local
trials, so the target's posterior rate really is \(r_iL\). Exact
powers of the hidden q, used in the full-size transfer above, are
outside this observation rule.

For a fixed target write \(F=\bigcup_{t\ne s}D_t\) for the other
columns in its row and \(m=5976\). When another cell is struck,
the positive part of \(a_p-b_p\) is at most \(a_p\), and this case
has probability at most \(ma_p\). With no other strike,
\(C=A^D H\setminus F\), so
\[
               a_p-b_p\le |D_s\cap F|/k .
\]
For another column t, an intersection requires the random assignment
of \((s/t)^M\) to equal a specified ratio of two roots. Its point
probabilities in H are at most \(1/k\), except for at most 40
columns giving a perfect power ratio, where they are at most
\(4/k\). This follows from the
[column interval bound](grid_parallel_pelldiskmiddenserectsignyield.md#why-the-initial-median-is-stable-inside-the-model).
Summing over at most \(h^2\) pairs of roots gives
\(\mathbf E|D_s\cap F|\le(m+120)h^2/k\).

Consequently, putting \(K=654620\), the independent quantities
\[
 Y_p=\frac{\max(0,a_p-b_p)}{1-a_p}
\]
satisfy \(\log L\le\sum_pY_p\),
\(0\le Y_p\le B=2/(K-1)\) and
\[
 \mathbf E Y_p\le
 (2m+120)\frac{K+1}{K-1}\frac{h^2}{k^2}.
\]
The deterministic bound \(h^2\le1+3[3\mid k]\) holds because the
two primitive sixth roots have equal kth powers only for \(3\mid k\).
Set \(d=3\cdot5\cdot7\cdot11\cdot13=15015\). Requiring
\(\gcd(Mk+1,d)=1\) leaves total weight 17,280 for this bound in
each complete period. For \(k>K\), summing by periods and bounding
the decreasing tail by an integral gives
\[
 \mu=(2m+120)\frac{K+1}{K-1}\,17280
       \left(\frac1{(K+1)^2}+\frac1{d(K+1)}\right)
 <0.021710
\]
as an upper bound on the summed means. The summed variances are
at most \(B\mu\). One-sided Bernstein with \(x=\log(1.024)-\mu\),
followed by a union bound over the original mask, gives
\[
 \Pr\{\max_i L_i\ge1.024\}
 \le4734622\exp\left(-\frac{x^2}{2B(\mu+x/3)}\right)
 <7.72\cdot10^{-7}.
\]

For a budget of b tests, require the decision to include each i
to be determined by its own allowed observations above, possibly
with external randomness. A fixed probe set and a separate set
of hidden targets meet this condition. Comparing scores that each
expose one another's target bits can violate it. With selection
indicators \(J_i\) and \(\sum_i J_i\le b\), sum
\(\mathbf E[J_i\,1_{L_i<1.024}\,r_iL_i]\) and add the exceptional
probability once. Since \(r_i<2.15\cdot10^{-7}\), the resulting
chance is below
\(10^{-6}+1.024\,b\cdot2.15\cdot10^{-7}\), below one half for
\(b\le2271071\). This ceiling addresses prediction under the random
model, with the underlying assumptions about marginals and residual
prime events. Direct arithmetic exclusions are verified separately.

## Replay

The default checks the large-grid contacts and the probability
bound. The two options run the smaller panels individually under
the CPU cap.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsigncontext.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsigncontext.py --panel initial
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsigncontext.py --panel replication
~~~
