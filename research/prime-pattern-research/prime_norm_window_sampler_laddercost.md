# Two proof deadlines for segmented cubic sampling

At a 70-million-bit screening cutoff the two-attempt plan allows
**10 ms per visited band plus 800 µs per added bit of cutoff
exponent**. The resulting conditional one-year success floor is
.50112038. At 250 µs per added bit, a 57.4-million-bit cutoff
suffices. Both assume Dirichlet GRH, the slower projected T4
calendar, and a source of screening information at those prices.
Finding that source remains open.

The [previous schedule](prime_norm_window_sampler_meter.md)
allowed 306 µs per bit. The new schedule spends the initial
.03 seconds per position on an exact screen through \(2^{32}\),
prices later bands only on positions still clear, and uses
ordered marks retained for every position in a completed segment.
The previous bound on the number of binary group queries applies
to its own interface. Here the price includes producing, reading
and retaining each visited response.

## Schedule

Use the [short cubic segments and stationary coefficient walk](prime_norm_window_sampler_thin.md).
For width \(w\le2^{16}\), segment \(j\) has labels
\[
 o+m\{j2^{50}K+a+(1+b)i+ci^2+di^3\},\qquad
 K=2^{219000000},\quad 0\le i<w .
\]
The same disjoint ranges work with different widths. Use fewer than
1,024 segments in total, 109,500,000 initial random bytes and 28,786
bytes per transition. The movement contraction is
\(\lambda<3.014\cdot10^{-9}\), with per-step tape loss below
\(2^{-128}\).

After the initial screen, at exponent \(u=32\) and each later
endpoint query the count in \((2^u,2^v]\) modulo 16, where
\[
 v=\min(h,u+\max(\lceil\sqrt{32u}\rceil,\lceil u/32\rceil)).
\]
Stop at the first nonzero response. A position still clear at
\(h\) is marked. Since \(v\le2u\), charge the
[first occupied band wrap](prime_norm_window_sampler_scalar.md)
over all potential segments. Its total probability is below
\(4\cdot10^{-9}\) for every row below. All subsequent calculations
use exact marks.

Read completed segments in order and attempt proofs on the first
two marks of the first \(n\) segments. Stop on success, with one
independent replay. Only if the entire prefix has zero marks,
extend through at most \(s\) more segments and try the first mark
there. A failed prefix attempt ends eligibility for the extension.
Check the time allowance before each operation and preserve enough
time for the next proof and its replay. Once a primary fails,
check the tighter deadline before continuing. The proof charges
all potential screens in the prefix against its two-proof budget
\(T_2\) and the whole draw against its one-proof budget \(T_1\).
On the complement of these two overloads every credited path fits.

Use the [proof-dependent deadlines](prime_norm_window_sampler_spacing.md)
with 75 days reserved, 10,800 setup seconds, 120 input seconds,
.031 seconds per position including the initial screen, and .25
seconds per transition. Charge .001 seconds per unfused linear
operation and the \(35.73/26.11\) multiplier on the T4 square
projection for both primaries and replay. All later screening and
associated work must fit the price \(.01+10^{-6}x(v-u)\) seconds
per visited band, where \(x\) is in microseconds.

## Ordered outcomes in a segment

Let \(M\) mean marked, \(P\) prime and \(F=M\setminus P\).
Use the [four-site bounds](prime_norm_window_sampler_thin.md#four-address-probabilities)
with prime rates \(p_-,p_+\), mark rates \(\ell,m_+\) and
false mark rates \(g=\ell-p_+\), \(f=m_+-p_-\). For costs we
also need joint mark events with unequal cutoffs. Fixing up to
three previous labels on the coefficient lines works independently
of their cutoffs. All gap primes lie in the wheel and the
averaged additive endpoint on a line extension is below \(2^{-180}\)
for each prime or mark rate.

For the mark rates at \(80u\le D=218999000\), apply orders
78 and 79 of the [anchor estimate](prime_norm_window_sampler_mix.md)
directly. The eligible reciprocal sum is below 17, the gap
\(17^{79}/79!\) is below \(10^{-7}\) times the product, and
\(79\lfloor D/80\rfloor+48-219000000<-180\).
At larger exponents use the two-sided error arrays. The resulting
upper and lower survival rates are
\[
 U_u,L_u=\frac{(1\pm E^\pm)e^{-\gamma}}
 {V_{\mp}(u\ln2\mp1/(2u\ln2))}.
\]
With at most four distinct labels the joint product bounds have
an additive \(2^{-176}\) allowance on either side, including
subtractions for \(F\). The rates are all at most one.

Read only the nonempty symbols of one segment. Write \(A,B,C,D_f\)
for the probabilities that the word begins with \(P,F,FP,FF\)
respectively. Put \(N_k=\binom wk,\ \epsilon=w^3 2^{-170}\).
Then
\[
\begin{aligned}
 A&\ge a=wp_- -N_2m_+p_+-\epsilon,\\
 B&\le b=wf-N_2\ell g+N_3m_+^2f+\epsilon,\\
 C&\ge c=N_2gp_--2N_3m_+fp_+-\epsilon,\\
 D_f&\le d=N_2f^2+\epsilon .
\end{aligned}
\]
For a prime subtract every earlier mark. For a false mark also
add back each pair of earlier marks. For an ordered \(FP\) pair
subtract any additional mark before the prime, giving two placements
per triple. Bound \(FF\) by counting all pairs of false marks.
These pointwise inequalities allow multiple marks at any positions.

With future success values \(0\le y_1\le y_2\le1\) for one or two
remaining attempts, the exact two-attempt value on independently
drawn segments is
\[
 y_2+(1-y_2)A-(y_2-y_1)B+(1-y_1)C-y_1 D_f .
\]
The one-attempt value is \(y_1+(1-y_1)A-y_1B\).
With \(e=1-a-b\), lower updates are therefore
\[
 y'_1=a+ey_1,\qquad y'_2=a+c+(b-c-d)y_1+ey_2 .
\]
The replay checks \(e>0,\ b>c+d\). Both updates are increasing
in the continuation values and preserve order. Initialize at the
end of the prefix with \(y_1=0,\ y_2=a_t(1-e_t^s)/(1-e_t)\),
where subscript \(t\) denotes the extension law. With
\(G=(1-e^n)/(1-e)\), the starting credit is
\[
 (a+c)G+\frac{(b-c-d)a}{1-e}(G-ne^{n-1})+e^ny_2 .
\]
Restore the stationary walk by replacing cuts one at a time. Two
live states suffice, each with centered prefix and suffix norms at
most \(1/2\). Charge \((n+s-1)(\lambda/2+\text{tape loss})\),
the wrap debit, both overloads and the earlier execution allowance
\(.002102+2^{-60}\).

## Fourth moments of stopped costs

Let \(B_u\) denote cumulative band cost through the band starting
at \(u\), and \(B_{u^-}\) the preceding cumulative cost. Put
\[
 \mu_r=\sum_u U_u(B_u^r-B_{u^-}^r).
\]
Replacing \(U_u\) by \(L_u\) gives \(\mu_r^-\). Stopped costs at
one position have nested survival indicators. Expanding their powers
gives the displayed increments with nonnegative coefficients. Joint
costs at up to four sites use products of these moments with the
endpoint allowance above.

For one segment let \(A_*=wB_{\rm final}\) and
\(\delta=2^{-160}\). The mean is at most \(w\mu_1+\delta A_*\).
Using falling factorials, variance and centered fourth moment are
bounded respectively by
\[
\begin{aligned}
 V&=w\mu_2+(w)_2(\mu_1^2-(\mu_1^-)^2)+\delta A_*^2,\\
 Q&=w\mu_4+(w)_2(4\mu_1\mu_3+3\mu_2^2)
       +6(w)_3\mu_1^2\mu_2+(w)_4\mu_1^4+\delta A_*^4 .
\end{aligned}
\]
For a nonnegative total \(X\), its raw fourth moment dominates
the centered fourth. Indeed \(\mathbb EX\,\mathbb EX^3\ge
(\mathbb EX^2)^2\), and \(4t^2-6t+3>0\) for
\(t=\mathbb EX^2/(\mathbb EX)^2\).

For \(r\) successive segments of one width and level let \(Z_i\)
be their centered costs, \(J=\lambda/(1-\lambda)\) and
\(L=A_*\sqrt{VQ}\). Then
\[
\begin{aligned}
 \mathbb E(\textstyle\sum_i Z_i)^4\le{}&
 rQ+3r(r-1)V^2+rJ(8L+6Q)\\
 &+12r^2JL+12(r+r^2)J^2 A_*^2V .
\end{aligned}
\]
For ordered distinct times, put \(\rho_{ij}=\lambda^{j-i}\).
A cube with a singleton costs at most \(\rho_{ij}L\), and two
squares at most \(V^2+\rho_{ij}Q\). At three times \(i<j<k\)
with the first term squared, condition the last centered endpoint
on time \(j\). This gives \(\rho_{jk}L\) by Cauchy–Schwarz.
Time reversal handles the last square. For a middle square,
condition both endpoints, giving
\(\rho_{ij}\rho_{jk}A_*^2V\). At four times the same argument
gives \(\rho_{ij}\rho_{kl}A_*^2V\). Summing geometric gaps with
multinomial factors \(4,6,12,24\) yields the bound.

Divide the fourth root by the positive gap between \(T_2\) and
the upper prefix mean and raise to the fourth power for the
prefix overrun debit. For \(T_1\), add the two fourth roots by
Minkowski and use the gap over the full mean. The zero-extension
row conservatively charges both tails.

## Results

The prefix column gives segments × width. The extension width
is always 32,768. Cutoffs are in millions of bits. Each floor is
rounded down and includes all the charges above.

| Prefix | Extra segments | Cutoffs | µs per bit | Net floor |
| ---: | ---: | ---: | ---: | ---: |
| 768 × 16,384 | 0 | 70 | 250 | .51612192 |
| 624 × 16,384 | 256 | 70, 60 | 790 | .50130967 |
| 624 × 16,384 | 320 | 70, 70 | 800 | .50112038 |
| 640 × 16,384 | 256 | 68, 60 | 770 | .50209200 |
| 740 × 16,384 | 240 | 62, 62 | 650 | .50188504 |
| 840 × 16,384 | 180 | 60, 60 | 550 | .50200287 |
| 840 × 20,480 | 180 | 58, 58 | 350 | .50072363 |
| 912 × 24,576 | 108 | 57.4, 57.4 | 250 | .50027378 |

At 800 µs the prefix and full allowances are 3,458,276.03 and
10,062,462.30 seconds. The respective upper means are below
2,752,824 and 5,576,232 seconds. The overrun debits are below
.00470350 and .00004786. The extension contributes .01037349
before charges. A probe at the same price with 608 prefix
segments and 256 extra segments at 60 million only reached
.49979430. At 250 µs a 57.35-million probe with 896 segments
of width 24,576 and 124 extra segments reached .49998378.

For expected work on the ideal exact walk, the independent
probability of reaching zero-based prefix segment \(i\) is at
most \(\bar e^i+i b\bar e^{i-1}\), with
\(\bar e=1-w\ell+N_2m_+^2+\epsilon\) bounding no marks.
It requires zero marks or a single false mark. Reaching extension
segment \(j\) costs at most \(\bar e^n\bar e_t^j\). Add
\(i\lambda/2\) or \((n+s)\lambda/2\) for the respective walk
comparisons. A reach indicator has covariance with the next
segment cost at most \(\lambda\sqrt V/2\), or with a visit or
increment count at most \(\lambda/4\) times that count's cap.

At 800 µs this bounds expected work by 7,013,241 positions,
12,155,452 band visits, 2,209,640,948 exponent increments and
1,888,394 seconds for the later bands. At 57.4 million and
250 µs, the respective bounds are 5,355,958 positions,
9,283,016 visits, 1,664,392,975 increments and 508,648 seconds.
These expectations use exact marks before deadline truncation.
The one-year claim still depends on the price assumptions.

The [192-bit replay](prime_norm_window_sampler_laddercost.py)
checked the closed form by direct backward updates on all eight
plans. Synthetic controls covered 6,561 ordered words, 729 weighted
prefix and extension paths, and 3,279 paths of a stationary walk.
Six low-priority M4 calculations used 4.77 CPU seconds, 5.03
summed wall seconds and at most 89,767,936 bytes RSS. All inputs
were analytical rates and synthetic symbols.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_laddercost.py
~~~
