# Two random parameters, a dyadic progression and deleted Euler factors

## Protocol · 2026-12-19

Collapse the [five-parameter cube](quadratic_line_radius_strip_singular_cancel_cube.md)
to a complete geometric progression with exactly \(n=2^{23}\)
positions. Use one random translation and one random
stride, all directions \(d_i=2^i s\), \(s=1\bmod nR\),
\(R=2^{24}+1\). Set the projected translation to zero
modulo \(n\). Predict there will be one label per low
word with no carry after the 23 sections.

* Use \(D=2^{158000001}\), the earlier start and stride
  bit counts, and the first prime cutoff between
  \(2^{22}\) and 5,100,000 at which the upper wheel
  product on a \(2^{72}\) grid is below
  \(n/(332192831\log 2)\), with the upper log endpoint.
  Require the finite diagonal lower bound under
  Dirichlet GRH to exceed half including the actual
  index gaps outside the reduced wheel, every marked
  composite and proof/replay. Compare the smaller
  dyadic cutoff, the original full wheel, and charging
  the worst gap uniformly. Verify integer ceilings,
  all arithmetic timing allowances and term counts.
* Compare the 48-bit phase with adaptive binary masks
  using only Euler products with at most three individual
  factors removed. Require that at most 45 binary
  answers suffice to identify one element of every
  singleton or pair. Exhaust such patterns through
  64 positions. Check the literal factors for strides
  1, 2, 3, 6 and 9 and widths 8, 16 and 32. Seek a
  counterexample to retaining the common deleted
  factor. Check the complete projected address,
  geometric masks and centered proof at small
  heights 11 and 12 and fresh heights 13 and 14
  with the same sieve on all inputs. Challenge the
  carry rule by shifting the translation by one.
  Reject any failed identity. One low-priority thread,
  no target-size integers or accelerator runs.

After the first replay, test a further reduction from
three to two deleted factors per query. At the first
nonzero pivot from the top, the singleton or pair has
identical higher bits. Predict that suffix comparisons
with a pivot condition above that bit and ordinary
suffixes below it find the greatest marked reverse
address. Require at most \(2t-1\) queries and
\((t-1)2^t+1\) selected positions on every credited
support at widths \(2^t\) through 64. Check literal
Euler deletions at the earlier strides and widths,
including suffix shifts and the merged double deletion.
Price ordinary independent testing on the same wheel
and label distribution.

## A complete cube with one stride

Two independent random integers suffice for a
**.500000013503840** lower bound under Dirichlet GRH,
conditional on acquiring the requested Euler coefficients
exactly and completing the deterministic proof and replay.
The [five-parameter cube](quadratic_line_radius_strip_singular_cancel_cube.md)
has more margin at .555154046426. Here all higher addresses
lie on one arithmetic progression, and even the binary
readout can use ordinary Euler products with at most two
individual factors removed. The acquisition cost is open.

Put
\[
\begin{gathered}
 n=2^{23},\quad R=2^{24}+1=97\cdot257\cdot673,\quad Q=nR,\\
 L=332192807,\quad U=L+24,\quad X=2^L,\quad
 a=158000001,\quad D=2^a,\\
 J=2^{166098000},\qquad B=2^{166097000}.
\end{gathered}
\]
For \(V=\prod_{p\le Y}(1-1/p)\), compute lower and upper
numerators on the grid \(G_0=2^{72}\), starting both at
\(G_0/2\). At successive odd primes replace each numerator
\(v\) by \(v(p-1)/p\) rounded outwards. At the first crossing
of the protocol threshold the [replay](quadratic_line_radius_strip_singular_cube_rank.py)
gives
\[
\begin{aligned}
 Y&=4930693,\quad
 172041755651224960633\le G_0 V\le172041755651225280478,\\
 \lfloor G_0 n/(U\log_{\rm hi}2)\rfloor
    &=172041757815770001374,\qquad
 v_{\rm hi,prev}=172041790543235499576 .
\end{aligned}
\]
The 343,976 primes from five through \(Y\) have summed
bit lengths 7,285,016. Write \(P\) for their product,
\(m=3DP<2^{165285019}\), \(W=m/24=2^{a-3}P\).
Set \(C\) to the first integer above \(X\) congruent to
\(-1\bmod D,\ 1\bmod 3P\), and \(s_0\) to the first
integer above \(2X/m\) congruent to one modulo \(Q\).
With \(h=\lfloor(C-7)/m\rfloor\) take \(\delta=-h\bmod n\)
in \([0,n)\). Draw \(u\in[0,J), b\in[0,B)\) independently
and uniformly. Use
\[
 s=s_0+Qb,\qquad N_0=C+m(\delta+nu),\qquad
 N_i=N_0+i m s,\quad 0\le i<n .
\]
The draw consumes **41,524,375 random bytes** without
rejection, down from 103,811,250. The \(n\) labels are
distinct in each draw with \(J\) possible first labels.
All are seven modulo 24 and units through \(Y\).
The start excess over \(X\) is at most \(mnJ\), and
\(0<ms-2X\le mQB\). The cap on \(m\), \(Q<2^{48}\),
and the [rational logarithm bounds](quadratic_line_radius_strip_ternary_line.md)
give \(N_0<ms\) and
\[
 10^{99999999}<X\le(1+2i)X<N_i<
 (1+2i)X(1+2^{-300})<2^U<D^3/4 .
\]

For \(c=(C-7)/24\bmod W\), write
\(G(z)=\sum_{k\ge0}[q^{c+Wk}]E(q)^7 z^k\), where
\(E(q)=\prod_{r\ge1}(1+q^r)\) in characteristic two.
The factor \(2^{a-3}\) of \(W\) fixes 78,999,999
base-four digits of the unprojected address. The index
of \(N_i\) in \(G\) is
\[
 H_i=h+\delta+nu+i s
 =n\left(\frac{h+\delta}{n}+u+
        i\left(\frac{s_0-1}{n}+Rb\right)\right)+i .
\]
Thus the 23 binary sections give one label in each
residue \(i\), zero carry, and one affine formula for
all the higher indices. The projected first address
is at least \(2^{166907788}\) by the strict integer
cap on \(m\). Even after 23 sections, acquiring the
individual section values or their contraction remains
an open computation.

## Three readouts of the same labels

The [Eisenstein marker](quadratic_line_radius_strip_singular_riesel_window.md)
gives \(f(N)=[q^{(N-7)/24}]E(q)^7=\tau(N)/2\bmod2\)
on this class. Put \(M=Ws,\ d=(N_0-7)/24,\ A=d+(n-1)M\).
Since \(0\le d<M\), \(A<nM\). Write
\(F_j=f(N_{n-1-j})\) for \(0\le j<n\).

**One 48-bit coefficient.** The directions are
\(d_r=2^r s\). With \(\alpha\) of order \(R\) in
the [verified 48-bit field](quadratic_line_radius_strip_singular_one_word.md),
the full mask equals
\[
 \prod_{r=0}^{22}(1+(\alpha q^M)^{2^r})
 =\frac{1+(\alpha q^M)^n}{1+\alpha q^M}.
\]
Hence the answer is exactly
\([q^A]E(q)^7/(1+\alpha q^M)=\sum_j\alpha^jF_j\).
The discarded numerator term starts beyond \(A\).
For a pair \(x,y\) of distinct tags with sum \(w\),
conjugation \(z\mapsto\bar z=z^{2^{24}}\) gives
\(xy=w/\bar w\). The sum and product determine both
tags. A sum of two cannot be a singleton, since
\(w\bar w=1\) would give \(x/y\) order three and
\(3\nmid R\). Walk the allowed tags to identify the
indices and verify the decoded sum. Submit one label.

**Binary masks with up to three deletions.** For a set
\(S\) of one or two bit positions, let \(v=\sum_{r\in S}2^r\).
Then
\[
 \bigoplus_{j:\,j_r=1\ \forall r\in S}F_j
 =
 [q^{A-Mv}]
 \frac{E(q)^7}{(1+q^M)\prod_{r\in S}(1+q^{2^rM})}.
\]
Selecting the forced bits contributes \(q^{Mv}\)
and removes their binomials from the full mask.
The numerator term at \(nM\) again vanishes. All the
denominators delete actual individual factors from
seven copies of \(E\). At bit zero two copies at \(M\)
are used. Factors above the shortened coefficient
degree can be skipped. This uses only untwisted binary
questions and avoids the [twisted absorption condition](quadratic_line_radius_strip_singular_cancel_euler.md).

For \(t=23\), scan \(p=t-1,\ldots,0\) with \(S=\{p\}\)
until the first one. On a singleton or pair, exactly
one marked index has bit \(p\). The \(t-1\) questions
\(\{p,r\}\), \(r\ne p\), identify its other bits.
If all answers are zero, the only credited possibility
is a singleton at zero. Submit that index by default.
This takes at most 45 replies and
\(23n/2+22n/4=17n\) selected positions.

**Binary suffixes with up to two deletions.** Use the
same pivot scan. All higher bits coincide on a pair,
as each of their parities was zero. The selected
index is therefore the greatest marked \(j\). For a
threshold \(k\equiv0\bmod 2^{p+1}\) the filtered suffix
is
\[
 \bigoplus_{j\ge k,\ j_p=1} F_j
  =[q^{A-(k+2^p)M}]
       \frac{E(q)^7}{(1+q^M)(1+q^{2^p M})}.
\]
This follows by shifting the previous identity by a
whole number of periods. At \(p=0\) the denominator
is just \(1+q^{2M}\). Starting with zero, test higher
bits in descending order by tentatively adding each
bit to the current address and asking this suffix.
Keep a bit exactly when the answer is one. Omitting
the pivot filter here would fail on \(\{2,3\}\) at
threshold two. Once the higher bits are known, add
\(2^p\). Every potential companion is now strictly
smaller than the current address. The lower bits can
therefore use the ordinary suffix
\[
 \bigoplus_{j\ge k}F_j=[q^{A-kM}]E(q)^7/(1+q^M).
\]
Both suffix rules count indices only through \(n-1\).

With pivot \(p\), the scan takes \(t-p\) half-row
visits. Each higher bit \(i>p\) costs at most
\((n-2^i)/2\), each lower bit \(i<p\) at most
\(n-2^p-2^i\). The sum is
\((t-1)n-p2^p+1\le22n+1\), attained for the singleton
at one. The all-zero branch costs \(tn/2\). There are
at most 45 answers even on uncredited inputs. Each
schedule allows one proof attempt and independent
replay. Any failed decode or certificate ends the run.

## A finite pair bound with a smaller wheel

Assume Dirichlet GRH. Put
\[
 x_i=\frac1{V\log((1+2i)X)},\quad
 \ell=\frac1{V_{\rm hi} U\log_{\rm hi}2},\quad
 h_+=\frac1{V_{\rm lo} L\log_{\rm lo}2},\quad
 \epsilon=2^{-120}.
\]
Conditional on the stride, \(N_i\) varies along a
reduced progression of \(J\) terms with step \(mn\).
Its totient ratio is \(V\). For \(i<j\) set
\(w=u+iRb\). Enlarge the injective image to
\(0\le w<J+iRB,\ 0\le b<B\). Then
\[
 \begin{aligned}
 N_i&=C+m(\delta+i s_0+n w),\\
 N_j&=C+m(\delta+j s_0+n w+Q(j-i)b).
 \end{aligned}
\]
At fixed \(w\) with prime first label, count second
primes with step \(mQ(j-i)\). Count first primes along
the \(w\) progression with step \(mn\). All prime
divisors of \(Q\) occur in \(m\). Because \(n<2Y\),
the only new prime possible is \(p=j-i>Y\) itself.
A nonunit class in the second count contributes zero
since the labels exceed every prime of the modulus.

The [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
at the predecessor and last terms gives combined
absolute count error below \(2^{\lceil U/2\rceil+30}\)
at each stage. Every modulus is below \(2^L\),
\(U\log2<2^{28}\), and the error divided by \(B\)
is below \(2^{-300}\). The enlarged endpoints still
differ from \((1+2i)X\) or \((1+2j)X\) by less than
\(2^{-300}X\), using \(m(nJ+2nQB+n)<2^{-300}X\).
This bounds the per-term change of each log integral
by \(2^{-290}\). The rectangle factor is below
\(1+2^{-300}\). Put \(g(d)=1/(d-1)\) for prime
\(d>Y\), and \(g(d)=0\) otherwise. Consequently
\[
 \begin{aligned}
 |\Pr(N_i\ {\rm prime})-x_i|&<\epsilon,\\
 \Pr(N_i,N_j\ {\rm prime})&\le x_i x_j(1+g(j-i))+\epsilon .
 \end{aligned}
\]

Write \(\sigma=4/(22Y)\). Each prime in \((z,2z]\)
divides \(\binom{2z}z\le 2^{2z}\), giving at most
\(2z/\log_2 z\) such primes. Sum over \(z=2^rY\),
\(r\ge0\), to obtain \(\sum_{p>Y}1/p^2\le\sigma\).
Using \(p(n-p)\le n^2/4\), the total pair correction is
\[
 H=h_+^2\sum_{Y<p<n}\frac{n-p}{p-1}
 \le (nh_+)^2(1+1/Y)\sigma/4 ,
\]
where the sum runs over primes. Charging the worst
gap to every pair loses the half bound.

A composite mark has the form \(pf^2\) with \(p\)
prime and \(f>Y\) coprime to \(mn\). For \(f\le2^{60}\)
divide the endpoints by \(f^2\), replace the class
by its product with \(f^{-2}\bmod mn\), and use the
same GRH count. Even the accumulated endpoint errors
divided by \(J\) are below \(\epsilon\). The log
denominator allows a factor \(L/(L-120)\), with
the predecessor shift absorbed in the error. Until
\(Y^2\) the cofactor is prime. Above this use the full
inverse-square tail. For \(f>2^{60}\), sum the bound
\(1/f^2+1/J\) through \(2^{\lceil U/2\rceil}\).
This yields a per-position upper bound
\[
 e=h_+\frac{L}{L-120}\left(\sigma+\frac1{Y^2-1}\right)
       +2^{-60}+2\epsilon .
\]

If \(K\) denotes the prime count, charge any marked
composite and all \(K\) outside one or two. Apply
\([1\le K\le2]\ge K-\binom K2\) with the same \(x_i\)
in both moments, as in the [one-word calculation](quadratic_line_radius_strip_singular_one_word.md).
The success floor is
\[
 \frac12+\frac{n\ell^2}2-
 \frac{\max(|1-n\ell|,|1-nh_+|)^2}2
 -ne-n^2\epsilon-H .
\]
The mean interval is contained in
\([1.00000001258150,1.00000008482872]\).
The diagonal gain exceeds \(5.96046462\cdot10^{-8}\),
the mean penalty is below \(3.60\cdot10^{-15}\),
the composite and rounding debit below
\(3.688211\cdot10^{-8}\), and the new gap correction
below \(9.218697\cdot10^{-9}\).

| Wheel or pair sensitivity | Lower bound rounded down |
| --- | ---: |
| \(Y=2^{22}\) | .499944929665836 |
| \(Y=4930693\) with worst gap uniformly | .499999921316907 |
| \(Y=4930693\) with summed gaps | .500000013503840 |
| Original \(2^{25}\) wheel, pair calculation | .492260430869086 |

The last row uses the [independent wheel interval](quadratic_line_radius_strip_singular_one_word_check.py)
and the earlier \(a=117510945\) so the endpoint
conditions fit. These are deterministic comparisons
of sufficient bounds. They use no fitted labels,
independence of positions, or empirical significance
tests. The tiny surplus assumes exact responses.

## Proof, cost and controls

For the selected \(N\), require \(V_{(N+1)/4}=0\bmod N\)
for \(V_j=(2+\sqrt3)^j+(2-\sqrt3)^j\). Write
\((N+1)/D=Dc'+r,\ -D/2\le r<D/2\), and require
\(c'=0\) or \(r^2+4c'\) nonsquare. The
[centered proof](quadratic_line_radius_strip_singular_riesel_window.md)
is necessary and sufficient independent of GRH
because \(N<D^3/4\). Use the half-trace ladder and
an independent ordinary trace replay. For
\(p=U-a-1,\ z=a-2\), each path needs at most
\(2p+z=506385657\) squares, saving 40,489,056 per
path against the earlier height. Together they use
\(8p+3z=1867542629\) linear operations.

At 6.6899224 ms per square with fused linear operations,
the two paths cost 78.41854 projected T4-days.
Charging 1 ms per linear operation gives 100.03362
days rounded up. Reserve 75 days for wheel construction,
sampling, setup, lookup, gap tests, certification and
retries, plus 1 ms per selected visit. Every input,
section, field operation, intermediate series and
delivery must fit the remaining seconds shown below.

| Schedule | Visits | Fused seconds | Separate linear seconds |
| --- | ---: | ---: | ---: |
| One 48-bit word | 8,388,608 | 18,272,249 | 16,404,707 |
| 45 binary masks | 142,606,336 | 18,138,032 | 16,270,489 |
| 45 binary suffixes | 184,549,377 | 18,096,089 | 16,228,546 |

At equal prices the masks allow 361,566–403,067 seconds
per query and the suffixes 360,634–402,135. For direct
testing, independently redraw \((u,b,i)\) each time
with uniform \(i\). Both endpoint rates
\(\ell-\epsilon,h_++\epsilon\) give **5,814,540**
trials for half odds using outward logarithm bounds.
Charging the primary path on all trials, one independent
replay, 1 ms per trial and the reserve gives
**624,614–811,346 projected T4-years**. The earlier
[direct comparison](quadratic_line_deep.md) for another
family is 252,934–253,125 T4-years. The arithmetic
rates and setup reserve are assumptions. No full-size
coefficient or eligible prime has been obtained.

The [finite replay](quadratic_line_radius_strip_singular_cube_rank.py)
exhausted all 2,793 singleton and pair supports through
64 positions. Both decoders succeeded and the suffix
visit bound was attained at each width. Direct multiplication
of the seven individual Euler factors at every degree
agreed with pentagonal coefficients and the requested
bit masks on 372 tests, including 144 double deletions.
Keeping the common factor failed in 205 tests. All
1,308 suffix checks and 336 merged double deletions
agreed.

For the miniature progression take \(m=15D,\ R=17\),
\(n=8,16,\ C=8m+D(2D^{-1}\bmod15)-1\), \(u=0,1\),
\(s=1+nRb,\ b=1,2\). Both proof paths and the gap
test agreed with trial division on all labels. Sparse
mask expansion, the geometric recurrence and divisor
parity agreed. Shifting the translation by one caused
one carry in every row.

| Heights | Rows | Visits | Prime visits | Extra marks | Rows with one or two marks |
| --- | ---: | ---: | ---: | ---: | ---: |
| 11, 12 | 16 | 192 | 48 | 6 | 3 |
| 13, 14 | 16 | 192 | 40 | 5 | 7 |

The toy checks test identities on equally screened
labels. They provide no discovery-rate estimate. The
new wheel bound and acquisition cost still need
independent validation. The next test is to compute
the suffix contraction with two deleted factors using
the affine higher indices, accounting for the cost of
constructing all retained Euler inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_rank.py
~~~

Two low-priority M4 runs used .37 and .56 CPU seconds,
.40 and .59 wall seconds, with peak RSS 26,198,016 and
26,263,552 bytes. Total .93 CPU and .99 summed wall
seconds, including the suffix follow-up. No target
powers, GPU, cloud or training.
