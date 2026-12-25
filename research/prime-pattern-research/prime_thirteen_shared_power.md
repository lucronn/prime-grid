# How long can the 100-million-digit grid share one power?

## Protocol · December 24, 2026

The [three copies](prime_thirteen_hulls.md#the-three-copies)
supply 4,732 distinct candidates on the first and last boards.
Write $N_u=1+uF$, $F=P2^e$, $e=187940951$, with P the product
of primes from five to $10^8$. Use $u=10^{17}+n$ on the first
board and four times this on the last. The base-three Proth
exponent is $uW$ with $W=F/2$. Try computing $3^W$ for the whole
list before raising to each small u separately.

An exploratory calculation identified the first reduction at the
28th binary prefix of W and a shared interior bit run exceeding
183 million positions. Test the exact division and common run by
direct arithmetic on small examples including carries, then by
a single target-size prefix power, one shared quotient and targeted
independent residue checks on the actual boards. Avoid a full
power or a full board of expanded integers in memory.

* Include the consecutive list $u=10^{17}+14933623+6j$ for
  $0\le j<5000000$. Verify eligibility, supply, coprimality,
  the common sign, exact length and all endpoint bounds. Determine
  the best possible enrichment from enlarging the embedded wheel
  and price the per-candidate time required at matched modeled odds.
* For any prefix L write $3^L$ in radix F. Evaluate the resulting
  polynomial at $-1/u$ by rational arithmetic. Test whether its
  degree is minimal among all ratios of integral polynomials in u
  with coefficients strictly below F in absolute value and
  denominator invertible on the whole group. Predict exact
  minimality up to prefixes 39 and 49 on the small and large
  groups respectively. Check the adjoining step, fraction
  cancellations, negative coefficients and height bounds. Use
  exhaustive reduced examples and a separate construction.
* Seek a uniform degree lower bound using consecutive states on
  a successful search path. Retain the conversion from a modular
  pass to a primality proof and require a fresh independent replay.
  Test small inputs with signed ratios, powers of three, exact
  edges and wraps. Price direct common-prefix reuse separately
  from any conjectured cost of maintaining a compressed state.
  Give no time credit for a space gain by itself.
* Compare the proposed shared reduction with direct remainders on
  small controls and on reduced blocks with a range of quotient
  widths. Record the count of decisions and both timings. Require
  correctness on every result and a lower whole-search budget
  including retries and setup for a discovery claim. Keep results
  conditional on any unverified density and hardware assumptions.

Use one low-priority M4 thread. No new held-out search outcomes,
GPU, cloud work or full target-size primality tests.

### Follow-up before the interpolation and group tests

An exploratory partial fraction identity for small individual
residues at prefix 34 suggests a stronger test. Allow subtracting
an arbitrary integer polynomial in u of degree 128 from the
residues, even after multiplying all residues by a nonzero
integer of up to 32 bits. Allow coefficients with up to twice
the target bit length, and choose the polynomial after inspecting
the actual states. Test whether at most 192 of 4,732 resulting
errors can have centered magnitude below $2^{278000000}$. On the
consecutive group use prefix 44, degree 8,192, five blocks of a
million consecutive sites, and target $2^{305000000}$ outside
at most 372,930 entries. Use the factorial denominator in place
of the raw Vandermonde. Test the identity on actual reduced
grids as well as synthetic inputs, with a failed control that
omits the interpolation weights. Try to defeat the claim with
rational rather than integral predictor coefficients.

For sustained sharing compare polynomials in u, polynomials in
its reciprocal, and arbitrary ratios. Check whether nonexact
edges must persist after the first if every reduced fraction
has log height at most 39% of the group's log lcm. Evaluate
capacity and time separately.

### Second reduction protocol before reading the target windows

At prefix 28 the target replay found the common bit interval
[4,353,806, 187,940,951). At prefix 29 take the interior interval
[8,707,488, 8,707,744). The three-point interpolation bound below
predicts no three readings can match. Test whether **all** 4,732
are distinct. For the consecutive list use the aligned interval
[8,707,456, 8,707,648) and prove a multiplicity bound without
scanning the five million candidates.

Truncate the real quotient after the second term of the geometric
series for the reciprocal of the modulus. Use two independently
rounded sets of guard bits and require the same 256-bit readings.
Check all small windows against direct remainders including
insufficient guards. In a reduced-size timing panel of 250
sites compare the entire new extraction, including preparation,
to ordinary remainders with prebuilt moduli. Use the same four
sizes and eight alternating passes as for the first reduction,
taking the 256-bit slice above bit 512. At the physical width
check one site on each board by direct reduction. Use a single
low-priority CPU thread, with a budget of one minute of CPU
for the target replay. Test only this prefix. No terminal labels.

### Additional display question after seeing 4,732 distinct readings

How few consecutive positions still separate all entries in the
measured 256-bit slice? Check every possible start in this slice,
from the low bit upwards, beginning at width 13 by counting.
Report the first solution and all ties, check minimality, and
retain the two positions producing primes on both small outer
boards as examples. This is an in-sample identifier. It uses
data from a power already computed and makes no prediction about
primality. Rebuild the readings once for the viewer, require
the same digest as the first replay, and verify the slice
search independently in the browser.

## What survived one more squaring

[Compare the exact bits and inspect the four primes](https://lucronn.github.io/prime-grid/shared/)
or [explore the original three boards](https://lucronn.github.io/prime-grid/junction/#lift).

The first common division worked. A consecutive interval of
**183,587,145 bits** was identical across all 4,732 remainders.
One square and a multiplication by three later, **21 bits**
inside that interval suffice to distinguish every remainder.
Two disjoint strips of 21 bits do it independently. This rules
out merging equal states at that step. It still leaves room
for different states to share some arithmetic.

### Inputs and proof condition

Use $H=\lfloor\log_2 F\rfloor=332192750$. The
[certified leading interval](prime_thirteen_hulls.md#the-shared-screen)
sets the bit lengths and every prefix used below. Write
$W=F/2$, let $L_t$ be its first $t$ binary digits interpreted
as an integer, and put $X_t=3^{L_t}$. A step sends a residue
$r$ to $3^\beta r^2\bmod N_u$, where $\beta$ is the next bit.
The final exponent is $uW$. After processing $W$ one still has
to raise the result to $u$.

The other population uses $u=100000000014933623+6j$ for
$0\le j<5000000$. Its range lies within that of the first
board. All numbers in this list and on both outer boards have
100 million digits, are 5 modulo 12, and have no prime divisor
through $10^8$. Their odd multipliers are smaller than the
power of two in $N_u-1$. The last board absorbs a factor of four
into that power. Thus $3^{uW}\equiv-1\bmod N_u$ is necessary
by quadratic reciprocity and sufficient by Proth's theorem.
A pass would require independent replay. These calculations
left primality open. A [later divisor scan](prime_thirteen_tail.md)
ruled out 172 grid candidates and 180,749 from the list,
including one candidate in both counts.

Any common divisor of $N_u,N_v$ divides $u-v$ by taking
$vN_u-uN_v$. The five million are pairwise coprime since
their differences have magnitude below 30 million. This is
an alternative list overlapping the boards. Count its supply
separately.

### Two pairs at 130 digits

With $P=97\#/6$ and $e=255$, the 373-bit common exponent
gave a single state through step 8. From step 9 through 373,
the 4,732 residues were all different even after replacing
$r$ by $\min(r,N_u-r)$. At the private exponents the first
and last boards produced 53 and 67 primes respectively.
The iterated chain, direct Python modular exponentiation and
FLINT agreed on every decision.

| Composite seed | Column (1-based) | A | B | N | $2N-1$ | $4N-3$ |
| ---: | ---: | ---: | ---: | --- | --- | --- |
| 4,083,529,379,087,863 | 2 | 10 | 1 | prime | divisible by 3 | prime |
| 7,161,189,884,577,433 | 9 | 5 | 12 | prime | divisible by 3 | prime |

These are the only two positions prime on both outer boards.
Independent uniform sets of 53 and 67 positions on 2,366
sites would average $53\cdot67/2366=1.50$ overlaps. These
two examples give no established enrichment. The browser
repeats all 4,732 Proth tests with integer arithmetic.

## The first reduction

$L_{27}=106168635$ and $L_{28}=212337271$. The two raw powers
have 168,273,306 and 336,546,613 bits. The first lies below
every modulus. Divide the second once as $A=Fq+r$ with
$0\le r<F$. On writing $q=ut+c$ we have

$$
A=tN_u+cF+r-t.
$$

For $A<F^2$ the last three terms lie strictly between $-N_u$
and $N_u$. Add $N_u$ once if negative. All 26,760 small cases
passed, including 1,275 borrows. The physical $q$ and $r$ have
4,353,862 and 332,192,751 bits respectively. Thus $r>q$ and
no correction occurs. The quotients $t$ are distinct since
$q$ times the minimum spacing exceeds the square of the
maximum $u$.

The low $e$ bits are $(A-t)\bmod 2^e$. Independently powering
3 modulo $2^{4353900}$ gives 17290104288658756780 in the
highest 64 positions of that block. Subtracting the largest
$t$ cannot borrow across its upper boundary. The extreme
differences at the two ends of the interval of $t$ have XOR
bit length 4,353,806. Every intermediate value therefore shares
the bits in $[4353806,187940951)$. Probes also differ at bit
$e$. The five-million list has the corresponding interval
$[4353778,187940951)$ of length 183,587,173. Positions here
and below count from the least significant bit at zero.

Four full-width probes, including the endpoints of both
populations, agreed with direct GMP remainders and quotients.
Their separate remainders took 2.560363 CPU seconds in total
versus 0.313375 shared, including 0.289613 for the initial
division. This **8.17×** measurement covers a single
reduction of a precomputed power on one CPU, with moduli
provided to the baseline. Four samples give limited timing
precision.

## Reading the second reduction without expanding every remainder

$L_{29}=424674543$. Now $X=X_{29}=3A^2$ has 673,093,226 bits
and lies below $F^3$. For the slice $[a,b)$ of width $w=b-a$,
$b\le e$, the remainder agrees modulo $2^b$ with
$J=X-\lfloor X/N_u\rfloor$. Compute two common quotients
$D=\lfloor X/F\rfloor$ and $Q=\lfloor X/F^2\rfloor$.
The reciprocal expansion gives

$$
\frac{X}{1+uF}=\frac{X}{uF}-\frac{X}{u^2 F^2}
 +\frac{X}{(uF)^2(1+uF)}.
$$

The last term is below one. With $g$ guard bits let
$s=2^{a-g}$ and $x,d,q$ be the floors of $X/s,D/s,Q/s$.
The numerator $u^2 x-ud+q$ differs from $u^2J/s$ by less
than $4u^2$. Indeed the floor error and omitted term have
opposite signs and combined magnitude below one before
scaling. The three remaining truncation errors contribute
at most $1+1/u+1/u^2$ in units of $J/s$.

Divide both ends of the resulting interval by $u^2 2^g$
and take floors. If they agree, keep the low $w$ bits.
Otherwise return undecided. One can reduce $x$ modulo
$2^{g+w}$ and $d$ modulo $u2^{g+w}$ since the change in
both floors is a multiple of $2^w$. Reduce the high part
of $d$ once modulo the product of all $u$, then modulo
each $u$. This needs no coprimality among the $u$.

Of 5,832 small trials including guards as small as one,
4,597 were undecided and all 1,235 decisions correct.
Omitting $Q$ produced 389 incorrect decisions. At the target
width both 96 and 211 guard bits resolved every reading and
agreed. The extraction took 3.763126 CPU seconds including
both common quotients, with $X$ and $P$ available. The second
guard check and two direct GMP reductions were timed outside
that figure.

### Exact observations

All 256 positions in $[8707488,8707744)$ varied. The first
and last sites matched direct remainders. The replay for
the viewer gave the same digest. Values below are displayed
most significant digit first. The digest covers the step 29
readings in order of increasing $u$, 32 little-endian bytes
apiece.

~~~text
Step 28    3d59b9da3acbb57aba41dd4a456df0932d856ab3f02e6aa7095488a2b7e23742
First      978148d24bb3233ef9b595a795c5d27bd3180e5a14d58b32ac7b82c61dbd412c
Last       60f0dfb113c86dbde57c23f04f1801cc0a1680ccc1f9b718cf05844c1f5c7357
SHA-256    04289bcecc93acacfa95884550cfcbbd41395fc3d3f580b6ea58a015a6c6c8a7
~~~

Of 236 possible 21-bit strips, exactly $[8707488,8707509)$
and $[8707509,8707530)$ distinguish all 4,732 readings.
The best of 237 strips of width 20 distinguishes 4,730.
Any shorter strip is contained in a 20-bit strip. This also
proves minimality within the observed 256 positions. Python
searched widths starting at 13. The browser independently
used rolling integer codes and a direct lookup table. These
identifiers describe this data only.

### A bound on coincidences without reading the whole list

No three sites can have identical readings in the measured
256-bit strip. For the five-million list the same conclusion
holds for both $[8707456,8707648)$ and the narrower
**126-bit** interval $[8707502,8707628)$. The list therefore
has at least 2,500,000 different readings in the latter
interval without enumerating them.

Suppose $u<v<w$ share a strip $[a,b)$. For each $i=u,v,w$
write the canonical remainder as $R_i=2^b t_i+C+l_i$ with
common aligned $C$ and $0\le l_i<2^a$. Then

$$
X/N_i=X-C+2^b z_i+\epsilon_i,\qquad
\epsilon_i=R_i/N_i-l_i\in(1-2^a,1)
$$

for integral $z_i$, since $N_i\equiv1\bmod 2^b$ and
$3\nmid N_i$. Let $d=v-u$, $f=w-v$ and $\Delta=df(d+f)$.
Weight the three expressions by $uf,-v(d+f),wd$. These
sum to zero and are divisible by the stride $m$ (33 for
the boards, 6 for the list). Direct subtraction shows
the weighted sum is $-A_*$, where

$$
A_*=\frac{XF\Delta}{N_u N_v N_w}.
$$

It must be within $E=2^a v(d+f)$ of a multiple of $2^b m$,
since the positive weights sum to $v(d+f)$. Let $L,U$ be
the population endpoints. Bit lengths give
$2^{8707723}<X/F^2<2^{8707726}$. The checked inequalities

$$
2^{8707723-a}m^2>(U+1)^4,\qquad
2^{8707727-b}(U-L)^3<4mL^3
$$

imply $E<A_*$ and $2A_*<2^b m$ respectively, using
$df\ge m^2$ and $\Delta\le(U-L)^3/4$. No such multiple
exists. The bound permits two matching sites. The stronger
uniqueness on the boards came from the actual readings.

## Can one rational formula follow the whole group?

Write $K=\log_2\operatorname{lcm}_u N_u$. We use the following
lower bounds $K>K_0$.

| Group | $K_0$ | Last prefix certified minimal | Degree there | Next radix degree |
| --- | ---: | ---: | ---: | ---: |
| Both boards | 1,571,768,286,816 | 39 | 2,074 | 4,149 |
| Consecutive list | 1,660,964,030,000,000 | 49 | 2,124,638 | 4,249,276 |

The list follows by coprimality and $N_u>2^{H+56}$.
On the boards the loss from the product to the lcm is
bounded by the product of pairwise gcds, prime by prime.
Group pairs by their common $u-v$. There are 182 rows
$(A,B)$ per board. For distinct rows in the same board,
choose one orientation per unordered row pair and allow 25
signed column differences. Counting both boards costs
$2\binom{182}{2}\cdot25$ bins. A single row has 12 positive
column differences on each board. Together these use at most
$182^2\cdot25$ bins. Across boards $x-4x'$ has 61 possibilities
per ordered row pair.

Within one such bin the gcds are pairwise coprime.
A prime shared by two gcds would divide a nonzero horizontal
difference on one board, of magnitude at most $4\cdot30030\cdot12$,
contradicting the common screen. So the product in one bin
divides its fixed difference, below $2^{59}$ in magnitude.
The loss is below $59\cdot182^2(25+61)=168071176$ bits.

### Exact minimum degree in the early prefixes

At one prefix let $X=3^L$ and $r=\lfloor\log_F X\rfloor$.
Writing $X=\sum_{j=0}^r x_jF^j$ gives a ratio of degree $r$
by putting $F=-1/u$ in each modular ring and clearing $u^r$.
Consider **any** ratio $U(u)/V(u)$ of degree at most $d$
with integer coefficients of magnitude below $F$ and denominator
invertible at every site. Substituting $u=-1/F$ and multiplying
both polynomials by $F^d$ gives integers $a,b$ of magnitude
below $F^{d+1}$ with $b$ a unit modulo the lcm. The lcm
must divide $Xb-a$. If $d<r$, then $|a|<F^r\le X$ and this
difference is nonzero. The condition

$$
(X+1)F^r < 2^{K_0}
$$

makes divisibility impossible. The interval replay checks it
through each stated prefix. The next prefix fails this
sufficient test. It may still have minimal radix degree.
In 785,298 small signed lower-degree trials, 203,316 had
invertible denominators and none represented the full group.

### A bound throughout a successful chain

On a fixed group containing a prime, let $a_i/b_i$ in lowest
terms represent the common residue at each step modulo the
lcm, and put $h_i=\log_2\max(|a_i|,|b_i|)$. For a nonempty
proper prefix $L=\lfloor W/2^s\rfloor$, neither $L$ nor $L+1$
is divisible by $2^{e-1}$. When $1\le s<e-1$ we have
$v_2(L)=e-1-s$, and for $s\ge e-1$ use $0<L\le P<2^{e-1}-1$.
The order of 3 at the prime contains $2^e$, so the fraction
cannot be $0,\pm1,\pm1/3$.

Call an edge exact if the successor as a rational number is
$3^\beta(a_i/b_i)^2$. After $w$ exact edges the fraction
is $3^j(a_i/b_i)^{2^w}$ for $0\le j<2^w$. Its height is at
least $2^w$ by a nonzero valuation at any prime other than 3.
For a signed power of 3 use the same argument at 3, since its
initial exponent is outside $\{-1,0\}$. On a nonexact edge
the nonzero integer $3^\beta a_i^2 b_{i+1}-a_{i+1}b_i^2$
is a multiple of the lcm, so

$$
2h_i+h_{i+1}>K_0-2.
$$

A ratio of degree $d$ as above gives $h_i<(d+1)(H+1)$.
Taking $D=\lfloor(K_0-2)/(3(H+1))\rfloor$, a sequence
with all degrees below $D$ must have every edge exact.
But $2^w\ge D(H+1)$ for $w=39,49$ respectively. Thus every
39 transitions (40 states) on the boards reach degree at
least **1,577** and every 49 transitions on the list reach
at least **1,666,666**. This covers transitions with a
nonempty proper prefix as source.

Under the different hypothesis $h_i\le0.39K_0$ throughout,
40 or 50 transitions suffice to force a nonexact edge from
any such start. The successor has $h_{i+1}>0.22K_0-2$.
An exact edge from there would give
$h_{i+2}\ge2h_{i+1}-\log_2 3>0.39K_0$. Hence every subsequent
edge is nonexact. Summing on any such tail forces an average
height at least $(K_0-2)/3$ up to endpoint terms. Reduced
controls covered 9,420 exact paths and 562 nonzero determinants.
These are bounds on explicit rational representations.
An implicit expression may be much shorter.

## How large must individual prediction errors be?

For $X=X_t$ and $d=\lfloor\log_F X\rfloor$, choose integer
polynomials $U,V$ of degree at most $h$. Coefficients of $U$
have magnitude below $2^{2(H+60)}$. Require $V\ne0$ with
first nonzero term at degree $s\le\min(h,d-2)$, that coefficient
of magnitude below $2^{32}$ and subsequent ones below $2^{64}$.
Let $e_i$ be the centered remainder of $XV(u_i)-U(u_i)$
modulo $N_i$. These choices can depend on the observed residues.

| Group | $t$ | $d$ | $h$ | Lower bound on $\lvert e_i\rvert$ | At least this many sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| Boards | 34 | 64 | 128 | $2^{278000000}$ | 4,540 |
| List | 44 | 66,394 | 8,192 | $2^{305000000}$ | 4,627,070 |
| List, [global argument](prime_thirteen_shared_vanishing.md) | 44 | 66,394 | 8,192 | $2^{302000000}$ | 4,915,001 |

For the first two rows suppose $k=d+h+1$ sites have smaller
errors, within a single block of one million for the list.
Set $z=-1/F$ and $w_i=1/\prod_{j\ne i}(u_i-u_j)$. For any
polynomial $P_0$ of degree below $k$, Lagrange interpolation
evaluated at $z$ gives

$$
\sum_i w_i\frac{P_0(u_i)}{N_i}
 = \frac{(-F)^{k-1}P_0(z)}{\prod_i N_i}.
$$

Take $A(t)=XV(t)-U(t)$ and $P_0(t)=t^{d-s}A(t)$. Then

$$
\sum_i w_i u_i^{d-s}\frac{A(u_i)-e_i}{N_i}
=\frac{(-F)^{h+s}A(z)}{\prod_iN_i}
 -\sum_i w_i u_i^{d-s}\frac{e_i}{N_i}=T-E.
$$

The quotients on the left are integers. If $B$ is the bit
length of $X$, the leading coefficient and tail give
$1/2<|(-F)^s V(z)|<2^{33}$ and
$F^s|U(z)|<2^{2(H+60)+1+(d-2)(H+1)}<2^{B-4}$.
Thus $X/4<|(-F)^s A(z)|<2^{B+34}$. The following integer
bounds use $|w_i|\le1$, $2^{56}<u_i<2^c$ with $c=59,57$
and $2^{H+56}<N_i<2^{H+c+1}$.

| $k$ | Lower and upper bounds on $\log_2 \lvert T\rvert$ | Upper bound on $\log_2 \lvert E\rvert$ | Denominator bits at most |
| ---: | ---: | ---: | ---: |
| 193 | −53,557,106 to −53,556,169 | −54,189,022 | 1,093,152 |
| 74,587 | −23,138,022 to −22,980,619 | −23,408,331 | 20,223,738 |

The first common denominator divides the Vandermonde product
of all absolute differences. Within one consecutive block it
divides $6^{k-1}999999!$ since the index differences at a site
divide, in product, the factorials to its left and right.
Their product divides $999999!$. In both cases $T-E$ is
nonzero and smaller in magnitude than the reciprocal of the
denominator. This contradiction permits at most 192 exceptions
on the boards or $5\cdot74586$ on the list. The
[global extension](prime_thirteen_shared_vanishing.md) uses
a different choice of integer weights to reduce the list
exceptions to 84,999 at a slightly lower cutoff.

For the first two bounds one may allow rational $U$ with a
common denominator $C\le2^{2700000}$, measuring the centered
error after clearing $C$ and dividing it back out. The same
argument adds at most 2,700,000 denominator bits and still
gives a contradiction. The exact replay checked 320 integer
and corresponding rational identities. All 320 controls
omitting the interpolation weights failed.

The order limit matters. At $s=d-1$ on the boards set
$V(t)=t^{d-1}$ and

$$
U(t)=\sum_{j=0}^{d-2}(-1)^j x_j t^{d-1-j}
       +(-1)^{d-1}(x_{d-1}+Fx_d)
$$

using the radix digits of $X$. The last two terms of the
expansion combine since $Fu_i\equiv-1\bmod N_i$.
All errors are zero within the other coefficient and degree
limits. Large literal errors do not by themselves imply
incompressibility or a lower bound on compute time.

## Timing and replay

Each reduced panel used the same 250 sites, eight passes
alternating order, prebuilt moduli and a precomputed power.
Shared setup is charged. Both sides produced exactly the same
requested output. Entries are median process milliseconds.

| Bits of F | Full first reduction, direct | Shared | Wins | Second 256-bit slice, direct | Shared | Wins |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | .023 | .052 | 0/8 | .5345 | .202 | 8/8 |
| 16,384 | .131 | .084 | 8/8 | 4.6545 | .226 | 8/8 |
| 65,536 | 1.605 | .2325 | 8/8 | 37.4125 | .567 | 8/8 |
| 262,144 | 14.217 | 1.0465 | 8/8 | 220.4815 | 2.5535 | 8/8 |

The second panel compares slice extraction against computing
each full GMP remainder and keeping its slice. The largest
ratio was 86.34×, then 88.97× on a second run. A specialized
single-modulus slice algorithm could change this comparison.
Neither panel measures continued modular powering.

Use a single low-priority Apple M4 thread in this directory.
For example, run the following and substitute the program
and arguments from the table.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --no-project --python 3.12 --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 python -B -u -W error prime_thirteen_shared_power.py
~~~

| Program | Arguments | User seconds | Elapsed seconds | Peak resident bytes |
| --- | --- | ---: | ---: | ---: |
| [First reduction](prime_thirteen_shared_power.py) | default | 3.64 | 3.78 | 110,559,232 |
| First reduction | --physical | 9.54 | 9.77 | 807,993,344 |
| [Second slice](prime_thirteen_shared_window.py) | default | 2.57 | 2.65 | 69,419,008 |
| Second slice | --physical, initial reading | 15.05 | 15.23 | 1,017,004,032 |
| Second slice | --viewer, replay and export | 16.59 | 17.25 | 1,021,394,944 |
| Second slice | default, 126-bit bound added | 2.57 | 2.76 | 67,190,784 |
| [Bounds and price](prime_thirteen_shared_bounds.py) | final controls | 2.78 | 3.03 | 69,042,176 |
| [Global weights](prime_thirteen_shared_vanishing.md#independent-checks) | standard library | .20 | .22 | 18,415,616 |

The viewer option includes the physical run and updates the
embedded data in the adjacent HTML file. Its timed extraction
was 3.976333 seconds. Both runs fit the one-minute CPU budget
together. Browser checks at 320, 390, 701, 768 and 1,160 pixels
covered the bit views, last block, divider extremes and both
prime pairs. No GPU, cloud use or full-scale primality tests.

## Price at equal modeled probability

The product of $1-1/p$ over the 5,761,455 primes through $10^8$
is about 0.0304797216105867369315834 by segmented sieve.
Dividing the usual density $1/(10^8\ln 10)$ by this product
gives a **hypothetical** per-candidate rate
$1.4248636764202\cdot10^{-7}$. With independence the boards
give probability 0.0674018% and the list gives 50.9550%.
The half-probability quota is 4,864,656. Matching .5000893166957486
requires 4,865,910 attempts, or 4,915,061 at .99 relative yield.
Coprimality alone cannot establish this density or independence.
There is no new held-out yield measurement.

Even optimizing which primes are embedded has limited upside
in this model. At fixed count their density multiplier is
maximal using the smallest primes. For a Proth number here the
odd multiplier is below $\sqrt N<2^{166100000}$. The existing
product $P$ occupies at least 144,251,799 log bits. Each extra
hundred primes above the bound costs more than 2,657 bits since
$(10^8)^{100}>2^{2657}$. Thus even the best ordering fits
fewer than 823,000 more primes. Counting 2 and the separate
condition at 3 already, the additional factor in the density
is bounded above by $\exp(823000/(10^8-1))<1.008264$.

Use the [separate direct plan](prime_thirteen_magic_wheel.md#search-cost)
as the price to beat. At the central matched quota, granting
free generation, setup, private exponents and retries, and
charging just one additional proof replay, the budget is
**6.897363 days per candidate**, or 1.793935 ms per common
binary step. At the [historical scenario](quadratic_heath.md#cost-model-and-decision)
of 6.6899224 ms for a single operation, even one operation per
step would cost 342,666.32 nominal T4-years. This rate is a
scenario for comparison, with no T4 measurement here. Giving
away the first 49 of 332,192,750 prefix bits saves at most
0.00001476% under equal step cost.

Credit **0%** to the campaign. The conditional estimate stays
91,887.629500 T4-years for .5000893166957486 modeled delivery,
or 92,799.768669 for .5000892344554952 at .99 relative yield.
That plan includes setup, generation, screening, incidents,
retries, proof and independent replay subject to the earlier
supply, dependence, field GRH, yield and hardware assumptions.
The [award and verification conditions](https://www.eff.org/awards/coop/rules)
were checked December 24. No qualifying prime has been proved.

### Next decisive test

A slice can distinguish states while failing to determine
the next slice of a square. Test a **closed** update on
reduced boards with a bounded number of shared integer
quotients and per-site low bits. For each proposed update,
look for two inputs with identical retained data and different
successor slices, including a carry or reduction across the cut.
Require an exact route to the final sign and its independent
replay before extrapolating. Reject a scheme as soon as its
required full-width work per step exceeds the matched budget.
No benefit from repeating the early prefix timing alone.
