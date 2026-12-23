# Moving the second interval in the inverse calculation

## Protocol · 2026-12-20

Use the [padded progression and slot tags](prime_norm_half_lottery_pull.md).
For any dyadic strip modulus \(D\ge N\) dividing \(G\),
test whether the scaled residue \(j\) is exactly the
word at a translation \(Dj\) of the second parameter
interval. At the physical sizes use \(D=N\) and
\(D=4\cdot2^{2p}\) with \(p=110730960,110730961,110730962\).
Test the relation between adjacent scales, including
all carries, signs, cyclic wraps and cancellations.
The smaller strip modulus here need only give a
translation, without a common low parameter across slots.

* Allow the second interval origin to move by
  \(0\le e\le N/64\). Check that every choice gives
  exactly the same guarded target at \(j=0\). Do not
  transfer guards to other coefficients. Test whether a
  short list of common functions of \(j\), combined
  linearly with coefficients depending on \(e\), could
  represent the parity of the entire family. Require a
  lower rank bound after binary cancellation for **every**
  draw. Aim above \(2^{578000}\) at the original scale
  and \(2^{55000000}\) at \(D=N\).
* Use the two endpoints added or removed at each step.
  Each event fixes a unique \(j\). Apply the
  [uniform rectangle estimate](prime_norm_half_uniform.md)
  at a finer modulus to locate events in each coarse
  column class. A prime-researcher suggested a single
  affine reduction for all collisions between events,
  including the two different parity branches. Check
  the resulting modulus loss, the case of opposite
  endpoints of the same slot, rank of first differences
  and the role of the address tag. Keep the single
  fixed origin question separate.
* On \(N=16,32,64,128\), take \(G=N^2/2,2N^2,4N^2\)
  and \(D=N,4N,16N\) whenever \(D\mid G\). Use four
  slots with strides \(N/4,N,3N\), starting at
  \(3N^2/4-3,3N^2/4,3N^2/4+5\). Use every integer
  \(0\le e\le N/8\) for these **unguarded** rows.
  Compare the direct inverse, explicit strip and
  adjacent differences as complete binary words with
  parity and powers \(1,3,5\) at natural cubic-field
  addresses. Independently check every translated
  coefficient on the smallest size by summing the
  original quadratic. Demand errors from using the
  unscaled quotient, dropping an endpoint and using
  the wrong stride between scales. Measure surviving
  parity, full-word support and binary ranks. Check
  multiplicity bounds directly on the actual small
  collision sets, without extrapolating miniature ranks.
* At \(N=64,128,\ G=2N^2\) choose the first four
  origins at or above \(3N^2/4\) with
  \(96(E+G)+31=5\bmod25\) and take stride 25. Compare
  all origins through \(e=N/64\) to positive norm counts.
  Check that an endpoint outside this band can change
  the answer on the unguarded panels. Require one
  failure to reject any claimed identity. No prime
  prediction fitting or target-size search.

Also check the limit of arguments using only residue
classes common to all odd derivatives \(16t+3\).
Compare all orbits and all compatible coarse classes
at \(R=2^r,\ 4\le r\le10\). Test a formal reassignment
of rows preserving the unscaled data. Such arrays must
be distinguished from real quadratic inputs.

## Result

A whole family of intervals gives the same desired
word. At the original strip size, even its **parity**
as a function of interval origin and scaled residue has
binary rank at least \(2^{578017}\). The estimate holds
at every allowed anchor and slope. It excludes tabulating
a short common linear basis for the entire family.
Neither a single centered tape's support nor the cost of
the desired column follows from this rank.

### Translation and the guarded column

Write \(k=166096420,\ s=k-20,\ N=2^s,\ G=N^2/2^{17}\)
and \(J_e=[-N/2+e,N/2+e)\cap\mathbb Z\).
Use \(a_\epsilon(v)=6v^2+(6\epsilon-1)v+\epsilon\),
\(b(t)=8t^2+3t\), \(E_i=E+iF\) and
\(n=2^w,\ 23\le w\le25\) from the
[padded sampler](prime_norm_half_lottery_pull.md).
In particular \(v_2(F)=d-4\ge111059511\)
and \(d\le k-457\). For \(v\in J_0,\ t\in J_e\)
keep each term with \(D\mid a_\epsilon(v)+b(t)-E_i\),
where \(N\le D\mid G\). Put
\[
 R=G/D,\quad q_2=(a_\epsilon(v)+b(t)-E_i)/D\bmod R,\quad
 j=q_1=-q_2/(16t+3)\bmod R.
\]
Let \(P_e(j)\) be the XOR of the tags of all these
terms at position \(j\). Since \(8D^2=0\bmod G\),
\[
 P_e(j)=
 \bigoplus_{\substack{i,\epsilon,\ v\in J_0,\ t'\in J_e+Dj\\
            a_\epsilon(v)+b(t')=E_i\bmod G}}\gamma_i .
\]
Replacing \(D\) by \(4D\mid G\) takes exactly every
fourth column, including the zero column. At \(D=N\)
this is the block index of the inverse in the earlier
one-term calculation.

For \(0\le e\le N/64\), every omitted second parameter
has degree at least \(8(31N/64)^2-O(N)>N^2\).
Both degrees together inside the box are below
\(3.629N^2\). Because \(.749N^2<E_i<N^2\), every
nonzero wrap at \(j=0\) has absolute offset below
\((3.629-.749)2^{17}<393217\), inside the existing
inert guard cover. Thus \(P_e(0)\) is constant and
exact. Translations by \(Dj\) in the other columns
have no such guarantee.

### How many endpoint events can coincide?

Take the parity bit and form rows of first differences
\(P_e+P_{e+1}\) for \(0\le e<N/64\).
Only \(t=-N/2+e\) and \(t+N\) occur. A channel
consists of an endpoint side, a branch and a slot.
At each \(e\) each channel has at most one event,
since \(a_\epsilon\) permutes residues modulo \(D\)
and \(N\le D\). Its position \(j\) is unique.
There are at most \(4n\) events per row.

For a pair of distinct events at the same \((e,j)\),
write the parameters as \(v,t\) and \(v',t+u\),
with \(u=0,\pm N\). The term \(16uDj\) vanishes
modulo \(G\), so
\[
 a_{\epsilon'}(v')-a_\epsilon(v)+16ut+8u^2+3u
             =F(i'-i)\pmod G.                                  \tag{1}
\]
In the same slot at the same endpoint the same branch
would give \(v'=v\). For different branches put
\(x=12v+6\epsilon-1,\ x'=12v'+6\epsilon'-1\).
Then \(24(a'-a)=x'^2-x^2\), \(v_2(x'-x)=1\)
and \(x+x'\ne0\) modulo three. Divisibility by
\(4G\) of this short nonzero sum is impossible.

In every other case put \(c=v_2(a'-a)\).
For the same slot at opposite endpoints \(c=s\).
For different slots \(c=d-4+v_2(i'-i)<s\),
since \(v_2(i'-i)\le24\). Thus \(111059511\le c\le s\).
Fix the two channels.

* In the same branch, fix \(\delta=v'-v\), of
  valuation \(c\) by the odd difference quotient.
  Then \(a'-a\) is affine in \(v\) of slope \(12\delta\).
* In different branches, fix \(S=x+x'\), of
  valuation \(c+2\). Then \(a'-a=(S^2-2Sx)/24\)
  is affine of slope \(-S\). For a realizable sum,
  \(v'\) is a fixed integer minus \(v\).

In either case there are fewer than \(16N/2^c\)
choices, using \(|\delta|<N,\ |S|\le12N+10\).
The slope has valuation \(c+2\). For a solvable (1)
divide by \(2^{c+2}\), obtaining
\(v=\lambda t+\mu\bmod Q\) with \(Q=G/2^{c+2}\).
Here \(\lambda\) is even, since \(2^{c+3}\mid16u\).
Substitute in the first strip congruence modulo
\(\min(D,Q)\). The result as a function of \(t\)
has odd difference quotient from \(b(t)\), hence
one possible residue. Both moduli are at least
\(N/2^{19}\), giving at most \(2^{13}\) lifts for
the endpoint in its band and \(2^{19}\) for \(v\)
in its full interval. They determine \(v',j,e\).
Consequently the total number of ordered collisions
is smaller than
\[
     (4n)^2 2^{s-111059511+4+13+19}<2^{55037000}.
\]
This deterministic reduction was independently
derived and checked by a prime-researcher.
Discarding every multiple cell costs at most this
many events, since \(m\le m(m-1)\) for \(m\ge2\).

### A nonzero difference in every coarse column class

Take \(D_*=2^{2\cdot111019983}\). For every
\(j_0\bmod D_*/D\) a channel's events with
\(j=j_0\bmod D_*/D\) are exactly the points of
\[
               a_\epsilon(v)+b(t+Dj_0)=E_i\bmod D_* .
\]
Apply the [uniform estimate](prime_norm_half_uniform.md)
on lengths \(N,N/64\). Multiplying by three changes
the first variable to \(-3v\) or \(3v+1\), both
odd-step progressions. Per channel and class the count
is \(2^{110152828}(1+\theta)\), \(|\theta|<2^{-88}\).
Even the **global** collision bound cannot exhaust any
one of these classes. Every class therefore has a
nonzero parity difference at some actual \(j\).
This counts the union of columns across origins.

A basis of the difference rows covers every column
appearing anywhere in those rows. Each basis row
covers at most \(4n\) columns, and taking differences
cannot increase the rank of the original parity matrix.
Its binary rank is therefore at least \(D_*/(4nD)\).

| Strip \(\log_2 D\) | \(\log_2 R\) | Bits of covered classes | Rank at least, \(\log_2\), width 25 |
|---:|---:|---:|---:|
| 166,096,400 | 166,096,383 | 55,943,566 | 55,943,539 |
| 221,461,922 | 110,730,861 | 578,044 | 578,017 |
| 221,461,924 | 110,730,859 | 578,042 | 578,015 |
| 221,461,926 | 110,730,857 | 578,040 | 578,013 |

A representation \(\sum_{\ell\le r}f_\ell(e)g_\ell(j)\)
over the binary field requires at least that many
terms. The bound applies if the full word is carried
by vector-valued functions of one argument with scalar
coefficients of the other, by projection onto parity.
The one desired column has rank at most one.

### What transfers to a single origin

A prime-researcher found a limitation of the unscaled
support argument. Modulo \(2^h\mid R=2^r\), the map
\(j\mapsto-(16t+3)j\) is independent of \(t\)
exactly when \(16j=0\bmod2^h\). Across all these
coarse tests one can recover only the totals on
orbits of multiplication by \(1+16\mathbb Z\) up to
a common permutation. Each nonzero orbit is specified
by the valuation and at most four initial bits of the
odd part. Its defining class is itself one of these
coarse tests. Including zero gives
\(1+1+2+4+8(r-3)=8r-16\) orbits for \(r\ge4\).

For arbitrary unscaled data, assign the entire word at
each \(q_2\) to a derivative so that \(j=-q_2/(16t+3)\)
is the least representative of its possible orbit.
All such derivatives are available as residue classes.
This preserves every unscaled coefficient and every
common coarse sum, with at most \(8r-16\) occupied
scaled positions. The assignment ignores the actual
relation between \(v,t\) and the slot. A stronger
single-origin result has to exploit that relation.

### Replay and price

The [replay](prime_norm_half_lottery_translate.py)
uses the [one-thread runner](prime_norm_half_mix.md).
All 227,259 inverse coefficients, 3,672 independent
direct counts of tagged coefficients, 1,809 decimations
and 80 protected counts passed. Using the raw residual
changed 15,113 coefficients. Dropping an endpoint
changed 1,964 rows, using step two changed 1,755
decimations, and unprotected origins changed 964
target words. Among 16,976 events, 13,906 cells
survived as parity differences and 15,159 as words.
Of 1,871 unordered collisions, 1,139 tested the
affine lift. Another 670 had zero degree difference
and 62 fell outside its divisibility or size conditions
on these miniature grids. The 315 rank comparisons
passed. Totals of the difference and original parity
ranks were 1,898 and 2,158. All 4,057 common-class
checks passed, with 2,032 formal inputs assigned to
280 positions across the seven sizes.

One low-priority M4 run used **1.96 CPU seconds**,
2.06 wall seconds and 60,375,040 bytes peak RSS.
No cloud, accelerator or target primality tests.
Even at one bit per term and 320 decimal GB/s
the original-scale linear basis would take over
\(2^{577950}\) years to write. The conditional
[discovery and proof budget](prime_norm_half_lottery_pull.md)
still requires the full reader to fit 16,025,674–
17,574,657 seconds at 25 bits. No measured saving on
the [direct 50% estimate](prime_near_precision.md).
