# Reading prime positions from one rounded sum

The **low 123 bits of the nearest integer** to either of two explicit
sums give the exact prime count in the [screened list](paired_band.md).
For up to four primes those bits also give all their positions. The
first sum uses Wilson factorials and the second uses Bernoulli numbers.
The rule is deterministic. [Replay](proth_wilson_signal.py)

The coefficient calculation and the first 256 normalized **2-adic**
bits worked on 8,192 archived positions. Computing the **real**
rounding at prize size remains open. The two operations differ because
the tiny rational remainder carries the prime indicators in the
2-adic calculation.

## A code with four power sums

Write \(B=5^{24}2^m,\ m=332192752,\ N=Bv,\ n_v=N+1\), with
\(v=1+6j<2^{30}\). The list has 7,826,559 entries. Number them in
increasing order starting at \(x=1\). Use the prime \(q=7826561\) and
nonnegative representatives in the code
\[
 c_v=1+2^{23}\sum_{j=1}^4(x^j\bmod q)\,2^{25(j-1)}.
\]
The low 23 bits of the sum of the codes of the primes give their
count since there are fewer than \(2^{23}\) entries. When the count
is at most four, each subsequent 25-bit block gives one power sum
because \(4q<2^{25}\). Reduce these sums modulo \(q\) and use Newton's
identities to obtain the monic polynomial with those labels as roots.
This requires division only by integers 1 through 4 in the field.
Factoring this polynomial recovers the labels. The code occupies
\(23+4\cdot25=123\) bits. Above four primes the count still survives
any carries into the upper blocks.

## Wilson and Bernoulli sums

Use \(\mathcal B_d\) for the Bernoulli numbers with
\(\mathcal B_1=-1/2\), and \(\mu\) for the Möbius function. Set
\[
 W_v=\frac{N!}{N+1},\qquad
 L_v=\sum_{d\mid N}\mu(N/d)\mathcal B_d,\qquad
 \delta_v=[n_v\text{ prime}].
\]
For \(Z_v=W_v\) or \(L_v\), the following are both true.
\[
 Z_v+\delta_v/n_v\in\mathbf Z,\qquad
 Z_v\equiv0\pmod{2^m}\quad\text{in }\mathbf Z_2.                 \tag{1}
\]

Wilson's theorem gives the first statement for \(W_v\) on prime inputs. For a
composite \(n_v=ab\) with \(1<a<b\), both factors occur in \(N!\).
For an odd square \(a^2\), use \(a\) and \(2a\). The 2-adic valuation
of \(W_v\) is \(N-s_2(N)\), where \(s_2\) is the
population count, and \(s_2(N)\le86\).

Every contributing \(d\) in \(L_v\) is even and divisible by
\(2^{m-1}\). The von Staudt–Clausen theorem gives
\[
 \mathcal B_d\equiv-\sum_{p-1\mid d}\frac1p\pmod1
\]
over primes \(p\). A prime with \(p-1\mid N\) occurs with total
weight \(\sum_{p-1\mid d\mid N}\mu(N/d)\), which equals one for
\(p-1=N\) and zero otherwise. Thus \(L_v\) has the same real
fractional part as \(W_v\). The 2-adic congruence follows below.

Let \(S=\sum_v c_v Z_v\). By (1) the integer \(J_v=Z_v+\delta_v/n_v\)
satisfies \(J_v\equiv\delta_v\bmod2^m\) since \(n_v\equiv1\bmod2^m\).
Also \(0<c_v<2^{122}\), giving
\[
 0\le\sum_v c_v J_v-S=\sum_v c_v\delta_v/n_v
     <2^{23+122}/B<1/4.
\]
Thus the nearest integer to \(S\) is exactly \(\sum c_v J_v\).
Its low 123 bits give the packed sum. Equivalently read the first
124 bits of \(\{S/2^{123}\}\), add one to that unsigned window,
shift right by one and reduce modulo \(2^{123}\). The extra bit
implements rounding even when the fraction crosses zero.

## Shared coefficients and arithmetic progression sums

For positive odd \(w\) define
\[
 E_w=\mathcal B_{Bw}-\mathcal B_{Bw/2}
      -\mathcal B_{Bw/5}+\mathcal B_{Bw/10}.
\]
Separate divisors 2 and 5 from the squarefree divisors in \(L_v\).
Then
\[
    \sum_v c_vL_v=\sum_w A_w E_w,\qquad
    A_w=\sum_{\substack{v=wt\\\gcd(t,10)=1}}\mu(t)c_v.
\]
The inner sum uses only listed \(v\). Already \(E_w\bmod1\)
contains just the negative reciprocals of primes \(1+Bh\) with
\(h\mid w\) and \(5\nmid w/h\). In fact the four terms force \(p-1\)
to have the full 2-part and 5-part of \(Bw\). Their reciprocal sum
is below \(w/B\) for \(w<2^{30}\). As in (1), the nearest integer to
\(E_w\) modulo \(2^m\) gives their count.

Each \(v\) is coprime to six. Excluding 5 leaves at most seven
distinct prime divisors because \(7\cdot11\cdot13\cdot17\cdot19\cdot
23\cdot29\cdot31>6\cdot2^{27}-5\). Factoring the small \(v\)'s and
enumerating these divisors takes at most **1,001,799,552** signed
updates for the full archive. Each \(|A_w|<2^{145}\). Storing
20 bytes for each possible \(w\) coprime to six through
\(V=6\cdot2^{27}-5\) would use just under 5 GiB for that table
alone. The four Bernoulli indices are multiples of \(B/10\) with
multipliers at most \(10V<2^{33}\).

For a digit producer it suffices to give every
\(\mathcal B_d/2^{123}\bmod1\) to circular error \(2^{-280}\).
There are fewer than \(2^{32}\) terms before merging, each weighted
by less than \(2^{122}\). Thus the induced error in \(S\bmod2^{123}\)
is below \(2^{32+122+123-280}=1/8\), within the rounding margin.
Direct exact evaluation has exponential size. Even the smallest
possible index \(d\ge B/10>2^{332192803}\) gives
\[
 |\mathcal B_d|=\frac{2d!\,\zeta(d)}{(2\pi)^d}
    >\left(\frac{\sqrt{d/2}}{2\pi}\right)^d.
\]
Its numerator alone has more than \(2^{332192830}\) bits.

## A separate population for symbolic summation

One can instead sum over all \(2^{27}\) positions \(0\le j<2^{27}\).
The original smoothness filter marked 76,229,717 positions eligible.
The wider interval restores multipliers excluded by that filter,
which can add primes. It needs a separate prime-density model.
The following identities allow any prime count.
[Pool data](../pool.json) · [Eligibility calculation](../pool.cpp)

At \(j=0\) the input has exactly 100,000,000 decimal digits and
is divisible by 17. All \(j\ge1\) give 100,000,001 through 100,000,009
digits by monotonicity and interval logarithms at \(v=7,V\).
For a weight \(j^k\), \(0\le k\le4\), the coefficients become
\[
   A_{w,k}=\sum_{\substack{t\le V/w\\ t\equiv w\bmod6\\5\nmid t}}
                \mu(t)\left(\frac{wt-1}{6}\right)^k
                \qquad((w,6)=1).
\]
For fixed \(\lfloor V/w\rfloor\) and \(w\bmod6\) this is polynomial
in \(w\) of degree at most four. Its coefficients use prefix sums
of \(\mu(t)t^a\) in the indicated classes. There are at most
\(2\lfloor\sqrt V\rfloor=56754\) distinct quotients by separating
\(w\le\sqrt V\) and larger \(w\). This reduces the formal problem
to weighted Bernoulli sums on intervals in arithmetic progressions.
For this population the 28 low bits of the rounded unweighted sum
recover any count through \(2^{27}\), since the total reciprocal
error is below \(2^{27}/B\). Differences of two prefixes give
interval counts. Given a positive total, at most 27 further prefix
counts locate a prime by binary search. This requires a way to
evaluate the real rounding for those sums.

For recovery from a single sum one can pack ordinary integer power
sums with successive widths \(28,29,56,83,110\) bits. The count fits
the first block in every case. If the count is at most four, the
other blocks recover all the \(j\)'s by Newton's identities. For
these weights the total reciprocal error is below \(2^{27+306}/B\).
The previous 123-bit coding and its coefficient bounds apply to the
screened archive.

## What 2-adic interpolation computes

For \(2^s\mid d\), \(s\ge4\), a universal odd 2-adic constant \(C\)
gives
\[
 \mathcal B_d\equiv\tfrac12+Cd\pmod{2^{2s+1}},\qquad
 C=-\tfrac35-\sum_{\substack{j\ge6\\j\ {\rm even}}}
                         \frac{2^{j-1}\mathcal B_j}{j}.           \tag{2}
\]
Congruence here means that the difference has the indicated
valuation. The Bernoulli polynomial multiplication formula at \(1/2\)
gives
\[
 (1-2^{d-1})\mathcal B_d=
           \tfrac12\sum_{j=0}^d \binom dj 2^j\mathcal B_j.
\]
The correction on the left has valuation \(d-2\ge2s+1\).
On the right the terms \(j=1,2,4\) together give
\[
          -3d/5+2d^2/45+d^3/15-d^4/90.
\]
Only the linear term contributes at this precision. The other odd
indices vanish. For even \(6\le j<2^s\), use
\[
 \binom dj=-\frac dj\prod_{a=1}^{j-1}(1-d/a).
\]
The product differs from one by a multiple of
\(2^{s-\lfloor\log_2(j-1)\rfloor}\). By von Staudt–Clausen,
\(v_2(\mathcal B_j)=-1\). Replacing the product by one therefore
incurs valuation at least
\[
 2s+j-2-v_2(j)-\lfloor\log_2(j-1)\rfloor\ \ge\ 2s+1.
\]
For the inequality check \(j=6,8\) directly and use
\(2\log_2 j\le j-3\) thereafter. For \(j\ge2^s\) the original
terms have valuation at least \(j-2\) and the linear terms at least
\(s+j-2-v_2(j)\), both sufficient. The linear tail converges and
every term starting at \(j=6\) has even numerator after reduction.
This proves (2).

The constant half cancels in \(L_v\). With \(s=m-1\) this gives
\[
 L_v\equiv C\varphi(Bv)\pmod{2^{2m-1}},\qquad
 E_w\equiv C(2Bw/5)\pmod{2^{2m-1}}.
\]
Both right sides have valuation at least \(m+1\). The first
\(m\) digits of \(L_v/2^{m-1}\) therefore agree with
\(C5^{23}\varphi(10v)\). This calculation uses the small \(v\)
and a universal slope. Recovering the low bits of the rounded
integer still requires the real remainder \(-\delta_v/n_v\),
whose 2-adic valuation on a prime is zero.

## Checks

* At \(B=5\cdot2^m\) for \(m=5,6,7\) the replay used respectively
  11, 5 and 5 consecutive multipliers \(v=1,7,\ldots\). It computed
  full factorials and exact Bernoulli rationals and checked (1),
  (2) after filtering, each four-term count, and each merged sum.
  These small spacings permitted a three-bit window for each code
  bit's sum. All 21 prefix decodings agreed with direct primality
  tests. The counts zero through four occurred 7, 2, 3, 5 and 4 times.
* Six planted cases at \(m=160\) checked the single 124-bit
  window, including the over-cap count of five. These use the
  fractional parts supplied by synthetic labels.
* For the wider interval the replay checks all three digit endpoints
  and the divisor 17. On 32 consecutive positions it compares each
  of the five coefficient formulas with direct divisor updates.
* On the first 8,192 restored positions through \(v=484849\),
  35,458 updates produced 13,567 table entries, with maximum
  magnitude of 126 bits. Combining repeated indices left 51,948
  nonzero weights. Three moments of the indices agreed with
  independent Jordan totient products of \(10v\).
* For that prefix the low 256 bits of \(\sum_v c_vL_v/2^{m-1}\)
  are given below in hexadecimal. The replay used (2) through
  \(j=272\) and checked through \(j=320\). The omitted terms of
  \(C\) have valuations \(j-2-v_2(j)>256\). The real rounding
  step over those positions remains unevaluated.

      181feb1754bc90b0a67e59a9fcb3399a83ae33f96f336f4da9e1d5b310290728

Run the bounded replay with

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_wilson_signal.py
