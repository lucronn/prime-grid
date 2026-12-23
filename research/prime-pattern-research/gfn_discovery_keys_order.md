# Ranking cells after deleting competing keys

Freeze the [axis messages](gfn_discovery_keys_audit.md), public data and
coins. Each score uses its own two keys. Use a fixed tie order. Deleting
a competitor must preserve the order between any two remaining rows.
For each row i in this check choose an odd seed pair \(e_i\), one seed
exclusive to each axis. Let \(D_i\) contain all rows with a key carrying
both seeds. Write \(d_i=|D_i|\), \(D=\sum_i d_i\), \(L=\max_i d_i\)
and \(c=\min_{z\ge0}(z+\#\{i:d_i>z\})\) over integer z.

For a fixed r-set S delete \(D_S=\bigcup_{i\in S}D_i\). Require
\(S\cap D_S=\varnothing\). If its last member i has original rank v
and surviving rank w then \(w\le v\le w+|D_S|\). For odd moments the
extra sets have \(w\le t<v\). For even moments the missed sets have
\(v\le t\) and \(w>t-|D_S|\). In both cases the distance from the
boundary, respectively \(v-t\) or \(t+1-v\), is between one and
\(d_i+\sum_{j\in S\setminus\{i\}}d_j\).

Put \(m=\min(n,t+rL)\) for odd r and \(m=t\) for even r, with
\(0\le t\le n\). Fix the other \(r-1\) members R among the first m.
At most \(z+\sum_{j\in R}d_j\) ranks qualify when \(d_i\le z\).
Count every larger-degree candidate once. Minimizing in z and
summing over R bounds changes by
\[
 c\binom m{r-1}+D\binom{m-1}{r-2}.
\]
Omit the second term for singletons. For \(t<r\) there are no changes.

For a second singleton bound, process in rank order every i with
rank at most t after deleting its own \(D_i\). At most \(t-1\) earlier
members lie outside \(D_i\), so avoid their colors from a palette of t.
Each earlier row in the same color carries the later chosen pair in
one key. Those pairs are distinct since each row lacks its own pair
inside either key. The first row has at most \(2\binom52=20\) internal
pairs. Thus at most \(21t\) rows qualify.

## Exact controls

The [checker](gfn_discovery_keys_order.py) tested 720 permutations and
64 binary score vectors on six products from two shared axes, with all
seven quotas. It excluded 43 of 63 nonempty subsets for internal
conflicts. Strict orders gave 2,880 and 4,320 outside changes at orders
one and three and 4,320 and 288 inside changes at orders two and four.
Tied scores gave 256, 320, 416 and 42 respectively.

Two tied cells attain the singleton shell and the two-row color limit
when the first carries one internal pair, the second row's pivot.
In a separate order put four rows first and give each a distinct
carrier below them. At \(t=4\) five of the six pairs in the first four
miss the conservative two-slot lower cutoff. The first term alone is
four, so the degree contribution matters.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_keys_order.py`.
The final M4 check used .04 CPU / .06 elapsed seconds and 18,071,552
bytes peak RSS. It tested ranking counts only. No discovery time credit.
