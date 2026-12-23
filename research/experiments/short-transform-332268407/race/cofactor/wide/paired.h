// Pack the two progressions into one strike. Offset q shares the same
// inverse wheel and depends only on m and the sieve prime, never start.
std::vector<Strike> strikes(U p, U max_m, bool paired) {
    require(paired, "paired kernel requires two progressions");
    const auto small=primes();
    std::vector<Strike> table;
    for (U m=1; m<=max_m; ++m) {
        for (U s:small) {
            U step=2*W(p)*m%s;
            U inv=inverse(wheel%s,s);
            U delta=step ? (s-inverse(step,s))*inv%s : UINT32_MAX;
            U lanes=1;
            while (lanes*s<256) lanes*=2;
            for (U i=0; i<lanes; ++i)
                table.push_back({s|(inv<<16),UINT32_MAX/s,delta,(lanes<<16)|i});
        }
    }
    return table;
}
