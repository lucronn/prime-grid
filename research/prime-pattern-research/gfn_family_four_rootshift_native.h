// Called from the serial replay after the middle square, before its inverse columns.
// Keep the standalone inverse as the reference. Feed the pitched values into the carry.
void folded_inverse(U* plane, const Compact* table) {
    const int q = table->first[0].value;
    constexpr int width = 32;
    std::vector<U> pitched(size);
    const auto offset = [](int i) {
        return (i%4096/width)*512*width + (i/4096)*width + i%width;
    };
    for (int i=0; i<size; ++i) pitched[offset(i)] = plane[i];
    for (int base=0; base<4096; base+=16) {
        auto address = pitched.data()+offset(base);
        S scratch[8192];
        detail::ColumnWords sent[512];
        for (int lane=0; lane<512; ++lane)
            detail::column_phase<true,true,false>(address,address,table,q,scratch,lane,sent,false);
        for (int lane=0; lane<512; ++lane)
            detail::column_phase<false,true,false>(address,address,table,q,scratch,lane,sent,true);
        for (int lane=511; lane>=0; --lane)
            detail::column_phase<false,true,false>(address,address,table,q,scratch,lane,sent,false);
    }
    columns<true>(plane,table);
    int differences = 0;
    for (int i=0; i<size; ++i) {
        const U got = pitched[offset(i)];
        const int64_t delta = int64_t(S(got))-S(plane[i]);
        assert(delta%q==0);
        if (q>last_variable && i<size/2) {
            assert(S(got)>=(1<<30)-q && S(got)<=2LL*q-(1<<30)-1);
            differences += delta!=0;
        } else {
            assert(!delta);
        }
        plane[i] = got;
    }
    if (q>last_variable) {
        assert(differences>0);
        std::cout << "Revised representatives " << q << ' ' << differences << '\n';
    }
}
