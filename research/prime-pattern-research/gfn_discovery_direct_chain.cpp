#include "gfn_discovery_direct_chain.h"

namespace {
constexpr int cap = 16384;

void report(const Image& data, const Draws& draws, bool tiled) {
    int count = 0;
    for (int i=0; i<length; ++i) {
        const U start = tiled ? Grid::source(i) : U(i);
        const int stride = tiled ? plane : length;
        U any = 0;
        S record[fields+3] = {i,draws[i],draws[(i+1)%length]};
        for (int j=0; j<fields; ++j) {
            const U word = data[start+j*stride];
            record[j+3] = S(word);
            any |= word;
        }
        if (any) {
            assert(++count<=cap);
            assert(fwrite(record,sizeof(record),1,stdout)==1);
        }
    }
    const int end = -1;
    assert(fwrite(&end,sizeof(end),1,stdout)==1);
}
} // namespace

int main() {
    Image data(length*fields);
    Draws draws(length);
    int count = 0;
    assert(fread(&count,sizeof(count),1,stdin)==1 && count>0 && count<=cap);
    int last = -1;
    for (int k=0; k<count; ++k) {
        S row[fields+1];
        assert(fread(row,sizeof(row),1,stdin)==1);
        const int i = row[0];
        assert(last<i && i<length);
        for (int j=0; j<fields; ++j)
            data[Grid::source(i)+j*plane] = U(row[j+1]);
        last = i;
    }
    assert(getchar()==EOF);
    fill(draws,20261221502ULL & 0xffffffffu);
    square(data);
    report(data,draws,true);
    execute<1>(data,draws,0,data);
    report(data,draws,true);

    fill(draws,20261221503ULL & 0xffffffffu);
    square(data);
    report(data,draws,true);
    Image output(length*fields);
    standalone(data,draws,output);
    report(output,draws,false);
}
