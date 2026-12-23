#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <numeric>
#include <vector>

using U = uint64_t;
using Wide = unsigned __int128;
constexpr int low = 77137927, high = 90999986, limit = high/457;
constexpr int split_at = 450, axis_max = high/split_at;
constexpr int bins = 54;
constexpr int bucket_count = 1 << 17;

struct Point {
    int a, b, norm;

    Point conjugate() const {
        return b ? Point{b,a,norm} : *this;
    }
};

Point multiply(Point x, Point y) {
    int a = x.a*y.a-x.b*y.b;
    int b = x.b*y.a+x.a*y.b;
    if (a <= 0) {
        int tmp = a;
        a = b;
        b = -tmp;
    }
    assert(a > 0 && b >= 0 && a*a+b*b == x.norm*y.norm);
    return {a,b,x.norm*y.norm};
}

struct Image {
    Point z;
    int left, right;
};

struct Axes {
    std::vector<Image> images = {{{1,0,1},-1,-1}};
    std::vector<int> small, large, smooth = {0}, left, right;
    int prime_end = 0;

    void include(Point p) {
        (p.norm < split_at ? small : large).push_back(int(images.size()));
        images.push_back({p,-1,-1});
    }

    int join(int i, int j) {
        Point z = multiply(images[i].z,images[j].z);
        images.push_back({z,i,j});
        return int(images.size())-1;
    }

    void expand(int parent, size_t start) {
        for (size_t j=start; j<small.size(); ++j) {
            int f = small[j];
            if (images[f].z.norm > axis_max/images[parent].z.norm) break;
            int child = parent ? join(parent,f) : f;
            smooth.push_back(child);
            expand(child,j);
        }
    }

    Axes() {
        std::vector<bool> prime(limit+1,true);
        for (int p=2; p*p<=limit; ++p) {
            if (prime[p]) {
                for (int j=p*p; j<=limit; j+=p) prime[j]=false;
            }
        }
        include({1,1,2});
        for (int r=5; r<=limit; r+=4) {
            if (prime[r]) {
                int x=1, y=int(std::sqrt(r));
                while (x*x+y*y != r) {
                    if (x*x+y*y < r) ++x;
                    else --y;
                    assert(x < y);
                }
                include({x,y,r});
                include({y,x,r});
            } else {
                int p = int(std::sqrt(r));
                if (p*p == r && p%4 == 3 && p != 3 && prime[p]) include({p,0,r});
            }
        }
        prime_end=int(images.size());
        assert(small.size() == 88 && large.size() == 17836);
        expand(0,0);
        auto by_norm = [&](int a, int b) { return images[a].z.norm < images[b].z.norm; };
        std::sort(smooth.begin(),smooth.end(),by_norm);
        left=smooth;
        right=smooth;
        right.insert(right.end(),large.begin(),large.end());
        for (int i : large) {
            int p=images[i].z.norm;
            if (p > high/p) break;
            for (int j : smooth) {
                if (images[j].z.norm > high/p/p) break;
                left.push_back(j ? join(i,j) : i);
            }
        }
        std::sort(left.begin(),left.end(),by_norm);
        std::sort(right.begin(),right.end(),by_norm);
        std::reverse(right.begin(),right.end());
    }
};

struct Field {
    U q, negative_inverse = 1, radix, radix2;

    explicit Field(U prime) : q(prime) {
        assert(q > high && q < (U(1)<<36));
        for (int i=0; i<6; ++i) negative_inverse *= 2-q*negative_inverse;
        negative_inverse = -negative_inverse;
        assert(q*negative_inverse == U(-1));
        radix = (Wide(1)<<64)%q;
        radix2 = Wide(radix)*radix%q;
    }

    U mul(U x, U y) const {
        Wide t = Wide(x)*y;
        U k = U(t)*negative_inverse;
        U h = U((t+Wide(k)*q)>>64);
        return h >= q ? h-q : h;
    }

    U power(U x, U n) const {
        U y=radix;
        while (n) {
            if (n&1) y=mul(x,y);
            x=mul(x,x);
            n>>=1;
        }
        return y;
    }
};

struct Shell {
    std::vector<int> base;
    std::vector<uint16_t> first;
    std::vector<uint8_t> paired;

    Shell() {
        int size=0;
        for (int x=0; x*x<=high; ++x) {
            int lo=x*x >= low ? 0 : 1+int(std::sqrt(low-1-x*x));
            int hi=int(std::sqrt(high-x*x));
            base.push_back(size-lo);
            size += hi-lo+1;
        }
        first.resize(size);
        paired.resize(size);
    }

    int index(Point z) const {
        assert(low <= z.norm && z.norm <= high);
        return base[z.a]+z.b;
    }

    void strike(Point z, int j) {
        auto& q=first[index(z)];
        if (!q) q=uint16_t(j);
    }
};

struct Sweep {
    const Axes& axes;
    Shell shell;
    std::vector<U> values, inverse;
    std::vector<int> head, previous;
    U probes=0, matches=0;

    explicit Sweep(const Axes& graph) : axes(graph), values(graph.images.size()),
        inverse(graph.right.size()), head(bucket_count), previous(graph.left.size()) {}

    static int bucket(U x, U q) {
        return int((std::min(x,q-x)*11400714819323198485ULL)>>(64-17));
    }

    void run(U q, U root, U target, int number) {
        Field f(q);
        assert((Wide(root)*root+1)%q == 0);
        U im=f.mul(root,f.radix2);
        U goal=f.mul(target,f.radix2);
        values[0]=f.radix;
        for (int i=1; i<axes.prime_end; ++i) {
            Point z=axes.images[i].z;
            U x=f.mul(z.a,f.radix2)+f.mul(f.mul(z.b,f.radix2),im);
            if (x >= q) x-=q;
            assert(x);
            for (int bit=0; bit<22; ++bit) x=f.mul(x,x);
            values[i]=x;
        }
        for (size_t i=axes.prime_end; i<values.size(); ++i) {
            const Image& image=axes.images[i];
            values[i]=f.mul(values[image.left],values[image.right]);
        }
        U acc=f.radix;
        for (size_t j=0; j<axes.right.size(); ++j) {
            inverse[j]=acc;
            acc=f.mul(acc,values[axes.right[j]]);
        }
        acc=f.mul(goal,f.power(acc,q-2));
        for (size_t j=axes.right.size(); j-- > 0;) {
            inverse[j]=f.mul(acc,inverse[j]);
            acc=f.mul(acc,values[axes.right[j]]);
        }
        assert(acc == goal);
        std::fill(head.begin(),head.end(),-1);
        size_t count=0;
        for (size_t j=0; j<axes.right.size(); ++j) {
            Point y=axes.images[axes.right[j]].z;
            int stop=high/y.norm;
            while (count < axes.left.size()) {
                int id=axes.left[count];
                if (axes.images[id].z.norm > stop) break;
                int slot=bucket(values[id],q);
                previous[count]=head[slot];
                head[slot]=int(count++);
            }
            int start=1+(low-1)/y.norm;
            U key=inverse[j];
            for (int t=head[bucket(key,q)]; t>=0; t=previous[t]) {
                int id=axes.left[t];
                Point x=axes.images[id].z;
                if (x.norm < start) break;
                ++probes;
                if (values[id] != key && values[id] != q-key) continue;
                Point z=multiply(x,y);
                shell.strike(values[id] == key ? z : z.conjugate(),number);
                ++matches;
            }
        }
    }
};

struct Summary {
    int32_t singles=0, repeat=0, histogram[bins]={};
};

struct Inventory {
    std::array<Summary,3> rows;
};

void report(Sweep& study, int split, const char* path, const char* leading_path) {
    const auto& axes=study.axes;
    Shell& shell=study.shell;
    std::vector<Inventory> data(axes.large.size());
    std::vector<std::array<int32_t,3>> leading;
    if (leading_path) leading.resize(axes.large.size());
    std::array<int,3> hits{}, singles{}, pairs{}, both{}, same{};
    for (int n : shell.first) {
        hits[1] += n && n<=split;
        hits[2] += n>0;
    }
    auto count = [&](Point z, std::array<int,3>& sums) {
        int id=shell.index(z);
        assert(!shell.paired[id]);
        shell.paired[id]=1;
        int index=shell.first[id];
        sums[0]++;
        sums[1] += !index || index>split;
        sums[2] += !index;
    };
    for (size_t i=0; i<axes.large.size(); ++i) {
        Point x=axes.images[axes.large[i]].z;
        std::array<int,3> one{};
        for (int id : axes.smooth) {
            Point y=axes.images[id].z;
            if (y.norm > high/x.norm) break;
            if (y.norm <= (low-1)/x.norm) continue;
            Point z=multiply(x,y);
            count(z,one);
            int a=shell.first[shell.index(z)], b=shell.first[shell.index(z.conjugate())];
            if (x.norm==457 && x.a<x.b) {
                both[0]++;
                both[1] += (!a || a>split) && (!b || b>split);
                both[2] += !a && !b;
                same[1] += a && a<=split && a==b;
                same[2] += a && a==b;
            }
        }
        for (int k=0; k<3; ++k) {
            data[i].rows[k].singles=one[k];
            singles[k]+=one[k];
            if (leading_path) leading[i][k]+=one[k];
        }
        for (size_t j=i; j<axes.large.size(); ++j) {
            Point y=axes.images[axes.large[j]].z;
            if (y.norm > high/x.norm) break;
            Point xy=multiply(x,y);
            std::array<int,3> two{};
            for (int id : axes.smooth) {
                Point z=axes.images[id].z;
                if (z.norm > high/xy.norm) break;
                if (z.norm > (low-1)/xy.norm) count(multiply(xy,z),two);
            }
            for (int k=0; k<3; ++k) {
                pairs[k]+=two[k];
                // A tie includes the square and the two conjugate generators.
                if (leading_path && x.norm < y.norm) leading[j][k]+=two[k];
                if (i==j) data[i].rows[k].repeat=two[k];
                else {
                    assert(two[k]<bins);
                    data[i].rows[k].histogram[two[k]]++;
                    data[j].rows[k].histogram[two[k]]++;
                }
            }
        }
    }
    for (int k=0; k<3; ++k) {
        int zero=341103-hits[k]+singles[0]-singles[k]+pairs[0]-pairs[k];
        std::printf("Stage %d zero %d singles %d pairs %d strikes %d both457 %d same457 %d\n",
                    k,zero,singles[k],pairs[k],hits[k],both[k],same[k]);
    }
    static_assert(sizeof(Inventory)==3*(2+bins)*4);
    std::ofstream out(path,std::ios::binary);
    out.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(Inventory));
    out.write(reinterpret_cast<const char*>(shell.first.data()),shell.first.size()*2);
    out.close();
    assert(out);
    if (leading_path) {
        std::ofstream counts(leading_path,std::ios::binary);
        counts.write(reinterpret_cast<const char*>(leading.data()),leading.size()*sizeof(leading[0]));
        counts.close();
        assert(counts);
    }
}

int main(int argc, char** argv) {
    assert(argc==2 || argc==3);
    Axes graph;
    Sweep study(graph);
    std::printf("Small, primes, smooth, left, right, images %zu %zu %zu %zu %zu %zu\n",
                graph.small.size(),graph.large.size(),graph.smooth.size(),
                graph.left.size(),graph.right.size(),graph.images.size());
    int n=0, split=0;
    U q, root, target;
    while (std::scanf("%llu %llu %llu",&q,&root,&target)==3) {
        ++n;
        if (q < (U(1)<<32)) split=n;
        study.run(q,root,target,n);
    }
    assert(std::feof(stdin) && n && n<=65535);
    std::printf("Primes, probes, matches %d %llu %llu\n",n,study.probes,study.matches);
    report(study,split,argv[1],argc==3 ? argv[2] : nullptr);
}
