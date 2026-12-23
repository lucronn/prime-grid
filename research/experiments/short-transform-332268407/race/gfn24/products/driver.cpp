#include "gpu.h"
#include <set>

constexpr U side=128, maxHits=16384, probeSize=256;
constexpr U tile=8192;

std::vector<U> readRow(U maxCount) {
    U n;
    require(bool(std::cin>>n) && n && n<=maxCount,"invalid input length");
    std::vector<U> values(n);
    for (auto& v:values) require(bool(std::cin>>v),"invalid row");
    return values;
}

W multiply(W a,W b,W q) { return (Big(a)*b)%q; }

struct Runner {
    Gpu& gpu;
    std::vector<U> axes,active;
    cl_kernel join,direct,inverted;
    cl_mem ks,bases,hits,count,checks,params,signs,pairs,counts;
    cl_mem index,coefficients;
    U groups;

    cl_mem allocate(size_t size,void* initial=nullptr) {
        cl_int err;
        auto mem=clCreateBuffer(gpu.context,initial ? CL_MEM_COPY_HOST_PTR : CL_MEM_READ_WRITE,
                                size,initial,&err);
        success(err);
        return mem;
    }

    Runner(Gpu& g,const std::vector<U>& a,const std::vector<U>& b)
        :gpu(g),axes(a),active(b),join(g.kernel),groups((b.size()+126)/127) {
        require(axes.size()==256 && axes.back()==1,"missing reference");
        for (U id:active) require(id<side*side && id%side<side-1,"bad pair");
        ks=allocate(tile*sizeof(U));
        bases=allocate(axes.size()*sizeof(U),axes.data());
        hits=allocate(maxHits*sizeof(Hit));
        count=allocate(sizeof(U));
        checks=allocate(probeSize*512*sizeof(W));
        cl_int error;
        inverted=clCreateKernel(gpu.program,"inverted",&error);
        success(error);
        for (auto method:{join,inverted}) {
            gpu.kernel=method;
            gpu.arg(0,ks);
            gpu.arg(1,bases);
            gpu.arg(2,hits);
            gpu.arg(3,count);
            gpu.arg(4,checks);
        }
        // If k=uy+r and m*(1+2^25*r)+1=y*D then y^(-1)=2^25*m*u+D (mod q).
        // Each y and r has a single entry, shared by all k in that class.
        std::vector<Hit> metadata;
        std::vector<W> entries;
        for (U j=side;j<256;++j) {
            U y=axes[j];
            metadata.push_back({y==1 ? 0 : UINT32_MAX/y,U(entries.size())});
            for (U r=0;r<y;++r) {
                W v=1+stride*r;
                mpz_class residue((unsigned long)(v%y)),m,modulus(y);
                if (y>1 && !mpz_invert(m.get_mpz_t(),residue.get_mpz_t(),modulus.get_mpz_t())) {
                    entries.push_back(0);
                    continue;
                }
                W t=y==1 ? 0 : y-m.get_ui();
                W d=(t*v+1)/y;
                require(d*y==t*v+1 && d<(W(1)<<40),"bad inverse table");
                entries.push_back((t<<40)|d);
            }
        }
        index=allocate(metadata.size()*sizeof(Hit),metadata.data());
        coefficients=allocate(entries.size()*sizeof(W),entries.data());
        gpu.arg(6,index);
        gpu.arg(7,coefficients);
        direct=clCreateKernel(gpu.program,"direct",&error);
        success(error);

        std::vector<unsigned char> table;
        std::vector<Row> rows;
        for (U b:axes) {
            U d=b/(b&-b);
            rows.push_back({b,d,d==1 ? 0 : UINT32_MAX/d,U(table.size())});
            for (U r=0;r<d;++r) {
                int v=symbol(1+stride*r,d);
                table.push_back(v==1 ? 0 : v==-1 ? 1 : 2);
            }
        }
        params=allocate(rows.size()*sizeof(Row),rows.data());
        signs=allocate(table.size(),table.data());
        pairs=allocate(active.size()*sizeof(U),active.data());
        counts=allocate(tile*groups*sizeof(U));
        gpu.kernel=direct;
        gpu.arg(0,ks);
        gpu.arg(1,params);
        gpu.arg(2,signs);
        gpu.arg(3,pairs);
        gpu.arg(4,U(active.size()));
        gpu.arg(5,hits);
        gpu.arg(6,count);
        gpu.arg(7,counts);
        gpu.kernel=join;
    }

    ~Runner() {
        gpu.kernel=join;
        clReleaseKernel(direct);
        clReleaseKernel(inverted);
        for (auto mem:{ks,bases,hits,count,checks,params,signs,pairs,counts,index,coefficients})
            clReleaseMemObject(mem);
    }

    void audit(const std::vector<U>& primes,const std::vector<Hit>& found,bool inverse) {
        std::vector<W> data(primes.size()*512);
        gpu.read(checks,data.size(),data.data());
        std::vector<Hit> expected;
        for (size_t i=0;i<primes.size();++i) {
            W q=stride*primes[i]+1;
            const W *v=&data[i*512];
            W radix=(Big(1)<<64)%q;
            W undo=power(radix,(inverse ? exponent : exponent/2)-1,q);
            W lift=multiply(power(undo,129,q),power(radix,128,q),q);
            W actual[256],all=1;
            for (U j=0;j<256;++j) {
                actual[j]=power(axes[j],exponent,q);
                W unscaled=multiply(v[j],undo,q);
                require(v[j]<q,"noncanonical input power");
                if (inverse && j>=side) {
                    require(v[256+j]<q && multiply(v[256+j],axes[j],q)==1,"bad inverse");
                    require(multiply(unscaled,actual[j],q)==1,"bad inverse power");
                } else {
                    require(unscaled==actual[j],"wrong input power");
                }
                if (j>=side) all=multiply(all,actual[j],q);
            }
            for (U j=0;j<side;++j) {
                if (!inverse) {
                    W u=v[256+j],w=v[384+j];
                    require(u<q && w<q,"noncanonical key");
                    require(multiply(u,lift,q)==multiply(actual[j],all,q),"bad x key");
                    require(multiply(multiply(w,lift,q),actual[side+j],q)==q-all,"bad y key");
                }
                for (U r=0;r<side;++r)
                    if (multiply(actual[j],actual[side+r],q)==q-1)
                        expected.push_back({primes[i],j*side+r});
            }
        }
        require(found==expected,"incomplete Cartesian match");
    }

    std::vector<Hit> run(const std::vector<U>& primes,cl_kernel kernel,bool probe,const char* name) {
        bool useDirect=kernel==direct;
        require(!primes.empty() && (!probe || (!useDirect && primes.size()<=probeSize)),"bad test");
        if (!useDirect) {
            gpu.kernel=kernel;
            gpu.arg(5,U(probe));
        }
        U total=0;
        success(clEnqueueWriteBuffer(gpu.queue,count,CL_TRUE,0,sizeof(total),&total,0,nullptr,nullptr));
        std::vector<U> selected(useDirect ? tile*groups : 0);
        W powers=0;
        auto start=Clock::now();
        for (size_t i=0;i<primes.size();i+=tile) {
            size_t n=std::min<size_t>(tile,primes.size()-i);
            success(clEnqueueWriteBuffer(gpu.queue,ks,CL_TRUE,0,n*sizeof(U),primes.data()+i,0,nullptr,nullptr));
            size_t local=useDirect ? 128 : 256;
            size_t global=local*n*(useDirect ? groups : 1u);
            success(clEnqueueNDRangeKernel(gpu.queue,kernel,1,nullptr,&global,&local,0,nullptr,nullptr));
            if (useDirect) {
                gpu.read(counts,n*groups,selected.data());
                for (U j=0;j<n*groups;++j) {
                    require(selected[j]<=127,"invalid power count");
                    powers+=selected[j];
                }
                powers+=n*groups; // The direct method also forms a scale per group.
            } else {
                powers+=n*256;
            }
        }
        gpu.read(count,1,&total);
        require(total<=maxHits,"hit overflow");
        std::vector<Hit> found(total);
        if (total) gpu.read(hits,total,found.data());
        double sec=std::chrono::duration<double>(Clock::now()-start).count();
        std::sort(found.begin(),found.end());
        if (probe) audit(primes,found,kernel==inverted);
        std::cout<<name<<' '<<primes.size()<<' '<<powers<<' '<<sec<<' '<<total;
        for (auto [k,id]:found) std::cout<<' '<<k<<' '<<id;
        std::cout<<std::endl;
        return found;
    }

    std::vector<Hit> eligible(const std::vector<Hit>& raw) const {
        std::set<U> keep(active.begin(),active.end());
        std::vector<Hit> result;
        for (auto h:raw) if (keep.contains(h[1])) result.push_back(h);
        return result;
    }
};

int main(int argc,char** argv) try {
    require(argc==4,"expected program, first k and exclusive stop");
    U first=std::stoul(argv[2]),stop=std::stoul(argv[3]);
    auto axes=readRow(256),pairs=readRow(side*side);
    std::cout<<std::setprecision(10);
    auto start=Clock::now();
    auto primes=first==1 ? readRow(1u<<17) : progression_primes(first,stop);
    double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    require(primes.size()>=probeSize && primes.front()>=first && primes.back()<stop &&
            std::is_sorted(primes.begin(),primes.end()) &&
            std::adjacent_find(primes.begin(),primes.end())==primes.end(),"invalid primes");
    std::cout<<"primes "<<first<<' '<<stop<<' '<<primes.size()<<' '<<elapsed<<' '<<fingerprint(primes)<<std::endl;
    Gpu gpu(argv[1]);
    Runner test(gpu,axes,pairs);
    std::vector<U> sample;
    for (U i=0;i<probeSize;++i) sample.push_back(primes[(primes.size()-1)*i/(probeSize-1)]);
    std::cout<<"sample";
    for (U k:sample) std::cout<<' '<<k;
    std::cout<<std::endl;
    auto controlled=test.run(sample,test.inverted,true,"audit");
    require(test.run(sample,test.join,true,"tree")==controlled,"sample mismatch");
    if (first==(1u<<17)) {
        require(test.run(sample,test.direct,false,"warm")==test.eligible(controlled),"warmup mismatch");
        require(primes.size()>=65536,"short comparison");
        std::vector<U> subset(primes.begin(),primes.begin()+65536);
        for (bool reverse:{false,true}) {
            std::vector<Hit> direct,tree,inverse;
            if (!reverse) direct=test.run(subset,test.direct,false,"direct");
            if (!reverse) tree=test.run(subset,test.join,false,"join");
            inverse=test.run(subset,test.inverted,false,"inverse");
            if (reverse) tree=test.run(subset,test.join,false,"join");
            if (reverse) direct=test.run(subset,test.direct,false,"direct");
            require(inverse==tree && direct==test.eligible(inverse),"shared results differ");
        }
    }
    test.run(primes,test.inverted,false,"interval");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
