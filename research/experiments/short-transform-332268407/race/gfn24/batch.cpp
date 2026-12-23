#include "gpu.h"
#include "primes.h"
#include <CommonCrypto/CommonDigest.h>
#include <iomanip>
#include <sstream>

using Row=std::array<U,4>;
using Hit=std::array<U,2>;
constexpr U lanes=128, max_hits=512, chunk=32768;
constexpr U exponent=1u<<24;
constexpr W stride=2*exponent;

std::string fingerprint(const std::vector<U>& ks) {
    unsigned char hash[CC_SHA256_DIGEST_LENGTH];
    require(ks.size()*sizeof(U)<=UINT32_MAX,"oversized digest");
    CC_SHA256(ks.data(),CC_LONG(ks.size()*sizeof(U)),hash);
    std::ostringstream out;
    out<<std::hex<<std::setfill('0');
    for (auto x:hash) out<<std::setw(2)<<unsigned(x);
    return out.str();
}

int symbol(W x,W y) {
    mpz_class a((unsigned long)x),b((unsigned long)y);
    return mpz_jacobi(a.get_mpz_t(),b.get_mpz_t());
}

W power(W x,W e,W q) {
    mpz_class base((unsigned long)x),modulus((unsigned long)q),answer;
    mpz_powm_ui(answer.get_mpz_t(),base.get_mpz_t(),e,modulus.get_mpz_t());
    return answer.get_ui();
}

struct Batch {
    Gpu& gpu;
    std::vector<Row> rows;
    cl_mem ks,params,table,counts,hits,hitCount,checks;
    cl_mem buffer(size_t n,void *init=nullptr) {
        cl_int error;
        auto result=clCreateBuffer(gpu.context,init ? CL_MEM_COPY_HOST_PTR : CL_MEM_READ_WRITE,
                                   n,init,&error);
        success(error);
        return result;
    }

    Batch(Gpu& device,const std::vector<U>& bases):gpu(device) {
        require(!bases.empty() && bases.size()<lanes,"invalid batch");
        std::vector<unsigned char> values;
        for (U b:bases) {
            require(b>=912987 && b<=1395014 && b%1024==0,"bad base");
            U d=b/(b&-b);
            require(d>1 && d<1024,"odd part");
            rows.push_back({b,d,UINT32_MAX/d,U(values.size())});
            for (U r=0;r<d;++r) {
                int sign=symbol(1+stride*r,d);
                values.push_back(sign==1 ? 0 : sign==-1 ? 1 : 2);
            }
        }
        ks=buffer(chunk*sizeof(U));
        params=buffer(rows.size()*sizeof(Row),rows.data());
        table=buffer(values.size(),values.data());
        counts=buffer(chunk*sizeof(U));
        hits=buffer(max_hits*sizeof(Hit));
        hitCount=buffer(sizeof(U));
        checks=buffer(256*lanes*sizeof(W));
        gpu.arg(0,ks);
        gpu.arg(1,params);
        gpu.arg(2,table);
        gpu.arg(3,U(rows.size()));
        gpu.arg(5,counts);
        gpu.arg(6,hits);
        gpu.arg(7,hitCount);
        gpu.arg(8,checks);
    }

    ~Batch() {
        for (auto m:{ks,params,table,counts,hits,hitCount,checks}) clReleaseMemObject(m);
    }

    // Recompute each sampled decision directly with (B/q), not (q/d).
    // Undo the Montgomery scale and check all selected powers against GMP.
    void audit(const std::vector<U>& indices, const std::vector<U>& sizes,
               const std::vector<Hit>& found,bool filter) {
        std::vector<W> data(indices.size()*lanes);
        gpu.read(checks,data.size(),data.data());
        std::vector<Hit> expected;
        for (U i=0;i<indices.size();++i) {
            U k=indices[i];
            W q=stride*k+1;
            W undo=power((Big(1)<<64)%q,(1<<23)-1,q);
            const W *values=&data[i*lanes];
            require(values[0]<q && Big(values[0])*undo%q==1,"wrong shared scale");
            U selected=0;
            for (U j=0;j<rows.size();++j) {
                U b=rows[j][0];
                W reference=power(b,exponent,q);
                if (reference==q-1) expected.push_back({b,k});
                bool keep=!filter || symbol(b,q)==(k%2 ? -1 : 1);
                W x=values[j+1];
                require(keep==(x!=UINT64_MAX),"quadratic character filter mismatch");
                if (keep) {
                    require(x<q && Big(x)*undo%q==reference,"bad GPU power");
                    ++selected;
                }
            }
            require(selected==sizes[i],"selection count mismatch");
        }
        std::sort(expected.begin(),expected.end());
        require(found==expected,"missed or spurious GPU hit");
    }

    std::vector<Hit> run(const char* name,const std::vector<U>& input,bool filter,bool check) {
        require(!input.empty() && (!check || input.size()<=256),"invalid prime list");
        U total=0;
        success(clEnqueueWriteBuffer(gpu.queue,hitCount,CL_TRUE,0,sizeof(total),&total,0,nullptr,nullptr));
        gpu.arg(4,U(filter));
        gpu.arg(9,U(check));
        std::vector<U> used(chunk);
        W selected=0;
        auto start=Clock::now();
        for (size_t i=0;i<input.size();i+=chunk) {
            size_t n=std::min<size_t>(chunk,input.size()-i);
            success(clEnqueueWriteBuffer(gpu.queue,ks,CL_TRUE,0,n*sizeof(U),input.data()+i,0,nullptr,nullptr));
            size_t global=n*lanes,local=lanes;
            success(clEnqueueNDRangeKernel(gpu.queue,gpu.kernel,1,nullptr,&global,&local,0,nullptr,nullptr));
            gpu.read(counts,n,used.data());
            for (size_t j=0;j<n;++j) {
                require(used[j]<=rows.size() && (filter || used[j]==rows.size()),"bad group size");
                selected+=used[j];
            }
        }
        gpu.read(hitCount,1,&total);
        require(total<=max_hits,"factor buffer full");
        std::vector<Hit> found(total);
        if (total) gpu.read(hits,total,found.data());
        double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
        std::sort(found.begin(),found.end());
        if (check) audit(input,used,found,filter);
        std::cout<<name<<' '<<filter<<' '<<input.size()<<' '<<rows.size()<<' '
                 <<selected<<' '<<elapsed<<' '<<total;
        for (auto [b,k]:found) std::cout<<' '<<b<<' '<<k;
        std::cout<<std::endl;
        return found;
    }
};

std::vector<U> read() {
    U n;
    require(bool(std::cin>>n) && n && n<=256,"invalid input");
    std::vector<U> v(n);
    for (auto& x:v) require(bool(std::cin>>x),"short input");
    require(std::is_sorted(v.begin(),v.end()) && std::adjacent_find(v.begin(),v.end())==v.end(),
            "duplicate or unsorted input");
    return v;
}

int main(int argc,char** argv) try {
    require(argc==5,"expected kernel, first k, exclusive stop k and mode");
    U first=std::stoul(argv[2]),stop=std::stoul(argv[3]);
    std::string mode=argv[4];
    require(mode=="compare" || mode=="search","unknown mode");
    auto positive=read(),known=read(),bases=read();
    Gpu gpu(argv[1]);
    std::cout<<std::setprecision(10);
    {
        Batch control(gpu,positive);
        auto hits=control.run("control",known,true,true);
        require(hits.size()>=positive.size(),"missing known hits");
    }
    auto start=Clock::now();
    auto primes=progression_primes(first,stop);
    double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    require(primes.size()>=256 && primes.front()>=first && primes.back()<stop,"prime range");
    require(std::is_sorted(primes.begin(),primes.end()) &&
            std::adjacent_find(primes.begin(),primes.end())==primes.end(),"invalid progression");
    std::cout<<"primes "<<first<<' '<<stop<<' '<<primes.size()<<' '<<elapsed<<' '<<fingerprint(primes)<<std::endl;
    std::vector<U> sample;
    for (U i=0;i<256;++i) sample.push_back(primes[(primes.size()-1)*i/255]);
    std::cout<<"sampled";
    for (U k:sample) std::cout<<' '<<k;
    std::cout<<std::endl;
    Batch run(gpu,bases);
    run.run("sample",sample,true,true);
    if (mode=="compare") {
        run.run("sample",sample,false,true);
        auto expected=run.run("full",primes,false,false);
        for (bool filter:{true,true,false})
            require(run.run("full",primes,filter,false)==expected,"comparison disagrees");
    } else {
        run.run("full",primes,true,false);
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr<<error.what()<<std::endl;
    return 1;
}
