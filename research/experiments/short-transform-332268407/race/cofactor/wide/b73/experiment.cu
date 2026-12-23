// The exceptional set is small compared with the sieve. Return only exact
// hits and host-audit samples, without downloading every wide residue.
__global__ void test_excess(const W* ks, U n, Sample* output, U* found, W* hits) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    W k=ks[i];
    auto value=inverse_power28(target,k);
    if (i%997==0) output[i/997]={k,value.x,value.y};
    if (value.x==1 && value.y==0) {
        U pos=atomicAdd(found,1u);
        if (pos<128) hits[pos]=k;
    }
}

std::string decimal(Big value) {
    std::string result;
    do {
        result.push_back('0'+unsigned(value%10));
        value/=10;
    } while (value);
    std::reverse(result.begin(),result.end());
    return result;
}

U exception_pass(W first,W last) {
    auto start=Clock::now();
    require(last<2200000ULL*2200000 && last<b1*b1,"bad exception range");
    std::vector<bool> composite(2200001);
    std::vector<W> keys;
    keys.reserve(6000000);
    Big sum=0;
    for (W s=2;s*s<=last;++s) {
        if (composite[s]) continue;
        for (W i=s*s;i<composite.size();i+=s) composite[i]=true;
        W power=s*s;
        while (power<=b1) power*=s;
        for (W k=((first-1)/power+1)*power;k<=last;k+=power) {
            keys.push_back(k);
            sum+=k;
        }
    }
    require(!keys.empty() && keys.size()<=UINT32_MAX,"exception count");
    U n=keys.size();
    Device<W> input(n), hits(128);
    Device<U> count(1);
    std::vector<Sample> host((n+996)/997);
    Device<Sample> samples(host.size());
    input.load(keys.data(),n);
    success(cudaMemset(count.ptr,0,sizeof(U)));
    test_excess<<<(n+255)/256,256>>>(input.ptr,n,samples.ptr,count.ptr,hits.ptr);
    success(cudaGetLastError());
    samples.read(host.data(),host.size());
    for (U i=0;i<host.size();++i) {
        require(host[i].k==keys[i*997],"missing exception sample");
        audit_power(target,host[i]);
    }
    U found;
    count.read(&found,1);
    require(found<=128,"hit overflow");
    if (found) {
        std::vector<W> values(found);
        hits.read(values.data(),found);
        for (W k:values) {
            require(k>=first && k<=last,"out of bounds hit");
            audit_power(target,{k,1,0});
            std::cout<<"factor k="<<k<<std::endl;
        }
    }
    std::cout<<"exceptions count="<<n<<" sum="<<decimal(sum)<<" checked="<<host.size()
             <<" hits="<<found<<" seconds="<<elapsed(start)<<std::endl;
    return found;
}

constexpr W boundary(Big lower) {
    return (lower-2)/(2*target)+1;
}

constexpr W edge(U i) {
    return boundary((Big(1)<<72)+(Big(i)<<68));
}

int main(int argc,char** argv) try {
    require(argc==3,"expected first and end");
    const U from=std::stoul(argv[1]), stop=std::stoul(argv[2]);
    require(from<stop && stop<=16,"outside interval");
    std::cout.precision(10);
    U best=0;
    bool packed=false;
    double fastest=1e10;
    // Compare both arithmetic paths on an audited historical window and
    // on a new one. Choose the fastest configuration on the new interval.
    for (W first:{boundary(Big(1)<<70),edge(from)}) {
        const W last=first+5499999999ULL;
        auto jobs=schedule(target,first,last,true);
        for (auto [limit,expected]:std::array<std::pair<U,W>,3>{{
                {4096,126833746},{8192,108315120},{16384,92582269}}}) {
            Scan scan(target,last/(b2+1),limit);
            double times[2]={};
            W count=0;
            std::vector<W> matches;
            for (int pass=0;pass<2;++pass) {
                for (U mode:{U(pass),U(1-pass)}) {
                    scan.packed=mode;
                    if (pass==0) scan.sample(jobs);
                    auto result=scan.execute(jobs,false,"bench");
                    times[mode]+=result.time;
                    if (!count) {
                        count=result.powers;
                        matches=result.found;
                        for (W k:matches) audit_power(target,{k,1,0});
                    }
                    require(result.powers==count && result.found==matches,"comparison mismatch");
                }
            }
            std::cout<<"timing limit="<<limit<<" original="<<times[0]<<" packed="<<times[1]<<std::endl;
            if (first<edge(from)) {
                require(count==expected && matches.empty(),"old counts changed");
                continue;
            }
            for (U mode:{0,1}) {
                if (times[mode]<fastest) {
                    best=limit;
                    packed=mode;
                    fastest=times[mode];
                }
            }
        }
    }
    std::cout<<"selected "<<best<<" "<<packed<<std::endl;
    for (auto [p,m,r]:controls) positive(U(p),U(m),r,best);
    Scan scan(target,(edge(stop)-1)/(b2+1),best);
    scan.packed=packed;
    for (U i=from;i<stop;++i) {
        auto start=Clock::now();
        W lo=edge(i), last=edge(i+1)-1;
        std::cout<<"slice "<<i<<std::endl;
        U hits=exception_pass(lo,last);
        std::cout<<"interval first="<<lo<<" last="<<last<<std::endl;
        auto jobs=schedule(target,lo,last,true);
        scan.sample(jobs);
        auto result=scan.execute(jobs,false,"paired");
        for (W k:result.found) audit_power(target,{k,1,0});
        std::cout<<"done "<<i<<" "<<elapsed(start)<<std::endl;
        if (hits || !result.found.empty()) break;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
