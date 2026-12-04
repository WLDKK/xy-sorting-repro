// Integer-instance C++17 implementation of Algorithm 2, fixed-round policy T.
// The heap, output type and exhaustive order/coverage check are shared with Table 2(b).
#include "tagged_output.hpp"
#include "kernel_field.hpp"
#include <chrono>
#include <iostream>
#include <limits>
#include <string>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace {
using field::Word;
using field::Rows;
using field::Vector;
using Clock=std::chrono::steady_clock;
using Ns=std::int64_t;
Ns elapsed(Clock::time_point start){
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}

struct Metrics {
    field::Counts sparse;
    Ns sampling=0,field_time=0,grouping=0,finish=0;
    int fallbacks=0;
    std::vector<int> survivors,training_rows,used_fields;
};

struct Compressed {
    Axis values;
    std::vector<int> index;
    explicit Compressed(const Axis& a) {
        for(Value v:a){
            if(values.empty()||v!=values.back())values.push_back(v);
            index.push_back(int(values.size())-1);
        }
    }
};

Rows witnesses(const Axis& a,const Axis& b,const Axis& value,const std::vector<int>& active,
               const std::vector<unsigned char>& live,field::Bits& rng){
    const int width=int(b.size()),offset=int(a.size()),r=6*(width+offset);
    std::vector<int> queries(r),partners;
    for(int& e:queries)e=active[rng.uniform(Word(active.size()))];
    std::stable_sort(queries.begin(),queries.end(),[&](int u,int v){return value[u]<value[v];});
    Rows rows;rows.reserve(r);
    for(int begin=0;begin<r;){
        const Value target=value[queries[begin]];
        int end=begin+1;
        while(end<r && value[queries[end]]==target)++end;
        partners.clear();
        for(int i=0,j=width-1;i<offset && j>=0;){
            const Value sum=a[i]+b[j];
            if(sum<target)++i;
            else if(sum>target)--j;
            else{
                const int e=i*width+j;
                if(live[e])partners.push_back(e);
                ++i;--j;
            }
        }
        if(partners.empty())throw std::runtime_error("active query has no equal representative");
        if(partners.size()>1)for(int t=begin;t<end;++t){
            const int z=queries[t],w=partners[rng.uniform(Word(partners.size()))];
            if(z==w)continue;
            const int lo=std::min(z,w),hi=std::max(z,w);
            rows.push_back({lo/width,offset+lo%width,hi/width,offset+hi%width});
        }
        begin=end;
    }
    std::sort(rows.begin(),rows.end());
    rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
    return rows;
}

void radix_sort(std::vector<int>& order,const Vector& residues,int n){
    const auto ends=std::minmax_element(residues.begin(),residues.end());
    const Word lo=*ends.first,span=*ends.second-lo;
    const int bits=std::max(1,field::bit_length(Word(n-1)));
    const Word base=Word(1)<<bits;
    std::vector<int> tmp(order.size()),offset(base);
    for(int shift=0;shift<field::bit_length(span);shift+=bits){
        std::fill(offset.begin(),offset.end(),0);
        auto digit=[&](int i){return ((residues[i]-lo)>>shift)&(base-1);};
        for(int i:order)++offset[digit(i)];
        int total=0;
        for(int& count:offset){int next=total+count;count=total;total=next;}
        for(int i:order)tmp[offset[digit(i)]++]=i;
        order.swap(tmp);
    }
}

void group(const Rows& rows,int hmax,Word forced,int n,int offset,int width,
           const std::vector<int>& active,const Axis& value,std::vector<int>& parent,
           field::Bits& rng,Metrics& metrics){
    const int size=int(active.size());
    std::vector<int> order(size),old_class(size,0),new_class(size);
    std::iota(order.begin(),order.end(),0);
    Vector residues(size);
    for(int h=1;h<=hmax;++h){
        auto start=Clock::now();
        const Word p=forced ? forced : field::prime(n,rng);
        const auto f=field::kernel(rows,offset+width,p,rng,metrics.sparse);
        metrics.field_time+=elapsed(start);start=Clock::now();
        for(int t=0;t<size;++t){
            int e=active[t];
            Word sum=f[e/width]+f[offset+e%width];
            residues[t]=sum>=p?sum-p:sum;
        }
        radix_sort(order,residues,n);
        // A tuple class is identified by its previous class and its new residue.
        int id=0,head=order.front();
        bool pure=true;
        for(int t:order){
            if(residues[t]!=residues[head]||old_class[t]!=old_class[head]){head=t;++id;}
            else if(value[active[t]]!=value[active[head]])pure=false;
            new_class[t]=id;
        }
        if(pure){
            std::vector<int> roots(id+1,std::numeric_limits<int>::max());
            for(int t=0;t<size;++t)roots[new_class[t]]=std::min(roots[new_class[t]],active[t]);
            for(int t=0;t<size;++t)parent[active[t]]=roots[new_class[t]];
            metrics.grouping+=elapsed(start);metrics.used_fields.push_back(h);return;
        }
        old_class.swap(new_class);metrics.grouping+=elapsed(start);
    }
    metrics.used_fields.push_back(hmax);++metrics.fallbacks;
}

Output tagged_sort(const Axis& x,const Axis& y,Word seed,Metrics& metrics,
                   Word forced=0,int max_fields=8,int round_limit=-1){
    if(x.empty()||y.empty())return {};
    const int n=int(x.size());
    const Compressed a(x),b(y);
    const int width=int(b.values.size()),height=int(a.values.size()),cells=height*width;
    Axis value(cells);
    std::vector<int> parent(cells),active(cells);
    std::iota(parent.begin(),parent.end(),0);std::iota(active.begin(),active.end(),0);
    std::vector<unsigned char> live(cells,1);
    for(int i=0;i<height;++i)for(int j=0;j<width;++j)value[i*width+j]=a.values[i]+b.values[j];
    field::Bits rng(seed);
    const int budget=round_limit>=0?round_limit:field::bit_length(field::bit_length(n+1)-1);
    for(int k=0;k<budget;++k){
        auto start=Clock::now();
        Rows rows=witnesses(a.values,b.values,value,active,live,rng);
        metrics.sampling+=elapsed(start);metrics.training_rows.push_back(int(rows.size()));
        group(rows,max_fields,forced,n,height,width,active,value,parent,rng,metrics);
        int kept=0;
        for(int e:active){
            if(parent[e]==e)active[kept++]=e;
            else live[e]=0;
        }
        active.resize(kept);metrics.survivors.push_back(kept);
    }
    const auto start=Clock::now();
    for(int e=0;e<cells;++e)parent[e]=parent[parent[e]];
    std::sort(active.begin(),active.end(),[&](int u,int v){return value[u]<value[v];});
    std::vector<int> rank(cells);
    int groups=0;
    for(std::size_t t=0;t<active.size();++t){
        if(!t || value[active[t]]!=value[active[t-1]])++groups;
        rank[active[t]]=groups-1;
    }
    // Contiguous buckets. Scanning the original indices in row order preserves ties.
    std::vector<int> counts(groups);
    for(int i:a.index)for(int j:b.index)++counts[rank[parent[i*width+j]]];
    int total=0;
    for(int& count:counts){int after=total+count;count=total;total=after;}
    Output answer(x.size()*y.size());
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
        int e=a.index[i]*width+b.index[j];
        answer[counts[rank[parent[e]]]++]={value[e],i,j};
    }
    metrics.finish+=elapsed(start);return answer;
}

void write_list(const std::vector<int>& v){
    std::cout<<'[';
    for(std::size_t i=0;i<v.size();++i){if(i)std::cout<<',';std::cout<<v[i];}
    std::cout<<']';
}

std::uint64_t peak_resident_bytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS counters{};
    counters.cb = sizeof(counters);
    if (!K32GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)))
        throw std::runtime_error("Cannot read peak working set");
    return counters.PeakWorkingSetSize;
#else
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage)) throw std::runtime_error("Cannot read maximum RSS");
#ifdef __APPLE__
    return usage.ru_maxrss;
#else
    return std::uint64_t(usage.ru_maxrss) * 1024;
#endif
#endif
}

void isolated_run(const Axis& x, const Axis& y, const std::string& method, Word seed) {
    if (method != "tree" && method != "heap" && method != "kernel")
        throw std::runtime_error("Expected tree, heap, or kernel");
    Metrics stats;
    const auto initial_peak = peak_resident_bytes();
    const auto start = Clock::now();
    Output answer;
    if (method == "tree") answer = row_tree(x, y);
    else if (method == "heap") answer = replace_root_heap(x, y);
    else answer = tagged_sort(x, y, seed, stats);
    const auto time_ns = elapsed(start);
    const auto peak = peak_resident_bytes();
    const auto support = validate(answer, x, y);
    std::cout << "{\"method\":\"" << method << "\",\"seed\":" << seed
              << ",\"time_ns\":" << time_ns << ",\"startup_peak_bytes\":" << initial_peak
              << ",\"peak_resident_bytes\":" << peak << ",\"output_bytes\":" << answer.size()*sizeof(Item)
              << ",\"checked\":" << answer.size() << ",\"S\":" << support
              << ",\"matrix_vector_calls\":" << stats.sparse.products
              << ",\"fallbacks\":" << stats.fallbacks << ",\"survivors\":";
    write_list(stats.survivors);
    std::cout << ",\"fields\":";
    write_list(stats.used_fields);
    std::cout << "}\n";
}
void pair_case(const Axis& x,const Axis& y,Word seed,bool heap_first,bool record,
               Word forced=0,int max_fields=8,int round_limit=-1){
    Metrics m;
    std::array<Ns,2> times{};
    std::array<std::size_t,2> supports{};
    for(int pass=0;pass<2;++pass){
        const bool heap=heap_first ? pass==0 : pass==1;
        const auto start=Clock::now();
        Output answer=heap?replace_root_heap(x,y):tagged_sort(x,y,seed,m,forced,max_fields,round_limit);
        times[heap]=elapsed(start);
        supports[heap]=validate(answer,x,y);
    }
    if(supports[0]!=supports[1])throw std::runtime_error("support mismatch");
    if(!record)return;
    std::cout<<"{\"seed\":"<<seed<<",\"heap_first\":"<<(heap_first?"true":"false")
             <<",\"kernel_ns\":"<<times[0]<<",\"heap_ns\":"<<times[1]
             <<",\"S\":"<<supports[0]<<",\"checked\":"<<x.size()*y.size()
             <<",\"matrix_vector_calls\":"<<m.sparse.products<<",\"sparse_row_visits\":"<<m.sparse.rows_visited
             <<",\"fallbacks\":"<<m.fallbacks<<",\"sampling_ns\":"<<m.sampling<<",\"field_ns\":"<<m.field_time
             <<",\"grouping_ns\":"<<m.grouping<<",\"finish_ns\":"<<m.finish<<",\"survivors\":";
    write_list(m.survivors);std::cout<<",\"training_rows\":";write_list(m.training_rows);
    std::cout<<",\"fields\":";write_list(m.used_fields);std::cout<<"}\n"<<std::flush;
}
} // namespace

int main(int argc,char** argv){
    try{
        int n;
        if(!(std::cin>>n)||n<1||n>4096)throw std::runtime_error("expected 1 <= n <= 4096");
        Axis x(n),y(n);
        for(Axis* a:{&x,&y}){
            for(auto& v:*a)if(!(std::cin>>v))throw std::runtime_error("missing coordinate");
            if(!std::is_sorted(a->begin(),a->end()))throw std::runtime_error("unsorted input");
        }
        if((y.front()<0 && x.front()<std::numeric_limits<Value>::min()-y.front()) ||
           (y.back()>0 && x.back()>std::numeric_limits<Value>::max()-y.back()))
            throw std::overflow_error("pair sum outside int64");
        if(argc==4 && std::string(argv[1])=="--isolated"){
            isolated_run(x,y,argv[2],Word(std::stoul(argv[3])));
        }else if(argc==6 && std::string(argv[1])=="--case"){
            const Word forced=Word(std::stoul(argv[3]));
            const int h=std::stoi(argv[4]),limit=std::stoi(argv[5]);
            if((forced!=0 && forced!=2) || h<1 || h>8 || limit < -1)throw std::runtime_error("invalid controls");
            pair_case(x,y,Word(std::stoul(argv[2])),false,true,forced,h,limit);
        }else if(argc==1){
            pair_case(x,y,55,true,false);
            // Each seed occurs once with each method first. Reverse the seed order in block 2.
            const std::array<Word,3> seeds{55,1729,20261128};
            for(int block=0;block<2;++block)for(int i=0;i<3;++i){
                const int k=block?2-i:i;
                pair_case(x,y,seeds[k],(k+block)%2==0,true);
            }
        }else throw std::runtime_error("use no arguments, --isolated method seed, or --case seed forced_prime fields rounds");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
