// One-batch C++17 implementation for integer test inputs. The shared
// v1.4.4 code supplies field sampling, prefix verification and the baseline.
// Integer sums are cached; no rank decision uses a numerical gap or sum bits.
#define XY_LIBRARY
#include "kernel_benchmark.cpp"

namespace {
struct Run : Metrics {
    Ns forest_ns=0;
    int listed=0, edges=0, marks=0;
};
struct Components {
    std::vector<int> par, sz;
    explicit Components(int d):par(d),sz(d,1){std::iota(par.begin(),par.end(),0);}
    int root(int v){while(par[v]!=v)v=par[v];return v;}
    bool link(int u,int v){
        u=root(u);v=root(v);
        if(u==v)return false;
        if(sz[u]<sz[v])std::swap(u,v);
        par[v]=u;sz[u]+=sz[v];return true;
    }
};
field::Row relation(int z,int w,int a,int b){
    if(w<z)std::swap(z,w);
    return {z/b,a+z%b,w/b,a+w%b};
}
Rows build(const Axis& sums,int a,int b,int n,field::Bits& rng,Run& m){
    int d=a+b, bits=(field::bit_length(Word(n-1))+3)/4;
    std::vector<unsigned char> marked(d);
    for(auto& q:marked){q=rng.bits(bits)==0;m.marks+=q;}
    std::vector<int> cols, listed;
    for(int j=0;j<b;++j)if(marked[a+j])cols.push_back(j);
    int nr=std::accumulate(marked.begin(),marked.begin()+a,0);
    listed.reserve(nr*b+(a-nr)*cols.size());
    for(int i=0;i<a;++i){
        if(marked[i])for(int j=0;j<b;++j)listed.push_back(i*b+j);
        else for(int j:cols)listed.push_back(i*b+j);
    }
    m.listed=int(listed.size());
    // Tie-break on cell id to reproduce stable row-major order.
    std::sort(listed.begin(),listed.end(),[&](int l,int r){
        return sums[l]!=sums[r] ? sums[l]<sums[r] : l<r;
    });
    auto vertex=[&](int e){
        int i=e/b,j=a+e%b;
        return marked[i] ? (marked[j]?d:j) : i;
    };
    Components comp(d+1);
    Rows rows;
    int first=-1;
    for(int e:listed){
        if(first<0||sums[e]!=sums[first])first=e;
        else if(comp.link(vertex(e),vertex(first)))rows.push_back(relation(e,first,a,b));
    }
    m.edges=int(rows.size());
    return rows;
}
void train(Rows& rows,const Axis& sums,int a,int b,field::Bits& rng){
    std::vector<int> q(a+b),partners;
    for(auto& t:q)t=int(rng.uniform(Word(sums.size())));
    std::stable_sort(q.begin(),q.end(),[&](int z,int w){return sums[z]<sums[w];});
    int prev=-1;
    for(int z:q){
        if(prev<0||sums[z]!=sums[prev]){
            partners.clear();
            for(int i=0,j=b-1;i<a&&j>=0;){
                int w=i*b+j;
                if(sums[w]<sums[z])++i;
                else if(sums[z]<sums[w])--j;
                else{partners.push_back(w);++i;--j;}
            }
            prev=z;
        }
        int w=partners.at(rng.uniform(Word(partners.size())));
        if(z!=w)rows.push_back(relation(z,w,a,b));
    }
    std::sort(rows.begin(),rows.end());
    rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
}
Output one_batch(const Axis& X,const Axis& Y,Word seed,Run& m,Word force=0){
    const int n=int(X.size());
    Compressed x(X),y(Y);
    int a=int(x.values.size()),b=int(y.values.size()),P=a*b;
    Axis sums(P);
    for(int i=0;i<a;++i)for(int j=0;j<b;++j)sums[i*b+j]=x.values[i]+y.values[j];
    field::Bits rng(seed);
    auto start=Clock::now();
    Rows rows=build(sums,a,b,n,rng,m);
    m.forest_ns=elapsed(start);start=Clock::now();
    train(rows,sums,a,b,rng);
    m.sampling=elapsed(start);
    m.training_rows.push_back(int(rows.size()));
    std::vector<int> reps(P),parent(P);
    std::iota(reps.begin(),reps.end(),0);
    parent=reps;
    group(rows,8,force,n,a,b,reps,sums,parent,rng,m);
    start=Clock::now();
    int kept=0;
    for(int e=0;e<P;++e)if(parent[e]==e)reps[kept++]=e;
    reps.resize(kept);
    m.survivors.push_back(kept);
    std::sort(reps.begin(),reps.end(),[&](int z,int w){return sums[z]<sums[w];});
    std::vector<int> rank(P);
    int S=0,last=-1;
    for(int e:reps){
        if(last<0||sums[e]!=sums[last])++S;
        rank[e]=S-1;last=e;
    }
    std::vector<int> pos(S);
    for(int i:x.index)for(int j:y.index)++pos[rank[parent[i*b+j]]];
    int total=0;
    for(int& count:pos){int next=total+count;count=total;total=next;}
    Output out(n*n);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
        int z=x.index[i]*b+y.index[j];
        out[pos[rank[parent[z]]]++]={sums[z],i,j};
    }
    m.finish=elapsed(start);
    return out;
}
void run(const Axis& x,const Axis& y,Word seed,char method){
    Run m;
    auto start=Clock::now();
    Output out;
    switch(method){
        case 'H':out=replace_root_heap(x,y);break;
        case 'M':out=tagged_sort(x,y,seed,m);break;
        case 'F':out=one_batch(x,y,seed,m);break;
        case 'C':out=one_batch(x,y,seed,m,2);break;
        default:throw std::runtime_error("method");
    }
    Ns ns=elapsed(start);
    auto S=validate(out,x,y);
    if(x.size()<=128 && out!=sort_all(x,y))throw std::runtime_error("reference");
    std::cout<<"{\"method\":\""<<method<<"\",\"seed\":"<<seed<<",\"ns\":"<<ns
             <<",\"S\":"<<S<<",\"checked\":"<<out.size()<<",\"listed\":"<<m.listed
             <<",\"marks\":"<<m.marks<<",\"edges\":"<<m.edges<<",\"forest_ns\":"<<m.forest_ns
             <<",\"sample_ns\":"<<m.sampling<<",\"field_ns\":"<<m.field_time<<",\"group_ns\":"<<m.grouping
             <<",\"finish_ns\":"<<m.finish<<",\"products\":"<<m.sparse.products
             <<",\"row_visits\":"<<m.sparse.rows_visited<<",\"fallback\":"<<m.fallbacks<<",\"R\":";
    write_list(m.survivors);
    std::cout<<",\"fields\":";write_list(m.used_fields);
    std::cout<<",\"rows\":";write_list(m.training_rows);
    std::cout<<"}\n"<<std::flush;
}
}
int main(){
    try{
        int n;
        while(std::cin>>n){
            if(n<1||n>4096)throw std::runtime_error("size");
            Axis x(n),y(n);
            for(auto* a:{&x,&y}){
                for(Value& v:*a)if(!(std::cin>>v))throw std::runtime_error("missing input");
                if(!std::is_sorted(a->begin(),a->end()))throw std::runtime_error("order");
            }
            if(!pair_sums_fit_int64(x,y))throw std::overflow_error("pair sums outside int64");
            int rounds;
            if(!(std::cin>>rounds)||rounds<=0)throw std::runtime_error("runs");
            for(int k=0;k<rounds;++k){
                Word seed;std::string methods;
                if(!(std::cin>>seed>>methods))throw std::runtime_error("schedule");
                for(char t:methods)run(x,y,seed,t);
            }
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

