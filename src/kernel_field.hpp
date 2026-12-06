#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace field {
using Word = std::uint32_t;
using Wide = std::uint64_t;
using Vector = std::vector<Word>;
using Row = std::array<int,4>;  // positive columns first, then negative columns
using Rows = std::vector<Row>;

inline int bit_length(Word v) {
    int bits=0;
    for (;v;v>>=1) ++bits;
    return bits;
}

// MT19937 with one unsigned seed, matching Python Random(seed).getrandbits(k)
// for k <= 32.  Rejection sampling consequently follows the Python reference.
class Bits {
    std::array<Word,624> state{};
    int index=624;
    Word next_word() {
        if(index==624) {
            for(int i=0;i<624;++i) {
                Word v=(state[i]&0x80000000u)|(state[(i+1)%624]&0x7fffffffu);
                state[i]=state[(i+397)%624]^(v>>1)^((v&1u)?0x9908b0dfu:0u);
            }
            index=0;
        }
        Word y=state[index++];
        y^=y>>11; y^=(y<<7)&0x9d2c5680u; y^=(y<<15)&0xefc60000u;
        return y^(y>>18);
    }
public:
    explicit Bits(Word seed) {
        state[0]=19650218u;
        for(Word i=1;i<624;++i)
            state[i]=1812433253u*(state[i-1]^(state[i-1]>>30))+i;
        int i=1;
        for(int k=0;k<624;++k) {
            state[i]=(state[i]^((state[i-1]^(state[i-1]>>30))*1664525u))+seed;
            if(++i==624) {state[0]=state[623];i=1;}
        }
        for(int k=0;k<623;++k) {
            state[i]=(state[i]^((state[i-1]^(state[i-1]>>30))*1566083941u))-i;
            if(++i==624) {state[0]=state[623];i=1;}
        }
        state[0]=0x80000000u;
    }
    Word bits(int count) {
        if(count<0 || count>32) throw std::out_of_range("bit count");
        return count ? next_word()>>(32-count) : 0;
    }
    Word uniform(Word size) {
        if(!size) throw std::domain_error("empty uniform range");
        const int k=bit_length(size-1);
        Word value;
        do {value=bits(k);} while(value>=size);
        return value;
    }
    Vector vector(int size,Word p) {
        Vector v(size);
        for(auto& x:v) x=uniform(p);
        return v;
    }
};

inline Word prime(int n,Bits& rng) {
    const int k=std::max(7,2*bit_length(n));
    for(;;) {
        const Word p=(Word(1)<<k)+2*rng.bits(k-1)+1;
        bool is_prime=true;
        for(Word d=3;Wide(d)*d<=p;d+=2)
            if(p%d==0){is_prime=false;break;}
        if(is_prime)return p;
    }
}
inline Word reduced(std::int64_t x,Word p) {
    std::int64_t r=x%p;
    return Word(r<0 ? r+p : r);
}
inline Word product(Word a,Word b,Word p) {return Word(Wide(a)*b%p);}

// Repeated reduction by the same positive modulus. The reciprocal rounded
// down makes the estimated quotient exact or one below the true quotient.
class UnsignedRemainder {
    Word modulus;
    Wide reciprocal;
public:
    explicit UnsignedRemainder(Word p)
        : modulus(p), reciprocal(std::numeric_limits<Wide>::max()/p) {}

    Word operator()(Wide value) const {
        const Wide quotient=Wide((static_cast<unsigned __int128>(value)*reciprocal)>>64);
        const Wide remainder=value-quotient*modulus;
        return Word(remainder>=modulus ? remainder-modulus : remainder);
    }
};

inline Word inverse(Word a,Word p) {
    std::int64_t r=p,s=a,x=0,y=1;
    while(s) {
        const auto q=r/s;
        const auto next=r-q*s, coefficient=x-q*y;
        r=s;s=next;x=y;y=coefficient;
    }
    if(r!=1) throw std::domain_error("non-invertible field element");
    return reduced(x,p);
}
inline Word dot(const Vector& a,const Vector& b,Word p) {
    unsigned __int128 sum=0;
    for(std::size_t i=0;i<a.size();++i) sum+=Wide(a[i])*b[i];
    return Word(sum%p);
}

inline Vector recurrence(const Vector& sequence,Word p) {
    int degree=0,shift=1;
    Word last=1;
    Vector current{1},backup{1};
    for(int pos=0;pos<int(sequence.size());++pos) {
        unsigned __int128 discrepancy=sequence[pos];
        for(int j=1;j<=degree;++j) discrepancy+=Wide(current[j])*sequence[pos-j];
        const Word z=Word(discrepancy%p);
        if(z==0){++shift;continue;}
        const bool extends=2*degree<=pos;
        Vector old;
        if(extends)old=current;
        const Word factor=product(z,inverse(last,p),p);
        if(current.size()<shift+backup.size())current.resize(shift+backup.size());
        for(std::size_t j=0;j<backup.size();++j) {
            Word delta=product(factor,backup[j],p);
            Word& v=current[shift+j];
            v=v>=delta?v-delta:v+p-delta;
        }
        if(extends){degree=pos+1-degree;backup.swap(old);last=z;shift=1;}
        else ++shift;
    }
    current.resize(degree+1);
    std::reverse(current.begin(),current.end());
    return current;
}

struct Counts {
    Wide products=0;
    Wide rows_visited=0;
};
inline Vector kernel(const Rows& rows,int dim,Word p,Bits& rng,Counts& counts) {
    if(rows.empty())return rng.vector(dim,p);
    const Vector row_weight=rng.vector(int(rows.size()),p);
    const Vector col_weight=rng.vector(dim,p);
    const UnsignedRemainder reduce(p);
    const Wide twice_modulus=Wide(2)*p;
    const bool biased_product_fits=p<=(Word(1)<<31);
    std::vector<Wide> sums(dim);
    // Each incidence contributes at most p to its column accumulator.
    // Use a single reduction when the largest weighted sum fits in Wide.
    for(const auto& row:rows)for(int column:row)++sums[column];
    const Wide max_incidence=*std::max_element(sums.begin(),sums.end());
    const bool column_product_fits=max_incidence<=std::numeric_limits<Wide>::max()/(Wide(p)*p);
    auto multiply=[&](const Vector& v,Vector& out){
        std::fill(sums.begin(),sums.end(),Wide(0));
        for(std::size_t t=0;t<rows.size();++t) {
            const auto& r=rows[t];
            // Adding 2p keeps the difference nonnegative without changing its residue.
            const Wide diff=Wide(v[r[0]])+v[r[1]]+twice_modulus-v[r[2]]-v[r[3]];
            const Wide factor=biased_product_fits ? diff : reduce(diff);
            const Word w=reduce(factor*row_weight[t]);
            const Word negated=p-w;
            sums[r[0]]+=w; sums[r[1]]+=w;
            sums[r[2]]+=negated; sums[r[3]]+=negated;
        }
        if(column_product_fits){
            for(int j=0;j<dim;++j)out[j]=reduce(sums[j]*col_weight[j]);
        }else{
            for(int j=0;j<dim;++j)out[j]=reduce(Wide(reduce(sums[j]))*col_weight[j]);
        }
        ++counts.products;counts.rows_visited+=rows.size();
    };
    const Vector left=rng.vector(dim,p);
    Vector right=rng.vector(dim,p),work(dim),sequence(2*dim);
    for(int t=0;t<2*dim;++t) {
        sequence[t]=dot(left,right,p);
        if(t+1<2*dim){multiply(right,work);right.swap(work);}
    }
    Vector poly=recurrence(sequence,p);
    if(poly.size()<2 || poly[0]!=0 || poly[1]==0)return Vector(dim,0);
    const Word scale=inverse(poly[1],p);
    for(std::size_t i=1;i<poly.size();++i)poly[i]=product(poly[i],scale,p);
    const Vector sample=rng.vector(dim,p);
    Vector result(dim);
    for(int j=0;j<dim;++j)result[j]=product(poly.back(),sample[j],p);
    for(int k=int(poly.size())-2;k>=1;--k) {
        multiply(result,work);result.swap(work);
        if(poly[k])for(int j=0;j<dim;++j)
            result[j]=Word((Wide(poly[k])*sample[j]+result[j])%p);
    }
    for(const Row& r:rows)
        if(reduced(std::int64_t(result[r[0]])+result[r[1]]-result[r[2]]-result[r[3]],p))
            return Vector(dim,0);
    return result;
}
} // namespace field
