#pragma once
#include <cstdint>
#include <stdexcept>
namespace hybrid {
// CPython random.Random(integer): MT19937 init_by_array and high-bit getrandbits.
class LegacyRandom {
    uint32_t state_[624];unsigned index_=624;
    void init(uint32_t value){state_[0]=value;for(unsigned i=1;i<624;++i)state_[i]=1812433253U*(state_[i-1]^(state_[i-1]>>30))+i;}
public:
    explicit LegacyRandom(uint64_t seed){
        uint32_t key[2]={uint32_t(seed),uint32_t(seed>>32)};unsigned count=key[1]?2:1;
        init(19650218U);unsigned i=1,j=0;
        for(unsigned n=624;n;--n){state_[i]=(state_[i]^((state_[i-1]^(state_[i-1]>>30))*1664525U))+key[j]+j;if(++i>=624){state_[0]=state_[623];i=1;}if(++j>=count)j=0;}
        for(unsigned n=623;n;--n){state_[i]=(state_[i]^((state_[i-1]^(state_[i-1]>>30))*1566083941U))-i;if(++i>=624){state_[0]=state_[623];i=1;}}
        state_[0]=0x80000000U;
    }
    uint32_t word(){
        if(index_==624){for(unsigned i=0;i<624;++i){uint32_t y=(state_[i]&0x80000000U)|(state_[(i+1)%624]&0x7fffffffU);state_[i]=state_[(i+397)%624]^(y>>1)^((y&1)?0x9908b0dfU:0);}index_=0;}
        uint32_t y=state_[index_++];y^=y>>11;y^=(y<<7)&0x9d2c5680U;y^=(y<<15)&0xefc60000U;y^=y>>18;return y;
    }
    uint32_t bits(unsigned n){if(n>32)throw std::runtime_error("legacy RNG width");return n?word()>>(32-n):0;}
    uint32_t below(uint32_t n){if(!n)throw std::runtime_error("legacy RNG empty range");unsigned k=0;for(uint32_t v=n;v;v>>=1)++k;uint32_t r;do{r=bits(k);}while(r>=n);return r;}
    uint32_t randint(uint32_t lo,uint32_t hi){return lo+below(hi-lo+1);}
    double random(){uint32_t a=word()>>5,b=word()>>6;return (a*67108864.0+b)/9007199254740992.0;}
};
}
