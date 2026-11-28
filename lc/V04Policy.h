#pragma once
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
namespace leanasm_v04 {
struct Policy {
    unsigned read_min=500, clear_gap1600=0, max_short_tip=4, max_hang=700;
    std::string text()const {
        return "read_min\t"+std::to_string(read_min)+"\nclear_gap1600\t"+std::to_string(clear_gap1600)+
            "\nmax_short_tip\t"+std::to_string(max_short_tip)+"\nmax_hang\t"+std::to_string(max_hang)+"\n";
    }
};
inline const Policy& policy() {
    static const Policy value=[](){
        Policy p;const char*path=getenv("LEANASM_V04_POLICY");if(!path||!*path)return p;
        std::ifstream f(path);if(!f)throw std::runtime_error("Cannot read frozen v0.4 policy");
        std::map<std::string,unsigned> kv;std::string key,value;
        while(f>>key>>value){size_t used=0;unsigned long n=std::stoul(value,&used);if(used!=value.size()||n>1000000||!kv.emplace(key,n).second)throw std::runtime_error("Invalid v0.4 policy record");}
        if(kv.size()!=4||!kv.count("read_min")||!kv.count("clear_gap1600")||!kv.count("max_short_tip")||!kv.count("max_hang"))throw std::runtime_error("Incomplete v0.4 policy");
        p.read_min=kv.at("read_min");p.clear_gap1600=kv.at("clear_gap1600");p.max_short_tip=kv.at("max_short_tip");p.max_hang=kv.at("max_hang");
        if(p.read_min<100||p.clear_gap1600>1||p.max_short_tip>100||!p.max_hang)throw std::runtime_error("Unsupported v0.4 policy values");
        return p;
    }();return value;
}
}
