#include "Budget.h"
#include "Stage3.h"
#include <algorithm>
#include <limits>
#include <numeric>
#include <sstream>

namespace hybrid {
Fraction Fraction::parse(const std::string& value) {
    require(!value.empty(),"Empty selection ratio");
    Fraction f;auto slash=value.find('/'),dot=value.find('.');
    if(slash!=std::string::npos) {
        require(dot==std::string::npos&&value.find('/',slash+1)==std::string::npos,"Invalid rational ratio");
        f.numerator=integer(value.substr(0,slash),"ratio numerator");
        f.denominator=integer(value.substr(slash+1),"ratio denominator");
    } else if(dot!=std::string::npos) {
        require(value.find('.',dot+1)==std::string::npos&&value.size()-dot-1<=9,"Ratio accepts up to nine decimal places");
        auto a=value.substr(0,dot),b=value.substr(dot+1);
        require(!a.empty()&&!b.empty(),"Use a ratio such as 0.25");
        f.denominator=1;for(size_t i=0;i<b.size();++i)f.denominator*=10;
        auto whole=integer(a,"ratio"),part=integer(b,"ratio fraction");
        require(whole<=1,"Ratio must be in [0,1]");
        f.numerator=whole*f.denominator+part;
    } else {f.numerator=integer(value,"ratio");f.denominator=1;}
    require(f.denominator&&f.numerator<=f.denominator,"Ratio must be in [0,1]");
    auto g=std::gcd(f.numerator,f.denominator);f.numerator/=g;f.denominator/=g;return f;
}
uint64_t Fraction::ceiling(uint64_t count)const {
    require(denominator&&numerator<=denominator,"Invalid ratio");
    __uint128_t n=__uint128_t(count)*numerator;
    return uint64_t(n/denominator+(n%denominator!=0));
}
std::string Fraction::text()const {return std::to_string(numerator)+"/"+std::to_string(denominator);}
std::vector<Fraction> fractions(const std::string& value) {
    std::vector<Fraction> out;for(auto&s:fields(value,','))out.push_back(Fraction::parse(s));
    require(!out.empty(),"Empty ratio schedule");return out;
}
std::string names_hash(const std::vector<std::string>& names) {
    Hash h;for(auto&name:names)h.add(name+"\n");return h.finish();
}
std::string BudgetConfig::text()const {
    auto list=[](const std::vector<Fraction>&v){std::string s;for(auto&f:v)s+=(s.empty()?"":",")+f.text();return s;};
    return "mode\t"+mode+"\nont_ratio\t"+list(ont)+"\nsr_ratio\t"+list(sr)+"\nmanifest\t"+manifest.string()+
           "\nrounds\t"+std::to_string(rounds)+"\n";
}
BudgetConfig BudgetConfig::load(const fs::path& p) {
    BudgetConfig c;for(auto&r:table_rows(p)) {
        require(r.size()==2,"Budget configuration schema");
        if(r[0]=="mode")c.mode=r[1];else if(r[0]=="ont_ratio")c.ont=fractions(r[1]);
        else if(r[0]=="sr_ratio")c.sr=fractions(r[1]);else if(r[0]=="manifest")c.manifest=r[1];
        else if(r[0]=="rounds")c.rounds=integer(r[1],"rounds");else throw std::runtime_error("Unknown budget key");
    }
    return c;
}
BudgetResult choose_budget(const BudgetConfig& c,const std::vector<std::string>& ont,
                          const std::vector<std::string>& sr,unsigned old_ont,unsigned old_sr) {
    uint64_t ko=0,ks=0;Fraction ro,rs;bool checked=false;
    require(c.mode=="legacy"||c.mode=="ratio"||c.mode=="frozen-replay","Invalid budget mode");
    if(c.mode=="legacy"||(c.mode=="frozen-replay"&&c.round>c.rounds)) {
        ko=std::min<uint64_t>(old_ont,ont.size());ks=std::min<uint64_t>(old_sr,sr.size());
    } else if(c.mode=="ratio") {
        ro=c.ont.at(std::min<size_t>(c.round-1,c.ont.size()-1));
        rs=c.sr.at(std::min<size_t>(c.round-1,c.sr.size()-1));
        ko=ro.ceiling(ont.size());ks=rs.ceiling(sr.size());
    } else {
        auto rows=table_rows(c.manifest);require(!rows.empty()&&rows[0]==fields("round\tONT_eligible\tSR_eligible\tONT_selected\tSR_selected\tONT_eligible_sha256\tSR_eligible_sha256\tONT_selected_sha256\tSR_selected_sha256"),"Frozen budget manifest schema");
        bool found=false;
        for(size_t i=1;i<rows.size();++i) {
            auto&r=rows[i];require(r.size()==9,"Frozen manifest row");
            if(integer(r[0],"round")!=c.round)continue;
            require(!found,"Repeated frozen budget round");found=true;
            require(integer(r[1],"ONT eligible")==ont.size()&&integer(r[2],"SR eligible")==sr.size(),"Frozen eligible denominator changed");
            require(r[5]==names_hash(ont)&&r[6]==names_hash(sr),"Frozen eligible set/order changed");
            ko=integer(r[3],"ONT selected");ks=integer(r[4],"SR selected");
            require(ko<=ont.size()&&ks<=sr.size(),"Frozen budget exceeds eligible set");
            require(r[7]==names_hash(std::vector<std::string>(ont.begin(),ont.begin()+ko))&&
                    r[8]==names_hash(std::vector<std::string>(sr.begin(),sr.begin()+ks)),"Frozen selected order changed");
        }
        require(found,"Missing frozen budget round");checked=true;
    }
    if(c.mode!="ratio"){ro={ko,std::max<uint64_t>(1,ont.size())};rs={ks,std::max<uint64_t>(1,sr.size())};}
    BudgetResult out;out.ont.assign(ont.begin(),ont.begin()+ko);out.sr.assign(sr.begin(),sr.begin()+ks);
    out.json="{\"mode\":"+quote(c.mode)+",\"round\":"+std::to_string(c.round)+
        ",\"ONT_eligible\":"+std::to_string(ont.size())+",\"SR_eligible\":"+std::to_string(sr.size())+
        ",\"ont_select_ratio\":"+quote(ro.text())+",\"sr_candidate_ratio\":"+quote(rs.text())+
        ",\"ONT_selected\":"+std::to_string(ko)+",\"SR_selected\":"+std::to_string(ks)+
        ",\"ONT_eligible_sha256\":"+quote(names_hash(ont))+",\"SR_eligible_sha256\":"+quote(names_hash(sr))+
        ",\"ONT_selected_sha256\":"+quote(names_hash(out.ont))+",\"SR_selected_sha256\":"+quote(names_hash(out.sr))+
        ",\"strict_replay_checked\":"+(checked?"true":"false")+",\"reference_used\":false}\n";
    return out;
}
}
