#include "Extend.h"
#include "ksw2.h"
#include <algorithm>
#include <cctype>
#include <sstream>
#include <cmath>

namespace hybrid {
bool EditChain::reversed()const {bool r=false;for(auto&s:steps)r^=s.reverse;return r;}
bool EditChain::project(uint64_t p,uint64_t& raw,unsigned guard)const {
    if(!valid)return false;
    for(auto s=steps.rbegin();s!=steps.rend();++s) {
        if(p>s->after)return false;
        if(s->reverse){p=s->before-p;continue;}
        uint64_t a=0,b=0,mapped=0;bool found=false;
        for(auto&o:s->operations) {
            uint64_t aa=a+(o.op==2?0:o.length),bb=b+(o.op==3?0:o.length);
            if(o.op==2||o.op==3) {
                // An insertion interior or deletion boundary is not a unique raw endpoint.
                uint64_t lo=b>guard?b-guard:0,hi=bb+guard;
                if(p>=lo&&p<=hi)return false;
            } else if(p>=b&&p<=bb){mapped=a+p-b;found=true;}
            a=aa;b=bb;
        }
        if(!found||a!=s->before||b!=s->after)return false;p=mapped;
    }
    raw=p;return true;
}
std::string EditChain::apply(std::string seq)const {
    for(char&c:seq)c=std::toupper(static_cast<unsigned char>(c));
    require(valid,"Invalid native edit chain");
    for(auto&s:steps) {
        require(seq.size()==s.before,"Native edit input length mismatch");
        if(s.reverse){seq=reverse_complement(std::move(seq));continue;}
        std::string out;out.reserve(s.after);uint64_t p=0;
        for(auto&o:s.operations) {
            if(o.op==0){require(p+o.length<=seq.size(),"Native match outside raw sequence");out+=seq.substr(p,o.length);}
            else if(o.op==1||o.op==2)out+=std::string(o.length,"ACGT"[o.base]);
            if(o.op!=2)p+=o.length;
        }
        require(p==seq.size()&&out.size()==s.after,"Native edit output length mismatch");seq=std::move(out);
    }
    return seq;
}
std::string EditChain::audit()const {
    std::string out;
    for(auto&s:steps) {
        if(!out.empty())out+=';';out+=std::to_string(s.before)+">"+std::to_string(s.after)+":";
        if(s.reverse){out+="RC";continue;}
        for(auto&o:s.operations)out+=std::to_string(o.length)+"MXID"[o.op]+((o.op==1||o.op==2)?std::string(1,"ACGT"[o.base]):"");
    }
    return out.empty()?"identity":out;
}
bool EditChain::boundary(uint64_t p,uint64_t& lo,uint64_t& hi)const {
    if(!valid)return false;lo=hi=p;
    for(auto s=steps.rbegin();s!=steps.rend();++s){
        if(hi>s->after)return false;
        if(s->reverse){auto x=lo;lo=s->before-hi;hi=s->before-x;continue;}
        uint64_t a=0,b=0,mn=UINT64_MAX,mx=0;
        for(auto&o:s->operations){uint64_t aa=a+(o.op==2?0:o.length),bb=b+(o.op==3?0:o.length);
            if(lo<=bb&&hi>=b){uint64_t x,y;if(o.op==2)x=y=a;else if(o.op==3){x=a;y=aa;}
                else{x=a+std::max(lo,b)-b;y=a+std::min(hi,bb)-b;}mn=std::min(mn,x);mx=std::max(mx,y);}
            a=aa;b=bb;
        }if(mn==UINT64_MAX||a!=s->before||b!=s->after)return false;lo=mn;hi=mx;
    }return true;
}
EditChain parse_edit_chain(const std::string& text){
    EditChain chain;if(text=="identity")return chain;
    for(auto&part:fields(text,';')){auto colon=part.find(':'),arrow=part.find('>');require(colon!=std::string::npos&&arrow<colon,"Malformed source edit chain");EditStep s;
        s.before=integer(part.substr(0,arrow),"edit before");s.after=integer(part.substr(arrow+1,colon-arrow-1),"edit after");auto ops=part.substr(colon+1);
        if(ops=="RC"){require(s.before==s.after,"Reverse edit length mismatch");s.reverse=true;}
        else for(size_t p=0;p<ops.size();){size_t start=p;while(p<ops.size()&&std::isdigit(ops[p]))++p;require(p>start&&p<ops.size(),"Malformed edit operation");
            auto n=integer(ops.substr(start,p-start),"edit length");auto op=std::string("MXID").find(ops[p++]);require(n>0&&n<=UINT32_MAX&&op!=std::string::npos,"Invalid edit operation");unsigned base=0;
            if(op==1||op==2){require(p<ops.size(),"Missing edit base");auto v=std::string("ACGT").find(ops[p++]);require(v!=std::string::npos,"Invalid edit base");base=v;}
            s.operations.push_back({unsigned(op),unsigned(n),base});
        }chain.steps.push_back(std::move(s));
    }return chain;
}
Alignment precise_alignment(const std::string&q,const std::string&t,unsigned band,bool query_end,bool right) {
    Alignment out;if(q.empty()||t.empty())return out;
    auto delta=q.size()>t.size()?q.size()-t.size():t.size()-q.size();
    if(delta>uint64_t(band)*2)return out;
    // KSW must reach its final diagonal even when backtracking the best full-query endpoint.
    unsigned effective_band=std::max<uint64_t>(band,delta+16);
    auto encode=[](const std::string&s){std::vector<uint8_t>v;v.reserve(s.size());for(char c:s){auto p=std::string("ACGT").find(std::toupper(static_cast<unsigned char>(c)));v.push_back(p==std::string::npos?4:p);}return v;};
    auto a=encode(q),b=encode(t);int8_t matrix[25];
    for(int i=0;i<5;++i)for(int j=0;j<5;++j)matrix[i*5+j]=(i==4||j==4)?-4:(i==j?2:-4);
    ksw_extz_t e{};
    int flags=KSW_EZ_GENERIC_SC|(right?KSW_EZ_RIGHT:0)|(query_end?KSW_EZ_EXTZ_ONLY:0);
    ksw_extz2_sse(nullptr,a.size(),a.data(),b.size(),b.data(),5,matrix,4,2,effective_band,-1,query_end?1000000:0,flags,&e);
    if(e.n_cigar<=0||(query_end&&!e.reach_end)){free(e.cigar);return out;}
    out.operations.assign(e.cigar,e.cigar+e.n_cigar);free(e.cigar);
    uint64_t x=0,y=0,matches=0,columns=0;
    for(auto c:out.operations){unsigned op=c&15,n=c>>4;if(op>2)return Alignment{};
        out.cigar+=std::to_string(n)+"MID"[op];columns+=n;
        if(op==0){if(x+n>a.size()||y+n>b.size())return Alignment{};for(unsigned k=0;k<n;++k)matches+=a[x+k]<4&&a[x+k]==b[y+k];}
        else out.max_indel=std::max(out.max_indel,n);
        if(op!=2)x+=n;if(op!=1)y+=n;
    }
    out.query_consumed=x;out.target_consumed=y;
    out.valid=x==q.size()&&(query_end||y==t.size());out.identity=double(matches)/std::max<uint64_t>(1,columns);
    return out;
}
SourceReads source_reads(const fs::path& path){SourceReads out;if(!fs::exists(path))return out;FastqReader in(path);Read r;while(in.next(r))require(out.emplace(r.name,r).second,"Duplicate corrected source");return out;}
SeamCheck verified_seam(const std::string&q,const std::string&t,const ExtendConfig&c) {
    SeamCheck result;
    if(q.size()<c.seam_min_bases||t.size()<c.seam_min_bases||q.size()>c.max_alignment_length||t.size()>c.max_alignment_length) {
        result.reason="seam_window_resource_or_length_limit";return result;
    }
    auto alignment=precise_alignment(q,t,c.alignment_band);
    result.identity=alignment.identity;result.max_indel=alignment.max_indel;result.cigar=alignment.cigar;
    if(!alignment.valid){result.reason="seam_CIGAR_incomplete";return result;}
    if(alignment.identity<c.min_identity){result.reason="seam_identity_below_threshold";return result;}
    if(alignment.max_indel>c.max_indel){result.reason="seam_large_indel";return result;}
    uint64_t x=0,y=0,best=UINT64_MAX;
    for(auto op:alignment.operations) {
        unsigned code=op&15,length=op>>4;
        if(code==0) {
            unsigned begin=0;
            while(begin<length) {
                auto same=[&](unsigned at){char a=std::toupper(static_cast<unsigned char>(q.at(x+at))),b=std::toupper(static_cast<unsigned char>(t.at(y+at)));return a==b&&(a=='A'||a=='C'||a=='G'||a=='T');};
                while(begin<length&&!same(begin))++begin;
                unsigned end=begin;while(end<length&&same(end))++end;
                if(end-begin>=c.endpoint_guard) {
                    uint64_t at=begin+(end-begin)/2,cut=x+at,distance=cut>q.size()/2?cut-q.size()/2:q.size()/2-cut;
                    if(cut>0&&cut<q.size()&&y+at>0&&y+at<t.size()&&distance<best) {
                        best=distance;result.query_cut=cut;result.target_cut=y+at;result.exact_anchor=end-begin;
                    }
                }
                begin=end;
            }
        }
        if(code!=2)x+=length;if(code!=1)y+=length;
    }
    if(best==UINT64_MAX){result.reason="seam_no_exact_anchor";return result;}
    result.valid=true;result.reason="accepted_CIGAR_seam";return result;
}
Read spell_helper(const std::vector<Segment>& segments,const RawReadStore& raw,const SourceReads& corrected) {
    Read out;
    for(auto&s:segments){require(s.basis=="raw"||s.basis=="corrected","Unknown segment basis");auto r=s.basis=="raw"?raw.fetch(s.source):corrected.at(s.source);require(s.begin<s.end&&s.end<=r.sequence.size()&&(s.strand=='+'||s.strand=='-'),"Invalid source provenance segment");
        auto seq=r.sequence.substr(s.begin,s.end-s.begin),qual=r.quality.substr(s.begin,s.end-s.begin);
        if(s.strand=='-'){seq=reverse_complement(std::move(seq));std::reverse(qual.begin(),qual.end());}out.sequence+=seq;out.quality+=qual;}
    return out;
}
SegmentIndex segment_index(const fs::path&p){
    auto rows=table_rows(p);require(!rows.empty()&&rows[0]==fields("helper\tpart\tsource\tsource_start\tsource_end\tstrand\thelper_start\thelper_end\tsequence_source"),"Composite v0.2 provenance schema");
    SegmentIndex out;std::map<std::string,uint64_t>positions;
    for(size_t i=1;i<rows.size();++i){auto&r=rows[i];require(r.size()==9,"Composite provenance row");auto&v=out[r[0]];auto&pos=positions[r[0]];
        Segment s{r[2],integer(r[3],"source start"),integer(r[4],"source end"),r[5].at(0),r[8]};require(integer(r[1],"part")==v.size()&&integer(r[6],"helper start")==pos&&s.end>s.begin,"Noncontiguous composite provenance");pos+=s.end-s.begin;require(integer(r[7],"helper end")==pos,"Composite output length mismatch");v.push_back(s);
    }return out;
}
std::vector<Segment> read_segments(const fs::path&p,const std::string& helper){auto index=segment_index(p);require(index.count(helper),"Missing composite provenance");return index.at(helper);}
std::string ExtendConfig::text()const {
    std::ostringstream o;o<<std::setprecision(17);
    o<<"min_overlap\t"<<min_overlap<<"\nmin_extension\t"<<min_extension<<"\nmax_extension\t"<<max_extension
     <<"\nmax_helper_length\t"<<max_helper_length<<"\nalignment_band\t"<<alignment_band<<"\nmax_alignment_length\t"<<max_alignment_length
     <<"\nmax_indel\t"<<max_indel<<"\nendpoint_guard\t"<<endpoint_guard
     <<"\nmin_witnesses\t"<<min_witnesses<<"\nmax_neighbors\t"<<max_neighbors<<"\nmin_identity\t"<<min_identity
     <<"\nseam_window\t"<<seam_window<<"\nseam_min_bases\t"<<seam_min_bases<<"\nmax_seam_candidates\t"<<max_seam_candidates
     <<"\nmin_BAC_witnesses\t"<<min_BAC_witnesses<<"\nmax_witness_offset_error\t"<<max_witness_offset_error<<"\nmax_source_records\t"<<max_source_records
     <<"\nmin_coverage\t"<<min_coverage<<"\nmax_boundary_uncertainty\t"<<max_boundary_uncertainty<<"\nmax_internal_gap\t"<<max_internal_gap<<"\nsequence_source\t"<<sequence_source<<'\n';return o.str();
}
ExtendConfig ExtendConfig::load(const fs::path&p) {
    ExtendConfig c;if(p.empty())return c;
    for(auto&r:table_rows(p)) {
        require(r.size()==2,"Extend config schema");auto&k=r[0];
        if(k=="min_identity"){c.min_identity=std::stod(r[1]);continue;}
        if(k=="min_coverage"){c.min_coverage=std::stod(r[1]);continue;}
        if(k=="sequence_source"){c.sequence_source=r[1];continue;}
        auto n=integer(r[1],k);require(n<=UINT32_MAX,"Extend integer overflow");
        if(k=="min_overlap")c.min_overlap=n;else if(k=="max_boundary_uncertainty")c.max_boundary_uncertainty=n;else if(k=="max_internal_gap")c.max_internal_gap=n;else if(k=="min_extension")c.min_extension=n;else if(k=="max_extension")c.max_extension=n;
        else if(k=="max_helper_length")c.max_helper_length=n;else if(k=="alignment_band")c.alignment_band=n;
        else if(k=="max_alignment_length")c.max_alignment_length=n;else if(k=="max_indel")c.max_indel=n;
        else if(k=="endpoint_guard")c.endpoint_guard=n;
        else if(k=="min_witnesses")c.min_witnesses=n;
        else if(k=="seam_window")c.seam_window=n;else if(k=="seam_min_bases")c.seam_min_bases=n;
        else if(k=="max_seam_candidates")c.max_seam_candidates=n;else if(k=="min_BAC_witnesses")c.min_BAC_witnesses=n;
        else if(k=="max_witness_offset_error")c.max_witness_offset_error=n;else if(k=="max_source_records")c.max_source_records=n;
        else if(k=="min_markers"||k=="min_opposite"||k=="marker_spacing")throw std::runtime_error("Obsolete v0.1 SNP parameter has no effect in native-overlap phasing: "+k);
        else if(k=="max_neighbors")c.max_neighbors=n;else throw std::runtime_error("Unknown extend configuration: "+k);
    }
    require((c.sequence_source=="raw"||c.sequence_source=="corrected")&&std::isfinite(c.min_coverage)&&c.min_coverage>=0&&c.min_coverage<=1&&c.max_boundary_uncertainty<=4096&&c.max_internal_gap>0&&std::isfinite(c.min_identity)&&c.min_identity>=.9&&c.min_identity<=1&&c.min_witnesses>=1&&c.alignment_band>=16&&c.alignment_band<=4096&&c.max_neighbors>0&&c.max_neighbors<=4096&&
            c.min_overlap>=100&&c.min_extension>0&&c.min_extension<=c.max_extension&&c.max_helper_length>0&&c.max_helper_length<=10000000&&
            c.max_alignment_length>=100&&c.max_alignment_length<=500000&&c.max_indel<=c.alignment_band&&c.endpoint_guard>=8&&c.endpoint_guard<c.min_overlap&&
            c.seam_min_bases>=100&&c.seam_window>=c.seam_min_bases&&c.seam_window<=c.max_alignment_length&&c.seam_window<=10000&&c.max_seam_candidates>0&&c.max_seam_candidates<=16&&c.min_BAC_witnesses>0&&c.max_witness_offset_error>0&&c.max_source_records>0,
            "Invalid conservative extend thresholds or alignment resource limits");
    return c;
}
ExtendConfig configured_extend(const AutoOptions&o){auto c=ExtendConfig::load(o.extend_config);if(!o.extend_sequence.empty())c.sequence_source=o.extend_sequence;if(o.extend_overlap)c.min_overlap=o.extend_overlap;if(o.extend_coverage>=0)c.min_coverage=o.extend_coverage;require((c.sequence_source=="raw"||c.sequence_source=="corrected")&&c.min_overlap>=100&&c.min_overlap<=500000&&std::isfinite(c.min_coverage)&&c.min_coverage>=0&&c.min_coverage<=1,"Invalid extend v0.2 parameters");return c;}
}
