#include "Extend.h"
#include <algorithm>
#include <cctype>
#include <sstream>

namespace hybrid {
namespace {bool good(const ma_hit_t&h){return !h.del&&(h.ml||h.el)&&h.no_l_indel;}}

struct ExtendSnapshot::Impl {
    const All_reads* reads;
    RawReadStore& raw;
    const std::vector<EditChain>& edits;
    ExtendConfig config;
    std::vector<std::string> names;
    std::unordered_map<std::string,unsigned> ids;
    std::vector<std::vector<ma_hit_t>> forward,opposite;
    std::vector<bool> limited;
    std::vector<uint8_t> abnormal;
    std::vector<unsigned> phase;
    std::vector<uint64_t> lengths;
    std::map<std::string,double> high;
    SourceReads sources;
    std::unordered_map<unsigned,std::string> corrected;
    std::set<unsigned> verified;
    std::map<std::string,uint64_t> source_uses;
    unsigned copies;
    uint64_t alignments=0;
    struct Choice {
        unsigned target=0,witnesses=0;
        char side='R';
        bool reverse=false;
        uint64_t added=0,anchor_cut=0,native_anchor_hint=0;
        uint64_t qs=0,qe=0,ts=0,te=0;
        Segment segment;
        std::string reason,evidence,phase_evidence;
        SeamCheck seam;
    };
    struct Coverage {uint64_t bases=0,internal_gap=0;unsigned peers=0;double fraction=0;};
    mutable std::unordered_map<unsigned,Coverage> coverage_cache;

    Impl(const All_reads*r,RawReadStore&store,const std::vector<EditChain>&e,const ExtendConfig&c,
         const std::vector<Feature>&f,const std::map<std::string,uint64_t>&uses,unsigned dose):
        reads(r),raw(store),edits(e),config(c),names(r->total_reads),forward(r->total_reads),
        opposite(r->total_reads),limited(r->total_reads,false),abnormal(r->total_reads),
        phase(r->total_reads),lengths(r->read_length,r->read_length+r->total_reads),source_uses(uses),copies(dose) {
        require(copies>0,"Extend dose must be positive");
        for(auto&x:f)high[x.name]=x.high;
        for(unsigned i=0;i<r->total_reads;++i) {
            names[i]=std::string(Get_NAME(*r,i),Get_NAME_LENGTH(*r,i));
            if(raw.contains(names[i]))ids[names[i]]=i;
        }
        for(auto&item:ids) {
            unsigned i=item.second;abnormal[i]=r->paf[i].is_abnormal;phase[i]=r->trio_flag?r->trio_flag[i]:0;
            for(unsigned source=0;source<2;++source) {
                auto&v=source?opposite[i]:forward[i];auto rows=source?r->reverse_paf:r->paf;if(!rows)continue;
                for(unsigned j=0;j<rows[i].length;++j) {
                    auto h=rows[i].buffer[j];
                    if(h.tn==i||h.tn>=names.size()||!ids.count(names[h.tn]))continue;
                    v.push_back(h);if(v.size()>c.max_neighbors){limited[i]=true;v.clear();break;}
                }
            }
        }
    }
    const std::string& sequence(unsigned i) {
        auto it=corrected.find(i);if(it!=corrected.end())return it->second;
        UC_Read u;init_UC_Read(&u);recover_UC_Read(&u,reads,i);std::string s(u.seq,u.length);
        for(char&c:s)c=std::toupper(static_cast<unsigned char>(c));destory_UC_Read(&u);
        return corrected.emplace(i,std::move(s)).first->second;
    }
    bool map_valid(unsigned i) {
        if(verified.count(i))return true;
        if(i>=edits.size()||!edits[i].valid)return false;
        try{if(edits[i].apply(raw.fetch(names[i]).sequence)!=sequence(i))return false;}catch(...){return false;}
        verified.insert(i);return true;
    }
    Read source(unsigned i) {
        if(config.sequence_source=="raw")return raw.fetch(names[i]);
        auto it=sources.find(names[i]);if(it!=sources.end())return it->second;
        auto s=sequence(i);if(edits[i].reversed())s=reverse_complement(std::move(s));
        Read r{names[i],names[i],s,std::string(s.size(),'5')};sources.emplace(r.name,r);return r;
    }
    const ma_hit_t* hit(unsigned a,unsigned b,bool bad=false)const {
        for(auto&h:(bad?opposite[a]:forward[a]))if(h.tn==b)return &h;return nullptr;
    }
    bool conflict(unsigned a,unsigned b)const {
        if((phase[a]==FATHER&&phase[b]==MOTHER)||(phase[a]==MOTHER&&phase[b]==FATHER))return true;
        auto f=hit(a,b);
        for(auto ab:{std::make_pair(a,b),std::make_pair(b,a)}) {
            auto h=hit(ab.first,ab.second,true);
            if(h&&!h->del&&h->no_l_indel&&h->qe-Get_qs(*h)>=config.min_overlap&&
               (!f||uint64_t(h->qe-Get_qs(*h))*5>=uint64_t(f->qe-Get_qs(*f))*4))return true;
        }
        return false;
    }
    bool positive(unsigned a,unsigned b)const {
        auto h=hit(a,b),r=hit(b,a);
        return h&&r&&good(*h)&&good(*r)&&h->rev==r->rev&&!conflict(a,b);
    }
    int64_t offset(const ma_hit_t&h)const {
        return int64_t(Get_qs(h))-int64_t(h.rev?lengths[h.tn]-h.te:h.ts);
    }
    bool triangle(unsigned a,unsigned b,unsigned w)const {
        auto ab=hit(a,b),aw=hit(a,w),bw=hit(b,w);
        if(!ab||!aw||!bw||aw->qe-Get_qs(*aw)<config.min_overlap||bw->qe-Get_qs(*bw)<config.min_overlap||!positive(a,w)||!positive(b,w)||
           bool(bw->rev)!=(bool(ab->rev)^bool(aw->rev)))return false;
        int64_t predicted=offset(*ab)+(ab->rev?int64_t(lengths[b])-offset(*bw)-int64_t(lengths[w]):offset(*bw));
        return std::llabs(predicted-offset(*aw))<=config.max_witness_offset_error;
    }
    Coverage coverage(unsigned a,unsigned exclude1=UINT32_MAX,unsigned exclude2=UINT32_MAX)const {
        bool cache=exclude1==UINT32_MAX&&exclude2==UINT32_MAX;
        auto prior=coverage_cache.find(a);if(cache&&prior!=coverage_cache.end())return prior->second;
        std::map<unsigned,std::vector<Interval>> peers;
        for(auto&h:forward[a])if(good(h)&&h.tn!=exclude1&&h.tn!=exclude2&&h.qe<=lengths[a])
            peers[h.tn].push_back({int64_t(Get_qs(h)),int64_t(h.qe)});
        std::vector<Interval>all;for(auto&p:peers)for(auto&i:merge_intervals(p.second))all.push_back(i);
        auto merged=merge_intervals(all);Coverage c;c.peers=peers.size();uint64_t pos=0;
        for(auto&i:merged) {
            if(uint64_t(i.lo)>pos&&pos>0&&uint64_t(i.lo)<lengths[a])c.internal_gap=std::max(c.internal_gap,uint64_t(i.lo)-pos);
            c.bases+=i.hi-i.lo;pos=i.hi;
        }
        c.fraction=double(c.bases)/std::max<uint64_t>(1,lengths[a]);
        if(cache)coverage_cache.emplace(a,c);return c;
    }
    // Coordinate on the corrected sequence in the ORIGINAL A orientation, or
    // on the B sequence oriented along A, to the matching source boundary.
    bool boundary(unsigned i,uint64_t oriented,bool reverse,uint64_t& result,std::string& why) {
        if(oriented>lengths[i]){why="seam_coordinate_outside_source";return false;}
        if(config.sequence_source=="corrected"){result=oriented;return true;}
        uint64_t point=reverse?lengths[i]-oriented:oriented;
        if(edits[i].reversed())point=lengths[i]-point;
        uint64_t lo,hi;
        if(!edits[i].boundary(point,lo,hi)){why="edit_boundary_unavailable";return false;}
        if(hi<lo||hi-lo>config.max_boundary_uncertainty){why="edit_boundary_uncertainty_limit";return false;}
        auto size=raw.fetch(names[i]).sequence.size();
        if(hi>size){why="raw_boundary_outside_source";return false;}
        auto p=lo+(hi-lo)/2;result=reverse?size-p:p;return true;
    }
    bool dose_available(unsigned id)const {
        auto it=source_uses.find(names[id]);uint64_t used=it==source_uses.end()?0:it->second;
        return used+copies<=config.max_source_records;
    }
    Choice evaluate(unsigned a,const ma_hit_t&h) {
        Choice c;c.target=h.tn;unsigned b=h.tn;auto ca=coverage(a),cb=coverage(b);
        std::ostringstream ev;
        ev<<"abnormalA="<<unsigned(abnormal[a])<<";abnormalB="<<unsigned(abnormal[b])
          <<";coverageA="<<ca.fraction<<";coverageB="<<cb.fraction
          <<";geometry_epoch=preclean;late_cut_del_ignored=1";c.evidence=ev.str();
        if(limited[a]||limited[b]){c.reason="evidence_resource_or_repeat_limit";return c;}
        if(!good(h)){c.reason="native_support_or_large_indel_risk";return c;}
        if(high[names[b]]>.2){c.reason="neighbor_repeat_risk";return c;}
        auto r=hit(b,a);
        if(!r||!good(*r)||r->rev!=h.rev){c.reason="no_reciprocal_native_support";return c;}
        if(conflict(a,b)){c.reason="native_phase_conflict";return c;}
        asg_arc_t arc{},rec{};
        if(ma_hit2arc(&h,lengths[a],lengths[b],asm_opt.max_hang_Len,asm_opt.max_hang_rate,asm_opt.min_overlap_Len,&arc)<0||
           ma_hit2arc(r,lengths[b],lengths[a],asm_opt.max_hang_Len,asm_opt.max_hang_rate,asm_opt.min_overlap_Len,&rec)<0||
           uint32_t(arc.ul>>32)!=(rec.v^1U)||arc.v!=(uint32_t(rec.ul>>32)^1U)) {
            c.reason="not_reciprocal_preclean_dovetail";return c;
        }
        if(std::min(h.qe-Get_qs(h),h.te-h.ts)<config.min_overlap){c.reason="overlap_too_short";return c;}
        if(!dose_available(a)||!dose_available(b)){c.reason="cumulative_source_dose_limit";return c;}
        if(ca.internal_gap>std::max<uint64_t>(config.max_internal_gap,lengths[a]*.30)||
           cb.internal_gap>std::max<uint64_t>(config.max_internal_gap,lengths[b]*.30)) {
            c.reason="current_internal_support_gap";return c;
        }
        std::set<unsigned>witnesses;
        for(auto&aw:forward[a])if(aw.tn!=b&&triangle(a,b,aw.tn))witnesses.insert(aw.tn);
        c.witnesses=witnesses.size();
        if(c.witnesses<config.min_witnesses){c.reason="insufficient_independent_raw_witnesses";return c;}
        bool aflip=edits[a].reversed(),bflip=edits[b].reversed();c.reverse=bool(h.rev)^aflip^bflip;
        c.qs=aflip?lengths[a]-h.qe:Get_qs(h);c.qe=aflip?lengths[a]-Get_qs(h):h.qe;
        c.ts=bflip?lengths[b]-h.te:h.ts;c.te=bflip?lengths[b]-h.ts:h.te;
        if(c.reverse){auto ts=c.ts;c.ts=lengths[b]-c.te;c.te=lengths[b]-ts;}
        c.side=((uint32_t(arc.ul>>32)&1)^unsigned(aflip))?'L':'R';
        // Only a ranking estimate. Accepted spelling never uses this offset.
        int64_t delta=int64_t(c.qs)-int64_t(c.ts);
        int64_t added=c.side=='R'?delta+int64_t(lengths[b])-int64_t(lengths[a]):-delta;
        if(added<=0){c.reason="path_orientation_inconsistent";return c;}
        c.added=added;
        c.phase_evidence="reciprocal_native_consistency_and_independent_geometric_witnesses;global_phase_unproven";
        c.reason="eligible_for_seam";return c;
    }
    bool verify(unsigned a,Choice&c) {
        unsigned b=c.target;
        if(!map_valid(a)||!map_valid(b)){c.reason="native_edit_chain_unavailable_or_mismatch";return false;}
        uint64_t span=std::min(c.qe-c.qs,c.te-c.ts),width=std::min<uint64_t>(span,config.seam_window);
        uint64_t qmid=c.qs+(c.qe-c.qs)/2,tmid=c.ts+(c.te-c.ts)/2;
        uint64_t qlo=qmid-width/2,qhi=qlo+width,tlo=tmid-width/2,thi=tlo+width;
        uint64_t qa,qb,ta,tb;
        if(!boundary(a,qlo,false,qa,c.reason)||!boundary(a,qhi,false,qb,c.reason)||
           !boundary(b,tlo,c.reverse,ta,c.reason)||!boundary(b,thi,c.reverse,tb,c.reason))return false;
        auto A=source(a),B=source(b);
        if(c.reverse){B.sequence=reverse_complement(std::move(B.sequence));std::reverse(B.quality.begin(),B.quality.end());}
        if(qa>=qb||ta>=tb||qb>A.sequence.size()||tb>B.sequence.size()){c.reason="mapped_seam_window_outside_source";return false;}
        ++alignments;c.seam=verified_seam(A.sequence.substr(qa,qb-qa),B.sequence.substr(ta,tb-ta),config);
        if(!c.seam.valid){c.reason=c.seam.reason;return false;}
        c.anchor_cut=qa+c.seam.query_cut;uint64_t donor_cut=ta+c.seam.target_cut;
        c.native_anchor_hint=edits[a].reversed()?lengths[a]-qmid:qmid;
        uint64_t lo=c.side=='R'?donor_cut:0,hi=c.side=='R'?B.sequence.size():donor_cut;
        c.segment={names[b],c.reverse?B.sequence.size()-hi:lo,c.reverse?B.sequence.size()-lo:hi,
                   c.reverse?'-':'+',config.sequence_source};
        uint64_t spelled=c.side=='R'?c.anchor_cut+B.sequence.size()-donor_cut:donor_cut+A.sequence.size()-c.anchor_cut;
        c.added=spelled>A.sequence.size()?spelled-A.sequence.size():0;
        if(c.added<config.min_extension||c.added>config.max_extension||spelled>config.max_helper_length) {
            c.reason="extension_length_limit";return false;
        }
        c.evidence+=";seam_identity="+std::to_string(c.seam.identity)+";seam_CIGAR="+c.seam.cigar+
                    ";exact_anchor="+std::to_string(c.seam.exact_anchor);
        c.reason="accepted_verified_seam";return true;
    }
    Choice* choose(unsigned a,std::vector<Choice>&v,std::string&reason) {
        if(v.empty())return nullptr;
        std::sort(v.begin(),v.end(),[&](const Choice&x,const Choice&y) {
            if(x.witnesses!=y.witnesses)return x.witnesses>y.witnesses;
            if(x.added!=y.added)return x.added>y.added;return names[x.target]<names[y.target];
        });
        // Reject unresolved competing copies before doing any source alignment.
        for(size_t i=1;i<v.size();++i)if(v[i].witnesses+1>=v[0].witnesses&&!positive(v[0].target,v[i].target)) {
            reason="ambiguous_competing_neighbors";return nullptr;
        }
        for(size_t i=0;i<std::min<size_t>(v.size(),config.max_seam_candidates);++i)if(verify(a,v[i]))return &v[i];
        reason="no_verified_seam";return nullptr;
    }
    unsigned BAC_witnesses(unsigned a,const Choice&left,const Choice&right)const {
        uint64_t lo=std::min(left.native_anchor_hint,right.native_anchor_hint),hi=std::max(left.native_anchor_hint,right.native_anchor_hint);
        std::set<unsigned>witnesses;
        for(auto&aw:forward[a])if(aw.tn!=left.target&&aw.tn!=right.target&&
            Get_qs(aw)<=lo&&aw.qe>=hi&&triangle(a,left.target,aw.tn)&&triangle(a,right.target,aw.tn))witnesses.insert(aw.tn);
        return witnesses.size();
    }
};

ExtendSnapshot::ExtendSnapshot(const All_reads*r,RawReadStore&s,const std::vector<EditChain>&e,
    const ExtendConfig&c,const std::vector<Feature>&f,const std::map<std::string,uint64_t>&uses,unsigned copies):
    impl(new Impl(r,s,e,c,f,uses,copies)){}
ExtendSnapshot::~ExtendSnapshot()=default;

void ExtendSnapshot::write(const ma_sub_t*,const fs::path&detection,const fs::path&out) {
    auto&x=*impl;fs::create_directories(out);auto selected=table_rows(detection/"selected_ONT.tsv");
    std::vector<std::string>plans,segments,audit,maps,global;std::set<unsigned>used;unsigned extended=0;
    auto evidence=[&](const std::string&name,const Impl::Choice&c) {
        audit.push_back(name+"\t"+x.names[c.target]+"\t"+c.side+"\t"+c.reason+"\t"+
            std::to_string(c.witnesses)+"\t0\t"+std::to_string(c.added)+"\tbounded_source_CIGAR\t"+c.phase_evidence+"\t"+c.evidence);
    };
    for(size_t i=1;i<selected.size();++i) {
        auto name=selected[i][0];require(x.ids.count(name),"Selected parent missing native ID");
        unsigned a=x.ids.at(name);auto raw_anchor=x.raw.fetch(name);
        std::vector<Impl::Choice>lefts,rights;std::string reason;
        for(auto&h:x.forward[a]) {
            auto c=x.evaluate(a,h);
            if(c.reason=="eligible_for_seam")(c.side=='L'?lefts:rights).push_back(c);else evidence(name,c);
        }
        auto left=x.choose(a,lefts,reason),right=x.choose(a,rights,reason);
        auto cov=x.coverage(a,left?left->target:UINT32_MAX,right?right->target:UINT32_MAX);
        unsigned common=left&&right?x.BAC_witnesses(a,*left,*right):0;
        bool direct=false;
        if(left&&right) {
            auto bc=x.hit(left->target,right->target);
            direct=bc&&x.positive(left->target,right->target)&&bc->qe-Get_qs(*bc)>=x.config.min_overlap;
            if(left->target==right->target||x.conflict(left->target,right->target)||
               left->anchor_cut>=right->anchor_cut||cov.fraction<x.config.min_coverage||cov.internal_gap>x.config.max_internal_gap||
               (!direct&&common<x.config.min_BAC_witnesses)) {
                reason="BAC_demoted_without_joint_evidence";
                if(left->witnesses<right->witnesses)left=nullptr;else right=nullptr;
            }
        }
        auto anchor=left||right?x.source(a):raw_anchor;
        std::vector<Segment>parts;
        if(left)parts.push_back(left->segment);
        parts.push_back({name,left?left->anchor_cut:0,right?right->anchor_cut:anchor.sequence.size(),'+',
                         left||right?x.config.sequence_source:"raw"});
        if(right)parts.push_back(right->segment);
        auto spelled=spell_helper(parts,x.raw,x.sources);bool ext=left||right;
        if(ext&&(spelled.sequence.size()<=anchor.sequence.size()||spelled.sequence.size()>x.config.max_helper_length)) {
            parts={{name,0,raw_anchor.sequence.size(),'+',"raw"}};spelled=raw_anchor;ext=false;left=right=nullptr;reason="composite_length_fallback";
        }
        if(ext)++extended;
        uint64_t pos=0;
        for(unsigned j=0;j<parts.size();++j) {
            auto&s=parts[j];segments.push_back(name+"\t"+std::to_string(j)+"\t"+s.source+"\t"+std::to_string(s.begin)+"\t"+
                std::to_string(s.end)+"\t"+s.strand+"\t"+std::to_string(pos)+"\t"+std::to_string(pos+s.end-s.begin)+"\t"+s.basis);
            pos+=s.end-s.begin;x.source_uses[s.source]+=x.copies;
            if(s.basis=="corrected")used.insert(x.ids.at(s.source));
        }
        for(auto&c:lefts)evidence(name,c);for(auto&c:rights)evidence(name,c);
        if(reason.empty())reason=ext?"CIGAR_and_raw_witness_supported":"no_unambiguous_extension";
        plans.push_back(name+"\t"+(ext?"ONT_EXTEND":"ONT_COPY")+"\t"+reason+"\t"+digest(spelled.sequence)+"\t"+
            digest(spelled.quality)+"\t"+std::to_string(ext?spelled.sequence.size()-anchor.sequence.size():0)+"\t"+std::to_string(spelled.sequence.size()));
        global.push_back(name+"\t"+std::to_string(cov.fraction)+"\t"+std::to_string(cov.internal_gap)+"\t"+std::to_string(cov.peers)+
            "\t"+(left&&right?"BAC":ext?"one_side":"copy")+"\t"+std::to_string(common)+"\t"+(direct?"1":"0"));
    }
    if(!used.empty()) {
        gzFile f=gzopen((out/"sources.fastq.gz").c_str(),"wb2");require(f,"Cannot write corrected sources");
        for(auto id:used) {
            require(x.map_valid(id),"Corrected source chain invalid");auto r=x.source(id);write_gz(f,r.fastq());
            maps.push_back(r.name+"\t"+x.edits[id].audit()+"\t"+digest(x.raw.fetch(r.name).sequence)+"\t"+digest(r.sequence));
        }
        require(gzclose(f)==Z_OK,"Corrected sources close failed");
    }
    write_table(out/"source_edits.tsv","read\tcomplete_native_edit_chain\traw_sequence_sha256\tcorrected_sequence_sha256",maps);
    write_table(out/"plan.tsv","parent\tkind\treason\tsequence_sha256\tquality_sha256\textension_bp\thelper_length",plans);
    write_table(out/"segments.tsv","helper\tpart\tsource\tsource_start\tsource_end\tstrand\thelper_start\thelper_end\tsequence_source",segments);
    write_table(out/"evidence.tsv","parent\tneighbor\tside\tdecision\traw_witnesses\tphase_markers\textension_bp\tspelling_method\tphase_evidence\tnative_evidence",audit);
    write_table(out/"BAC_support.tsv","parent\tindependent_coverage_without_BC\tmax_internal_gap\tindependent_peers\tresult\tjoint_raw_witnesses\tdirect_consistent_BC",global);
    std::vector<std::string>usage;for(auto&u:x.source_uses)usage.push_back(u.first+"\t"+std::to_string(u.second));
    write_table(out/"source_usage.tsv","source\thelper_records",usage);
    atomic_write(out/"summary.json","{\"version\":\"0.3.1\",\"parents\":"+std::to_string(plans.size())+",\"extended\":"+
        std::to_string(extended)+",\"copy_fallback\":"+std::to_string(plans.size()-extended)+",\"pairwise_realignments\":"+
        std::to_string(x.alignments)+",\"alignment_scope\":\"bounded_best_candidates_only\",\"sequence_source\":"+
        quote(x.config.sequence_source)+",\"identity_and_witness_filters_effective\":true,\"global_haplotype_proven\":false,\"new_independent_molecules\":0,\"reference_used\":false}\n");
}
}
