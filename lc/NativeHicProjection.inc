// Reuse the native mapper's deduplicated, paired unitig hits. No read realignment.
// Every projection is a local affine relation from the same corrected-read A records.
// Ambiguous placements share a total mass of one, or are explicitly rejected.
struct NativeReadAnchor {
    std::string name;uint64_t offset=0,start=0,end=0,rid=0;bool reverse=false;
};
struct NativeUnitig {
    std::string name;uint64_t length=0;bool circular=false,present=false;
    std::vector<NativeReadAnchor> reads;
};
struct NativeProjection {
    int contig=-1;int64_t offset=0;uint64_t start=0,end=0;bool reverse=false;
};
struct NativeProjectionIndex {
    std::vector<NativeUnitig> unitigs;
    std::vector<std::vector<NativeProjection>> intervals;
    std::vector<std::vector<uint64_t>> prefix_end;
    unsigned uid_bits=0,pos_bits=0;
    uint64_t mask=0,pairs=0;
};
uint64_t native_unitig_id(const std::string& name){
    require(name.size()>4&&name.rfind("utg",0)==0&&(name.back()=='l'||name.back()=='c'),"Invalid native unitig name: "+name);
    auto n=number(name.substr(3,name.size()-4));require(n>0&&n<100000000,"Invalid unitig ID");return n-1;
}
NativeReadAnchor native_anchor(const std::vector<std::string>& f){
    require(f.size()>=8&&(f[3]=="+"||f[3]=="-"),"Invalid GFA A record");NativeReadAnchor a;
    a.name=f[4];a.offset=number(f[2]);a.reverse=f[3]=="-";a.start=number(f[5]);a.end=number(f[6]);require(a.start<a.end,"Empty corrected-read A interval");
    bool id=false;for(size_t i=7;i<f.size();++i)if(f[i].rfind("id:i:",0)==0){a.rid=number(f[i].substr(5));id=true;break;}
    require(id,"Missing A-record native read ID");return a;
}
template<class T>T native_binary(std::ifstream& in){T x{};in.read(reinterpret_cast<char*>(&x),sizeof(x));require(bool(in),"Truncated native Hi-C cache");return x;}
NativeProjectionIndex native_unitig_index(State& s){
    uint32_t endian=1;require(*reinterpret_cast<unsigned char*>(&endian)==1&&sizeof(uint64_t)==8,"Legacy native cache requires little-endian LP64");
    NativeProjectionIndex index;Lines in(s.cfg.native_unitigs);std::string line;
    while(in.next(line)){
        if(line.rfind("S\t",0)==0){auto f=split(line);require(f.size()>=4&&f[2]=="*","Mapping unitig input must be a no-sequence GFA");auto id=native_unitig_id(f[1]);if(index.unitigs.size()<=id)index.unitigs.resize(id+1);auto& u=index.unitigs[id];require(!u.present,"Duplicated native mapping unitig");u.name=f[1];u.circular=f[1].back()=='c';u.present=true;bool length=false;
            for(size_t j=3;j<f.size();++j)if(f[j].rfind("LN:i:",0)==0){u.length=number(f[j].substr(5));length=true;}
            require(length,"Missing unitig length");
        }else if(line.rfind("A\t",0)==0){auto f=split(line);auto id=native_unitig_id(f[1]);require(id<index.unitigs.size()&&index.unitigs[id].present,"A record before unitig S");require(f.size()>4&&f[4]!="Ns"&&f[4]!="FAKE","Unsupported non-read mapping-unitig A record");index.unitigs[id].reads.push_back(native_anchor(f));}
    }
    std::ifstream cache(s.cfg.native_hits,std::ios::binary);require(bool(cache),"Cannot read native Hi-C cache");index.pairs=native_binary<uint64_t>(cache);
    auto bytes=fs::file_size(s.cfg.native_hits);require(bytes>=16&&index.pairs<=(bytes-16)/32,"Invalid native hit count/file size");cache.seekg(8+32*index.pairs);auto nodes=native_binary<uint64_t>(cache);
    require(nodes==index.unitigs.size()&&nodes>0,"Native cache/unitig node count mismatch");
    for(uint64_t id=0;id<nodes;++id){auto& u=index.unitigs[id];require(u.present,"Native mapping-unitig IDs must include every graph slot");
        uint32_t length=native_binary<uint32_t>(cache),circ=native_binary<uint32_t>(cache),start=native_binary<uint32_t>(cache),end=native_binary<uint32_t>(cache),n=native_binary<uint32_t>(cache);
        require(length==u.length&&bool(circ)==u.circular&&circ<=1&&n==u.reads.size(),"Native cache/GFA length, circle or path mismatch");uint64_t offset=0,first=0,last=0;
        for(uint32_t j=0;j<n;++j){uint64_t p=native_binary<uint64_t>(cache);if(j==0)first=p;last=p;auto& a=u.reads[j];require(a.offset==offset&&a.rid==(p>>33)&&a.reverse==bool((p>>32)&1),"Native cache/GFA read-path identity mismatch");offset+=uint32_t(p);}
        require(offset==length,"Native unitig path extension sum mismatch");if(n&&!circ)require(start==(first>>32)&&end==((last>>32)^1),"Native unitig graph endpoint mismatch");
    }
    require(cache.peek()==std::ifstream::traits_type::eof(),"Unexpected native cache trailer");
    for(index.uid_bits=1;(uint64_t(1)<<index.uid_bits)<nodes;++index.uid_bits){}
    index.pos_bits=63-index.uid_bits;index.mask=(uint64_t(1)<<index.pos_bits)-1;
    index.intervals.resize(nodes);index.prefix_end.resize(nodes);return index;
}
void native_build_projection(State& s,NativeProjectionIndex& index){
    struct Origin { int unitig; int64_t step; const NativeReadAnchor* anchor; };
    std::map<std::string,std::vector<Origin>> origin;
    for(size_t i=0;i<index.unitigs.size();++i) {
        const auto& reads=index.unitigs[i].reads;
        for(size_t j=0;j<reads.size();++j)
            origin[reads[j].name].push_back({int(i),int64_t(j),&reads[j]});
    }
    using MappingKey=std::tuple<int,int,bool,int64_t>;
    std::map<MappingKey,std::vector<std::pair<uint64_t,uint64_t>>> anchors;
    std::set<int> source_contigs;uint64_t matched=0,clipped=0;
    // Allele constraints use stretches of consecutive shared read placements.
    // Contact projection below uses stricter coordinate-compatible intervals.
    struct Span { uint64_t us,ue,cs,ce,count; };
    using Chain = std::tuple<int,bool,int64_t>;
    std::ofstream allele_map;
    if(s.cfg.unitigs.empty()){
        s.cfg.unitigs=s.cfg.out/"native_unitig_map.csv";
        allele_map.open(s.cfg.unitigs);
        require(bool(allele_map),"Cannot write native unitig-to-contig map");
        allele_map<<"utg_id,utg_length,utg_start,utg_end,ctg_id,ctg_length,ctg_start,ctg_end,shared_reads,forward_reads,reverse_reads,orientation\n";
    }
    auto input=[&](const fs::path& path,const std::string& prefix){
        Lines in(path);std::string line;
        std::map<Chain,Span> active;
        int previous=-1;
        auto flush=[&] {
            if(allele_map.is_open())for(const auto& entry:active){
                const auto& [uid,rev,step]=entry.first;
                const auto& span=entry.second;
                const auto& u=index.unitigs[uid];const auto& c=s.seq[previous];
                allele_map<<u.name<<','<<u.length<<','<<span.us<<','<<span.ue<<','
                          <<c.name<<','<<c.length<<','<<span.cs<<','<<span.ce<<','<<span.count<<','
                          <<(rev?0:span.count)<<','<<(rev?span.count:0)<<','<<(rev?"reverse":"forward")<<'\n';
            }
            active.clear();
        };
        while(in.next(line)){
            if(line.rfind("S\t",0)==0){size_t first=line.find('\t',2),second=line.find('\t',first+1);require(first!=std::string::npos,"Malformed haplotype S record");std::string name=line.substr(2,first-2);int id=resolve(s,name.rfind(prefix,0)==0?name:prefix+name);require(source_contigs.insert(id).second,"Duplicated contig projection source");
                std::string seq=line.substr(first+1,second==std::string::npos?second:second-first-1);require(seq!="*"&&seq.size()==s.seq[id].length,"Projection source must contain exact final contig S sequence");
                for(char& c:seq)c=std::toupper(static_cast<unsigned char>(c));
                require(hybrid::digest(seq)==s.seq[id].sha,"Projection hap GFA/assembly sequence mismatch");
            }else if(line.rfind("A\t",0)==0){auto f=split(line);require(f.size()>=7,"Malformed haplotype A record");
                int id=resolve(s,f[1].rfind(prefix,0)==0?f[1]:prefix+f[1]);
                if(id!=previous){flush();previous=id;}
                auto hit=origin.find(f[4]);if(hit==origin.end()){flush();continue;}
                auto c=native_anchor(f);
                std::map<Chain,Span> fresh;
                for(auto& source:hit->second){const auto& a=*source.anchor;uint64_t low=std::max(a.start,c.start),high=std::min(a.end,c.end);if(low>=high)continue;
                    int64_t up=a.offset+(a.reverse?a.end-high:low-a.start),cp=c.offset+(c.reverse?c.end-high:low-c.start),span=high-low;bool rev=a.reverse!=c.reverse;
                    if(allele_map.is_open()){
                        const auto ue=std::min(index.unitigs[source.unitig].length,uint64_t(up+span));
                        const auto ce=std::min(s.seq[id].length,uint64_t(cp+span));
                        if(ue>uint64_t(up)&&ce>uint64_t(cp)){
                            Span range{uint64_t(up),ue,uint64_t(cp),ce,1};
                            auto old=active.find({source.unitig,rev,source.step-(rev?-1:1)});
                            if(old!=active.end()){
                                auto& p=old->second;
                                range={std::min(range.us,p.us),std::max(range.ue,p.ue),
                                       std::min(range.cs,p.cs),std::max(range.ce,p.ce),p.count+1};
                                active.erase(old);
                            }
                            fresh[{source.unitig,rev,source.step}]=range;
                        }
                    }
                    int64_t delta=rev?cp+span-1+up:cp-up;
                    int64_t lo=std::max(int64_t(0),up),hi=std::min(int64_t(index.unitigs[source.unitig].length),up+span);
                    if(rev){lo=std::max(lo,delta-int64_t(s.seq[id].length)+1);hi=std::min(hi,delta+1);}else{lo=std::max(lo,-delta);hi=std::min(hi,int64_t(s.seq[id].length)-delta);}
                    if(lo>=hi)continue;
                    if(lo!=up||hi!=up+span)++clipped;
                    anchors[{source.unitig,id,rev,delta}].emplace_back(lo,hi);++matched;
                }
                flush();
                active=std::move(fresh);
            }
        }
        flush();
    };
    input(s.cfg.native_hap1,"H1__");input(s.cfg.native_hap2,"H2__");require(source_contigs.size()==s.seq.size(),"Projection sources do not cover exactly the requested assembly");
    std::ofstream table(s.cfg.out/"native_unitig_to_contig.tsv");table<<"unitig\tcontig\tunitig_start_0\tunitig_end_0\tcontig_start_0\tcontig_end_0\torientation\taffine_offset\n";
    uint64_t blocks=0,covered=0;
    for(auto& item:anchors){auto [uid,cid,rev,delta]=item.first;auto intervals=item.second;std::sort(intervals.begin(),intervals.end());std::vector<std::pair<uint64_t,uint64_t>> merged;
        for(auto span:intervals){if(!merged.empty()&&span.first<=merged.back().second)merged.back().second=std::max(merged.back().second,span.second);else merged.push_back(span);}
        for(auto [start,end]:merged){index.intervals[uid].push_back({cid,delta,start,end,rev});++blocks;uint64_t cs=rev?delta-int64_t(end)+1:int64_t(start)+delta,ce=rev?delta-int64_t(start)+1:int64_t(end)+delta;
            table<<index.unitigs[uid].name<<'\t'<<s.seq[cid].name<<'\t'<<start<<'\t'<<end<<'\t'<<cs<<'\t'<<ce<<'\t'<<(rev?'-':'+')<<'\t'<<delta<<'\n';}
    }
    for(size_t uid=0;uid<index.intervals.size();++uid){auto& intervals=index.intervals[uid];std::sort(intervals.begin(),intervals.end(),[](const NativeProjection& a,const NativeProjection& b){return std::tie(a.start,a.end,a.contig,a.offset)<std::tie(b.start,b.end,b.contig,b.offset);});uint64_t high=0;
        for(auto& p:intervals){high=std::max(high,p.end);index.prefix_end[uid].push_back(high);}covered+=!intervals.empty();
    }
    s.stats["native_graph_unitigs"]=index.unitigs.size();s.stats["unitigs_with_projectable_intervals"]=covered;s.stats["shared_read_anchor_matches"]=matched;s.stats["clipped_read_anchors"]=clipped;s.stats["projection_blocks"]=blocks;
}
struct NativePlacedEnd {int contig;uint64_t center;bool operator<(const NativePlacedEnd& b)const{return std::tie(contig,center)<std::tie(b.contig,b.center);}};
std::vector<NativePlacedEnd> native_project_end(const NativeProjectionIndex& index,uint64_t encoded,uint32_t length){
    uint64_t uid=(encoded>>index.pos_bits)&((uint64_t(1)<<index.uid_bits)-1),pos=encoded&index.mask;bool rev=encoded>>63;
    require(uid<index.unitigs.size(),"Native hit unitig ID outside mapping graph");if(!length||pos>=index.unitigs[uid].length)return {};
    if((rev&&uint64_t(length)>pos+1)||(!rev&&uint64_t(length)>index.unitigs[uid].length-pos))return {};
    uint64_t low=rev?pos+1-length:pos,high=low+length;const auto& intervals=index.intervals[uid];const auto& maximum=index.prefix_end[uid];
    auto last=std::upper_bound(intervals.begin(),intervals.end(),low,[](uint64_t x,const NativeProjection& p){return x<p.start;});std::set<NativePlacedEnd> unique;
    for(size_t i=last-intervals.begin();i>0;){--i;if(maximum[i]<high)break;const auto& p=intervals[i];if(p.start>low||p.end<high)continue;
        int64_t start=p.reverse?p.offset-int64_t(high)+1:int64_t(low)+p.offset,end=p.reverse?p.offset-int64_t(low)+1:int64_t(high)+p.offset;
        require(start>=0&&end>start,"Invalid projected interval");unique.insert({p.contig,uint64_t((start+end)/2)});
    }
    return {unique.begin(),unique.end()};
}
void native_hic_contacts(State& s,const NativeProjectionIndex& index){
    struct NativeHit {uint64_t s,e,id,len;};static_assert(sizeof(NativeHit)==32,"pe_hit ABI mismatch");
    std::vector<NativeHit> buffer(32768);std::ifstream in(s.cfg.native_hits,std::ios::binary);require(native_binary<uint64_t>(in)==index.pairs,"Native cache changed during projection");
    long double intra_mass=0,inter_mass=0,endpoint_mass=0;uint64_t consumed=0,previous_s=0,previous_e=0;bool have_previous=false;
    while(consumed<index.pairs){size_t n=std::min(uint64_t(buffer.size()),index.pairs-consumed);in.read(reinterpret_cast<char*>(buffer.data()),n*sizeof(NativeHit));require(size_t(in.gcount())==n*sizeof(NativeHit),"Truncated native hit records");
        for(size_t j=0;j<n;++j){auto& hit=buffer[j];++s.stats["native_pairs"];if(have_previous&&hit.s==previous_s&&hit.e==previous_e){++s.stats["duplicate_native_coordinates"];continue;}previous_s=hit.s;previous_e=hit.e;have_previous=true;
            if((hit.len>>32)<s.cfg.native_min_span||uint32_t(hit.len)<s.cfg.native_min_span){++s.stats["filtered_short_span_pairs"];continue;}
            auto a=native_project_end(index,hit.s,hit.len>>32),b=native_project_end(index,hit.e,uint32_t(hit.len));
            if(a.empty()||b.empty()){++s.stats["unprojectable_pairs"];continue;}
            if(a.size()>s.cfg.max_projection_candidates||b.size()>s.cfg.max_projection_candidates){++s.stats["excess_placement_pairs"];continue;}
            if(a.size()>1||b.size()>1){++s.stats["ambiguous_pairs"];if(s.cfg.projection_policy=="unique"){++s.stats["rejected_ambiguous_pairs"];continue;}
                if(s.cfg.projection_policy=="inter"){
                    bool possible_intra=false;for(const auto& x:a)for(const auto& y:b)possible_intra|=x.contig==y.contig;
                    if(possible_intra){++s.stats["rejected_potential_intra_ambiguous_pairs"];continue;}
                }
            }
            else ++s.stats["unique_pairs"];
            ++s.stats["accepted_projected_pairs"];double weight=1.0/(a.size()*b.size());
            for(const auto& x:a)for(const auto& y:b){require(x.center<s.seq[x.contig].length&&y.center<s.seq[y.contig].length,"Projected position outside contig");
                if(x.contig==y.contig){intra_mass+=weight;continue;}s.full[key(x.contig,y.contig)]+=weight;inter_mass+=weight;
                auto end=[&](const NativePlacedEnd& p){double flank=std::min(double(s.cfg.endpoint_window),s.seq[p.contig].length/2.0);return p.center<=flank?2*p.contig:p.center>=s.seq[p.contig].length-flank?2*p.contig+1:-1;};
                int ex=end(x),ey=end(y);if(ex>=0&&ey>=0){s.ends[key(ex,ey)]+=weight;endpoint_mass+=weight;}
            }
        }
        consumed+=n;
    }
    require(std::abs(inter_mass+intra_mass-s.stats["accepted_projected_pairs"])<=1e-7*std::max(uint64_t(1),s.stats["accepted_projected_pairs"]),"Native projection inflated/dropped accepted pair mass");
    for(auto& row:s.full)s.full_order.emplace_back(row.first.first,row.first.second,row.second);
    std::ostringstream report;report<<std::setprecision(17)<<"{\"source\":\"native_unitig_pe_hit_cache\",\"new_HiC_mapping\":false,\"graph_identity_verified\":true,\"hap_sequence_identity_verified\":true,\"policy\":"<<quote(s.cfg.projection_policy)<<",\"minimum_native_span\":"<<s.cfg.native_min_span<<",\"MAPQ_and_NM_retained_in_legacy_cache\":false,\"uid_bits\":"<<index.uid_bits<<",\"weighted_intra_contacts\":"<<double(intra_mass)<<",\"weighted_inter_contacts\":"<<double(inter_mass)<<",\"weighted_endpoint_contacts\":"<<double(endpoint_mass)<<",\"stats\":{";bool comma=false;
    for(auto& row:s.stats){report<<(comma?",":"")<<quote(row.first)<<':'<<row.second;comma=true;}report<<"}}\n";write(s.cfg.out/"native_projection.json",report.str());
}
