#include "Stage3.h"
#include "V04Policy.h"
#include <algorithm>
#include <numeric>
#include <sstream>
namespace hybrid {
std::pair<char,char> geometry(const Hit&h){int64_t ts=h.ts,te=h.te;if(h.strand=='-'){ts=h.tl-h.te;te=h.tl-h.ts;}auto l=std::min(h.qs,ts),r=std::min(h.ql-h.qe,h.tl-te),span=std::min(h.qe-h.qs,te-ts);if(std::max(l,r)>leanasm_v04::policy().max_hang||span<.8*(span+l+r)||(h.qs<=ts&&h.ql-h.qe<=h.tl-te)||(h.qs>=ts&&h.ql-h.qe>=h.tl-te)||span+l+r<50)return {0,0};return h.qs>ts?std::make_pair('R',h.strand=='+'?'L':'R'):std::make_pair('L',h.strand=='+'?'R':'L');}
Support query_support(const std::vector<Hit>&hits,const std::unordered_map<std::string,std::string>&alias,const std::set<std::string>&sr,unsigned cutoff){
    Support out;if(hits.empty())return out;out.qlen=hits.front().ql;std::map<std::string,std::vector<Interval>> peers;std::set<std::string>left,right;
    for(auto&h:hits){if(sr.count(h.t))continue;auto it=alias.find(h.t);std::string parent=it==alias.end()?h.t:it->second;if(parent==h.q)continue;peers[parent].push_back({h.qs,h.qe});auto g=geometry(h);if(g.first){(g.first=='L'?left:right).insert(parent);out.targets[g.first=='L'?0:1].push_back({h.t,g.second});}}
    out.left=left.size();out.right=right.size();std::vector<uint64_t>bins((out.qlen+999)/1000);
    for(auto&peer:peers)for(auto&r:merge_intervals(peer.second))for(int64_t b=r.lo/1000;b<=(r.hi-1)/1000;++b)bins.at(b)+=std::min<int64_t>(r.hi,(b+1)*1000)-std::max<int64_t>(r.lo,b*1000);
    unsigned low=0;for(unsigned b=0;b<bins.size();++b){double depth=double(bins[b])/std::max<int64_t>(1,std::min<int64_t>(1000,out.qlen-b*1000));if(depth<cutoff){++low;out.weak.push_back({{int64_t(b)*1000,std::min<int64_t>(out.qlen,(b+1)*1000)},depth});}}
    out.low=bins.empty()?1.:double(low)/bins.size();for(auto&v:out.targets){std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());}return out;
}
Graph read_graph(const fs::path&path,const fs::path&seq){Graph g;std::unordered_map<std::string,unsigned>names;TextLines in(path);std::string l;std::vector<std::vector<std::string>>links;
    while(in.next(l)){auto a=fields(l);if(a[0]=="S"){Node n;n.name=a.at(1);n.sequence=a.at(2)=="*"?"":a.at(2);for(auto&f:a)if(f.rfind("LN:i:",0)==0)n.length=std::stoll(f.substr(5));names[n.name]=g.nodes.size();g.nodes.push_back(std::move(n));}else if(a[0]=="A"){auto&n=g.nodes.at(names.at(a[1]));n.reads.push_back({a.at(4),std::stoll(a[2]),std::stoll(a[6])-std::stoll(a[5]),a[3][0]});}else if(a[0]=="L")links.push_back(a);}
    for(auto&a:links)g.edges.push_back({names.at(a[1]),names.at(a[3]),a[2]=="+"?'R':'L',a[4]=="+"?'L':'R'});
    if(!seq.empty()){TextLines s(seq);while(s.next(l)){auto a=fields(l);if(a[0]=="S")g.nodes.at(names.at(a[1])).sequence=a[2];}}return g;
}
Detector::Detector(Policy p,std::vector<Feature>f,std::vector<Origin>r):policy(p),profile(std::move(f)),registry(std::move(r)){
    std::vector<double>positive;for(unsigned i=0;i<profile.size();++i){require(raw.emplace(profile[i].name,i).second,"Duplicate profile parent");if(profile[i].mean>0)positive.push_back(profile[i].mean);}std::sort(positive.begin(),positive.end());size_t n=positive.size();median=n?(n%2?positive[n/2]:(positive[n/2-1]+positive[n/2])/2):0;
}
void Detector::graph(const Graph&g){
    candidates.clear();anchors.clear();std::vector<unsigned>uf(g.nodes.size());std::iota(uf.begin(),uf.end(),0);auto find=[&](unsigned v){while(v!=uf[v]){uf[v]=uf[uf[v]];v=uf[v];}return v;};std::vector<std::map<char,unsigned>>degree(g.nodes.size());
    for(auto&e:g.edges){uf[find(e.from)]=find(e.to);degree[e.from][e.from_end]++;degree[e.to][e.to_end]++;}
    std::unordered_map<std::string,std::string>alias;std::map<std::string,unsigned>dose;std::set<std::string>sr;
    for(auto&r:registry){if(r.kind!="ONT_EXTEND")alias[r.helper]=r.parent;
        if(r.kind=="SR_sequence"||r.kind=="SR_HELPER"||r.kind=="ONT_EXTEND")sr.insert(r.helper);
        if(r.kind!="SR_sequence"&&r.kind!="SR_HELPER")++dose[r.parent];}
    using Ends=std::set<std::pair<unsigned,char>>;std::unordered_map<std::string,Ends>exact;std::set<std::string>boundary;
    uint64_t all_anchor_count=0;
    for(unsigned i=0;i<g.nodes.size();++i){auto&n=g.nodes[i];unsigned component=find(i);for(auto&r:n.reads){for(char side:{'L','R'}){bool near=side=='L'?r.pos<policy.anchor:r.pos+r.span>=n.length-policy.anchor;if(near&&!degree[i][side]){char re=r.strand=='+'?side:(side=='L'?'R':'L');exact[r.name].insert({component,re});auto it=alias.find(r.name);boundary.insert(it==alias.end()?r.name:it->second);}}}
        for(char side:{'L','R'})if(!degree[i][side]&&n.sequence.size()>=leanasm_v04::policy().read_min){++all_anchor_count;std::set<std::string>bio;for(auto&r:n.reads){auto it=alias.find(r.name);auto name=it==alias.end()?r.name:it->second;if(raw.count(name)&&!sr.count(r.name)&&(side=='L'?r.pos<5000:r.pos+r.span>=n.length-5000))bio.insert(name);}if(!bio.empty()){Anchor a;a.name="anchor_"+std::to_string(all_anchor_count);a.unitig=n.name;a.component=g.nodes[component].name;a.end=side;a.sequence=side=='L'?n.sequence.substr(0,5000):n.sequence.substr(n.sequence.size()>5000?n.sequence.size()-5000:0);anchors.push_back(std::move(a));}}}
    for(unsigned i=0;i<profile.size();++i){auto&p=profile[i];unsigned d=dose[p.name];if(p.length<leanasm_v04::policy().read_min||d>=1000000)continue;auto it=supports.find(p.name);Support empty;const Support&s=it==supports.end()?empty:it->second;
        std::set<unsigned>touch[2];for(unsigned side=0;side<2;++side)for(auto&t:s.targets[side]){auto ex=exact.find(t.first);if(ex!=exact.end())for(auto&e:ex->second)if(e.second==t.second)touch[side].insert(e.first);}
        bool bridge=false;for(auto a:touch[0])for(auto b:touch[1])if(a!=b)bridge=true;bool near=boundary.count(p.name)||!touch[0].empty()||!touch[1].empty();std::set<unsigned>all=touch[0];all.insert(touch[1].begin(),touch[1].end());bool repeat=p.high>.2||all.size()>policy.max_components;
        bool weak=std::min(s.left,s.right)<=policy.max_peers||s.low>=policy.low_fraction;double score=100*int(bridge)+20*int(near)+10*int(std::min(s.left,s.right)<=2)+10*s.low+5*int(p.mean>0&&p.mean<.6*median)-30*int(repeat)-5*int(d);
        if(near&&(bridge||weak)&&!repeat)candidates.push_back({i,score,s.low,s.left,s.right,d,bridge,near,repeat,s.left<s.right?'L':(s.right<s.left?'R':'B')});}
    for(auto&c:candidates)c.tie=digest(std::to_string(policy.seed)+":"+profile[c.raw].name);
    std::stable_sort(candidates.begin(),candidates.end(),[](const Candidate&a,const Candidate&b){if(a.score!=b.score)return a.score>b.score;return a.tie<b.tie;});
}
void Detector::write(const fs::path&out)const{
    fs::create_directories(out);std::vector<std::string>all,ont,sr,weak;
    std::vector<std::string>eo,es;
    for(auto&c:candidates){auto name=profile[c.raw].name;es.push_back(name);if(c.dose<policy.cap)eo.push_back(name);}
    auto chosen=choose_budget(budget,eo,es,policy.ont_budget,policy.sr_budget);
    std::set<std::string>os(chosen.ont.begin(),chosen.ont.end()),ss(chosen.sr.begin(),chosen.sr.end());
    atomic_write(out/"budget.json",chosen.json);
    atomic_write(out/"eligible_ONT.names",[&](){std::string s;for(auto&n:eo)s+=n+"\n";return s;}());
    atomic_write(out/"eligible_SR.names",[&](){std::string s;for(auto&n:es)s+=n+"\n";return s;}());
    std::string header="parent\tlength\tnative_depth\tleft_independent_peers\tright_independent_peers\tlow_peer_window_fraction\topposite_end_components\tendpoint_related\trepeat_flag\texisting_helpers\tscore\tweak_side\tselected";
    for(unsigned i=0;i<candidates.size();++i){auto&c=candidates[i];auto&p=profile[c.raw];std::ostringstream row;row<<std::setprecision(17)<<p.name<<'\t'<<p.length<<'\t'<<p.mean<<'\t'<<c.left<<'\t'<<c.right<<'\t'<<c.low<<'\t'<<c.bridge<<'\t'<<c.boundary<<'\t'<<c.repeat<<'\t'<<c.dose<<'\t'<<c.score<<'\t'<<c.side<<'\t'<<ss.count(p.name);all.push_back(row.str());if(ss.count(p.name))sr.push_back(row.str());if(os.count(p.name))ont.push_back(row.str());
        if(ss.count(p.name)){auto it=supports.find(p.name);if(it!=supports.end())for(auto&w:it->second.weak){std::ostringstream line;line<<std::setprecision(17)<<p.name<<'\t'<<w.first.lo<<'\t'<<w.first.hi<<'\t'<<w.second;weak.push_back(line.str());}}}
    write_table(out/"candidates.tsv",header,all);write_table(out/"selected_ONT.tsv",header,ont);write_table(out/"selected_SR.tsv",header,sr);write_table(out/"weak_windows.tsv","parent\tstart\tend\tindependent_peer_depth",weak);
    std::vector<std::string>ar;std::string fa;for(auto&a:anchors){ar.push_back(a.name+"\t"+a.unitig+"\t"+std::string(1,a.end)+"\t"+a.component+"\t"+std::to_string(a.sequence.size()));fa+=">"+a.name+"\n"+a.sequence+"\n";}write_table(out/"anchors.tsv","anchor\tunitig\tend\tcomponent\tlength",ar);atomic_write(out/"anchors.fa",fa);
    atomic_write(out/"selection.json","{\"eligible_candidates\":"+std::to_string(all.size())+",\"ONT_selected\":"+std::to_string(ont.size())+",\"SR_selected\":"+std::to_string(sr.size())+",\"raw_native_median\":"+std::to_string(median)+",\"independent_support_collapsed\":true,\"reference_used\":false}\n");
}
}
