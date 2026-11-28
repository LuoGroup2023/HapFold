// Native C++ implementation of MCL, homolog constraints and bidirected forest sorting.
// The confidence/forest iteration is adapted from HapHiC_sort.py (BSD-3-Clause),
// Copyright (c) 2023 Xiaofei Zeng. Full retained notice: THIRD_PARTY.md.
// LeanAsm additions: telomere locks, shared-origin exclusions, backbone reassignment,
// multiscale endpoint evidence, whole-path checks and reciprocal path extension.

struct UnionFind {
    std::vector<int> parent;
    explicit UnionFind(size_t n):parent(n){std::iota(parent.begin(),parent.end(),0);}
    int find(int n){return parent[n]==n?n:parent[n]=find(parent[n]);}
    bool unite(int a,int b){a=find(a);b=find(b);if(a==b)return false;parent[b]=a;return true;}
};
uint64_t union_length(std::vector<std::pair<uint64_t,uint64_t>> intervals){
    std::sort(intervals.begin(),intervals.end());uint64_t total=0,right=0;
    for(auto [a,b]:intervals){if(b>std::max(a,right))total+=b-std::max(a,right);right=std::max(right,b);}return total;
}
void pair_evidence(State& s){
    std::ofstream output(s.cfg.out/"allelic_pairs.tsv");output<<"a\tb\tshared_unitig_bp\tunitigs\tfraction_shorter\tallelic_exclusion\tpair_propagation\n";
    if(s.cfg.unitigs.empty())return;
    std::set<std::string> labels;for(auto& c:s.seq)if(!c.hap.empty())labels.insert(c.hap);require(labels.size()>=2,"Unitig pairing requires at least two haplotype labels");
    struct Span {uint64_t score=0,start=0,end=0;};std::map<std::string,std::map<int,Span>> byunitig;
    std::ifstream in(s.cfg.unitigs);std::string line;require(bool(std::getline(in,line)),"Missing shared-unitig CSV");auto h=header(line,',');
    while(std::getline(in,line))if(!line.empty()){
        auto f=split(line,',');int id=resolve(s,cell(f,h,"ctg_id"));auto length=number(cell(f,h,"ctg_length")),a=number(cell(f,h,"ctg_start")),b=number(cell(f,h,"ctg_end")),ua=number(cell(f,h,"utg_start")),ub=number(cell(f,h,"utg_end"));
        require(length==s.seq[id].length&&a<=b&&b<=length&&ua<=ub,"Invalid shared-unitig coordinates or length");auto& old=byunitig[cell(f,h,"utg_id")][id];uint64_t score=std::min(b-a,ub-ua);if(score>old.score)old={score,a,b};
    }
    struct Pair {Key ids;uint64_t bp=0,count=0;std::array<std::vector<std::pair<uint64_t,uint64_t>>,2> intervals;bool eligible=false;};std::map<Key,Pair> pairs;
    for(const auto& u:byunitig){if(u.second.size()>4)continue;for(auto a=u.second.begin();a!=u.second.end();++a)for(auto b=std::next(a);b!=u.second.end();++b){
        if(s.seq[a->first].hap.empty()||s.seq[b->first].hap.empty()||s.seq[a->first].hap==s.seq[b->first].hap)continue;
        Key ids=key(a->first,b->first);auto& p=pairs[ids];p.ids=ids;++p.count;p.intervals[0].emplace_back(a->second.start,a->second.end);p.intervals[1].emplace_back(b->second.start,b->second.end);
    }}
    std::map<int,uint64_t> best;std::vector<Pair*> sorted;
    for(auto& r:pairs){auto& p=r.second;p.bp=std::min(union_length(p.intervals[0]),union_length(p.intervals[1]));best[p.ids.first]=std::max(best[p.ids.first],p.bp);best[p.ids.second]=std::max(best[p.ids.second],p.bp);sorted.push_back(&p);}
    std::stable_sort(sorted.begin(),sorted.end(),[](const Pair* a,const Pair* b){return a->bp>b->bp;});
    for(auto p:sorted){auto [a,b]=p->ids;auto shorter=std::min(s.seq[a].length,s.seq[b].length);double fraction=double(p->bp)/shorter;
        p->eligible=p->bp>=250000&&fraction>=.10&&p->count>=3&&p->bp>=.5*std::max(best[a],best[b]);
        if(p->eligible){s.blocked.insert(p->ids);bool propagate=shorter>=10000000||(shorter>=1000000&&fraction>=.5);if(propagate&&!s.partners.count(a)&&!s.partners.count(b)){s.partners[a]=b;s.partners[b]=a;}}
        output<<s.seq[a].name<<'\t'<<s.seq[b].name<<'\t'<<p->bp<<'\t'<<p->count<<'\t'<<fraction<<'\t'<<(p->eligible?"True":"False")<<'\t'<<(s.partners.count(a)&&s.partners[a]==b?"True":"False")<<'\n';
    }
}
using Matrix=std::vector<double>;
Matrix square(const Matrix& a,size_t n){Matrix b(n*n,0);for(size_t i=0;i<n;++i)for(size_t k=0;k<n;++k){double x=a[i*n+k];if(x)for(size_t j=0;j<n;++j)b[i*n+j]+=x*a[k*n+j];}return b;}
void column_normalize(Matrix& m,size_t n){for(size_t j=0;j<n;++j){double sum=0;for(size_t i=0;i<n;++i)sum+=std::abs(m[i*n+j]);require(sum>0&&std::isfinite(sum),"MCL invalid column mass");for(size_t i=0;i<n;++i)m[i*n+j]/=sum;}}
std::vector<std::vector<int>> mcl_groups(State& s){
    const size_t n=s.seq.size();Matrix m(n*n,0);std::vector<double> degree(n,0);
    for(auto [a,b,count]:s.full_order){if(s.blocked.count(key(a,b)))continue;double w=count;if(!s.seq[a].hap.empty()&&!s.seq[b].hap.empty()&&s.seq[a].hap!=s.seq[b].hap)w*=s.cfg.phase_weight;m[a*n+b]+=w;m[b*n+a]+=w;}
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)degree[j]+=m[i*n+j];
    for(auto& d:degree)d=std::sqrt(std::max(d,1.0));
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)m[i*n+j]/=degree[i]*degree[j];
    for(size_t j=0;j<n;++j){double largest=.001;for(size_t i=0;i<n;++i)largest=std::max(largest,m[i*n+j]);m[j*n+j]=largest;}column_normalize(m,n);m=square(m,n);
    std::ofstream trace(s.cfg.out/"mcl_iterations.tsv");trace<<"iteration\tnonzero\tmax_absolute_change\tconverged\n";
    for(int iteration=0;iteration<100;++iteration){Matrix previous=m;if(iteration)m=square(m,n);for(auto& x:m)x=std::pow(x,s.cfg.inflation);column_normalize(m,n);
        for(size_t j=0;j<n;++j){size_t largest=0;for(size_t i=1;i<n;++i)if(m[i*n+j]>m[largest*n+j])largest=i;for(size_t i=0;i<n;++i)if(i!=largest&&m[i*n+j]<.0001)m[i*n+j]=0;}column_normalize(m,n);
        bool converged=iteration>1;double diff=0;size_t nonzero=0;for(size_t k=0;k<m.size();++k){diff=std::max(diff,std::abs(m[k]-previous[k]));converged&=std::abs(m[k]-previous[k])<=1e-8+1e-5*std::abs(previous[k]);nonzero+=m[k]!=0;}
        trace<<iteration+1<<'\t'<<nonzero<<'\t'<<diff<<'\t'<<converged<<'\n';if(converged)break;
    }
    std::set<std::vector<int>> unique;
    for(size_t i=0;i<n;++i)if(m[i*n+i]!=0){std::vector<int> group;for(size_t j=0;j<n;++j)if(m[i*n+j]!=0)group.push_back(j);unique.insert(group);}
    std::vector<int> membership(n,0);std::vector<std::vector<int>> groups(unique.begin(),unique.end());for(auto& g:groups)for(int id:g)++membership[id];for(int count:membership)require(count==1,"MCL did not produce an exact partition");
    return groups;
}
void reassign_small(State& s){
    std::vector<int> original(s.seq.size(),-1);for(size_t g=0;g<s.groups.size();++g)for(int id:s.groups[g])original[id]=g;
    std::map<Key,uint64_t> group_pairs;std::map<int,int> group_partner;
    if(s.cfg.pair_weight)for(auto [a,b]:s.partners)if(original[a]!=original[b])group_pairs[{original[a],original[b]}]+=std::min(s.seq[a].length,s.seq[b].length);
    for(size_t g=0;g<s.groups.size();++g){std::pair<uint64_t,int> best{0,-1};for(auto& p:group_pairs)if(p.first.first==int(g))best=std::max(best,{p.second,p.first.second});if(best.second>=0)group_partner[g]=best.second;}
    std::vector<std::vector<std::pair<int,double>>> adjacency(s.seq.size());for(auto [a,b,n]:s.full_order){adjacency[a].emplace_back(b,n);adjacency[b].emplace_back(a,n);}
    std::vector<int> order(s.seq.size()),assign=original;std::iota(order.begin(),order.end(),0);std::stable_sort(order.begin(),order.end(),[&](int a,int b){return s.seq[a].length>s.seq[b].length;});
    std::ofstream out(s.cfg.out/"reassignments.tsv");out<<"contig\toriginal_group\tnew_group\tconfidence\n";
    for(int id:order){if(s.seq[id].length>=s.cfg.backbone_min)continue;std::vector<int> insertion_order;std::map<int,double> values,mass;
        for(auto [b,v]:adjacency[id])if(s.seq[b].length>=s.cfg.backbone_min&&!s.blocked.count(key(id,b))){int g=original[b];if(!values.count(g))insertion_order.push_back(g);values[g]+=v;mass[g]+=std::sqrt(double(s.seq[b].length));}
        for(auto& p:values)p.second/=std::max(mass[p.first],1.0);
        if(s.cfg.pair_weight&&s.partners.count(id)){int pg=original[s.partners[id]];if(group_partner.count(pg)){int target=group_partner[pg];if(values.count(target))values[target]*=1+s.cfg.pair_weight;}}
        std::stable_sort(insertion_order.begin(),insertion_order.end(),[&](int a,int b){return values[a]>values[b];});if(insertion_order.empty()||values[insertion_order[0]]<=0)continue;
        int best=insertion_order[0];double confidence=insertion_order.size()>1?values[best]/(values[insertion_order[1]]+1e-12):std::numeric_limits<double>::infinity();if(confidence<s.cfg.reassign_ratio)continue;
        bool blocked=false;for(int b:s.groups[best])blocked|=s.blocked.count(key(id,b));if(blocked)continue;if(best!=original[id]){assign[id]=best;++s.reassignments;out<<s.seq[id].name<<'\t'<<original[id]<<'\t'<<best<<'\t'<<confidence<<'\n';}
    }
    // Keep the first-encounter group order used by the input contig traversal.
    std::vector<std::vector<int>> groups;std::map<int,size_t> index;
    for(size_t i=0;i<s.seq.size();++i){if(!index.count(assign[i])){index[assign[i]]=groups.size();groups.emplace_back();}groups[index[assign[i]]].push_back(i);}s.groups=std::move(groups);
    std::ofstream outgroups(s.cfg.out/"groups.tsv");outgroups<<"group\tcontig\tlength\n";for(size_t g=0;g<s.groups.size();++g)for(int id:s.groups[g])outgroups<<g<<'\t'<<s.seq[id].name<<'\t'<<s.seq[id].length<<'\n';
}
using Half=std::vector<int>;
double half_length(const State& s,const Half& half){double result=0;for(int e:half)result+=s.seq[e/2].length/2.0;return result;}
void append(Half& a,const Half& b){a.insert(a.end(),b.begin(),b.end());}
Half reversed(Half a){std::reverse(a.begin(),a.end());return a;}
struct HalfPair {Half first,second;};
HalfPair split_scaffold(const State& s,const std::vector<int>& path,const std::vector<Half>& halves,std::set<Key>& known){
    require(path.size()%2==0,"Odd bidirected path");Half result;
    for(size_t i=0;i<path.size();i+=2){Half a=halves[path[i]],b=halves[path[i+1]];require(!a.empty()&&!b.empty(),"Empty half");
        if(known.count(key(a.front(),b.front())))a=reversed(a);
        else if(known.count(key(a.back(),b.back())))b=reversed(b);
        else if(known.count(key(a.front(),b.back()))){a=reversed(a);b=reversed(b);}
        else require(known.count(key(a.back(),b.front())),"Unresolved bidirected adjacency");
        append(result,a);append(result,b);
    }
    double target=half_length(s,result)/2,accum=0,best=std::numeric_limits<double>::infinity();size_t split_at=0;
    for(size_t i=0;i<result.size();++i){accum+=s.seq[result[i]/2].length/2.0;double diff=std::abs(accum-target);if(diff<best){best=diff;split_at=i+1;}}
    require(split_at>0&&split_at<result.size(),"Cannot split scaffold halves");Half a(result.begin(),result.begin()+split_at),b(result.begin()+split_at,result.end());known.insert(key(a.back(),b.front()));return {a,b};
}
// Retain the established 5Mb aggregate-half rule; original endpoint evidence is 1Mb by default.
std::pair<Half,double> flank_half(const State& s,const Half& half,bool backwards){
    double rest=half_length(s,half);if(rest<=5000000)return {half,rest};size_t m=0;
    for(;m<half.size();++m){int e=half[backwards?half.size()-1-m:m];double len=s.seq[e/2].length/2.0;if(rest-len>5000000)rest-=len;else break;}
    Half trimmed=half;if(m){if(backwards)trimmed=Half(half.begin()+m,half.end());else trimmed=Half(half.begin(),half.end()-m);}return {trimmed,half_length(s,trimmed)};
}
std::vector<Half> forest_sort(State& s,std::vector<int> group){
    std::stable_sort(group.begin(),group.end(),[&](int a,int b){return s.seq[a].length>s.seq[b].length;});if(group.size()==1)return {Half{2*group[0],2*group[0]+1}};
    std::map<int,int> initial_index;std::vector<int> initial_ends;std::vector<std::tuple<int,int,double>> ordered_links;
    auto index=[&](int e){if(!initial_index.count(e)){initial_index[e]=initial_ends.size();initial_ends.push_back(e);}return initial_index[e];};
    for(size_t i=0;i<group.size();++i)for(size_t j=i+1;j<group.size();++j){int a=group[i],b=group[j];if(s.seq[a].name>s.seq[b].name)std::swap(a,b);
        for(int x:{0,1})for(int y:{0,1}){int ea=2*a+x,eb=2*b+y,ia=index(ea),ib=index(eb);double count=contact(s.ends,ea,eb);
            double minimum=s.cfg.initial_min_links;
            if(count>0&&count>=minimum&&!s.telo.count(ea)&&!s.telo.count(eb)&&!s.blocked.count(key(a,b)))ordered_links.emplace_back(ia,ib,count);}}
    size_t shape=2*group.size(),base_shape=shape;Matrix old(shape*shape,0);for(auto [a,b,n]:ordered_links)old[a*shape+b]=old[b*shape+a]=float(n);
    std::vector<Half> halves;for(int e:initial_ends)halves.push_back(Half{e});std::set<Key> known;std::vector<Key> sisters;
    std::vector<Half> output,removed;for(int id:group){sisters.emplace_back(initial_index[2*id],initial_index[2*id+1]);output.push_back({2*id,2*id+1});known.insert(key(2*id,2*id+1));}
    std::map<Half,std::pair<Half,double>> flank_cache;Matrix density;bool reuse_density=false;
    for(size_t iteration=0;output.size()>1;++iteration){require(iteration<10000,"Endpoint forest iteration limit exceeded");
        if(!reuse_density){density.assign(shape*shape,0);for(auto [a,b,count]:ordered_links){double la=flank_cache.count(halves[a])?flank_cache[halves[a]].second:half_length(s,halves[a]);double lb=flank_cache.count(halves[b])?flank_cache[halves[b]].second:half_length(s,halves[b]);double value=double(float(count))/(la*lb);density[a*shape+b]=density[b*shape+a]=value;}}
        Matrix confidence(shape*shape,0);double maxs=0;
        for(auto [a,b,count]:ordered_links){double largest=0,second=0;
            // The candidate occurs once at each endpoint; exclude exactly one copy,
            // then take second largest, as in the original confidence definition.
            std::vector<double> all;all.reserve(2*shape-1);for(size_t k=0;k<shape;++k)if(int(k)!=b)all.push_back(density[a*shape+k]);for(size_t k=0;k<shape;++k)all.push_back(density[k*shape+b]);
            for(double d:all){if(d>largest){second=largest;largest=d;}else if(d>second)second=d;}
            double d=density[a*shape+b],v=d==0?0:second==0?2:d/second;confidence[a*shape+b]=confidence[b*shape+a]=v;maxs=std::max(maxs,v);
        }
        if(maxs<=s.cfg.confidence){if(output.size()<=2)break;
            auto removed_pair=sisters.back();sisters.pop_back();ordered_links.erase(std::remove_if(ordered_links.begin(),ordered_links.end(),[&](auto e){int a=std::get<0>(e),b=std::get<1>(e);return a==removed_pair.first||a==removed_pair.second||b==removed_pair.first||b==removed_pair.second;}),ordered_links.end());
            removed.push_back(output.back());output.pop_back();Matrix smaller((shape-2)*(shape-2));for(size_t i=0;i<shape-2;++i)for(size_t j=0;j<shape-2;++j)smaller[i*(shape-2)+j]=density[i*shape+j];density=std::move(smaller);shape-=2;halves.resize(shape);reuse_density=true;continue;
        }
        reuse_density=false;for(auto [a,b,n]:ordered_links)if(confidence[a*shape+b]<=s.cfg.confidence)confidence[a*shape+b]=confidence[b*shape+a]=0;
        for(auto [a,b]:sisters)confidence[a*shape+b]=confidence[b*shape+a]=maxs>1?2*maxs:2;
        std::vector<std::tuple<double,int,int>> edges;for(size_t a=0;a<shape;++a)for(size_t b=a+1;b<shape;++b)if(confidence[a*shape+b]>0)edges.emplace_back(confidence[a*shape+b],a,b);
        std::stable_sort(edges.begin(),edges.end(),[](auto a,auto b){return std::get<0>(a)>std::get<0>(b);});UnionFind uf(shape);std::vector<std::vector<int>> tree(shape);
        for(auto [w,a,b]:edges)if(uf.unite(a,b)){tree[a].push_back(b);tree[b].push_back(a);}
        std::set<int> visited;std::vector<std::pair<std::vector<int>,double>> components;
        for(size_t begin=0;begin<shape;++begin)if(!visited.count(begin)){
            std::vector<int> nodes{int(begin)};visited.insert(begin);for(size_t i=0;i<nodes.size();++i)for(int next:tree[nodes[i]])if(visited.insert(next).second)nodes.push_back(next);
            std::sort(nodes.begin(),nodes.end());std::vector<int> ends;for(int id:nodes){require(tree[id].size()<=2,"Forked endpoint forest");if(tree[id].size()==1)ends.push_back(id);}require(ends.size()==2,"Invalid/circular endpoint forest");
            std::vector<int> path;int previous=-1,current=ends[0];while(true){path.push_back(current);int next=-1;for(int v:tree[current])if(v!=previous){next=v;break;}if(next<0)break;previous=current;current=next;}
            double length=0;for(int id:path)length+=half_length(s,halves[id]);components.push_back({path,length});
        }
        std::stable_sort(components.begin(),components.end(),[](const auto& a,const auto& b){return a.second>b.second;});std::vector<Half> new_halves;output.clear();sisters.clear();
        for(auto& component:components){auto& path=component.first;Half a,b;if(path.size()==2){a=halves[path[0]];b=halves[path[1]];}else{auto split=split_scaffold(s,path,halves,known);a=split.first;b=split.second;flank_cache[a]=flank_half(s,a,true);flank_cache[b]=flank_half(s,b,false);}
            int id=new_halves.size();new_halves.push_back(a);new_halves.push_back(b);sisters.emplace_back(id+1,id);Half full=a;append(full,b);output.push_back(full);
        }
        shape=new_halves.size();halves=std::move(new_halves);ordered_links.clear();
        for(size_t a=0;a<shape;++a)for(size_t b=0;b<a;++b){if(a/2==b/2)continue;const Half& ha=flank_cache.count(halves[a])?flank_cache[halves[a]].first:halves[a];const Half& hb=flank_cache.count(halves[b])?flank_cache[halves[b]].first:halves[b];double count=0;
            for(int ea:ha)for(int eb:hb)count+=old[initial_index[ea]*base_shape+initial_index[eb]];
            if(count)ordered_links.emplace_back(a,b,count);
        }
    }
    for(auto it=removed.rbegin();it!=removed.rend();++it)output.push_back(*it);
    return output;
}
void sort_paths(State& s){
    std::set<int> used;
    for(const auto& group:s.groups){auto raw=forest_sort(s,group);for(const auto& ends:raw){require(ends.size()%2==0,"Odd contig endpoint path");Path current;std::set<int> seen;
        for(size_t i=0;i<ends.size();i+=2){require(ends[i]/2==ends[i+1]/2&&ends[i]%2!=ends[i+1]%2,"Contig endpoints separated");Node n{ends[i]/2,bool(ends[i]%2)};require(used.insert(n.id).second,"Repeated forest contig");
            if(!current.empty()){auto e=join(current.back(),n);std::string reason;if(s.telo.count(e.first)||s.telo.count(e.second))reason="terminal_telomere_interior";for(int id:seen)if(s.blocked.count(key(id,n.id)))reason+=(reason.empty()?"":";")+std::string("allelic_path_conflict");if(contact(s.ends,e.first,e.second)<=0)reason+=(reason.empty()?"":";")+std::string("no_direct_oriented_end_contact");
                double minimum=s.cfg.initial_min_links;
                if(contact(s.ends,e.first,e.second)>0&&contact(s.ends,e.first,e.second)<minimum)reason+=(reason.empty()?"":";")+std::string("oriented_end_contact_below_floor");
                if(!reason.empty()){s.decisions<<s.seq[current.back().id].name<<'\t'<<s.seq[n.id].name<<'\t'<<reason<<'\n';s.paths.push_back(current);current.clear();seen.clear();}}
            current.push_back(n);seen.insert(n.id);
        }
        if(!current.empty())s.paths.push_back(current);
    }}require(used.size()==s.seq.size(),"Forest lost input contigs");
}
void extend_paths(State& s){
    std::vector<int> group(s.seq.size(),-1);for(size_t g=0;g<s.groups.size();++g)for(int id:s.groups[g])group[id]=g;
    std::ofstream out(s.cfg.out/"extensions.tsv");out<<std::setprecision(17)<<"a\tb\tend_a\tend_b\tlinks\tscore\titeration\n";
    struct Candidate {double score,count;int i,j;bool ai,bj;int ea,eb;};
    auto tuple=[&](const Candidate& c){return std::make_tuple(c.score,c.count,c.i,c.j,c.ai,c.bj,end_name(s,c.ea),end_name(s,c.eb));};
    for(int iteration=0;iteration<1000;++iteration){std::vector<Candidate> candidates;
        for(size_t i=0;i<s.paths.size();++i)for(size_t j=i+1;j<s.paths.size();++j){if(group[s.paths[i][0].id]!=group[s.paths[j][0].id]||conflict(s,s.paths[i],s.paths[j]))continue;
            for(bool ai:{false,true})for(bool bj:{false,true}){Node a=ai?s.paths[i].front():s.paths[i].back(),b=bj?s.paths[j].back():s.paths[j].front();if(ai)a.reverse=!a.reverse;if(bj)b.reverse=!b.reverse;
                int ea=2*a.id+!a.reverse,eb=2*b.id+b.reverse;if(s.telo.count(ea)||s.telo.count(eb))continue;double count=contact(s.ends,ea,eb);
                double minimum=s.cfg.initial_min_links;
                if(count<std::max(double(s.cfg.min_links),minimum))continue;
                double score=count/std::sqrt(double(std::min(s.seq[a.id].length,uint64_t(5000000)))*std::min(s.seq[b.id].length,uint64_t(5000000)));candidates.push_back({score,count,int(i),int(j),ai,bj,ea,eb});
        }}
        if(candidates.empty())break;
        std::sort(candidates.begin(),candidates.end(),[&](const Candidate& a,const Candidate& b){return tuple(a)>tuple(b);});int selected=-1;
        for(size_t i=0;i<candidates.size();++i){const auto& a=candidates[i];double alternative=0;for(const auto& b:candidates)if(key(a.ea,a.eb)!=key(b.ea,b.eb)&&(a.ea==b.ea||a.ea==b.eb||a.eb==b.ea||a.eb==b.eb))alternative=std::max(alternative,b.score);if(a.score/std::max(alternative,1e-12)>=s.cfg.confidence){selected=i;break;}}
        if(selected<0)break;
        auto c=candidates[selected];Path a=c.ai?reverse(s.paths[c.i]):s.paths[c.i],b=c.bj?reverse(s.paths[c.j]):s.paths[c.j];out<<s.seq[a.back().id].name<<'\t'<<s.seq[b.front().id].name<<'\t'<<end_name(s,c.ea)<<'\t'<<end_name(s,c.eb)<<'\t'<<c.count<<'\t'<<c.score<<'\t'<<iteration<<'\n';a.insert(a.end(),b.begin(),b.end());s.paths[c.i]=std::move(a);s.paths.erase(s.paths.begin()+c.j);++s.extensions;
    }
}
