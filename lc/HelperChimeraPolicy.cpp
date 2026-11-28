#include "HelperChimeraPolicy.h"
#include "Process_Read.h"
#include <atomic>
#include <set>
#include <map>
#include <sstream>
#include <cstdio>
namespace leanasm {
namespace {
bool enabled=false,initialized=false;
hybrid::fs::path report;
std::set<std::string> names;
std::vector<uint8_t> mask;
std::atomic<uint64_t> counts[CHIMERA_STAGE_COUNT]{};
uint64_t admitted=0;
const char *labels[]={"chemical","read_chimera","read_graph_chimera","chemical_graph_chimera","bubble_chimera","unitig_topology_chimera"};
}
void configure_helper_policy(const hybrid::fs::path& path) {
    using namespace hybrid;
    require(!initialized&&names.empty(),"Helper policy cannot be reconfigured in a native worker");
    std::map<std::string,std::string> values;
    std::istringstream in(read_text(path));std::string line;
    while(std::getline(in,line)){auto f=fields(line);require(f.size()==2&&values.emplace(f[0],f[1]).second,"Invalid helper-policy metadata");}
    require(values["schema"]=="1"&&(values["enabled"]=="0"||values["enabled"]=="1"),"Invalid helper protection mode");
    require(values["scope"]=="validated_generated_helpers","Helper policy requires generated-helper provenance");
    require(sha256(values.at("names"))==values.at("names_sha256"),"Helper whitelist checksum mismatch");
    std::istringstream ids(read_text(values.at("names")));
    while(std::getline(ids,line)) {
        require(!line.empty()&&line.find_first_of(" \t\r")==std::string::npos&&names.insert(line).second,"Invalid/duplicate exact helper ID");
    }
    require(names.size()==integer(values.at("records"),"helper whitelist records"),"Helper policy count mismatch");
    enabled=values["enabled"]=="1";report=path.parent_path()/"helper_chimera.json";
}
void initialize_helper_policy() {
    if(initialized)return;initialized=true;
    if(enabled&&!names.empty()) {
        mask.assign(R_INF.total_reads,0);
        for(uint64_t i=0;i<R_INF.total_reads;++i) {
            if(names.count(std::string(Get_NAME(R_INF,i),Get_NAME_LENGTH(R_INF,i))))mask[i]=1,++admitted;
        }
    }
    if(!report.empty())fprintf(stderr,"[LeanAsm::helper_chimera] enabled=%u requested=%zu admitted=%lu biological_ONT_checks=normal\n",unsigned(enabled),names.size(),admitted);
}
bool helper_policy_enabled(){return enabled&&!names.empty();}
bool helper_chimera_protected(uint64_t id){return enabled&&id<mask.size()&&mask[id];}
bool skip_helper_chimera(uint64_t id,ChimeraStage stage) {
    if(!helper_chimera_protected(id))return false;
    ++counts[stage];return true;
}
void write_helper_policy_report() {
    if(report.empty())return;
    std::string json="{\"schema\":1,\"enabled\":"+std::string(enabled?"true":"false")+",\"requested_helpers\":"+std::to_string(names.size())+
        ",\"admitted_protected_helpers\":"+std::to_string(admitted)+",\"biological_ONT_chimera_detection\":true,\"ordinary_geometry_containment_phase_filters\":true,\"stage_bypass_opportunities\":{";
    for(unsigned i=0;i<CHIMERA_STAGE_COUNT;++i) {
        json+=(i?",":"")+hybrid::quote(labels[i])+":"+std::to_string(counts[i].load());
        if(enabled)fprintf(stderr,"[LeanAsm::helper_chimera] %s=%lu\n",labels[i],counts[i].load());
    }
    hybrid::atomic_write(report,json+"}}\n");
}
}
