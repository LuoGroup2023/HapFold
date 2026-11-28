#pragma once
#include <cstdint>
#include "native_stage1/Support.h"
namespace leanasm {
enum ChimeraStage {CHEMICAL=0,READ_CHIMERA,READ_GRAPH,CHEMICAL_GRAPH,BUBBLE_CHIMERA,UNITIG_TOPOLOGY,CHIMERA_STAGE_COUNT};
// Only the controller's verified, cumulative helper provenance authorizes IDs.
// Standalone native assembly never enables this policy by environment variables.
void configure_helper_policy(const hybrid::fs::path& file);
void initialize_helper_policy();
bool helper_chimera_protected(uint64_t id);
bool skip_helper_chimera(uint64_t id,ChimeraStage stage);
bool helper_policy_enabled();
void write_helper_policy_report();
}
