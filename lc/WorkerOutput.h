#pragma once

namespace leanasm {
enum class WorkerOutput { Full, Unitigs, Contigs };
extern WorkerOutput worker_output;
extern bool lc_worker;
extern bool debug_primary_before_hic;
}
