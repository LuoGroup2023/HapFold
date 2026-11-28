#include "hifiasm_entry.h"
#include "native_stage1/HybridController.h"
#include "native_stage1/HybridObservers.h"
#include "HelperChimeraPolicy.h"
#include "Stage3.h"
#include "WorkerOutput.h"

#include <iostream>
#include <sys/resource.h>

leanasm::WorkerOutput leanasm::worker_output = leanasm::WorkerOutput::Full;
bool leanasm::lc_worker = false;
bool leanasm::debug_primary_before_hic = false;

int hapfold_lc_worker(int argc, char** argv)
{
    try {
        hybrid::require(argc > 4, "Missing LC worker arguments");
        leanasm::lc_worker = true;
        const auto bytes = hybrid::integer(argv[3], "worker memory budget");
        if (bytes) {
            struct rlimit limit;
            hybrid::require(getrlimit(RLIMIT_AS, &limit) == 0, "Cannot read worker memory limit");
            if (limit.rlim_cur == RLIM_INFINITY || bytes < limit.rlim_cur) limit.rlim_cur = bytes;
            hybrid::require(setrlimit(RLIMIT_AS, &limit) == 0, "Cannot set worker memory limit");
        }

        int start = 4;
        const std::string mode = argv[start];
        if (mode == "--worker-unitigs-only") {
            leanasm::worker_output = leanasm::WorkerOutput::Unitigs;
            ++start;
        } else if (mode == "--worker-contigs-only") {
            leanasm::worker_output = leanasm::WorkerOutput::Contigs;
            ++start;
        } else {
            hybrid::install_observer(argv[2]);
        }

        const hybrid::fs::path observations(argv[2]);
        hybrid::install_stage2(observations / "stage2.tsv");
        leanasm::configure_helper_policy(observations / "helper_chimera_policy.tsv");
        std::vector<char*> native{argv[0]};
        for (int i = start; i < argc; ++i) {
            if (std::string(argv[i]) == "--debug-primary-before-hic") {
                leanasm::debug_primary_before_hic = true;
            } else {
                native.push_back(argv[i]);
            }
        }
        native.push_back(nullptr);
        const int status = hifiasm_main(int(native.size() - 1), native.data());
        leanasm::write_helper_policy_report();
        return status;
    } catch (const std::exception& error) {
        std::cerr << "[HapFold-LC] " << error.what() << '\n';
        return 2;
    }
}

int hapfold_lc_main(int argc, char** argv)
{
    try {
        return hybrid::controller_main(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "[HapFold-LC] " << error.what() << '\n';
        return 2;
    }
}
