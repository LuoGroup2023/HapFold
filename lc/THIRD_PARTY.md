# Native scaffolding algorithm attribution

The C++ implementation is in `Scaffolding.cpp` and `ScaffoldAlgorithms.inc`.

The endpoint confidence, maximum spanning forest iteration, scaffold-half
aggregation and MCL pruning/convergence conventions were adapted from
HapHiC_cluster.py and HapHiC_sort.py, authored by Xiaofei Zeng,
Copyright (c) 2023 Xiaofei Zeng, BSD 3-Clause. The full notice and disclaimer
are retained in [LICENSE.HapHiC](LICENSE.HapHiC). Source algorithm attribution
remains necessary when distributing this C++ adaptation.

The LC module combines homolog-pair constrained Markov clustering and
bidirected endpoint scaffolding with telomere locks, shared-unitig interval
exclusions, backbone reassignment, local endpoint evidence and whole-path
constraints. The default pair propagation weight is zero, with homolog
exclusions enabled.

Boost.PropertyTree is used as a header-only JSON parser under the Boost Software
License; zlib and OpenSSL provide compressed input and hashes. Minimap2,
samtools, samblaster and NCRF remain optional external preprocessing tools, each
under its own license. They are not bundled by this module.
