#pragma once
#include "native_stage1/Support.h"
#include <cstdint>

namespace hybrid {
struct Fraction {
    uint64_t numerator=0,denominator=1;
    static Fraction parse(const std::string& text);
    uint64_t ceiling(uint64_t count)const;
    std::string text()const;
};
struct BudgetConfig {
    std::string mode="legacy";
    std::vector<Fraction> ont{Fraction{16000,55598}},sr{Fraction{1,1}};
    fs::path manifest;
    unsigned round=1,rounds=3;
    std::string text()const;
    static BudgetConfig load(const fs::path& file);
};
struct BudgetResult {
    std::vector<std::string> ont,sr;
    std::string json;
};
std::vector<Fraction> fractions(const std::string& value);
std::string names_hash(const std::vector<std::string>& names);
BudgetResult choose_budget(const BudgetConfig& config,const std::vector<std::string>& ont,
                           const std::vector<std::string>& sr,unsigned legacy_ont,unsigned legacy_sr);
}
