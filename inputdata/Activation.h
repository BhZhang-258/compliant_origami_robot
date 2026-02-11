#pragma once
#include <vector>
#include "utils/eigenIncludes.h"

struct TimeInterval {
    double t_start;
    double t_end;
};

struct ActivationRule {
    std::vector<TimeInterval> intervals;

    bool isActive(double t) const {
        constexpr double eps = 1e-12;
        for (const auto& I : intervals) {
            if (t >= I.t_start - eps && t <= I.t_end + eps)
                return true;
        }
        return false;
    }
};