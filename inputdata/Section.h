#pragma once
#include <vector>
#include "utils/eigenIncludes.h"

struct Section {
    std::vector<int> triId;       
    double YoungM;
    double Possion;
    double thickness;
};
