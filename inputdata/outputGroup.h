#pragma once
#include <vector>
#include "utils/eigenIncludes.h"

struct OutputRequest
{
    std::string type;
    std::vector<int> dofs;
};