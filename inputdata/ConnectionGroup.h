#pragma once
#include <vector>
#include "utils/eigenIncludes.h"

struct ConnectionGroup {
    std::vector<Vector2i> connectPair;
    
    double Hingestiffness;
    std::string connectionType;
};

