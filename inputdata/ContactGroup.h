#pragma once
#include <vector>
#include "utils/eigenIncludes.h"

struct ContactGroup {
    std::vector<int> nodeIndices;
    double dBar;
    double contactPosition;
    double stiffness;
    double mu;
    Vector3d normal;
};