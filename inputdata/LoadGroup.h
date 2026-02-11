#pragma once
#include <vector>
#include "utils/eigenIncludes.h"
#include "inputdata/Activation.h"


struct LoadGroup {
    std::vector<int> dofId;       
    std::vector<double> value;               
    // std::function<double(double)> timeScale;  
    std::vector<double> ts_time;
    std::vector<double> ts_value;
    enum Type { FORCE, DISPLACEMENT, VELOCITY} type;

    ActivationRule activation;

    bool isActive(double currTime) const {
        // 如果没定义 interval，默认一直激活（向后兼容）
        if (activation.intervals.empty())
            return true;
        return activation.isActive(currTime);
    }
};

