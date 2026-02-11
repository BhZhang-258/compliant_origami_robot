#pragma once
#include <vector>
#include "utils/eigenIncludes.h"
#include "inputdata/Activation.h"



struct RotationGroup {
    std::vector<int> pointId;   
    Vector3d center;  
    Vector3d axis;  // axis in world coordinates
    std::vector<double> value;               
    // std::function<double(double)> timeScale;  
    std::vector<double> ts_time;
    std::vector<double> ts_value;

    enum class Mode {
    Absolute,    // x = R(theta(t)) * x_ref
    Incremental  // x = R(delta_theta) * x_current
    };

    Mode mode = Mode::Absolute;

    ActivationRule activation;

    bool isActive(double currTime) const {
        // 如果没定义 interval，默认一直激活（向后兼容）
        if (activation.intervals.empty())
            return true;
        return activation.isActive(currTime);
    }
    
};

