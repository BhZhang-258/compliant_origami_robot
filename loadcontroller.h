#ifndef LOADCONTROLLER_H
#define LOADCONTROLLER_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "connection.h"
#include "timeStepper.h"
#include "inputdata/LoadGroup.h"
#include "inputdata/RotationGroup.h"
#include <optional>

struct LoadControllerParams {
    std::vector<LoadGroup> loadGroup;
    std::vector<RotationGroup> rotationGroup;

    std::optional<double> theta_bar;

    std::optional<double> press;
    std::optional<double> d_press;

    std::optional<Vector3d> BaVec_ref;
    std::optional<double> forceScale;
};

class LoadController
{
public:     
    LoadController(elasticPlate &m_plate, connection &m_connection, timeStepper &m_stepper,
    const LoadControllerParams& params);
    ~LoadController();

    void plateBoundaryCondition(double currtime);

    void plateBoundaryCondition();
    void MergeNodeConditions();

    bool updateSolveMap();

    void updateConstrain(double currentTime);

    void updateLoad(double currentTime, double deltaTime);

    void computeFe();

    double interpolate(const std::vector<double> &t_list, const std::vector<double> &v_list, double t);
    double getMagLoadFactor(double t);
    
    
    void updateRotation(double currentTime);

    bool isMagnetic(){
        return isMagnet;
    };
    Vector3d updateMagnetic(double currentTime);

    bool isThetaBar(){
        return isTheta_bar;
    };
    void updateThetaBar(double currentTime);

    bool isPressForce(){
        return isPress;
    };
    double updatePress(double deltaTime);


private:
    elasticPlate *plate;
    connection *hinges;
    timeStepper *stepper;

    VectorXd externalForce;
    std::vector<LoadGroup> loadGroup;
    std::vector<RotationGroup> rotationGroup;

    LoadControllerParams params;

    bool isTheta_bar;
    double theta_bar;

    bool isPress;
    double press;
    double dpress;

    bool isMagnet;
    Vector3d BaVec_ref;

    double forceScale;

    
    
};

#endif // LOADCONTROLLER_H