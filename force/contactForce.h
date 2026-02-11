#ifndef CONTACTFORCE_H
#define CONTACTFORCE_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "timeStepper.h"
#include "inputdata/ContactGroup.h"

struct ContactState
{
    int node_Ind;
    double dBar;
    double face;
    double stiffness;
    double mu;
    Vector3d normal;

    
    double delta_crawl = 0.0;      // 累积切向位移（蠕动变量）

    
};

class contactForce {
public:
    contactForce(elasticPlate &m_plate, timeStepper &m_stepper, 
        const std::vector<ContactGroup>& m_ContactGroup);  
    ~contactForce();
    bool ispenetrating();
    void computeFc();
    void computeJc();

    void setFirstJacobian();

private:
    elasticPlate *plate;
    timeStepper *stepper;
    std::vector<ContactState> ContactStates; 
    
    

};

#endif