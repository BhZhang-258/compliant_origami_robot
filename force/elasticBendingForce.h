#ifndef ELASTICBENDINGFORCE_H
#define ELASTICBENDINGFORCE_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "timeStepper.h"
#include "utils/GeometryUtils.h"

class elasticBendingForce
{
public:
	elasticBendingForce(elasticPlate &m_plate, timeStepper &m_stepper);
	~elasticBendingForce();

	void computeFb();
	void computeJb();
    void setFirstJacobian();
    
    VectorXd TotalForceVec;

private:
	elasticPlate *plate;
    timeStepper *stepper;

    
    Matrix2d secondFundamentalForm(
            int kk,
            Matrix<double, 4, 18>* derivative,
            std::vector<Matrix<double, 18, 18> >* hessian);

    Vector3d secondFundamentalFormEntries(
            int kk,
            Matrix<double, 3, 18>* derivative,
            std::vector<Matrix<double, 18, 18> >* hessian);

   
};

#endif
