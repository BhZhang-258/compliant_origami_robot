#ifndef HINGEFORCE_H
#define HINGEFORCE_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "connection.h"
#include "timeStepper.h"

class hingeForce
{
public:
	hingeForce(elasticPlate &m_plate, connection &m_connection, timeStepper &m_stepper, bool m_ishingeConstitutive);
	~hingeForce();
	void computeFh();
	void computeJh();

	void setFirstJacobian();

    

private:
	elasticPlate *plate;
    connection *hinges;
    timeStepper *stepper;
	bool ishingeConstitutive;
    
    double HingeFaceforce(const Vector3d& p1, const Vector3d& p2,
    					const Vector3d& p3, const Vector3d& q1,
    					double thetahinge, int sign,
    					const triangularElement& tri,  
						int base_direction,       
    					Matrix<double,1,13>* deriv,
    					Matrix<double,13,13>* hess);

	void addForceForArbitraryDirection(const VectorXi& arrayIndex, 
		const Matrix<double,1,13>& deriv, 
		const Matrix<double,13,13>& hess, 
		int sign);
	
	void highLevelHingeforce(double theta,double theta_bar, double K,
    double& Fhinge,
    double& Hhinge);

};

#endif