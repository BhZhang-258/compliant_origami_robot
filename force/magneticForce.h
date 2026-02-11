#ifndef MAGNETICFORCE_H
#define MAGNETICFORCE_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "timeStepper.h"
#include "inputdata/MagneticGroup.h"
#include "utils/GeometryUtils.h"


struct magneticElement {
    Vector3i node;            

    Vector3d X1, X2, X3;    
    double area0;          
    
	Vector2d Br_c;
	double BrVal;

    Vector3d BrVec;    
	double BrComp_n;

};

class magneticForce
{
	public:
	magneticForce(elasticPlate &m_plate, timeStepper &m_stepper, 
				const std::vector<MagneticGroup> &m_magneticGroup , Vector3d m_BaVec);
	~magneticForce();

    void updateMagneticField(Vector3d m_BaVec);

    

	void computeFm();
	void computeJm();



	private:
	elasticPlate *plate;
    timeStepper *stepper;

	Vector3d  BaVec;

	std::vector<magneticElement> m_magElement;

	void initializeMagneticElements(const std::vector<MagneticGroup> &magneticGroups);
	void setupMagneticElement(int TriInd, Vector3d BrVac);

	
	

};


#endif