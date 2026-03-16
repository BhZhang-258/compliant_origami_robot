#ifndef PRESSFORCE_H
#define PRESSFORCE_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "timeStepper.h"

class pressForce
{
public:
	pressForce(elasticPlate &m_plate, timeStepper &m_stepper, double press);
	~pressForce();

    void updatePress(double m_press);

    void computeFp();
	void computeJp();


	Vector3d gVector;
	
private:
	elasticPlate *plate;
	timeStepper *stepper;
	
    double press;
};

#endif