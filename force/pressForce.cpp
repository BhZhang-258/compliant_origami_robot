#include "pressForce.h"

pressForce::pressForce(elasticPlate &m_plate, timeStepper &m_stepper, double m_press)
{
    plate = &m_plate;
    stepper = &m_stepper;

    press = m_press;
}

pressForce::~pressForce()
{
    ;
}
void pressForce::updatePress(double m_press)
{
    press = m_press;
}

void pressForce::computeFp()
{   
    double currentPress = press;
    
    for (int i = 0; i < plate->triangularNum; i++)
    {
        

        int index1 = plate->v_triangularElement[i].nv_1;
		int index2 = plate->v_triangularElement[i].nv_2;
		int index3 = plate->v_triangularElement[i].nv_3;

		Vector3d vi = plate->getVertex(index1);
		Vector3d vj = plate->getVertex(index2);
		Vector3d vk = plate->getVertex(index3);

		VectorXi arrayIndex = plate->v_triangularElement[i].arrayIndex;

        Vector3d orient = plate->faceNormal(vi, vj, vk);
        double area = 0.5 * orient.norm();

        Vector3d pressureLoad = orient.normalized() * area * currentPress / 3;
       
       for (int j = 0; j < 3; j++)
        {
            stepper->addForce(arrayIndex(3 * j), - pressureLoad(0) );
            stepper->addForce(arrayIndex(3 * j + 1), - pressureLoad(1) );
            stepper->addForce(arrayIndex(3 * j + 2), - pressureLoad(2) );
        }
    }
}

void pressForce::computeJp()
{
    ;
}
