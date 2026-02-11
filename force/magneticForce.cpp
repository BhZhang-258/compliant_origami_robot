#include "magneticForce.h"

magneticForce::magneticForce(elasticPlate &m_plate, timeStepper &m_stepper, 
                            const std::vector<MagneticGroup> &m_magneticGroup ,Vector3d m_BaVec)
{
    plate = &m_plate;
    stepper = &m_stepper;

    BaVec = m_BaVec;

    
    initializeMagneticElements(m_magneticGroup);

    // for (auto& mg : m_magElement)
    // {
    //     cerr << mg.node.transpose() << " " << mg.Br_c.transpose() << endl;

    // }

}

magneticForce::~magneticForce()
{
    ;
}
void magneticForce::updateMagneticField(Vector3d m_BaVec)
{
    BaVec = m_BaVec;
}

void magneticForce::initializeMagneticElements(const std::vector<MagneticGroup> &magneticGroups)
{
    
    for (const auto& group : magneticGroups)
    {
        for (int TriInd : group.MagnetizedTri)
        {
            Vector3d BrVec = group.BrVec; 
            
            setupMagneticElement(TriInd, BrVec);

        }
    }
}

void magneticForce::computeFm()
{
    Vector3d Bext = BaVec;
    for (const magneticElement &elem : m_magElement)
    {
        
        Vector3d X1 = plate->getVertex(elem.node(0));
        Vector3d X2 = plate->getVertex(elem.node(1));
        Vector3d X3 = plate->getVertex(elem.node(2));

        Vector3d e1 = X2 - X1;
        Vector3d e2 = X3 - X1;
        Vector3d N  = e1.cross(e2);         
        double normN = N.norm();
        double Area = 0.5 * normN;

        // reconstruct Br from stored material components c1,c2
        double c1 = elem.BrVal *  elem.Br_c(0) * elem.area0 / Area;
        double c2 = elem.BrVal *  elem.Br_c(1) * elem.area0 / Area;
        double hat_c1 = elem.BrVal * elem.Br_c(0);
        double hat_c2 = elem.BrVal * elem.Br_c(1);
        Vector3d Br = c1 * e1 + c2 * e2;

        

        double Em = Br.dot(Bext) * Area;


        // node forces as derived:
        VectorXd grad = VectorXd::Zero(9);
        grad.segment<3>(0) =  elem.area0 * (hat_c1 + hat_c2) * Bext;
        grad.segment<3>(3) =  - elem.area0 * hat_c1 * Bext;
        grad.segment<3>(6) =  - elem.area0 * hat_c2 * Bext;

        for (int a = 0; a < 3; a++)   // local node id
        {
            int global_node = elem.node(a);
            int global_index = 3 * global_node;   // x,y,z 自由度起始位置

            stepper->addForce(global_index    , grad[3*a    ]);
            stepper->addForce(global_index + 1, grad[3*a + 1]);
            stepper->addForce(global_index + 2, grad[3*a + 2]);
        }
        
    }

}



void magneticForce::setupMagneticElement(int TriInd, Vector3d BrVec)
{
    magneticElement magElem;

    magElem.BrVal = BrVec.norm();

    Vector3d BrVec_norm = BrVec.normalized();

    magElem.node(0) = plate->faceVertex(TriInd,0);
    magElem.node(1) = plate->faceVertex(TriInd,1);
    magElem.node(2) = plate->faceVertex(TriInd,2);

    magElem.X1 = plate->getVertex(magElem.node(0));
    magElem.X2 = plate->getVertex(magElem.node(1));
    magElem.X3 = plate->getVertex(magElem.node(2));

    Vector3d e1 = magElem.X2 - magElem.X1;
    Vector3d e2 = magElem.X3 - magElem.X1;

    // Contravariant component b
    Vector2d b;
    b(0) = BrVec_norm.dot(e1);
    b(1) = BrVec_norm.dot(e2);

    // Inverted component c = abarinv * b
    Matrix2d abarInv = plate->v_triangularElement[TriInd].abarinv;

    magElem.Br_c = abarInv * b;   // Tangent plane projection

    // 其他信息保持不变
    magElem.area0 = 0.5 * (e1.cross(e2)).norm();
    
    m_magElement.push_back(magElem);
}
