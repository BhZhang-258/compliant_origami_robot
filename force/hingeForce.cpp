#include "hingeForce.h"

hingeForce::hingeForce(elasticPlate &m_plate, connection &m_connection, timeStepper &m_stepper, bool m_ishingeConstitutive)
{
    plate = &m_plate;
    hinges = &m_connection;
    stepper = &m_stepper;
    ishingeConstitutive = m_ishingeConstitutive ;


}

hingeForce::~hingeForce()
{
    ;
}

void hingeForce::computeFh()
{
    // stepper = &m_stepper;
    for(int i = 0; i < hinges->nhinges; i++)
    {   
        double theta = hinges->theta(i);

        Hinge hg = hinges->m_hinges[i];
        int ExtraDof = i + plate->ndof;
        VectorXi arrayIndex1 = VectorXi::Zero(13);
        arrayIndex1.block<12,1>(0,0) = hg.arrayIndex.head(12);
        arrayIndex1(12) = ExtraDof;
        // std::cerr << "arrayIndex1 \t" << arrayIndex1.transpose() << std::endl;

        VectorXi arrayIndex2 = VectorXi::Zero(13);
        arrayIndex2.block<9,1>(0,0) = hg.arrayIndex.tail(9);
        arrayIndex2.block<3,1>(9,0) = hg.arrayIndex.segment<3>(0);
        arrayIndex2(12) = ExtraDof;
        // std::cerr << "arrayIndex2 \t" << arrayIndex2.transpose() << std::endl;

        Vector3d p1 = plate->getVertex(hg.HingeVert(0));
        Vector3d p2 = plate->getVertex(hg.HingeVert(1));
        Vector3d p3 = plate->getVertex(hg.HingeVert(2));
        Vector3d q1 = plate->getVertex(hg.HingeVert(3));
        Vector3d q2 = plate->getVertex(hg.HingeVert(4));
        Vector3d q3 = plate->getVertex(hg.HingeVert(5));

        Matrix<double, 1, 13 > hingederiv;
        Matrix<double, 13 , 13 > hingehess;
        
    // triangleElement bendforce near the hinge
        // Repeat the process for two surfaces
        double theta0 = theta;
        
        double energy1 = HingeFaceforce(p1,p2,p3,q1, theta0, hg.signTri(0),
                            plate->v_triangularElement[hg.tri1_Index],
                            hg.base_direction_1,
                            &hingederiv, &hingehess);
        
        plate->v_triangularElement[hg.tri1_Index].bendingEnergy += energy1;

        addForceForArbitraryDirection(arrayIndex1, hingederiv, hingehess, hg.signTri(0));
        
        // if (i==0)
        // {
        //     std::cerr <<  hingederiv.transpose() << std::endl;
        // }

        
        double theta1 = theta*hg.signTri(1); 
        double energy2 = HingeFaceforce(q1,q2,q3,p1,theta0, hg.signTri(1),
                            plate->v_triangularElement[hg.tri2_Index],
                            hg.base_direction_2,
                            &hingederiv,&hingehess);

        plate->v_triangularElement[hg.tri2_Index].bendingEnergy += energy2;

        addForceForArbitraryDirection(arrayIndex2, hingederiv, hingehess, hg.signTri(1)); 
        
        // if (i==0)
        // {
        //     std::cerr <<  hingederiv << std::endl;
        // }
        // if ((energy1 - energy2)/energy1>= 1e-5) 
        // {
        //     std::cerr << "hinge energy in two join is not equal " << i << std::endl;
        //     std::cerr << "energy1: " << energy1 << " energy2: " << energy2 << std::endl;
        // }
        
        
        // hinge spring Force
        double dL= (p2 - p3).norm();
        hinges->m_hinges[i].hingeEnergy = 0.5* hg.K_hinge * (theta - hg.theta_bar) * (theta - hg.theta_bar) * dL;
        double HingeForce = hg.K_hinge * (theta - hg.theta_bar) * dL;
        double HingeHess = hg.K_hinge * dL;

        if (ishingeConstitutive)
        {
            highLevelHingeforce(theta, hg.theta_bar, hg.K_hinge * dL, HingeForce, HingeHess);
            hinges->m_hinges[i].hingeEnergy =  HingeForce * (theta - hg.theta_bar);
            if (abs(theta) > 3.1415)
            {
                std::cerr<< "theta exceed pi " << std::endl;

            }
            if (hinges->m_hinges[i].hingeEnergy <0)
            {
                std::cerr<< "Negative hinge energy " 
                << "\ntheta: "<< theta << " theta_bar: "<< hg.theta_bar 
                << "\nHingeForce: "<<HingeForce 
                << "\nHF"<< hg.K_hinge *(theta - hg.theta_bar )<< std::endl;

            }
        }
        
        if (HingeHess < 1e-6)
        {
            HingeHess = 1e-6;
        }

        stepper->addForce(ExtraDof, HingeForce);
        stepper->addJacobian(ExtraDof, ExtraDof, HingeHess);




    }
    
}


void hingeForce::setFirstJacobian()
{
    for(int i = 0; i < hinges->nhinges; i++)
    {   
        Hinge hg = hinges->m_hinges[i];
        int ExtraDof = i + plate->ndof;
        VectorXi arrayIndex1 = VectorXi::Zero(13);
        arrayIndex1.block<12,1>(0,0) = hg.arrayIndex.head(12);
        arrayIndex1(12) = ExtraDof;
        // std::cerr << "arrayIndex1 \t" << arrayIndex1.transpose() << std::endl;

        VectorXi arrayIndex2 = VectorXi::Zero(13);
        arrayIndex2.block<9,1>(0,0) = hg.arrayIndex.tail(9);
        arrayIndex2.block<3,1>(9,0) = hg.arrayIndex.segment<3>(0);
        arrayIndex2(12) = ExtraDof;
        
        for (int j = 0; j < 13; j++)
        {
            for (int k = 0; k < 13; k++)
            {
                stepper->addJacobian(arrayIndex1(j), arrayIndex1(k), 1 );
                stepper->addJacobian(arrayIndex2(j), arrayIndex2(k), 1 );
            }
        }
    }

}
void hingeForce::highLevelHingeforce(double theta,double theta_bar, double K,
    double& Fhinge,
    double& Hhinge)
{
    double pi = constants::pi;
    double theta1 = pi / 12.0;
    double theta2 = 2.0 * pi - theta1;
    theta = theta + pi;
    theta_bar = theta_bar + pi;

    if (theta < theta1)
    {
        double arg = pi / 2.0 * (theta - theta1) / theta1;

        Fhinge = K * (theta1 - theta_bar)
               + 2.0 * K * theta1 / pi * std::tan(arg);

        double sec = 1.0 / std::cos(arg);
        Hhinge = K * sec * sec;
    }
    else if (theta >= theta1 && theta <= theta2)
    {
        Fhinge = K * (theta - theta_bar);
        Hhinge = K;
    }
    else // theta > theta2
    {
        double denom = 4.0 * pi - 2.0 * theta2;
        double arg = pi * (theta - theta2) / denom;

        Fhinge = K * (theta2 - theta_bar)
               + 2.0 * K * (2.0 * pi - theta2) / pi * std::tan(arg);

        double sec = 1.0 / std::cos(arg);
        Hhinge = K * sec * sec;
    }
}
double hingeForce::HingeFaceforce(const Vector3d& opp, const Vector3d& edge1,
                                     const Vector3d& edge2, const Vector3d& oppfaceVert,
                                     double thetahinge, int sign,
                                     const triangularElement& tri,  
                                     int base_direction,       
                                     Matrix<double,1,13>* deriv,
                                     Matrix<double,13,13>* hess)
{
    if (deriv)    deriv->setZero();
    if (hess)     hess->setZero();
    Vector3d q0 = opp;
    Vector3d q1 = edge1;
    Vector3d q2 = edge2;
    Vector3d q3 = oppfaceVert;

    Matrix<double, 1, 9 > tmpderiv;
    Matrix<double, 9 , 9 > tmphess;

    double altitude = Geometry::triangleAltitude(q0,q1,q2,&tmpderiv,&tmphess);
    Matrix<double, 1, 12 > Altitderiv;
    Matrix<double, 12,12 > Altithess;
    Altitderiv.setZero();
    Altithess.setZero();

    Altitderiv.block<1,9>(0,0) = tmpderiv;
    Altithess.block<9,9>(0,0) = tmphess;

    // std::cerr << "Altitderiv \n" << Altitderiv << std::endl;
    // std::cerr << "Altithess \n" << Altithess << std::endl;



    Matrix<double, 1, 12 > thetaderiv;
    Matrix<double, 12 , 12 > thetahess;
    double theta_current = Geometry::edgeTheta(edge1, edge2, opp, oppfaceVert, &thetaderiv, &thetahess);
    // std::cerr << "thetaderiv \n" << thetaderiv << std::endl;
    // std::cerr << "thetahess \n" << thetahess << std::endl;

    std::array<int,12> reorder_idx = {3,4,5,6,7,8,0,1,2,9,10,11};
    Geometry::reorderMatrix<12>(reorder_idx,&thetaderiv,&thetahess);    //reorder with q1-> q2-> q0-> q3;
    // std::cerr << "reorder thetaderiv \n" << thetaderiv << std::endl;
    // std::cerr << "reorder hetahess \n" << thetahess << std::endl;

    // compute II and dII hII
    double alpha = theta_current / 2.0 - thetahinge * sign / 2.0;

    double II = 2.0 * altitude * sin(alpha);


    Matrix<double,1,13> dII;

    dII.block<1,12>(0,0) = 2.0 * Altitderiv * sin(alpha) + 2.0  * altitude * cos(alpha) * thetaderiv / 2.0;
    dII(12) = - 2.0 * altitude * cos(alpha) / 2.0 * sign;

    Matrix<double,13,13> hII;

    hII.block<12,12>(0,0) = 2.0 * Altithess * sin(alpha)
                            + 2.0 * cos(alpha) * (Altitderiv.transpose() * thetaderiv) / 2.0
                            + 2.0 * cos(alpha) * (thetaderiv.transpose() * Altitderiv) / 2.0
                            + 2.0 * altitude * ( -sin(alpha) * (thetaderiv.transpose() * thetaderiv) / 4.0
                                                 + cos(alpha) * thetahess / 2.0 );
    hII.topRightCorner(12,1) =  2.0 * Altitderiv.transpose() * cos(alpha) / 2.0 * -1 * sign
                            + 2.0 * altitude * sin(alpha) * thetaderiv.transpose() / 4.0 * -1 * -1 * sign ;
    hII.bottomLeftCorner(1,12) = hII.topRightCorner(12,1).transpose();

    hII(12,12) = 2.0 * altitude * (-sin(alpha)) / 4.0 * sign * sign;
    

    // compute StVK energy
    double lameAlpha = tri.alpha;
    double lameBeta = tri.beta;
    double h = tri.thickness;
    Matrix2d abarinv = tri.abarinv;
    double coeff = h*h*h / 12.0;
    double dA = tri.area;

    Matrix2d B;
    // base_direction =0;
    if (base_direction == 0) {
        B = Matrix2d::Ones();
    } else if (base_direction == 1) {
        B << 1, 0,
             0, 0;
    } else if (base_direction == 2) {
        B << 0, 0,
             0, 1;
    }
    

    double StVK = 0.5 * lameAlpha * std::pow((abarinv * B).trace(), 2)
              + lameBeta * ((abarinv * B * abarinv * B).trace());
    
    double energy = coeff * dA * StVK * II * II;


    deriv->block<1,13>(0,0) = coeff * dA * StVK * (2.0 * II * dII);

    hess->block<13,13>(0,0) = coeff * dA * StVK * (2.0 * (dII.transpose() * dII) + 2.0 * II * hII);

    *hess = 0.5 * (*hess + hess->transpose());
    return energy;
}
void hingeForce::addForceForArbitraryDirection(const VectorXi &arrayIndex, 
    const Matrix<double, 1, 13> &deriv, 
    const Matrix<double, 13, 13> &hess, 
    int sign) {
    for (int j = 0; j < 13; j++)
    {
        stepper->addForce(arrayIndex(j), deriv(j) );
    }
            
    for (int j = 0; j < 13; j++)
    {
        for (int k = 0; k < 13; k++)
        {
            stepper->addJacobian(arrayIndex(j), arrayIndex(k), hess(j,k) );
        }
    }
        
};
