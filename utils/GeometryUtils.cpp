#include "utils/GeometryUtils.h"

namespace Geometry {

void place3(MatrixXd& M, int bi, int bj, Matrix3d B) 
{
  M.block<3,3>(3*bi, 3*bj) = B;
}

Vector3d faceNormal(
        const Vector3d& q0,
        const Vector3d& q1,
        const Vector3d& q2,
        Matrix<double, 3, 9>* derivative,
        std::vector<Matrix<double, 9, 9> >* hessian)
{
    if (derivative)
    {
        derivative->setZero();
    }

    if (hessian)
    {
        hessian->resize(3);
        for (int i = 0; i < 3; i++) 
        {
            (*hessian)[i].setZero();
        }
    }

    Vector3d n = (q1 - q0).cross(q2 - q0);

    if (derivative)
    {
        derivative->block(0, 0, 3, 3) += crossMat(q2 - q1);
        derivative->block(0, 3, 3, 3) += crossMat(q0 - q2);
        derivative->block(0, 6, 3, 3) += crossMat(q1 - q0);
    }

    if (hessian)
    {
        for (int j = 0; j < 3; j++)
        {
            Vector3d ej(0, 0, 0);
            ej[j] = 1.0;
            Matrix3d ejc = crossMat(ej);
            (*hessian)[j].block(0, 3, 3, 3) -= ejc;
            (*hessian)[j].block(0, 6, 3, 3) += ejc;
            (*hessian)[j].block(3, 6, 3, 3) -= ejc;
            (*hessian)[j].block(3, 0, 3, 3) += ejc;
            (*hessian)[j].block(6, 0, 3, 3) -= ejc;
            (*hessian)[j].block(6, 3, 3, 3) += ejc;
        }
    }

    return n;
}

double edgeTheta(const Vector3d &edge1,const  Vector3d &edge2,
					 const Vector3d &opp,  const  Vector3d &oppfaceVert, 
                	 Matrix<double, 1, 12>* derivative,
					 Matrix<double, 12, 12>* hessian)
{
    if (derivative) derivative->setZero();

    if (hessian) hessian->setZero();
    
    // 
    Vector3d q0 = edge1;
    Vector3d q1 = edge2;
    Vector3d q2 = opp;
    Vector3d q3 = oppfaceVert;

    Vector3d n0 = (q0 - q2).cross(q1 - q2);
    Vector3d n1 = (q1 - q3).cross(q0 - q3);
    Vector3d axis = q1 - q0;

    Matrix<double, 1, 9> angderiv;
    Matrix<double, 9, 9> anghess;
    double theta = angle(n0, n1, axis,(derivative || hessian) ? &angderiv : NULL, hessian ? &anghess : NULL);

    if (derivative)
    {
        derivative->block<1, 3>(0, 0) += angderiv.block<1, 3>(0, 0) * crossMatrix(q2 - q1);
        derivative->block<1, 3>(0, 3) += angderiv.block<1, 3>(0, 0) * crossMatrix(q0 - q2);
        derivative->block<1, 3>(0, 6) += angderiv.block<1, 3>(0, 0) * crossMatrix(q1 - q0);

        derivative->block<1, 3>(0, 0) += angderiv.block<1, 3>(0, 3) * crossMatrix(q1 - q3);
        derivative->block<1, 3>(0, 3) += angderiv.block<1, 3>(0, 3) * crossMatrix(q3 - q0);
        derivative->block<1, 3>(0, 9) += angderiv.block<1, 3>(0, 3) * crossMatrix(q0 - q1);
    }

    if (hessian)
    {
        Eigen::Matrix3d vqm[3];
        vqm[0] = crossMatrix(q0 - q2);
        vqm[1] = crossMatrix(q1 - q0);
        vqm[2] = crossMatrix(q2 - q1);
        Eigen::Matrix3d wqm[3];
        wqm[0] = crossMatrix(q0 - q1);
        wqm[1] = crossMatrix(q1 - q3);
        wqm[2] = crossMatrix(q3 - q0);

        int vindices[3] = { 3, 6, 0 };
        int windices[3] = { 9, 0, 3 };

        for (int i = 0; i < 3; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                hessian->block<3, 3>(vindices[i], vindices[j]) += vqm[i].transpose() * anghess.block<3, 3>(0, 0) * vqm[j];
                hessian->block<3, 3>(vindices[i], windices[j]) += vqm[i].transpose() * anghess.block<3, 3>(0, 3) * wqm[j];
                hessian->block<3, 3>(windices[i], vindices[j]) += wqm[i].transpose() * anghess.block<3, 3>(3, 0) * vqm[j];
                hessian->block<3, 3>(windices[i], windices[j]) += wqm[i].transpose() * anghess.block<3, 3>(3, 3) * wqm[j];
            }

            hessian->block<3, 3>(vindices[i], 3) += vqm[i].transpose() * anghess.block<3, 3>(0, 6);
            hessian->block<3, 3>(3, vindices[i]) += anghess.block<3, 3>(6, 0) * vqm[i];
            hessian->block<3, 3>(vindices[i], 0) += -vqm[i].transpose() * anghess.block<3, 3>(0, 6);
            hessian->block<3, 3>(0, vindices[i]) += -anghess.block<3, 3>(6, 0) * vqm[i];

            hessian->block<3, 3>(windices[i], 3) += wqm[i].transpose() * anghess.block<3, 3>(3, 6);
            hessian->block<3, 3>(3, windices[i]) += anghess.block<3, 3>(6, 3) * wqm[i];
            hessian->block<3, 3>(windices[i], 0) += -wqm[i].transpose() * anghess.block<3, 3>(3, 6);
            hessian->block<3, 3>(0, windices[i]) += -anghess.block<3, 3>(6, 3) * wqm[i];

        }

        Eigen::Vector3d dang1 = angderiv.block<1, 3>(0, 0).transpose();
        Eigen::Vector3d dang2 = angderiv.block<1, 3>(0, 3).transpose();

        Eigen::Matrix3d dang1mat = crossMatrix(dang1);
        Eigen::Matrix3d dang2mat = crossMatrix(dang2);

        hessian->block<3, 3>(6, 3) += dang1mat;
        hessian->block<3, 3>(0, 3) -= dang1mat;
        hessian->block<3, 3>(0, 6) += dang1mat;
        hessian->block<3, 3>(3, 0) += dang1mat;
        hessian->block<3, 3>(3, 6) -= dang1mat;
        hessian->block<3, 3>(6, 0) -= dang1mat;

        hessian->block<3, 3>(9, 0) += dang2mat;
        hessian->block<3, 3>(3, 0) -= dang2mat;
        hessian->block<3, 3>(3, 9) += dang2mat;
        hessian->block<3, 3>(0, 3) += dang2mat;
        hessian->block<3, 3>(0, 9) -= dang2mat;
        hessian->block<3, 3>(9, 3) -= dang2mat;
    }

    return theta;

}
double angle(const Eigen::Vector3d &v, const Eigen::Vector3d &w, const Eigen::Vector3d &axis, 
             Eigen::Matrix<double, 1, 9> *derivative, Eigen::Matrix<double, 9, 9> *hessian)
{
    if (derivative) derivative->setZero();
    if (hessian)    hessian->setZero();

    double nv = v.norm();
    double nw = w.norm();
    double na = axis.norm();
    double dot_vw = v.dot(w);
    double cross_dot = (v.cross(w)).dot(axis);

    double theta = 2.0 * std::atan2(cross_dot / na, dot_vw + nv * nw);

    double nv2 = v.squaredNorm();
    double nw2 = w.squaredNorm();
    if (derivative) 
    {
        derivative->segment<3>(0) = -axis.cross(v) / nv2 / na;
        derivative->segment<3>(3) =  axis.cross(w) / nw2 / na;
        derivative->segment<3>(6).setZero();
    }
    if (hessian)
    {
        hessian->block<3, 3>(0, 0) += 2.0 * (axis.cross(v)) * v.transpose() / nv2 / nv2 / na;
        hessian->block<3, 3>(3, 3) += -2.0 * (axis.cross(w)) * w.transpose() / nw2 / nw2 / na;
        hessian->block<3, 3>(0, 0) += -crossMatrix(axis) / nv2 / axis.norm();
        hessian->block<3, 3>(3, 3) += crossMatrix(axis) / nw2 / axis.norm();

        Eigen::Matrix3d dahat = (Eigen::Matrix3d::Identity() / axis.norm() - axis * axis.transpose() / na / na / na);

        hessian->block<3, 3>(0, 6) += crossMatrix(v) * dahat / nv2;
        hessian->block<3, 3>(3, 6) += -crossMatrix(w) * dahat / nw2;
    }

        return theta;
};

double triangleAltitude(const Vector3d& q0, const Vector3d& q1, const Vector3d& q2,
                        Eigen::Matrix<double, 1, 9>* derivative,
                        Eigen::Matrix<double, 9, 9>* hessian)
{
    if (derivative)    derivative->setZero();
    if (hessian)    hessian->setZero();

    Eigen::Matrix<double, 3, 9> nderiv;
    std::vector<Eigen::Matrix<double, 9, 9> > nhess;
    Eigen::Vector3d n = faceNormal(q0, q1, q2, (derivative || hessian ? &nderiv : NULL), hessian ? &nhess : NULL);

    

    Eigen::Vector3d e = q2 - q1;
    double nnorm = n.norm();
    double enorm = e.norm();
    double h = nnorm / enorm;

    if (derivative)
    {
        for (int i = 0; i < 3; i++)
        {
            *derivative += nderiv.row(i) * n[i] / nnorm / enorm;
        }
        derivative->block(0, 6, 1, 3) += -nnorm / enorm / enorm / enorm * e.transpose();
        derivative->block(0, 3, 1, 3) += nnorm / enorm / enorm / enorm * e.transpose();
    }

    if (hessian)
    {
        for (int i = 0; i < 3; i++)
        {
            *hessian += nhess[i] * n[i] / nnorm / enorm;
        }
        Eigen::Matrix3d P = Eigen::Matrix3d::Identity() / nnorm - n * n.transpose() / nnorm / nnorm / nnorm;
        *hessian += nderiv.transpose() * P * nderiv / enorm;
        hessian->block(6, 0, 3, 9) += -e * n.transpose() * nderiv / nnorm / enorm / enorm / enorm;
        hessian->block(3, 0, 3, 9) += e * n.transpose() * nderiv / nnorm / enorm / enorm / enorm;
        hessian->block(0, 6, 9, 3) += -nderiv.transpose() * n * e.transpose() / nnorm / enorm / enorm / enorm;
        hessian->block(0, 3, 9, 3) += nderiv.transpose() * n * e.transpose() / nnorm / enorm / enorm / enorm;
        hessian->block(6, 6, 3, 3) += -nnorm / enorm / enorm / enorm * Eigen::Matrix3d::Identity();
        hessian->block(6, 3, 3, 3) += nnorm / enorm / enorm / enorm * Eigen::Matrix3d::Identity();
        hessian->block(3, 6, 3, 3) += nnorm / enorm / enorm / enorm * Eigen::Matrix3d::Identity();
        hessian->block(3, 3, 3, 3) += -nnorm / enorm / enorm / enorm * Eigen::Matrix3d::Identity();
        Eigen::Matrix3d outer = e * e.transpose() * 3.0 * nnorm / enorm / enorm / enorm / enorm / enorm;
        hessian->block(6, 6, 3, 3) += outer;
        hessian->block(6, 3, 3, 3) += -outer;
        hessian->block(3, 6, 3, 3) += -outer;
        hessian->block(3, 3, 3, 3) += outer;
    }

    return h;
}

Matrix3d crossMat(Vector3d a)
{
    Matrix3d b;

    b<<0,-a(2),a(1),
    a(2),0,-a(0),
    -a(1),a(0),0;

    return b;
}

Eigen::Matrix3d crossMatrix(Eigen::Vector3d v)
{
    Eigen::Matrix3d ret;
    ret << 0, -v[2], v[1],
        v[2], 0, -v[0],
        -v[1], v[0], 0;
    return ret;
}

Eigen::Matrix2d  firstFundamentalForm(const Vector3d &vi, const Vector3d &vj, const Vector3d &vk,
                                      Matrix<double, 4, 9>* derivative,
                                      std::vector <Eigen::Matrix<double, 9, 9> >* hessian)
{
    Matrix3d I3;
    Matrix3d Z3;
    
    I3 << 1,0,0,
          0,1,0,
          0,0,1;

	Z3 << 0,0,0,
          0,0,0,
          0,0,0;

    Vector3d e_1 = vj - vi;  
	Vector3d e_2 = vk - vi; 

	Matrix2d A;

    A(0,0) = e_1.dot(e_1);
    A(0,1) = e_1.dot(e_2);
    A(1,0) = e_2.dot(e_1);
    A(1,1) = e_2.dot(e_2);
    if (derivative)
    {
        derivative->setZero();

        VectorXd gradA1, gradA2, gradA3, gradA4;
        gradA1 = VectorXd::Zero(9);
        gradA2 = VectorXd::Zero(9);
        gradA3 = VectorXd::Zero(9);
        gradA4 = VectorXd::Zero(9);

        gradA1.segment(0,3) = - 2 * e_1; 
        gradA1.segment(3,3) =   2 * e_1; 

        gradA2.segment(0,3) = - e_1 - e_2;
        gradA2.segment(3,3) =         e_2;        
        gradA2.segment(6,3) =   e_1;


        gradA3.segment(0,3) = - e_2 - e_1;
        gradA3.segment(3,3) =   e_2;
        gradA3.segment(6,3) =         e_1;

        gradA4.segment(0,3) = - 2 * e_2;
        gradA4.segment(6,3) =   2 * e_2;

        
        derivative->block<1, 9>(0, 0) = gradA1.transpose();
        derivative->block<1, 9>(1, 0) = gradA2.transpose();
        derivative->block<1, 9>(2, 0) = gradA3.transpose();
        derivative->block<1, 9>(3, 0) = gradA4.transpose();
        
    }
    if (hessian)
    {
        hessian->resize(4);
        for (int i = 0; i < 4; i++)
        {
            (*hessian)[i].setZero();
        }


        Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
        (*hessian)[0].block<3, 3>(0, 0) += 2.0 * I;
        (*hessian)[0].block<3, 3>(3, 3) += 2.0 * I;
        (*hessian)[0].block<3, 3>(0, 3) -= 2.0 * I;
        (*hessian)[0].block<3, 3>(3, 0) -= 2.0 * I;

        (*hessian)[1].block<3, 3>(3, 6) += I;
        (*hessian)[1].block<3, 3>(6, 3) += I;
        (*hessian)[1].block<3, 3>(0, 3) -= I;
        (*hessian)[1].block<3, 3>(0, 6) -= I;
        (*hessian)[1].block<3, 3>(3, 0) -= I;
        (*hessian)[1].block<3, 3>(6, 0) -= I;
        (*hessian)[1].block<3, 3>(0, 0) += 2.0 * I;

        (*hessian)[2].block<3, 3>(3, 6) += I;
        (*hessian)[2].block<3, 3>(6, 3) += I;
        (*hessian)[2].block<3, 3>(0, 3) -= I;
        (*hessian)[2].block<3, 3>(0, 6) -= I;
        (*hessian)[2].block<3, 3>(3, 0) -= I;
        (*hessian)[2].block<3, 3>(6, 0) -= I;
        (*hessian)[2].block<3, 3>(0, 0) += 2.0 * I;

        (*hessian)[3].block<3, 3>(0, 0) += 2.0 * I;
        (*hessian)[3].block<3, 3>(6, 6) += 2.0 * I;
        (*hessian)[3].block<3, 3>(0, 6) -= 2.0 * I;
        (*hessian)[3].block<3, 3>(6, 0) -= 2.0 * I;
    }


    return A;

}

Matrix2d secondFundamentalForm(
        const sFFinformation &sFFinf,
        Matrix<double, 4, 18>* derivative,
        std::vector<Matrix<double, 18, 18> >* hessian)
    {
        if (derivative)
        {
            derivative->resize(4, 18);
            derivative->setZero();
        }

        if (hessian)
        {
            hessian->resize(4);
            for (int i = 0; i < 4; i++)
            {
                (*hessian)[i].resize(18, 18);
                (*hessian)[i].setZero();
            }
        }

        Matrix<double, 3, 18> IIderiv;
        std::vector < Matrix<double, 18, 18> > IIhess;

        Vector3d II = secondFundamentalFormEntries(sFFinf,  &IIderiv , &IIhess );

        Matrix2d result;
        result << II[0] + II[1], II[0], II[0], II[0] + II[2];

        if (derivative)
        {
            derivative->row(0) += IIderiv.row(0);
            derivative->row(0) += IIderiv.row(1);

            derivative->row(1) += IIderiv.row(0);
            derivative->row(2) += IIderiv.row(0);

            derivative->row(3) += IIderiv.row(0);
            derivative->row(3) += IIderiv.row(2);
        }
        if (hessian)
        {
            (*hessian)[0] += IIhess[0];
            (*hessian)[0] += IIhess[1];

            (*hessian)[1] += IIhess[0];
            (*hessian)[2] += IIhess[0];

            (*hessian)[3] += IIhess[0];
            (*hessian)[3] += IIhess[2];
        }

        return result;
    }

Vector3d secondFundamentalFormEntries(
        const sFFinformation &sFFinf,
        Matrix<double, 3, 18>* derivative,
        std::vector<Matrix<double, 18, 18> >* hessian)
    {
        if (derivative)
        {
            derivative->setZero();
        }

        if (hessian)
        {
            hessian->resize(3);
            for (int i = 0; i < 3; i++)
            {
                (*hessian)[i].setZero();
            }
        }

        Vector3d II;

        Vector3d oppNormals[3];
        oppNormals[0].setZero();
        oppNormals[1].setZero();
        oppNormals[2].setZero();

        Matrix<double, 3, 9> dn[3];
        std::vector<Matrix<double, 9, 9> > hn[3];

        dn[0].setZero();
        dn[1].setZero();
        dn[2].setZero();

        
        for (int i = 0; i < 3; ++i) 
        {
            hn[i].resize(3);

            for (int j = 0; j < 3; ++j) 
            {
                hn[i][j] = Matrix<double, 9, 9>::Zero(); 
            }
        }

        Matrix<double, 3, 9> dcn;
        std::vector<Matrix<double, 9, 9> > hcn;

        
        Vector3d qi = sFFinf.getVertex(0);
        Vector3d qj = sFFinf.getVertex(1);
        Vector3d qk = sFFinf.getVertex(2);
        
        Matrix3d qc;
        qc.col(0) = qi;
        qc.col(1) = qj;
        qc.col(2) = qk;

        Vector3d cNormal = Geometry::faceNormal(qi, qj, qk,   &dcn , &hcn );

        for (int ii = 0; ii < 3; ii++)
        {
            
            int idx = ii;


            if (sFFinf.isInner(idx)) 
            {
                Vector3d v1 = sFFinf.getAdjVertex(idx); 
                
                Vector3d v2 = sFFinf.getVertex((idx + 2) % 3); 

                Vector3d v3 = sFFinf.getVertex((idx + 1) % 3); 

                oppNormals[ii] = Geometry::faceNormal(v1,v2,v3,  &dn[ii] , &hn[ii]);
            }
            else if (sFFinf.isVirtualNormal(idx)) 
            {
                
                Vector3d oppNormal = sFFinf.getVirtualNormal(idx);
                oppNormals[ii] = oppNormal;
            }
        }

        Vector3d qs[3];
        Vector3d mvec[3];
        Vector3d qvec[3];
        double mnorms[3];

        qs[0] = qi;
        qs[1] = qj;
        qs[2] = qk;

        for (int i = 0; i < 3; i++)
        {
            mvec[i] = oppNormals[i] + cNormal;
            mnorms[i] = mvec[i].norm();
        }


        for (int i = 0; i < 3; i++)
        {
            int ip1 = (i + 1) % 3;
            int ip2 = (i + 2) % 3;
            qvec[i] = qs[ip1] + qs[ip2] - 2.0 * qs[i];
        }

        for (int i = 0; i < 3; i++)
        {
            int ip1 = (i + 1) % 3;
            int ip2 = (i + 2) % 3;
            II[i] = (qs[ip1] + qs[ip2] - 2.0 * qs[i]).dot(oppNormals[i]) / mnorms[i];
            if (derivative)
            {
                derivative->block<1, 3>(i, 3 * i) += -2.0 * oppNormals[i].transpose() / mnorms[i];
                derivative->block<1, 3>(i, 3 * ip1) += 1.0 * oppNormals[i].transpose() / mnorms[i];
                derivative->block<1, 3>(i, 3 * ip2) += 1.0 * oppNormals[i].transpose() / mnorms[i];

                derivative->block<1, 3>(i, 9 + 3 * i) += qvec[i].transpose() / mnorms[i] * dn[i].block<3, 3>(0, 0);
                derivative->block<1, 3>(i, 3 * ip2) += qvec[i].transpose() / mnorms[i] * dn[i].block<3, 3>(0, 3);
                derivative->block<1, 3>(i, 3 * ip1) += qvec[i].transpose() / mnorms[i] * dn[i].block<3, 3>(0, 6);

                derivative->block<1, 3>(i, 9 + 3 * i) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dn[i].block<3, 3>(0, 0); // 9+3i是i的对顶点，也就是qi_bar
                derivative->block<1, 3>(i, 3 * ip2) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dn[i].block<3, 3>(0, 3);   // ip2是i在三角内部左侧的点，表明dn中第二个索引应该组装到qk
                derivative->block<1, 3>(i, 3 * ip1) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dn[i].block<3, 3>(0, 6);

                derivative->block<1, 3>(i, 0) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dcn.block<3, 3>(0, 0);
                derivative->block<1, 3>(i, 3) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dcn.block<3, 3>(0, 3);
                derivative->block<1, 3>(i, 6) += -qvec[i].dot(oppNormals[i]) / mnorms[i] / mnorms[i] / mnorms[i] * mvec[i].transpose() * dcn.block<3, 3>(0, 6);
            }
            if (hessian)
            {
                int ip1 = (i + 1) % 3;
                int ip2 = (i + 2) % 3;

                int miidx[3];
                miidx[0] = 9 + 3 * i;
                miidx[1] = 3 * ip2;
                miidx[2] = 3 * ip1;

                Matrix3d dnij[3];
                for (int j = 0; j < 3; j++)
                    dnij[j] = dn[i].block<3, 3>(0, 3 * j);

                for (int j = 0; j < 3; j++)
                {

                    (*hessian)[i].block<3, 3>(miidx[j], 3 * ip1) += (1.0 / mnorms[i]) * dnij[j].transpose();
                    (*hessian)[i].block<3, 3>(miidx[j], 3 * ip2) += (1.0 / mnorms[i]) * dnij[j].transpose();
                    (*hessian)[i].block<3, 3>(miidx[j], 3 * i) += (-2.0 / mnorms[i]) * dnij[j].transpose();

                    Vector3d dnijTm = dnij[j].transpose() * mvec[i];
                    Vector3d dcnjTm = (dcn.block<3, 3>(0, 3 * j).transpose() * mvec[i]);
                    Matrix3d term3 = dnijTm * oppNormals[i].transpose();

                    (*hessian)[i].block<3, 3>(miidx[j], 3 * ip1) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term3;
                    (*hessian)[i].block<3, 3>(miidx[j], 3 * ip2) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term3;
                    (*hessian)[i].block<3, 3>(miidx[j], 3 * i) += (2.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term3;

                    Matrix3d term4 = dcnjTm * oppNormals[i].transpose();

                    (*hessian)[i].block<3, 3>(3 * j, 3 * ip1) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term4;
                    (*hessian)[i].block<3, 3>(3 * j, 3 * ip2) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term4;
                    (*hessian)[i].block<3, 3>(3 * j, 3 * i) += (2.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term4;

                    (*hessian)[i].block<3, 3>(3 * ip1, miidx[j]) += (1.0 / mnorms[i]) * dnij[j];
                    (*hessian)[i].block<3, 3>(3 * ip2, miidx[j]) += (1.0 / mnorms[i]) * dnij[j];
                    (*hessian)[i].block<3, 3>(3 * i, miidx[j]) += (-2.0 / mnorms[i]) * dnij[j];

                    for (int k = 0; k < 3; k++)
                    {
                        (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * (dnij[j].transpose() * mvec[i]) * (qvec[i].transpose() * dnij[k]);
                        (*hessian)[i].block<3, 3>(3 * j, miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * (dcn.block<3, 3>(0, 3 * j).transpose() * mvec[i]) * (qvec[i].transpose() * dnij[k]);
                    }

                    Matrix3d term1 = oppNormals[i] * dnijTm.transpose();
                    (*hessian)[i].block<3, 3>(3 * ip1, miidx[j]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term1;
                    (*hessian)[i].block<3, 3>(3 * ip2, miidx[j]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term1;
                    (*hessian)[i].block<3, 3>(3 * i, miidx[j]) += (2.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term1;

                    Matrix3d term2 = oppNormals[i] * dcnjTm.transpose();
                    (*hessian)[i].block<3, 3>(3 * ip1, 3 * j) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term2;
                    (*hessian)[i].block<3, 3>(3 * ip2, 3 * j) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term2;
                    (*hessian)[i].block<3, 3>(3 * i, 3 * j) += (2.0 / mnorms[i] / mnorms[i] / mnorms[i]) * term2;

                    Vector3d dnijTq = dnij[j].transpose() * qvec[i];

                    for (int k = 0; k < 3; k++)
                    {
                        (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * dnijTq * (mvec[i].transpose() * dnij[k]);
                        (*hessian)[i].block<3, 3>(miidx[j], 3 * k) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * dnijTq * (mvec[i].transpose() * dcn.block<3, 3>(0, 3 * k));
                    }

                    double qdoto = qvec[i].dot(oppNormals[i]);

                    for (int k = 0; k < 3; k++)
                    {
                        (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dnij[j].transpose() * dnij[k];
                        (*hessian)[i].block<3, 3>(miidx[j], 3 * k) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dnij[j].transpose() * dcn.block<3, 3>(0, 3 * k);
                        (*hessian)[i].block<3, 3>(3 * j, miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dcn.block<3, 3>(0, 3 * j).transpose() * dnij[k];
                        (*hessian)[i].block<3, 3>(3 * j, 3 * k) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dcn.block<3, 3>(0, 3 * j).transpose() * dcn.block<3, 3>(0, 3 * k);

                        (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (3.0 / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dnijTm * (mvec[i].transpose() * dnij[k]);
                        (*hessian)[i].block<3, 3>(miidx[j], 3 * k) += (3.0 / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dnijTm * (mvec[i].transpose() * dcn.block<3, 3>(0, 3 * k));
                        (*hessian)[i].block<3, 3>(3 * j, miidx[k]) += (3.0 / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dcnjTm * (mvec[i].transpose() * dnij[k]);
                        (*hessian)[i].block<3, 3>(3 * j, 3 * k) += (3.0 / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * dcnjTm * (mvec[i].transpose() * dcn.block<3, 3>(0, 3 * k));

                        for (int l = 0; l < 3; l++)
                        {
                            (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * mvec[i][l] * hn[i][l].block<3, 3>(3 * j, 3 * k);
                            (*hessian)[i].block<3, 3>(3 * j, 3 * k) += (-1.0 / mnorms[i] / mnorms[i] / mnorms[i]) * qdoto * mvec[i][l] * hcn[l].block<3, 3>(3 * j, 3 * k);
                            (*hessian)[i].block<3, 3>(miidx[j], miidx[k]) += (1.0 / mnorms[i]) * qvec[i][l] * hn[i][l].block<3, 3>(3 * j, 3 * k);
                        }
                    }
                }
            }
        }

        return II;
    }

}