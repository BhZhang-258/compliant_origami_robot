#ifndef TIMESTEPPER_H
#define TIMESTEPPER_H



#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <iostream>


#include "mkl_pardiso.h"
#include "mkl_types.h"
#include "mkl_spblas.h"

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <GL/glut.h>

// Define the format to printf MKL_INT values
#if !defined(MKL_ILP64)
#define IFORMAT "%i"
#else
#define IFORMAT "%lli"
#endif

class timeStepper
{
public:
    timeStepper();
    timeStepper(int uncon_dof , int Extra_dof , Eigen::VectorXi &fullToUnconsMap);
    ~timeStepper();

    void setupMap(int uncon_dof, int Extra_dof, Eigen::VectorXi &m_fullToUnconsMap);

    Eigen::VectorXd GlobalForceVec;
    Eigen::MatrixXd GlobalJacobianMax;
    Eigen::VectorXd GlobalMotionVec;
    
    Eigen::VectorXd TotalForceVec;

    Eigen::SparseMatrix<double> sm1;

    void setZero();
    void addForce(int ind, double p);
    void addJacobian(int ind1, int ind2, double p);
    void integrator();

    void first_time_PARDISO_setup();

    Eigen::VectorXd HessianExamin(Eigen::VectorXd force);

    Eigen::SparseMatrix<double> ReadHessian()
    {
        return sm1;
    }

    Eigen::VectorXd getReadForce()
    {
    	return TotalForceVec;
    }
    Eigen::VectorXi getSolveMap()
    {
    	return fullToUnconsMap;
    }

private:


    /// int total_dof;
    int uncon_dof;
    int Extra_dof = 0;
    // int con_dof;
    Eigen::VectorXi fullToUnconsMap;
    Eigen::VectorXi fullToReadMap;
    int mappedInd, mappedInd1, mappedInd2;

    int n;
    int *ia;
    int *ja;
    double *a;

    int *ia1;
    int *ja1;

    MKL_INT mtype;

    double *b;
    double *x;

    MKL_INT nrhs;

    void *pt[64]; 

    MKL_INT iparm[64];
    double dparm[64];

    MKL_INT maxfct, mnum, phase, error, msglvl;

    double ddum;

    MKL_INT idum;

    int total_num;

    void pardisoSolver();

    

    Eigen::VectorXi num1;
    Eigen::VectorXi num2;

    Eigen::VectorXi num11;
    Eigen::VectorXi num22;
};

#endif
