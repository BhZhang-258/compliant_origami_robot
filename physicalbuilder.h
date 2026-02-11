#ifndef PHYSICALBUILDER_H
#define PHYSICALBUILDER_H

#include "utils/eigenIncludes.h"
// include input file and option
#include "setInput.h"
#include "world.h"

// include elastic Plate class
#include "elasticPlate.h"
#include "connection.h"

// include load / time stepper
#include "loadcontroller.h"
#include "timeStepper.h"

// include force
#include "inertialForce.h"
#include "externalGravityForce.h"
#include "elasticStretchingForce.h"
#include "dampingForce.h"
#include "elasticBendingForce.h"
#include "contactForce.h"
#include "pressForce.h"
#include "magneticForce.h"
#include "hingeForce.h"




class physicalBuilder
{ 
    public:
    physicalBuilder(setInput& input);

    void buildPlate();
    void buildTimeStepper();
    void buildForce();
    
    
    std::unique_ptr<world> createWorld();

private:
    setInput* input_;
    
    // physical parameters
	bool render;
	bool saveData;
	double deltaTime;
	double totalTime;
	double YoungM;
	double density;
	double thickness;
	double Possion;
	double stol;
	double forceTol;
	double scaleRendering;
	int maxIter;
	Vector3d gVector;
	double viscosity;
	double press;
	double d_press;
	double forceScale;
	double isTheta_bar;
	double theta_bar;
	Vector3d BaVec;
	Vector3d BaVec_ref;
	bool hingeConstitutive;
    
    int Nstep;
	int timeStep;
	int plotStep;

    std::unique_ptr<elasticPlate> plate_;
    std::unique_ptr<timeStepper> stepper_;
    std::unique_ptr<connection> hinges_;
    std::unique_ptr<LoadController> loadController_;

    // Contact
	std::vector<ContactGroup> contactGroup;
	// ConnectionGroup
	std::vector<ConnectionGroup> connectionGroup;

	std::vector<MagneticGroup> magneticGroup;
	// inputPlate  Message
	std::vector<Vector3d> nodes_input;

  	std::vector<Vector3i> triangle_input;

	std::vector<Section> section;

	std::vector<LoadGroup> loadGroup;

	std::vector<RotationGroup> rotationGroup;

    // 
    std::unique_ptr<inertialForce> m_inertialForce_;
    std::unique_ptr<externalGravityForce> m_gravityForce_;
    std::unique_ptr<elasticStretchingForce> m_stretchForce_;
    std::unique_ptr<dampingForce> m_dampingForce_;
    std::unique_ptr<elasticBendingForce> m_elasticBendingForce_;
    std::unique_ptr<contactForce> m_contactForce_;
    std::unique_ptr<pressForce> m_pressForce_;
    std::unique_ptr<magneticForce> m_magneticForce_;
    std::unique_ptr<hingeForce> m_hingeForce_;

    // 一些辅助数据
    int total_dof_;
    void designatedSection();

};

#endif