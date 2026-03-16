#ifndef WORLD_H
#define WORLD_H

#include "utils/eigenIncludes.h"

// include input file and option
#include "setInput.h"

// include elastic Plate class
#include "elasticPlate.h"
#include "connection.h"

// include time stepper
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

#include "inputdata/outputGroup.h"

struct ScopedTimer {
    std::string name;
    std::chrono::high_resolution_clock::time_point start;
    ScopedTimer(const std::string& n)
        : name(n), start(std::chrono::high_resolution_clock::now()) {}
    ~ScopedTimer() {
        auto end = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(end - start).count();
		
        std::cerr << name << ": " << ms << " ms\n";
    }
};
struct WorldObject{
	std::unique_ptr<elasticPlate> m_plate;
    std::unique_ptr<connection> m_hinges;
    std::unique_ptr<timeStepper> m_stepper;
	std::unique_ptr<LoadController> m_loadController;

};
struct WorldParams {
    std::unique_ptr<inertialForce> m_inertialForce;
    std::unique_ptr<externalGravityForce> m_gravityForce;
    std::unique_ptr<elasticStretchingForce> m_stretchForce;
    std::unique_ptr<dampingForce> m_dampingForce;
    std::unique_ptr<elasticBendingForce> m_elasticBendingForce;
    std::unique_ptr<contactForce> m_contactForce;
    std::unique_ptr<pressForce> m_pressForce;
    std::unique_ptr<magneticForce> m_magneticForce;
    std::unique_ptr<hingeForce> m_hingeForce;

    bool render;
    bool saveData;
    double deltaTime;
    double totalTime;
    int plotStep;
    double stol;
    double forceTol;
    double scaleRendering;
    int maxIter;

	std::vector<OutputRequest> outputGroup;
};

class world
{
public:
	world();
	world(WorldObject obect,
          WorldParams params);   
    

	~world();
	
	bool isRender();
	
	// file output
	void OpenFile(ofstream &outfile);
	void CloseFile(ofstream &outfile);
	void CoutData(ofstream &outfile);

    VectorXd  outputDisplacement( const std::vector<int> dofs);

    VectorXd  outputForce( const std::vector<int> dofs);

    void outputEnergy(ofstream &outfile);

    void setPlateStepper();

	void updateTimeStep();

    void updateConstrainDof();

    void updateLoad();

    int simulationRunning();

	int numStretchingPair();
	Vector3d getScaledCoordinate(int i, int j);
		
private:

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
	double theta_bar;
	Vector3d BaVec;
	Vector3d BaVec_ref;

	int Nstep;
	int timeStep;
	int plotStep;

	

	double currentTime;
	

	
	void updateNewtonMethod(double alpha = 1.0);
	
	
	// physical objects
	std::unique_ptr<elasticPlate> plate;
	std::unique_ptr<connection> hinges;
    std::unique_ptr<timeStepper> stepper;
	std::unique_ptr<LoadController> load;
    
	// force
    std::unique_ptr<inertialForce> m_inertialForce;
    std::unique_ptr<externalGravityForce> m_gravityForce;
    std::unique_ptr<elasticStretchingForce> m_stretchForce;
    std::unique_ptr<elasticBendingForce> m_elasticBendingForce;
    std::unique_ptr<dampingForce> m_dampingForce;
	std::unique_ptr<contactForce> m_contactForce;
	std::unique_ptr<pressForce> m_pressForce;
	std::unique_ptr<magneticForce> m_magneticForce;
	std::unique_ptr<hingeForce> m_hingeForce;

	int uncons ;
	int plate_dof ;

	int Extra_dof ;

	int computNum ;
	int total_dof ;

	std::vector<OutputRequest> outputGroup;
	std::vector<int> readInd;

};

#endif
