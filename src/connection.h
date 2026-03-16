#ifndef connection_H
#define connection_H

#include "utils/eigenIncludes.h"
#include "elasticPlate.h"
#include "timeStepper.h"
#include "inputdata/ConnectionGroup.h"
#include "utils/GeometryUtils.h"
#include <fstream>

struct Hinge
{

	Vector2i HingeEdge;          
	VectorXi HingeVert;          
	
	

	int tri1_Index;
	int base_direction_1;

	int tri2_Index;
	int base_direction_2;

	double theta_bar;

	Vector2i  signTri;
	
	double K_hinge;

	VectorXi arrayIndex;

	double hingeEnergy;
};


class connection
{
	public:
	connection(elasticPlate &m_plate, 
				const std::vector<ConnectionGroup>& m_ConnectionGroup);
	~connection();

	void MergeNodeConditions();

	const VectorXi& getSlaveToMasterMap() const {
        return slaveToMasterMap;
    } 
	int getMasterIndex(int i) const { return slaveToMasterMap(i); }

	VectorXd getTheta() { return theta; }

	VectorXd theta;
	int nhinges;
	int nties;

	std::vector<Hinge> m_hinges; 
	std::vector<Hinge> m_ties;

	
	void setTimeStepper(timeStepper &stepper);
	
    void setFirstJacobian();



	
	void setThetaBar(double m_thetaBar,int k);
	void updateHingeState(VectorXd m_motion);


	private:
	elasticPlate *plate;
    timeStepper *stepper;

	VectorXi slaveToMasterMap;

	 
	

	void setupHingeConnection(const std::vector<ConnectionGroup>& m_ConnectionGroup);
	void setupTieConnection(const std::vector<ConnectionGroup>& m_ConnectionGroup);

	
	

};

#endif
