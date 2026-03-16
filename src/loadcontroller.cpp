#include "loadcontroller.h"



LoadController::LoadController(elasticPlate &m_plate, 
	connection &m_connection, 
	timeStepper &m_stepper, 
	const LoadControllerParams &params)
	: plate(&m_plate)
    , hinges(&m_connection)
    , stepper(&m_stepper)
    , params(params)
{
	loadGroup = params.loadGroup;
	rotationGroup = params.rotationGroup;

	isTheta_bar = params.theta_bar.has_value();
	if (isTheta_bar)	theta_bar = params.theta_bar.value();


	isPress = params.press.has_value();
	if (isPress){
		press = params.press.value();
		dpress = params.d_press.value();
	}
	


	isMagnet = params.BaVec_ref.has_value();
	if (isMagnet) 	BaVec_ref = params.BaVec_ref.value();


	if (params.forceScale.has_value() )
		forceScale = params.forceScale.value();
	else
		forceScale = 1.0;
	cerr << "forceScale: " << forceScale << endl;


}

LoadController::~LoadController()
{
    ;
}

void LoadController::plateBoundaryCondition(double currtime)
{
	// build new constraints
	std::vector<int> constraintInd;
	
	for (const auto& lg : loadGroup)
	{
		if (lg.type == LoadGroup::DISPLACEMENT || lg.type == LoadGroup::VELOCITY)
		{
			if (lg.isActive(currtime)) {
				
				for (int dof : lg.dofId) 
				{
					constraintInd.push_back(dof);
				}
			}
		}
	}
	for (const auto& rg : rotationGroup)
	{
		if (rg.isActive(currtime)) {
			for (int pointId : rg.pointId)
			{
				int baseInd = pointId * 3;
				constraintInd.push_back(baseInd + 1);
				constraintInd.push_back(baseInd + 2);
			}
		}
	}
	
	for (int i = 0; i < constraintInd.size(); i++)
	{
		int idx = constraintInd[i];
		double xCurrent = plate->x(idx);
		plate->setConstraint(xCurrent, idx);
	}

	
	
	
}

void LoadController::plateBoundaryCondition()
{
	std::vector<int> constraintInd;
	
	for (int i = 0; i < constraintInd.size(); i++)
	{
		int idx = constraintInd[i];
		double xCurrent = plate->x(idx);
		plate->setConstraint(xCurrent, idx);
	}

}

void LoadController::MergeNodeConditions()
{
	hinges->MergeNodeConditions();
	for (int i = 0; i < plate->nv; i++)
	{
		int masterNode = hinges->getMasterIndex(i);
		if (masterNode != i)
		{
			Vector3d xCurrent = plate->getVertex(masterNode);
			plate->setSlaveVertexCondition(i);
			// std::cerr << "slave coord" << xCurrent.transpose() << std::endl;
		}	

	}


}

bool LoadController::updateSolveMap()
{
	int uncons = plate->uncons;
	int plate_dof = plate->ndof;

	int Extra_dof = (hinges) ? hinges->nhinges : 0;

	int computNum = uncons + Extra_dof;
    int total_dof = plate_dof + Extra_dof;

	VectorXi assemblefullToUnconsMap = VectorXi::Zero(total_dof);
	assemblefullToUnconsMap.head( plate_dof) = plate->fullToUnconsMap;
	if (hinges)
	{
		for (int i = 0; i < Extra_dof; i++)
		{
			assemblefullToUnconsMap( plate_dof + i ) = uncons + i;
		}
	}

	Eigen::VectorXi OldMap = stepper->getSolveMap();
	Eigen::VectorXi NewMap = assemblefullToUnconsMap;
	bool rebuildStepper = false;
	for (int i = 0; i < OldMap.size(); ++i) {
		if (OldMap[i] != NewMap[i]) {
			rebuildStepper = true;
			break; 
		}
	}
	if (rebuildStepper)
	{
		stepper->setupMap(uncons, Extra_dof, assemblefullToUnconsMap);
	}
		
	return rebuildStepper;
}

void LoadController::updateConstrain(double currentTime)
{
	// clear previous constraints
	plate->setZero();	

	// Constraint always include boundary condition and master/slave condition
	MergeNodeConditions();
	plateBoundaryCondition(currentTime);
	
	// setup plate with updated constraints
	plate->setup(hinges->getSlaveToMasterMap());
}

void LoadController::updateLoad(double currentTime, double deltaTime)
{
	

	externalForce.setZero(plate->ndof);
	for (const auto &lg : loadGroup)
    {
        // 
		// if (!lg.isActive(currentTime))
		// 	continue;
		// cerr << "forceScale" << forceScale << endl;
        double timeScale = interpolate(lg.ts_time, lg.ts_value, currentTime);

        if (lg.type == LoadGroup::FORCE)
        {
            for (int k = 0; k < lg.dofId.size(); k++)
                externalForce(lg.dofId[k]) +=  lg.value[k] * timeScale * forceScale;
        }

        else if (lg.type == LoadGroup::DISPLACEMENT)
        {
            for (int k = 0; k < lg.dofId.size(); k++)
			{
				double position = lg.value[k] * timeScale;
				plate->setConstraint(position, lg.dofId[k]);
			}
        }

        else if (lg.type == LoadGroup::VELOCITY)
        {
            for (int k = 0; k < lg.dofId.size(); k++)
			{
				double Oldposition = plate->x(lg.dofId[k]);
				double Newposition = Oldposition + lg.value[k] * timeScale * deltaTime;
				plate->setConstraint(Newposition, lg.dofId[k]);
			}
			
        }
		
    }
	
	


}
void LoadController::computeFe()
{
	
	for (int i = 0; i < plate->ndof; i++)
	{
		if (externalForce(i) != 0.0)
			stepper->addForce(i, externalForce(i));
	}
}
void LoadController::updateRotation(double currentTime)
{
    
	// load rotation constraint
	for (const auto &rg : rotationGroup)
	{
		double timeScale = interpolate(rg.ts_time, rg.ts_value, currentTime);
		if (rg.mode == RotationGroup::Mode::Absolute) {
			for (int k = 0; k < rg.pointId.size(); k++)
			{
				int pointIdx = rg.pointId[k];
				Vector3d center = rg.center;
				Vector3d axis = rg.axis.normalized();
				double theta =  timeScale;  // target angle

				// current position
				Vector3d xRef = plate->getVertexOriginal(pointIdx);

				// rotation matrix using Rodrigues' rotation formula
				double cosTheta = cos(theta);
				double sinTheta = sin(theta);
				Matrix3d K;
				K <<     0, -axis.z(),  axis.y(),
					axis.z(),     0, -axis.x(),
					-axis.y(),  axis.x(),     0;

				Matrix3d R = Matrix3d::Identity()
						+ sinTheta * K
						+ (1 - cosTheta) * K * K;

				
				// new position
				Vector3d xNew = center + R * (xRef - center);

				// set constraint
				plate->setConstraint(xNew(1), 3 * pointIdx + 1);
				plate->setConstraint(xNew(2), 3 * pointIdx + 2);
			}

		}
		else if (rg.mode == RotationGroup::Mode::Incremental) {
			;
		}
	}
}

Vector3d LoadController::updateMagnetic(double currentTime)
{

	double loadTime = 10.0;
	double magfact = getMagLoadFactor(currentTime);
	Vector3d BaVec = magfact * BaVec_ref * forceScale;
	cerr << "magfact: " << magfact << endl;

	return BaVec;
	
}
void LoadController::updateThetaBar(double currentTime)
{//	
	// load target theta_bar
	double loadTime = 2.0;
	if (currentTime <= loadTime)
	{
		for (int i = 0; i < hinges->nhinges; i++)
		{	
			double theta_bar_increase = theta_bar * currentTime / loadTime;
			hinges->setThetaBar(theta_bar_increase,i);
		}
	}
}

double LoadController::updatePress(double deltaTime)
{
	press += dpress * deltaTime;
	return press;
}

double LoadController::interpolate(const std::vector<double>& t_list,
                   const std::vector<double>& v_list,
                   double t)
{
    int n = t_list.size();
    if (n == 0) return 0.0;
    if (n == 1) return v_list[0];

    // Case 1
    if (t <= t_list[0])
        return 0.0;

    // Case 2: t > t_last 
    if (t >= t_list[n-1])
        return 0.0;

    // Find interval [i, i+1] such that t_list[i] <= t <= t_list[i+1]
    for (int i = 0; i < n - 1; i++)
    {
        if (t_list[i] <= t && t <= t_list[i + 1])
        {
            double t0 = t_list[i];
            double t1 = t_list[i + 1];
            double v0 = v_list[i];
            double v1 = v_list[i + 1];

            // Linear interpolation
            double alpha = (t - t0) / (t1 - t0);
            return (1 - alpha) * v0 + alpha * v1;
        }
    }

    // Should never reach here
    return v_list.back();
}

double LoadController::getMagLoadFactor(double t)
{
    double loadTime = 10.0;

    if (t <= loadTime) {
        return t / loadTime;
    }
	
    // -----------------------------
    // 10 after [0.25, 1]
    // -----------------------------

    double period = 10.0;

    double tau = fmod(t - loadTime, period);
	
	double s = tau / (period / 2.0);

	double triangle;
	if (s <= 1.0)
		triangle = 1.0 - s;   // 1 → 0
	else
		triangle = s - 1.0;   // 0 → 1

    // 将 0~1 的三角波缩放到 0.25~1
    double minVal = 0.25;
    double maxVal = 1.0;
    return minVal + (maxVal - minVal) * triangle;
}