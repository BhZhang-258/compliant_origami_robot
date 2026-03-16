#include "physicalbuilder.h"

physicalBuilder::physicalBuilder(setInput &input)
{
    input_ = &input;
    render = input_->GetBoolOpt("render");				
	saveData = input_->GetBoolOpt("saveData");			
	deltaTime = input_->GetScalarOpt("deltaTime");     
	totalTime = input_->GetScalarOpt("totalTime");    
	plotStep = input_->GetIntOpt("plotStep");    
	
    YoungM = input_->GetScalarOpt("YoungM");
	density = input_->GetScalarOpt("density");
	thickness = input_->GetScalarOpt("thickness");
	Possion = input_->GetScalarOpt("Possion");

	stol = input_->GetScalarOpt("stol");
	forceTol = input_->GetScalarOpt("forceTol");
	scaleRendering = input_->GetScalarOpt("scaleRendering");
	maxIter = input_->GetIntOpt("maxIter");

	gVector = input_->GetVecOpt("gVector");
	viscosity = input_->GetScalarOpt("viscosity");
	press = input_->GetScalarOpt("press");
	d_press = input_->GetScalarOpt("d_press");
	forceScale = input_->GetScalarOpt("forceScale");

	
	theta_bar = input_->GetScalarOpt("theta_bar_input");
	BaVec_ref = input_->GetVecOpt("BaVec");
	BaVec = BaVec_ref;

	hingeConstitutive = input_->GetBoolOpt("hingeConstitutive");

    // 
    nodes_input = input_->m_nodes_input;
	triangle_input = input_->m_triangle_input;

    // forceInd = m_inputData.m_forceInd;  
	section = input_->m_section;
	
	loadGroup = input_->m_loadGroup;
	rotationGroup = input_->m_rotationGroup;
	
	contactGroup = input_->m_ContactGroup; 

	connectionGroup = input_->m_ConnectionGroup;

	magneticGroup = input_->m_MagneticGroup;
}

void physicalBuilder::buildPlate()
{
    plate_ = std::make_unique<elasticPlate>(
            YoungM, density, thickness, Possion, deltaTime, nodes_input, triangle_input
        );
    if (!input_->m_section.empty())
        designatedSection();   

    // set up connection 
	hinges_ = std::make_unique<connection>(*plate_,  connectionGroup);
    
	// set up empty time stepper
	stepper_ = std::make_unique<timeStepper>();
	
    // set up load controller
	LoadControllerParams params;	
	
    params.loadGroup = input_->m_loadGroup;
	params.rotationGroup = input_->m_rotationGroup;

	if (input_->GetWasReadOpt("theta_bar_input")) 
		params.theta_bar = input_->GetScalarOpt("theta_bar_input");
	
	if (input_->GetWasReadOpt("press")) {
		params.press = input_->GetScalarOpt("press");
		params.d_press = input_->GetScalarOpt("d_press");
	}
	
	
	if (input_->GetWasReadOpt("BaVec")) 
		params.BaVec_ref = input_->GetVecOpt("BaVec");
	
	if (input_->GetWasReadOpt("forceScale")) {
		params.forceScale = input_->GetScalarOpt("forceScale");
	}
	
	
    loadController_ = std::make_unique<LoadController>(
        *plate_, *hinges_, *stepper_,
        params
    );  
    //     // set boundary condition 
    // loadController_->plateBoundaryCondition();
    //     // set master/slave condition
    // loadController_->MergeNodeConditions();


    // // set up mapping after connection
    plate_->setup();
	
	// // build dof mapping in time stepper 
	buildTimeStepper();

}

void physicalBuilder::buildTimeStepper()
{
	int uncons = plate_->uncons;
	int plate_dof = plate_->ndof;

	int Extra_dof = (hinges_) ? hinges_->nhinges : 0;

	int computNum = uncons + Extra_dof;
    int total_dof = plate_dof + Extra_dof;

	VectorXi assemblefullToUnconsMap = VectorXi::Zero(total_dof);
	assemblefullToUnconsMap.head( plate_dof) = plate_->fullToUnconsMap;
	if (hinges_)
	{
		for (int i = 0; i < Extra_dof; i++)
		{
			assemblefullToUnconsMap( plate_dof + i ) = uncons + i;
		}
	}
	
	stepper_->setupMap(uncons,Extra_dof,assemblefullToUnconsMap);

}

void physicalBuilder::buildForce()
{
    m_inertialForce_ = std::make_unique<inertialForce>(*plate_, *stepper_);
	m_gravityForce_ = std::make_unique<externalGravityForce>(*plate_, *stepper_, gVector);
	m_stretchForce_ = std::make_unique<elasticStretchingForce>(*plate_, *stepper_);
	m_elasticBendingForce_ = std::make_unique<elasticBendingForce>(*plate_, *stepper_);
	m_dampingForce_ = std::make_unique<dampingForce>(*plate_, *stepper_, viscosity);
	
    if (!contactGroup.empty())  
		m_contactForce_ = std::make_unique<contactForce>(*plate_, *stepper_, contactGroup);
	
	if (press != 0.0 || d_press != 0.0)  
		m_pressForce_ = std::make_unique<pressForce>(*plate_, *stepper_, press);
	
    if (!magneticGroup.empty()) 
	    m_magneticForce_ = std::make_unique<magneticForce>(*plate_, *stepper_, magneticGroup, BaVec);
     
    m_hingeForce_ = std::make_unique<hingeForce>(*plate_, *hinges_, *stepper_, hingeConstitutive);
}

std::unique_ptr<world> physicalBuilder::createWorld()
{
    WorldParams params;
	params.m_inertialForce = std::move(m_inertialForce_);
	params.m_gravityForce = std::move(m_gravityForce_);
	params.m_stretchForce = std::move(m_stretchForce_);
	params.m_dampingForce = std::move(m_dampingForce_);
	params.m_elasticBendingForce = std::move(m_elasticBendingForce_);
	params.m_contactForce = std::move(m_contactForce_);
	params.m_pressForce = std::move(m_pressForce_);
	params.m_magneticForce = std::move(m_magneticForce_);
	params.m_hingeForce = std::move(m_hingeForce_);
	
	params.render = render;
	params.saveData = saveData;
	params.deltaTime = deltaTime;
	params.totalTime = totalTime;
	params.plotStep = plotStep;
	params.stol = stol;
	params.forceTol = forceTol;
	params.scaleRendering = scaleRendering;
	params.maxIter = maxIter;
	params.outputGroup = input_->m_outputGroup;

	WorldObject object;
	object.m_plate = std::move(plate_);
	object.m_hinges = std::move(hinges_);
	object.m_stepper =  std::move(stepper_);
	object.m_loadController = std::move(loadController_);
	
	return std::make_unique<world>(
        std::move(object),
        std::move(params)
    );
}

void physicalBuilder::designatedSection()
{
	section = input_->m_section;
    for (const auto& sc : section)
	{
		double m_YoungM = sc.YoungM;
		double m_Possion = sc.Possion;
		// double m_thickness = sc.thickness;
		double m_thickness = sc.thickness;

		if (m_YoungM != YoungM || m_Possion != Possion || m_thickness != thickness)
		{
			for (int triId : sc.triId)
			{
				double m_alpha = m_YoungM * m_Possion / ( 1 - m_Possion * m_Possion );
				double m_beta = m_YoungM / ( 2 * (1 + m_Possion) );
	 
				plate_->v_triangularElement[triId].alpha = m_alpha; 
				plate_->v_triangularElement[triId].beta = m_beta; 
				plate_->v_triangularElement[triId].thickness = m_thickness ; 
			}
		}
		
	}
}