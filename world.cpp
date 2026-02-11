#include "world.h"
#include <chrono>

world::world()
{
	;
}
 

world::world(WorldObject object, 
	WorldParams params)
{
	plate = std::move(object.m_plate);
	hinges = std::move(object.m_hinges);
	stepper = std::move(object.m_stepper);
	load = std::move(object.m_loadController);
 
	render = params.render;
	saveData = params.saveData;
	deltaTime = params.deltaTime;
	totalTime = params.totalTime;
	plotStep = params.plotStep;
	stol = params.stol;
	forceTol = params.forceTol;
	scaleRendering = params.scaleRendering;
	maxIter = params.maxIter;

	outputGroup = params.outputGroup;

	m_inertialForce = std::move(params.m_inertialForce);
	m_gravityForce = std::move(params.m_gravityForce);
	m_stretchForce = std::move(params.m_stretchForce);
	m_dampingForce = std::move(params.m_dampingForce);
	m_elasticBendingForce = std::move(params.m_elasticBendingForce);
	m_contactForce = std::move(params.m_contactForce);
	m_pressForce = std::move(params.m_pressForce);
	m_magneticForce = std::move(params.m_magneticForce);
	m_hingeForce = std::move(params.m_hingeForce);

	plate_dof = plate->ndof;
	Extra_dof =  (hinges) ? hinges->nhinges : 0;


}

world::~world()
{
	;
}

bool world::isRender()
{
	return render;
}

void world::OpenFile(ofstream &outfile)
{
	if (saveData==false) return;
	
	int systemRet = system("mkdir -p datafiles"); //make the directory
	if(systemRet == -1)
	{
		cout << "Error in creating directory\n";
	}

	// Open an input file named after the current time
	ostringstream name;
	name.precision(6);
	name << fixed;

    name << "datafiles/simDiscretePlate";
    name << ".txt";

	outfile.open(name.str().c_str());
	outfile.precision(10);	
}

void world::CloseFile(ofstream &outfile)
{
	if (saveData==false) 
	{
		return;
	}
}

void world::CoutData(ofstream &outfile)
{
	if (saveData==false) 
	{
		return;
	}

	if (timeStep % plotStep == 0)
	{
		outfile << "TIME " << currentTime << endl;
		outfile << "NODE "  << endl;
		for (int i = 0; i < plate->nv; i++)
		{
			Vector3d xCurrent = plate->getVertex(i);

			outfile << xCurrent(0) << " " << xCurrent(1) << " " << xCurrent(2) << endl;
		}
		outfile << "ANGLE "  << endl;
		outfile << hinges->theta.transpose() << endl;
		for (const auto& out : outputGroup)
		{
			outfile << out.type << endl;

			
			if (out.type == "U") {
				for (int dof : out.dofs)
				{
					double value = plate->x(dof);
					outfile << dof << " " << value << endl;
				}
				
			}
			else if (out.type == "F") {
				VectorXd totalForce = stepper->TotalForceVec;
				for (int dof : out.dofs)
				{
					double value = totalForce(dof);
					outfile << dof << " " << value << endl;
				}
			}
			else if (out.type == "ENERGY") {
				outputEnergy(outfile);
			}
			
		}

	}
}

void world::outputEnergy(ofstream &outfile)
{
	double stretchEnergy = 0.0;
	double bendingEnergy = 0.0;
	double hingeEnergy = 0.0;
	for (int i = 0; i < plate->triangularNum; i++)
	{
		stretchEnergy += plate->v_triangularElement[i].stretchingEnergy;
		bendingEnergy += plate->v_triangularElement[i].bendingEnergy;
	}
	if (hinges)
	{
		for (int i = 0; i < hinges->nhinges; i++)
		{
			hingeEnergy += hinges->m_hinges[i].hingeEnergy;
		}
	}
	outfile << "stretchEnergy " << stretchEnergy << endl;
	outfile << "bendingEnergy " << bendingEnergy << endl;
	outfile << "hingeEnergy " << hingeEnergy << endl;
}
void world::setPlateStepper()
{
	

	plate->updateTimeStep();
	
	// time step 
	Nstep = totalTime / deltaTime;
	timeStep = 0;
	currentTime = 0.0;
}


void world::updateTimeStep()
{
	// ScopedTimer t("updateTimeStep");
	double normf = forceTol * 10.0;
	double normf0 = 0;
	
	bool solved = false;
	
	int iter = 0;

	// Start with a trial solution for our solution x
	double alpha = 1.0;
	plate->updateGuess(alpha); // x = x0 + u * dt
	if (m_contactForce)
	{
		while (m_contactForce->ispenetrating())
		{
			alpha = 0.5*alpha;
		
			plate->updateGuess(-alpha);
		}
		if (alpha < 1.0)
		{
			double min_z = std::numeric_limits<double>::infinity();

			for (int i = 2; i < plate->ndof; i += 3) {
				min_z = std::min(min_z, plate->x[i]);
			}

			cerr << "\tinitial guess alpha: " << alpha  << " min " << min_z << endl;
		}
			
	}
	// if (hinges)  plate->updateSlavePositions();

	// updata Constrain State and mapping in time stepper
	updateConstrainDof();
	
	// update external force
	updateLoad();
	
	
	// ScopedTimer t("Iter time");
	while (solved == false)
	{	
		plate->prepareForIteration();
		
		stepper->setZero();  
		
		if (m_inertialForce) 		m_inertialForce->computeFi();
		
		if (m_gravityForce)  		m_gravityForce->computeFg();
		
		if (m_stretchForce)  		m_stretchForce->computeFs();
		 
		if (m_elasticBendingForce)	m_elasticBendingForce->computeFb();
		
		if (m_dampingForce)			m_dampingForce->computeFd();
		
		if (m_contactForce)			m_contactForce->computeFc();
		
		if (m_pressForce)			m_pressForce->computeFp();
		
		if (Extra_dof > 0) 			m_hingeForce->computeFh();

		if (m_magneticForce)		m_magneticForce->computeFm();

		load->computeFe();
		
		normf = stepper->GlobalForceVec.norm();

		if (iter == 0) 
		{
			normf0 = normf;
		}
		
		if (normf <= forceTol)
		{
			solved = true;
		}
		else if(iter > 0 && normf <= normf0 * stol)
		{
			solved = true;
		}

		normf = 0.0;
		
		if (solved == false)
		{	
			if (m_inertialForce)			m_inertialForce->computeJi();
			
			if (m_gravityForce)				m_gravityForce->computeJg();
			
			if (m_stretchForce)				m_stretchForce->computeJs();
			
			if (m_elasticBendingForce)		m_elasticBendingForce->computeJb();
			
			if (m_dampingForce)				m_dampingForce->computeJd();
			
			if (m_contactForce)				m_contactForce->computeJc();
			
		

			stepper->integrator(); // Solve equations of motion
			
			alpha = 1.0;		//
			updateNewtonMethod(alpha);
			if (m_contactForce)
			{
				while (m_contactForce->ispenetrating())
				{
					alpha = 0.5*alpha;
				
					updateNewtonMethod(-alpha);
				}
				if (alpha < 1.0)
				{
					double min_z = std::numeric_limits<double>::infinity();

					for (int i = 2; i < plate->ndof; i += 3) {
						min_z = std::min(min_z, plate->x[i]);
					}
					cerr << "\titer" << iter << " alpha: " << alpha << " min " << min_z << endl;
				}
			}
			
			
			iter++;
		}

		if (iter > maxIter)
		{
			if (render)
				cout << "Error. Could not converge. Exiting.\n";
			break;
		}
	}
	
	plate->updateTimeStep();
	if (render)
		cout << "time: " << currentTime << " iter=" << iter << endl;

	



	currentTime += deltaTime;
		
	timeStep++;
	
	// if (solved == false)
	// {
	// 	timeStep = Nstep; // we are exiting
	// }
}
void world::updateConstrainDof()
{
	// first update boundary condition
	load->updateConstrain(currentTime);
	// then update mapping in time stepper
	bool rebuildStepper = load->updateSolveMap();


	// set up first jacobian
	if (rebuildStepper)
	{
		std::cerr << "Rebuild time stepper matrix pattern at time " << currentTime << std::endl;

		m_inertialForce->setFirstJacobian();
		m_stretchForce->setFirstJacobian();
		m_elasticBendingForce->setFirstJacobian();
		m_dampingForce->setFirstJacobian();
		if (m_contactForce)	m_contactForce->setFirstJacobian();
		if (Extra_dof > 0)	m_hingeForce->setFirstJacobian();
		
		
		stepper->first_time_PARDISO_setup();
	}
	
}

void world::updateLoad()
{
	
	
	// // update external load

	load->updateLoad(currentTime, deltaTime);
	// updata rotation
	load->updateRotation(currentTime);

	
	// update magnetic field
	if (m_magneticForce)
	{
		Vector3d BaVecCurrent = load->updateMagnetic(currentTime);
		m_magneticForce->updateMagneticField(BaVecCurrent);
	}
	// update press
	if (m_pressForce)
	{
		double pressCurrent = load->updatePress(deltaTime);
		m_pressForce->updatePress(pressCurrent);
	}
	
	// update target theta_bar
	if (load->isThetaBar())
	{
		load->updateThetaBar(currentTime);
	}

}

 
int world::simulationRunning()
{	
	if (timeStep <= Nstep) 
	{
		return 1;
	}
	else 
	{
		return -1;
	}
}

Vector3d world::getScaledCoordinate(int i, int j)
{
	Vector3d xCurrent;
	
	int index = plate->mesh.EV(i, j);

	xCurrent = plate->getVertex(index);

	return xCurrent * scaleRendering;
}

int world::numStretchingPair()
{
	return plate->totalEdge;
}

void world::updateNewtonMethod(double alpha)
{
	
	uncons = plate->uncons;
	Extra_dof = (hinges) ? hinges->nhinges : 0;
	VectorXd motion = alpha * stepper->GlobalMotionVec;
	
	if (motion.size()!= (uncons+Extra_dof))
	{
		std::cerr << "Error: plate Motion vector size does not match number of uncons." << std::endl;
		std::cerr <<  motion.size() << "\t" << uncons << "\t" << Extra_dof << std::endl;
		
	}
	VectorXd motion_hinge = motion.tail(Extra_dof);
	double max_hingemotion = motion_hinge.cwiseAbs().maxCoeff();
	if (max_hingemotion > 3.14/4.0)
	{
		double alpha = 3.14/4.0 / max_hingemotion;
		motion *= alpha;
	}
	


	plate->updateNewtonMethod(motion.head(uncons)); // new q = old q + Delta q
	plate->updateSlavePositions();
	hinges->updateHingeState(motion.tail(Extra_dof)); // new hinge angle = old angle + Delta angle

}