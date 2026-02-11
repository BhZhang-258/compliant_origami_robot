#include "contactForce.h"
#include <csignal>
#include <fstream>

contactForce::contactForce(elasticPlate &m_plate, timeStepper &m_stepper, const std::vector<ContactGroup> &m_ContactGroup)
{
  plate = &m_plate;
  stepper = &m_stepper;


  for (int i = 0; i < m_ContactGroup.size(); i++)
	{
    vector<int> contactInd = m_ContactGroup[i].nodeIndices;

    for(int ii = 0; ii < contactInd.size(); ii++)
    {
      ContactState CS;
      CS.node_Ind = contactInd[ii];

      CS.face = m_ContactGroup[i].contactPosition;
      CS.stiffness = m_ContactGroup[i].stiffness;
      CS.mu = m_ContactGroup[i].mu;
      CS.dBar = m_ContactGroup[i].dBar;
      CS.normal = m_ContactGroup[i].normal;

      ContactStates.push_back(CS);
    }
  }

}

contactForce::~contactForce()
{
  ;
}

bool contactForce::ispenetrating()
{
  bool isPenetrating = false;
  const VectorXd& x = plate->x;   // 当前节点坐标
  

  for (int i = 0; i < ContactStates.size(); i++)
	{
    int node_Ind = ContactStates[i].node_Ind;
    double face = ContactStates[i].face;
    double stiffness = ContactStates[i].stiffness;
    double dBar = ContactStates[i].dBar;
    Vector3d normal = ContactStates[i].normal;
    
    // contact state variables
    Vector3d local_node = plate->getVertex(node_Ind);
    double d = normal.dot(local_node) - face;  
    

    Vector3d f_contact;
    if (d <= 0)
    {
      // cerr<< "Warning. Contact penetration  "<<endl;
      isPenetrating = true; 
    }
  }
  return isPenetrating;
}

void contactForce::computeFc()
{
  const VectorXd& x = plate->x;   // 当前节点坐标
  

  for (int i = 0; i < ContactStates.size(); i++)
	{
    int node_Ind = ContactStates[i].node_Ind;
    double face = ContactStates[i].face;
    double stiffness = ContactStates[i].stiffness;
    double dBar = ContactStates[i].dBar;
    Vector3d normal = ContactStates[i].normal;
    
    // contact state variables
    Vector3d local_node = plate->getVertex(node_Ind);
    double d = normal.dot(local_node) - face;  
    

    Vector3d f_contact;
    if (d <= 0)
    {
      
      std::string msg = "Error. Contact penetration  ";

      std::ofstream penFile("datafiles/last.txt");
      penFile.precision(10);
      
      for (int i = 0; i < x.size()/3; ++i)
                    penFile << x(3*i) << ", " << x(3*i+1) << ", " << x(3*i+2) << ";\n";
      penFile.close();
      
      cerr << msg << "node: " << node_Ind  << "position: " << local_node.transpose() << endl;
      raise(SIGTRAP);
    }

    if (d <= dBar)
    {
      double dEnergydD = -2 * (d - dBar) * log(d / dBar) - (d - dBar) * (d - dBar) / d;
      f_contact = stiffness * dEnergydD * normal ; 

      double d2EnergydD2 = - 2 * log(d / dBar) - 2 * (d - dBar) / d - 2 * (d - dBar) / d + (d - dBar) * (d - dBar) / (d * d);
      Vector3d j_contact = stiffness * d2EnergydD2 * normal ;


      for (int k = 0; k < 3; k++)
      {
        int ind = 3 * node_Ind + k;

        stepper->addForce(ind, f_contact[k]);
        stepper->addJacobian(ind, ind, j_contact[k]);

      };

    }
  }    

  for (int i = 0; i < ContactStates.size(); i++)
	{
    int node_Ind = ContactStates[i].node_Ind;
    double face = ContactStates[i].face;
    double stiffness = ContactStates[i].stiffness;
    double dBar = ContactStates[i].dBar;
    Vector3d normal = ContactStates[i].normal;
    // friction parameters
    double mu = ContactStates[i].mu;
    double epsilonV = 1e-3;

    // contact state variables
    Vector3d local_node = plate->getVertexOld(node_Ind);
    double d = normal.dot(local_node) - face;  

    Vector3d crawlDir(-1.0, 0.0, 0.0);
    crawlDir.normalize();

    Vector3d local_v = plate->getVelocity(node_Ind);
    double v_proj = local_v.dot(crawlDir);

    Vector3d friction = Vector3d::Zero();
    if (d <= dBar)
    {
      double dEnergydD = - 2 * (d - dBar) * log(d / dBar) - (d - dBar) * (d - dBar) / d;
      double N = std::abs(stiffness * dEnergydD);

      if (v_proj > 0)   //
      {
          double vmag = std::abs(v_proj);

          double fVelocity;
          if (vmag >= epsilonV)
              fVelocity = 1.0;
          else
          {
              double x = std::abs(v_proj) / epsilonV;
              fVelocity = 3.0*x*x - 2.0*x*x*x;
              // fVelocity = - (vmag * vmag) / (epsilonV * epsilonV)+ 2.0 * vmag / epsilonV;
          }
              
              
          // 
          friction = - mu * N * fVelocity * crawlDir;
          // cerr<< "Vec" << local_v.transpose() << "Fric" << friction.transpose() << endl;
          for (int k = 0; k < 3; k++)
          {
              int ind = 3 * node_Ind + k;

              stepper->addForce(ind, - friction[k]);
          }
      }



    }
  }
  

	
}

void contactForce::computeJc()
{
  ;
}

void contactForce::setFirstJacobian()
{
  for (int i = 0; i < ContactStates.size(); i++)
	{
		
    int node_Ind = ContactStates[i].node_Ind;
    
    for (int k = 0; k < 3; k++)
    {
      int ind = 3 * node_Ind + k;

      stepper->addJacobian(ind, ind, 1 );
    };
    
	};
}