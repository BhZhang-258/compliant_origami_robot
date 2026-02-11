#ifndef SETINPUT_H
#define SETINPUT_H

#include <iostream>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <map>

#include "Option.h"
#include "utils/eigenIncludes.h"
#include "json.hpp"
#include "inputdata/ContactGroup.h"
#include "inputdata/ConnectionGroup.h"
#include "inputdata/MagneticGroup.h"
#include "inputdata/Section.h"
#include "inputdata/LoadGroup.h"
#include "inputdata/RotationGroup.h"
#include "inputdata/outputGroup.h"

using json = nlohmann::json;




class setInput
{
public:

  typedef std::map<std::string, Option> OptionMap;
  OptionMap m_options;

  std::vector<ContactGroup> m_ContactGroup;

  std::vector<ConnectionGroup> m_ConnectionGroup;

  std::vector<Vector3d> m_nodes_input;

  std::vector<Vector3i> m_triangle_input;

  std::vector<Section> m_section;

  // Eigen::VectorXi m_forceInd;
  // Eigen::VectorXi m_constraintInd;
  std::vector<LoadGroup> m_loadGroup;

  std::vector<OutputRequest> m_outputGroup;

  std::vector<RotationGroup> m_rotationGroup;

  std::vector<MagneticGroup> m_MagneticGroup;

  setInput();
  ~setInput();

  template <typename T>
	int AddOption(const std::string& name, const std::string& desc, const T& def);

  Option* GetOption(const std::string& name);
  
  bool& GetWasReadOpt(const std::string& name);
  bool& GetBoolOpt(const std::string& name);
  int& GetIntOpt(const std::string& name);
  double& GetScalarOpt(const std::string& name);
  Vector3d& GetVecOpt(const std::string& name);
  string& GetStringOpt(const std::string& name);

  int LoadOptions(const char* filename);
  int LoadOptions(const std::string& filename)
  {
    return LoadOptions(filename.c_str());
  }
  int LoadOptions(int argc, char** argv);

  void LoadContactGroup(const char* filename);
  void LoadContactGroup(const std::string& filename)
  {
    return LoadContactGroup(filename.c_str());
  };

  void Loadnodes(const char* filename);
  void Loadnodes(const std::string& filename)
  {
    return Loadnodes(filename.c_str());
  };

  void Loadtriangle(const char* filename);
  void Loadtriangle(const std::string& filename)
  {
    return Loadtriangle(filename.c_str());
  };

  void Loadconnection(const char* filename);
  void Loadconnection(const std::string& filename)
  {
    return Loadconnection(filename.c_str());
  };

  void Loadconstriant(const char *filename);   
  void Loadconstriant(const std::string& filename)  
  {
    return Loadconstriant(filename.c_str());
  };

  void LoadmagneticPlate(const char *filename);   
  void LoadmagneticPlate(const std::string& filename)  
  {
    return LoadmagneticPlate(filename.c_str());
  };

  void Loadsection(const char *filename);
  void Loadsection(const std::string &filename)
  {
    return Loadsection(filename.c_str());
  };

  void LoadRotationConstraint(const char* filename);
  void LoadRotationConstraint(const std::string& filename)
  {
    return LoadRotationConstraint(filename.c_str());
  };

  void Loadoutput(const char* filename);
  void Loadoutput(const std::string& filename)
  {
    return Loadoutput(filename.c_str());
  };
private:
	std::string outputFile;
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
  double dBar;
  double contactstiffness;
  double mu = 0.0;
  double press;
  double d_press;
  double Hingestiffness;
  double isTheta_bar;
  double theta_bar_input;
  double forceScale;
  int plotStep;
  Vector3d BaVec;
  bool hingeConstitutive = false;
  

  
};

#include "setInput.tcc"

#endif // PROBLEMBASE_H
