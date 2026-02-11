#include "setInput.h"

using namespace std;

setInput::setInput()
{
	AddOption("outputFile", "output Name", outputFile);
  AddOption("render", "visualization", render);
	AddOption("saveData", "should results be saved", saveData);
  AddOption("deltaTime", "deltaTime", deltaTime);
  AddOption("totalTime", "totalTime", totalTime);
  AddOption("plotStep", "plotStep", plotStep);
  AddOption("YoungM", "YoungM", YoungM);
  AddOption("density", "density", density);
  AddOption("thickness", "thickness", thickness);
  AddOption("Possion", "Possion", Possion);
  AddOption("stol", "stol", stol);
  AddOption("forceTol", "forceTol", forceTol);
  AddOption("scaleRendering", "scaleRendering", scaleRendering);
  AddOption("maxIter", "maxIter", maxIter);
  AddOption("gVector", "gVector", gVector);
  AddOption("viscosity", "viscosity", viscosity);
  AddOption("dBar", "contactTol", dBar);
  AddOption("contactstiffness", "contactstiffness", contactstiffness);
  AddOption("mu","mu",mu);
  AddOption("press", "press", press);
  AddOption("d_press", "pressWithTime", d_press);
  AddOption("forceScale", "forceScale", forceScale);
  AddOption("Hingestiffness", "Hingestiffness", Hingestiffness);
  AddOption("theta_bar_input", "theta_bar_input", theta_bar_input);
  AddOption("BaVec","external magnetic field", BaVec);
  AddOption("hingeConstitutive","high level  hinge Constitutive", hingeConstitutive);
}

setInput::~setInput()
{
	;
}

Option* setInput::GetOption(const string& name)
{
  if (m_options.find(name) == m_options.end()) 
  {
    cerr << "Option " << name << " does not exist" << endl;
  }
  return &(m_options.find(name)->second);
}

bool& setInput::GetWasReadOpt(const std::string &name)
{
  return GetOption(name)->wasRead;
}

bool& setInput::GetBoolOpt(const string& name)
{
  return GetOption(name)->b;
}

int& setInput::GetIntOpt(const string& name)
{
  return GetOption(name)->i;
}

double& setInput::GetScalarOpt(const string& name)
{
  return GetOption(name)->r;
}

Vector3d& setInput::GetVecOpt(const string& name)
{
  return GetOption(name)->v;
}

string& setInput::GetStringOpt(const string& name)
{
  return GetOption(name)->s;
}

int setInput::LoadOptions(const char* filename)
{
  ifstream input(filename);
  if (!input.is_open()) 
  {
    cerr << "ERROR: File " << filename << " not found" << endl;
    return -1;
  }

  string line, option;
  istringstream sIn;
  string tmp;
  for (getline(input, line); !input.eof(); getline(input, line)) 
  {
    sIn.clear();
    option.clear();
    sIn.str(line);
    sIn >> option;
    if (option.size() == 0 || option.c_str()[0] == '#') continue;
    OptionMap::iterator itr;
    itr = m_options.find(option);
    if (itr == m_options.end()) 
    {
      cerr << "Invalid option: " << option << endl;
      continue;
    }
    if (itr->second.type == Option::BOOL) 
    {
      sIn >> tmp;
      if (tmp == "true" || tmp == "1") itr->second.b = true;
      else if (tmp == "false" || tmp == "0") itr->second.b = false;
    } 
    else if (itr->second.type == Option::INT) 
    {
      sIn >> itr->second.i;
    } 
    else if (itr->second.type == Option::DOUBLE) 
    {
      sIn >> itr->second.r;
    } 
    else if (itr->second.type == Option::VEC) 
    {
      Vector3d& v = itr->second.v;
      sIn >> v[0];
      sIn >> v[1];
      sIn >> v[2];
    } 
    else if (itr->second.type == Option::STRING) 
    {
      sIn >> itr->second.s;
    } else 
    {
      cerr << "Invalid option type" << endl;
    }

    if (itr->second.wasRead) 
      cerr << "Warning: option " << option << " redefined\n";
    else 
      itr->second.wasRead = true;
  }
  input.close();

  return 0;
}

int setInput::LoadOptions(int argc, char** argv)
{
  string option, tmp;
  int start = 0;
  while (start < argc && string(argv[start]) != "--") ++start;
  for (int i = start + 1; i < argc; ++i) 
  {
    option = argv[i];
    OptionMap::iterator itr;
    itr = m_options.find(option);
    if (itr == m_options.end()) 
    {
      cerr << "Invalid option on command line: " << option << endl;
      continue;
    }
    if (i == argc - 1) 
    {
      cerr << "Too few arguments on command line" << endl;
      break;
    }
    if (itr->second.type == Option::BOOL) 
    {
      tmp = argv[i+1]; ++i;
      if (tmp == "true" || tmp == "1") itr->second.b = true;
      if (tmp == "false" || tmp == "0") itr->second.b = false;
    } 
    else if (itr->second.type == Option::INT) 
    {
      itr->second.i = atoi(argv[i+1]); ++i;
    } 
    else if (itr->second.type == Option::DOUBLE) 
    {
      itr->second.r = atof(argv[i+1]); ++i;
    } 
    else if (itr->second.type == Option::VEC) 
    {
      if (i >= argc - 3) 
      {
        cerr << "Too few arguments on command line" << endl;
        break;
      }
      Vector3d& v = itr->second.v;
      v[0] = atof(argv[i+1]); ++i;
      v[1] = atof(argv[i+1]); ++i;
      v[2] = atof(argv[i+1]); ++i;
    } 
    else if (itr->second.type == Option::STRING) 
    {
      itr->second.s = argv[i+1]; ++i;
    } 
    else 
    {
      //cerr << "Invalid option type" << endl;
    }
  }
  return 0;
}

void setInput::LoadContactGroup(const char* filename) 
{
  ifstream f(filename);
  json j;
  f >> j;
  for (auto& c : j["contacts"]) {
      ContactGroup group;

      if (c["nodes"].is_array()) {
        group.nodeIndices = c["nodes"].get<vector<int>>();
      } else {
          group.nodeIndices = { c["nodes"].get<int>() };
      }
      group.dBar = GetScalarOpt("dBar");
      
      if (c.contains("position")) {
        group.contactPosition = c["position"].get<double>();
      } else {
          group.contactPosition = -group.dBar;
      }

      group.stiffness = GetScalarOpt("contactstiffness");
      group.mu = GetScalarOpt("mu");
      if (c.contains("normal")) {
        auto normal_vec = c["normal"];
        group.normal = Vector3d(normal_vec[0], normal_vec[1], normal_vec[2]);
      } else {
          group.normal = Vector3d(0.0, 0.0, 1.0);
      }

      m_ContactGroup.push_back(group);
  }
  if (m_ContactGroup.size() >0)
    cerr << "Load Contact completed" << endl;

}


void setInput::Loadnodes(const char* filename)
{
  ifstream f(filename);
  json j;
  f >> j;
  for (const auto& arr : j["nodes"]) {
      Vector3d node(arr[0].get<double>(),
                    arr[1].get<double>(),
                    arr[2].get<double>());
      m_nodes_input.push_back(node);
  }
}

void setInput::Loadtriangle(const char *filename)
{
  ifstream f(filename);
  json j;
  f >> j;
  for (const auto& arr : j["triangle"]) {
      Vector3i triangle(arr[0].get<int>(),
                  arr[1].get<int>(),
                  arr[2].get<int>());
      m_triangle_input.push_back(triangle);
  }
}

void setInput::Loadconnection(const char *filename)   
{
  ifstream f(filename);
  json j;
  f >> j;
  for (const auto& c : j["connections"]) {
      ConnectionGroup group;
      Vector2i Pair;
      int i = 0;
      for (const auto& val : c["pairs"]) {
          Pair[i] = val.get<int>();
          i++;
          if (i == 2) break;  
      }
      group.connectPair.push_back(Pair);
      double json_value = c.value("Hingestiffness", 0.0);
      double opt_value = GetScalarOpt("Hingestiffness");
      group.Hingestiffness = (opt_value != 0.0 ? opt_value : json_value);
      group.connectionType = c.value("type", "tie");
      m_ConnectionGroup.push_back(group);
  }
  if (m_ConnectionGroup.size() >0)
    cerr << "Load Connection completed" << endl;
}

void setInput::Loadconstriant(const char *filename)   
{
  std::ifstream f(filename);
  if (!f.is_open()) {
      std::cerr << "Cannot open file: " << filename << std::endl;
      return;
  }

  json j;
  f >> j;

  for (const auto& item : j["constraints"]) {
    LoadGroup lg;

    // type
    std::string t = item["type"].get<std::string>();
    if (t == "FORCE") lg.type = LoadGroup::FORCE;
    else if (t == "DISPLACEMENT") lg.type = LoadGroup::DISPLACEMENT;
    else if (t == "VELOCITY") lg.type = LoadGroup::VELOCITY;
    else {
        std::cerr << "Unknown type: " << t << std::endl;
        continue;
    }

    // dofId
    lg.dofId = item["dofId"].get<std::vector<int>>();

    // value
    lg.value  = item["value"].get<std::vector<double>>();

    if (item.contains("timeScale")) {
        const auto& ts = item["timeScale"];
        if (ts.contains("time") && ts.contains("value")) {
            lg.ts_time  = ts["time"].get<std::vector<double>>();
            lg.ts_value = ts["value"].get<std::vector<double>>();

            if (lg.ts_time.size() != lg.ts_value.size()) {
                std::cerr << "[Error] timeScale length mismatch!" << std::endl;
            }
        } else {
            // std::cerr << "[Warning] timeScale exists but missing time/value." << std::endl;
            lg.ts_time  = {0.0};
            lg.ts_value = {0.0};
        }
    } else {
        lg.ts_time  = {0.0};
        lg.ts_value = {0.0};
    }
    // activation
        if (item.contains("activation")) {
            const auto& act = item["activation"];
            for (const auto& interval : act["intervals"]) {
                if (!interval.is_array() || interval.size() != 2) {
                  throw std::runtime_error(
                      "activation interval must be an array of size 2 [t_start, t_end]"
                  );
                }
                TimeInterval ti;
                ti.t_start = interval[0].get<double>();
                ti.t_end   = interval[1].get<double>();
                std::cerr << "t_start: " << ti.t_start << ", t_end: " << ti.t_end << std::endl;
                lg.activation.intervals.push_back(ti);
            }
        }

    m_loadGroup.push_back(lg);
  }
}

void setInput::LoadRotationConstraint(const char* filename)
{
    std::ifstream f(filename);
    if (!f.is_open()) {
        std::cerr << "Cannot open file: " << filename << std::endl;
        return;
    }

    json j;
    f >> j;

    if (!j.contains("rotationConstraints")) return;

    for (const auto& item : j["rotationConstraints"]) {

        RotationGroup rg;

        // pointId
        rg.pointId = item["pointId"].get<std::vector<int>>();

        // center
        auto c = item["center"].get<std::vector<double>>();
        rg.center = Vector3d(c[0], c[1], c[2]);

        // axis
        auto a = item["axis"].get<std::vector<double>>();
        rg.axis = Vector3d(a[0], a[1], a[2]).normalized();

        // mode
        if (item.contains("mode")) {
            std::string m = item["mode"].get<std::string>();
            if (m == "ABSOLUTE")      rg.mode = RotationGroup::Mode::Absolute;
            else if (m == "INCREMENTAL") rg.mode = RotationGroup::Mode::Incremental;
            else {
                std::cerr << "Unknown rotation mode: " << m << std::endl;
            }
        }

        // timeScale
        if (item.contains("timeScale")) {
            const auto& ts = item["timeScale"];
            rg.ts_time  = ts["time"].get<std::vector<double>>();
            rg.ts_value = ts["value"].get<std::vector<double>>();
        } else {
            rg.ts_time  = {0.0};
            rg.ts_value = {0.0};
        }
        // activation
        if (item.contains("activation")) {
            const auto& act = item["activation"];
            for (const auto& interval : act["intervals"]) {
                if (!interval.is_array() || interval.size() != 2) {
                  throw std::runtime_error(
                      "activation interval must be an array of size 2 [t_start, t_end]"
                  );
                }
                TimeInterval ti;
                ti.t_start = interval[0].get<double>();
                ti.t_end   = interval[1].get<double>();
                std::cerr << "t_start: " << ti.t_start << ", t_end: " << ti.t_end << std::endl;
                rg.activation.intervals.push_back(ti);
            }
        }

        m_rotationGroup.push_back(rg);
    }
}

void setInput::LoadmagneticPlate(const char *filename)
{
  std::ifstream f(filename);
  
  json j;
  f >> j;
  for (const auto& item : j["magneticPlates"]) {
    MagneticGroup Mg;

    
    // nodeId
    if (item["triId"].is_array()) {
        Mg.MagnetizedTri = item["triId"].get<vector<int>>();
      } else {
        Mg.MagnetizedTri = { item["triId"].get<int>() };
      }

    // value
    if (item.contains("BrVec") && item["BrVec"].size() == 3) {
        Mg.BrVec = Vector3d(
            item["BrVec"][0].get<double>(),
            item["BrVec"][1].get<double>(),
            item["BrVec"][2].get<double>()
        );
    } else {
        std::cerr << "BrVec missing or not length 3\n";
        continue;
    }

    m_MagneticGroup.push_back(Mg);
    if (m_ConnectionGroup.size() >0)
        cerr << "Load Magnetic Plate completed" << endl;
  }
}

void setInput::Loadsection(const char *filename)
{
  std::ifstream f(filename);
  
  json j;
  f >> j;
  for (const auto& item : j["sections"]) {
    Section sc;

    
    // nodeId
    if (item["triId"].is_array()) {
        sc.triId = item["triId"].get<vector<int>>();
      } else {
        sc.triId = { item["triId"].get<int>() };
      }

    // value
    if (item.contains("YoungM")) 
        sc.YoungM = item["YoungM"].get<double>() ;
    else 
        sc.YoungM = GetScalarOpt("YoungM");
    // value2
    if (item.contains("Possion")) 
        sc.Possion = item["Possion"].get<double>() ;
    else 
        sc.Possion = GetScalarOpt("Possion");
    // value3
    if (item.contains("thickness")) 
        sc.thickness = item["thickness"].get<double>() ;
    else 
        sc.thickness = GetScalarOpt("thickness");
    

    m_section.push_back(sc);
    if (m_section.size() >0)
    cerr << "Load Specified section completed" << endl;
  }
}

void setInput::Loadoutput(const char *filename)  
{
  std::ifstream f(filename);
  
  json j;
  f >> j;
  
      
  for (const auto& o : j["output"])
  {
      OutputRequest req;

      // 1. type（必须）
      req.type = o["type"].get<std::string>();

      // 2. dofs（可选）
      if (o.contains("dofId")) {
          req.dofs = o["dofId"].get<std::vector<int>>();
      }

      m_outputGroup.push_back(req);
  }
}