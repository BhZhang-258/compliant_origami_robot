/**
 * simDiscretePlate
 * simDiscretePlate stands for "[sim]plified Discrete Plate"
 * NOV 2019
 * Author: Weicheng Huang 
 * */

//This line is for mac
//#include <GLUT/glut.h>

//This is for linux
#include <GL/glut.h>

#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>
namespace fs = std::filesystem;
#include "utils/eigenIncludes.h"

// Rod and stepper are included in the world
#include "physicalbuilder.h"
#include "setInput.h"

std::unique_ptr<world> myWorld;
int NPTS;
ofstream outfile;

static void Key(unsigned char key, int x, int y)
{
  switch (key) // ESCAPE to quit
  {
	case 27:
		exit(0);
  }
}

/* Initialize OpenGL Graphics */
void initGL() 
{
	glClearColor(0.7f, 0.7f, 0.7f, 0.0f); // Set background color to black and opaque
	glClearDepth(10.0f);                   // Set background depth to farthest
	//glEnable(GL_DEPTH_TEST);   // Enable depth testing for z-culling
	//glDepthFunc(GL_LEQUAL);    // Set the type of depth-test
	glShadeModel(GL_SMOOTH);   // Enable smooth shading
	//glHint(GL_PERSPECTIVE_CORRECTION_HINT, GL_NICEST);  // Nice perspective corrections

	glLoadIdentity();
	gluLookAt(0.05, 0.05, 0.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);
	glPushMatrix();

	//glMatrixMode(GL_MODELVIEW);
}

void display(void)
{
	while ( myWorld->simulationRunning() > 0)
	{
		//  Clear screen and Z-buffer
		glClear(GL_COLOR_BUFFER_BIT);

		// draw axis
		double axisLen = 1;
		glLineWidth(0.5);
		
		glBegin(GL_LINES);
			glColor3f(1.0, 0.0, 0.0);
			glVertex3f(0.0, 0.0, 0.0);
			glVertex3f(axisLen, 0.0, 0.0);

			glColor3f(0.0, 1.0, 0.0);
			glVertex3f(0.0, 0.0, 0.0);
			glVertex3f(0.0, axisLen, 0.0);

			glColor3f(0.0, 0.0, 1.0);
			glVertex3f(0.0, 0.0, 0.0);
			glVertex3f(0.0, 0.0, axisLen);
		glEnd();

		glColor3f(0.1, 0.1, 0.1);
		glLineWidth(1.0);

		NPTS = myWorld->numStretchingPair();
		glBegin(GL_LINES);
		for (int i = 0; i < NPTS; i++)
		{
			Vector3d xCurrent_1 = myWorld->getScaledCoordinate(i, 0);
			Vector3d xCurrent_2 = myWorld->getScaledCoordinate(i, 1);

			glVertex3f(xCurrent_1(0), xCurrent_1(1), xCurrent_1(2));
			glVertex3f(xCurrent_2(0), xCurrent_2(1), xCurrent_2(2));
		}
		glEnd();

		glColor3f(1.0, 0.0, 0.0);
		glPointSize(5.0);
		glBegin(GL_POINTS);

		glEnd();
		
		glFlush();
		
		// Update step
		myWorld->updateTimeStep();
		myWorld->CoutData(outfile);
	}
	exit(1);
}

int main(int argc,char *argv[])
{
	setInput inputData;
	inputData = setInput();
	//read input parameters from txt file and cmd

	std::string caseName = argv[1];
	fs::path caseDir = fs::path(argv[1]);
    fs::path optionFile = caseDir / "option.txt";
    fs::path inputDataFile = caseDir / "inputdata.json";
    fs::path outputDir = caseDir / "output";

	if (!fs::exists(optionFile)) {
        std::cerr << "Option file not found: " << optionFile << "\n";
        return EXIT_FAILURE;
    }

    if (!fs::exists(inputDataFile)) {
        std::cerr << "Input data file not found: " << inputDataFile << "\n";
        return EXIT_FAILURE;
    }

	

	inputData.LoadOptions(optionFile.string());
	fs::create_directories(outputDir);
	std::string outputName = "simDiscretePlate.txt";
	if (inputData.GetWasReadOpt("outputFile")) {
		outputName = inputData.GetStringOpt("outputFile");
	}
	outfile.open(outputDir / outputName);
	outfile.precision(10);
	if (!outfile) {
		throw std::runtime_error("Failed to open output file");
	}
	//read input nodes and triangle
	
	inputData.Loadnodes(inputDataFile.string());
	inputData.Loadtriangle(inputDataFile.string());
	inputData.Loadsection(inputDataFile.string());
	
	//read input constrainte
	inputData.LoadContactGroup(inputDataFile.string());
	inputData.Loadconnection(inputDataFile.string());
	inputData.Loadconstriant(inputDataFile.string());
	inputData.LoadRotationConstraint(inputDataFile.string());
	inputData.LoadmagneticPlate(inputDataFile.string());
	inputData.Loadoutput(inputDataFile.string());


	physicalBuilder builder(inputData);
	builder.buildPlate();
	builder.buildForce();
	myWorld  = builder.createWorld();

	myWorld->setPlateStepper();

	// myWorld->OpenFile(outfile);
	bool render = myWorld->isRender();

	NPTS = myWorld->numStretchingPair();

	if (render) // if OpenGL visualization is on
	{
		glutInit(&argc,argv);
		glutInitDisplayMode (GLUT_SINGLE | GLUT_RGB);
		glutInitWindowSize (1000, 1000);
		glutInitWindowPosition (100, 100);
		glutCreateWindow ("simDiscretePlate");
		initGL();
		glutKeyboardFunc(Key);
		glutDisplayFunc(display);
		glutMainLoop();
	}	
	else
	{
		while ( myWorld->simulationRunning() > 0)
		{
			myWorld->updateTimeStep(); // update time step
			myWorld->CoutData(outfile); // write data to file
		}
	}

	// Close (if necessary) the data file
	myWorld->CloseFile(outfile);
	
	return 0;
}

