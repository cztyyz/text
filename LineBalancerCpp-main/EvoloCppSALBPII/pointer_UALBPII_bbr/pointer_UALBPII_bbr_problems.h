#ifndef __PointerUALBPIIBbrProblem__
#define __PointerUALBPIIBbrProblem__
#include <windows.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include "SALBPII_problems.h"
class PointerUALBPIIBbrProblem :public PointerALBPIIBase {
public:
	PointerUALBPIIBbrProblem(std::string file_path, std::string filename);
	~PointerUALBPIIBbrProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
};
#endif