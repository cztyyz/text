#ifndef __PointerUALBPIBbrBaseProblem__
#define __PointerUALBPIBbrBaseProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include <SALBPI_problems.h>
class PointerUALBPIBbrBaseProblem :public PointerALBPIBase {
public:
	PointerUALBPIBbrBaseProblem(std::string file_path, std::string filename);
	~PointerUALBPIBbrBaseProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
};
#endif