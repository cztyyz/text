#ifndef __PointerStochasticUALBPIBbrbacktrackBaseProblem__
#define __PointerStochasticUALBPIBbrbacktrackBaseProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include "StochasticALBPI_problems.h"
class PointerStochasticUALBPIBbrbacktrackBaseProblem :public PointerStochasticALBPIBase {
public:
	PointerStochasticUALBPIBbrbacktrackBaseProblem(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerStochasticUALBPIBbrbacktrackBaseProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
};
#endif