#ifndef __PointerStochasticALBPIBbrbacktrackBaseProblem__
#define __PointerStochasticALBPIBbrbacktrackBaseProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include "StochasticALBPI_problems.h"
class PointerStochasticALBPIBbrbacktrackBaseProblem :public PointerStochasticALBPIBase {
public:
	PointerStochasticALBPIBbrbacktrackBaseProblem(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerStochasticALBPIBbrbacktrackBaseProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
};
#endif