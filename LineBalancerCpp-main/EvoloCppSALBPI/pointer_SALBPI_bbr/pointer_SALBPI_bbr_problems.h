#ifndef __PointerSALBPIBbrBaseProblem__
#define __PointerSALBPIBbrBaseProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include <SALBPI_problems.h>
class PointerSALBPIBbrBaseProblem :public PointerALBPIBase {
public:
	PointerSALBPIBbrBaseProblem(std::string file_path, std::string filename);
	~PointerSALBPIBbrBaseProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
};
#endif