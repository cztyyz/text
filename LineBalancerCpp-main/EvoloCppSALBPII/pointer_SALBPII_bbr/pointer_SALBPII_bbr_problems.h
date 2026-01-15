#ifndef __PointerSALBPIIBbrProblem__
#define __PointerSALBPIIBbrProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include "SALBPII_problems.h"
class PointerSALBPIIBbrProblem :public PointerALBPIIBase {
public:
	PointerSALBPIIBbrProblem(std::string file_path, std::string filename);
	~PointerSALBPIIBbrProblem();
	void __read_instance_from_file(std::string file_path, std::string filename);
};
#endif