#ifndef __ProblemFactory__
#define __ProblemFactory__
#include <stdio.h>
#include <string.h>
#include "Problem.h"
#include "DTLZ.h"
#include "LZ09.h"
#include "ZDT.h"
#include "MOFloatProblem.h"
#include "MOBinaryArrayProblem.h"
#include "CEC2005Problem.h"
#include "SOFloatProblem.h"
#include "SOBinaryArrayProblem.h"
class ProblemFactory {
public:
	static Problem* get_problem(char* name);
	static Problem* get_problem(char* name, int problem_id);
};
#endif