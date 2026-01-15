// Fonseca.h
#ifndef __FONSECA__
#define __FONSECA__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class Fonseca : public FloatProblem {
public:
	Fonseca();
	~Fonseca();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __KURSAWE__
#define __KURSAWE__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class Kursawe : public FloatProblem {
public:
	Kursawe(int number_of_variables = 3);
	~Kursawe();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __SCHAFFER__
#define __SCHAFFER__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class Schaffer : public FloatProblem {
public:
	Schaffer();
	~Schaffer();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __SRINIVAS__
#define __SRINIVAS__
#include <stdio.h>
#include <string.h>
#include "Solution.h"
#include "Problem.h"
/*
 * @class Srinivas
 * @brief Class representing problem Srinivas
*/
class Srinivas : public FloatProblem {
public:
	Srinivas();
	~Srinivas();
	void evaluate_solution(Solution* solution);
	void evaluate_constraints(Solution* solution);
};
#endif


#ifndef __TANAKA__
#define __TANAKA__
#include <cmath>
#include <stdio.h>
#include <string.h>
#include "Solution.h"
#include "Problem.h"
/*
 * @class Tanaka
 * @brief Class representing problem Tanaka
*/
class Tanaka : public FloatProblem {
private:
	static const double PI;
public:
	Tanaka();
	~Tanaka();
	void evaluate_solution(Solution* solution);
	void evaluate_constraints(Solution* solution);
};
#endif