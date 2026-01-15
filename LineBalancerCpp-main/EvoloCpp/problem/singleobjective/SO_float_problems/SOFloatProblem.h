// Griewank.h
#ifndef __GRIEWANK__
#define __GRIEWANK__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
/*
 * @class Griewank
 * @brief Class representing problem Griewank
*/
class Griewank : public FloatProblem {
public:
	Griewank(int number_of_variables = 10);
	~Griewank();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __RASTRIGIN__
#define __RASTRIGIN__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
/*
 * @class Rastrigin
 * @brief Class representing problem Rastrigin
*/
class Rastrigin : public FloatProblem {
private:
	static const double PI;
public:
	Rastrigin(int number_of_variables = 10);
	~Rastrigin();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __ROSENBROCK__
#define __ROSENBROCK__
#include "Solution.h"
#include "Problem.h"
/*
 * @class Rosenbrock
 * @brief Class representing problem Rosenbrock
*/
class Rosenbrock : public FloatProblem {
public:
	Rosenbrock(int number_of_variables = 10);
	~Rosenbrock();
	void evaluate_solution(Solution* solution);
};
#endif


#ifndef __SPHERE__
#define __SPHERE__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class Sphere : public FloatProblem {
public:
	Sphere(int number_of_variables = 10);
	~Sphere();
	void evaluate_solution(Solution* solution);
};
#endif