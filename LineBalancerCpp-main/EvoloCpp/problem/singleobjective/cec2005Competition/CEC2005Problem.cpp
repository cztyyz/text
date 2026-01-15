#include "CEC2005Problem.h"

const double CEC2005Problem::PI = 3.141592653589793;
CEC2005Problem::CEC2005Problem(int problem_id, int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	Benchmark* cec2005ProblemFactory = new Benchmark();
	test_function_ = cec2005ProblemFactory->testFunctionFactory(problem_id, number_of_variables);
	delete cec2005ProblemFactory;
	cec2005ProblemFactory = NULL;
	problem_name_ = "CEC2005: " + test_function_->name();
	upper_bound_ = new double[number_of_variables_];
	lower_bound_ = new double[number_of_variables_];
	double u_limit = 0;
	double l_limit = 0;
	switch (problem_id) {
	case 1:
	case 2:
	case 3:
	case 4:
	case 5:
	case 6:
	case 14:
		u_limit = 100;
		l_limit = -100;
		break;
	case 7:
	case 25:
		u_limit = std::numeric_limits<double>::max();
		l_limit = -std::numeric_limits<double>::max();
		break;
	case 8:
		u_limit = 32; l_limit = -32;
		break;
	case 9:
	case 10:
	case 15:
	case 16:
	case 17:
	case 18:
	case 19:
	case 20:
	case 21:
	case 22:
	case 23:
	case 24:
		u_limit = 5; l_limit = -5;
		break;
	case 11:
		u_limit = 0.5; l_limit = -0.5;
		break;
	case 12:
		u_limit = PI; l_limit = -PI;
		break;
	case 13:
		u_limit = 3; l_limit = 1;
		break;
	}
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = l_limit;
		upper_bound_[i] = u_limit;
	}
}
CEC2005Problem::~CEC2005Problem() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete test_function_;
}
void CEC2005Problem::evaluate_solution(Solution* solution) {
	Variable** decision_variables = solution->variables_;
	double* x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		x[i] = decision_variables[i]->get_value();
	}
	double result;
	result = test_function_->f(x);
	delete[] x;
	solution->objectives_[0] = result;
}
