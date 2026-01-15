#include "SOFloatProblem.h"

Griewank::Griewank(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	problem_name_ = "Griewank";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -600.0;
		upper_bound_[i] = 600.0;
	}
}
Griewank::~Griewank() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Griewank::evaluate_solution(Solution* solution) {
	Variable** decision_variables = solution->variables_;
	double sum = 0.0;
	double mult = 1.0;
	double d = 4000.0;
	for (int i = 0; i < number_of_variables_; i++) {
		sum += decision_variables[i]->get_value() * decision_variables[i]->get_value();
		mult *= cos(decision_variables[i]->get_value() / sqrt(i + 1));
	}
	solution->objectives_[0] = 1.0 / d * sum - mult + 1.0;
}


const double Rastrigin::PI = 3.141592653589793;
Rastrigin::Rastrigin(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	problem_name_ = "Rastrigin";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -5.12;
		upper_bound_[i] = 5.12;
	}
}
Rastrigin::~Rastrigin() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Rastrigin::evaluate_solution(Solution* solution) {
	Variable** variables = solution->variables_;
	double* fx = new double[number_of_objectives_];
	double* x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++)
		x[i] = variables[i]->get_value();
	// First function
	double result = 0.0;
	double a = 10.0;
	double w = 2 * PI;
	for (int i = 0; i < number_of_variables_; i++) {
		result += x[i] * x[i] - a * cos(w * x[i]);
	}
	fx[0] = a * number_of_variables_ + result;
	solution->objectives_[0] = fx[0];
	delete[] fx;
	delete[] x;
}


Rosenbrock::Rosenbrock(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	problem_name_ = "Rosenbrock";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -5.12;
		upper_bound_[i] = 5.12;
	}
}
Rosenbrock::~Rosenbrock() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Rosenbrock::evaluate_solution(Solution* solution) {
	Variable** variables = solution->variables_;
	double* fx = new double[number_of_objectives_];
	double* x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++)
		x[i] = variables[i]->get_value();
	double sum = 0.0;
	for (int i = 0; i < number_of_variables_ - 1; i++) {
		sum += 100.0 * (x[i + 1] - x[i] * x[i]) * (x[i + 1] - x[i] * x[i]) + (x[i] - 1) * (x[i] - 1);
	}
	fx[0] = sum;
	solution->objectives_[0] = fx[0];
	delete[] fx;
	delete[] x;
}


Sphere::Sphere(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	problem_name_ = "Sphere";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -5.12;
		upper_bound_[i] = 5.12;
	}
}
Sphere::~Sphere() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Sphere::evaluate_solution(Solution* solution) {
	Variable** variables = solution->variables_;
	double* fx = new double[number_of_objectives_];
	double* x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++)
		x[i] = variables[i]->get_value();
	double sum = 0.0;
	for (int i = 0; i < number_of_variables_; i++) {
		sum += pow(x[i], 2.0);
	}
	fx[0] = sum;
	solution->objectives_[0] = fx[0];
	delete[] fx;
	delete[] x;
}
