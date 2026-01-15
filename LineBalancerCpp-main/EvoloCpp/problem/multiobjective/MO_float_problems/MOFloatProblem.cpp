#include "MOFloatProblem.h"

Fonseca::Fonseca() {
	number_of_variables_ = 3;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "Fonseca";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -4.0;
		upper_bound_[i] = 4.0;
	}
}
Fonseca::~Fonseca() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Fonseca::evaluate_solution(Solution* solution) {
	double* fx;
	double* x;
	Variable** variables = solution->variables_;
	fx = new double[number_of_objectives_];
	x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++)
		x[i] = variables[i]->get_value();
	double sum1 = 0.0;
	for (int i = 0; i < number_of_variables_; i++)
		sum1 += pow(x[i] - (1.0 / sqrt((double)number_of_variables_)), 2.0);
	double exp1 = exp((-1.0) * sum1);
	fx[0] = 1 - exp1;
	double sum2 = 0.0;
	for (int i = 0; i < number_of_variables_; i++) {
		sum2 += pow(x[i] + (1.0 / sqrt((double)number_of_variables_)), 2.0);
	}
	double exp2 = exp((-1.0) * sum2);
	fx[1] = 1 - exp2;
	solution->objectives_[0] = fx[0];
	solution->objectives_[1] = fx[1];
	delete[] fx;
	delete[] x;
}


Kursawe::Kursawe(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "Kursawe";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -5.0;
		upper_bound_[i] = 5.0;
	}
}
Kursawe::~Kursawe() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Kursawe::evaluate_solution(Solution* solution) {
	double aux, xi, xj; // auxiliary variables
	double* fx = new double[2]; // function values
	double* x = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		x[i] = solution->get_value(i);
	}
	fx[0] = 0.0;
	for (int i = 0; i < number_of_variables_ - 1; i++) {
		xi = x[i] * x[i];
		xj = x[i + 1] * x[i + 1];
		aux = (-0.2) * sqrt(xi + xj);
		fx[0] += (-10.0) * exp(aux);
	}
	fx[1] = 0.0;
	for (int i = 0; i < number_of_variables_; i++) {
		fx[1] += pow(fabs(x[i]), 0.8) + 5.0 * sin(pow(x[i], 3.0));
	}
	solution->objectives_[0] = fx[0];
	solution->objectives_[1] = fx[1];
	delete[] fx;
	delete[] x;
}


Schaffer::Schaffer() {
	number_of_variables_ = 1;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -10000.0;
		upper_bound_[i] = 10000.0;
	}
}
Schaffer::~Schaffer() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Schaffer::evaluate_solution(Solution* solution) {
	double* fx;
	Variable** variables = solution->variables_;
	fx = new double[number_of_objectives_];
	fx[0] = variables[0]->get_value() * variables[0]->get_value();
	fx[1] = (variables[0]->get_value() - 2.0) * (variables[0]->get_value() - 2.0);
	solution->objectives_[0] = fx[0];
	solution->objectives_[1] = fx[1];
	delete[] fx;
}


Srinivas::Srinivas() {
	number_of_variables_ = 2;
	number_of_objectives_ = 2;
	number_of_constraints_ = 2;
	problem_name_ = "Srinivas";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = -20.0;
		upper_bound_[i] = 20.0;
	}
}
Srinivas::~Srinivas() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Srinivas::evaluate_solution(Solution* solution) {
	Variable** variables = solution->variables_;
	double* fx = new double[number_of_objectives_];
	double* x = new double[number_of_variables_];
	if (x == NULL) {
		std::cout << "Srinivas::evaluate: Error reserving memory for the variable values array" << std::endl;
		exit(-1);
	}
	double x1 = variables[0]->get_value();
	double x2 = variables[1]->get_value();
	fx[0] = 2.0 + (x1 - 2.0) * (x1 - 2.0) + (x2 - 1.0) * (x2 - 1.0);
	fx[1] = 9.0 * x1 - (x2 - 1.0) * (x2 - 1.0);
	solution->objectives_[0] = fx[0];
	solution->objectives_[1] = fx[1];
	delete[] fx;
	delete[] x;
}
void Srinivas::evaluate_constraints(Solution* solution) {
	double* constraint = new double[this->number_of_constraints_];
	double x1 = solution->variables_[0]->get_value();
	double x2 = solution->variables_[1]->get_value();
	constraint[0] = 1.0 - (x1 * x1 + x2 * x2) / 225.0;
	constraint[1] = (3.0 * x2 - x1) / 10.0 - 1.0;
	int number = 0;
	double total = 0.0;
	for (int i = 0; i < this->number_of_constraints_; i++) {
		if (constraint[i] < 0.0) {
			number += 1;
			total += constraint[i];
		}
	}
	solution->overall_constraint_violation_degree_ = total;
	solution->number_of_violated_constraints_ = number;
}


const double Tanaka::PI = 3.141592653589793;
Tanaka::Tanaka() {
	number_of_variables_ = 2;
	number_of_objectives_ = 2;
	number_of_constraints_ = 2;
	problem_name_ = "Tanaka";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 10e-5;
		upper_bound_[i] = PI;
	}
}
Tanaka::~Tanaka() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void Tanaka::evaluate_solution(Solution* solution) {
	Variable** variables = solution->variables_;
	double* fx = new double[number_of_objectives_];
	fx[0] = variables[0]->get_value();
	fx[1] = variables[1]->get_value();
	solution->objectives_[0] = fx[0];
	solution->objectives_[1] = fx[1];
	delete[] fx;
}
void Tanaka::evaluate_constraints(Solution* solution) {
	double* constraint = new double[this->number_of_constraints_];
	double x1 = solution->variables_[0]->get_value();
	double x2 = solution->variables_[1]->get_value();
	constraint[0] = (x1 * x1 + x2 * x2 - 1.0 - 0.1 * cos(16.0 * atan(x1 / x2)));
	constraint[1] = -2.0 * ((x1 - 0.5) * (x1 - 0.5) + (x2 - 0.5) * (x2 - 0.5) - 0.5);
	int number = 0;
	double total = 0.0;
	for (int i = 0; i < this->number_of_constraints_; i++) {
		if (constraint[i] < 0.0) {
			number += 1;
			total += constraint[i];
		}
	}
	delete[] constraint;
	solution->overall_constraint_violation_degree_ = total;
	solution->number_of_violated_constraints_ = number;
}
