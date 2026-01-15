#include "ZDT.h"

ZDT1::ZDT1(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT1";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT1::~ZDT1() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
}
void ZDT1::evaluate_solution(Solution* solution) {
	fx_[0] = solution->get_value(0);
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
}
double ZDT1::evalG(Solution* solution) {
	double g = 0.0;
	for (int i = 1; i < solution->get_number_of_decision_variables(); i++)
		g += solution->get_value(i);
	double c = 9.0 / (number_of_variables_ - 1);
	g = c * g;
	g = g + 1.0;
	return g;
}
double ZDT1::evalH(double f, double g) {
	double h = 0.0;
	h = 1.0 - sqrt(f / g);
	return h;
}


ZDT2::ZDT2(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT2";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT2::~ZDT2() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
}
void ZDT2::evaluate_solution(Solution* solution) {
	fx_[0] = solution->get_value(0);
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
}
double ZDT2::evalG(Solution* solution) {
	double g = 0.0;
	for (int i = 1; i < solution->get_number_of_decision_variables(); i++)
		g += solution->get_value(i);
	double c = 9.0 / (number_of_variables_ - 1);
	g = c * g;
	g = g + 1.0;
	return g;
}
double ZDT2::evalH(double f, double g) {
	double h = 0.0;
	h = 1.0 - pow(f / g, 2.0);
	return h;
}


const double ZDT3::PI = 3.141592653589793;
ZDT3::ZDT3(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT3";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT3::~ZDT3() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
}
void ZDT3::evaluate_solution(Solution* solution) {
	fx_[0] = solution->get_value(0);
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
}
double ZDT3::evalG(Solution* solution) {
	double g = 0.0;
	for (int i = 1; i < solution->get_number_of_decision_variables(); i++)
		g += solution->get_value(i);
	double c = 9.0 / (number_of_variables_ - 1);
	g = c * g;
	g = g + 1.0;
	return g;
}
double ZDT3::evalH(double f, double g) {
	double h = 0.0;
	h = 1.0 - sqrt(f / g) - (f / g) * sin(10.0 * PI * f);
	return h;
}


const double ZDT4::PI = 3.141592653589793;
ZDT4::ZDT4(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT4";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	lower_bound_[0] = 0.0;
	upper_bound_[0] = 1.0;
	for (int i = 1; i < number_of_variables_; i++) {
		lower_bound_[i] = -5.0;
		upper_bound_[i] = 5.0;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT4::~ZDT4() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
}
void ZDT4::evaluate_solution(Solution* solution) {
	double* fx = new double[number_of_objectives_];
	fx_[0] = solution->get_value(0);
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
	delete[] fx;
}
double ZDT4::evalG(Solution* solution) {
	double g = 0.0;
	for (int i = 1; i < solution->get_number_of_decision_variables(); i++)
		g += pow(solution->get_value(i), 2.0) -
		10.0 * cos(4.0 * PI * solution->get_value(i));
	double c = 1.0 + 10.0 * (number_of_variables_ - 1);
	return g + c;
}
double ZDT4::evalH(double f, double g) {
	return 1.0 - sqrt(f / g);
}


const double ZDT6::PI = 3.141592653589793;
ZDT6::ZDT6(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT6";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT6::~ZDT6() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
}
void ZDT6::evaluate_solution(Solution* solution) {
	double x1 = solution->get_value(0);
	fx_[0] = 1.0 - exp(-4.0 * x1) * pow(sin(6.0 * PI * x1), 6.0);
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
}
double ZDT6::evalG(Solution* solution) {
	double g = 0.0;
	for (int i = 1; i < solution->get_number_of_decision_variables(); i++)
		g += solution->get_value(i);
	g = g / (number_of_variables_ - 1);
	g = pow(g, 0.25);
	g = 0.9 * g;
	g = g + 1.0;
	return g;
}
double ZDT6::evalH(double f, double g) {
	return 1.0 - pow((f / g), 2.0);
}
