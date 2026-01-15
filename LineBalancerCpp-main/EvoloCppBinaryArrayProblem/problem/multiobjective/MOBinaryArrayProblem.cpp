#include "MOBinaryArrayProblem.h"

ZDT5::ZDT5(int number_of_variables) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	problem_name_ = "ZDT5";
	std::cout << "Problem: " << problem_name_ << std::endl;
	length_ = new int[number_of_variables_];
	length_[0] = 30;
	for (int variance = 1; variance < number_of_variables_; variance++) {
		length_[variance] = 5;
	}
	fx_ = new double[number_of_objectives_];
}
ZDT5::~ZDT5() {
	delete[] length_;
	delete[] fx_;
	length_ = NULL;
}
void ZDT5::evaluate_solution(Solution* solution) {
	BinaryArray* variable;
	variable = (BinaryArray*)(solution->variables_[0]);
	fx_[0] = 1 + variable->cardinality();
	double g = evalG(solution);
	double h = evalH(fx_[0], g);
	fx_[1] = h * g;
	solution->objectives_[0] = fx_[0];
	solution->objectives_[1] = fx_[1];
}
double ZDT5::evalG(Solution* solution) {
	double res = 0.0;
	BinaryArray* variable;
	for (int i = 1; i < number_of_variables_; i++) {
		variable = (BinaryArray*)(solution->variables_[i]);
		res += evalV(variable->cardinality());
	}
	return res;
}
double ZDT5::evalH(double f, double g) {
	return 1 / f;
}
double ZDT5::evalV(double value) {
	if (value < 5.0) {
		return 2.0 + value;
	}
	else {
		return 1.0;
	}
}
