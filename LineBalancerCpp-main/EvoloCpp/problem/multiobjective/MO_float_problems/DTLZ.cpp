#include "DTLZ.h"

const double DTLZ1::PI = 3.141592653589793;
DTLZ1::DTLZ1(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ1";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
}
DTLZ1::~DTLZ1() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
	delete[] x_;
}
void DTLZ1::evaluate_solution(Solution* solution) {
	int k = number_of_variables_ - number_of_objectives_ + 1;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	double g = 0.0;
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += (x_[i] - 0.5) * (x_[i] - 0.5) - cos(20.0 * PI * (x_[i] - 0.5));
	g = 100 * (k + g);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = (1.0 + g) * 0.5;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= x_[j];
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= 1 - x_[aux];
		}
	}
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}


const double DTLZ2::PI = 3.141592653589793;
DTLZ2::DTLZ2(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ2";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
}
DTLZ2::~DTLZ2() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] fx_;
	delete[] x_;
}
void DTLZ2::evaluate_solution(Solution* solution) {
	int k = number_of_variables_ - number_of_objectives_ + 1;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	double g = 0.0;
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += (x_[i] - 0.5) * (x_[i] - 0.5);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = 1.0 + g;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= cos(x_[j] * 0.5 * PI);
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= sin(x_[aux] * 0.5 * PI);
		}
	}
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}


const double DTLZ3::PI = 3.141592653589793;
DTLZ3::DTLZ3(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ3";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
}
DTLZ3::~DTLZ3() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void DTLZ3::evaluate_solution(Solution* solution) {
	int k = number_of_variables_ - number_of_objectives_ + 1;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	double g = 0.0;
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += (x_[i] - 0.5) * (x_[i] - 0.5) - cos(20.0 * PI * (x_[i] - 0.5));
	g = 100.0 * (k + g);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = 1.0 + g;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= cos(x_[j] * 0.5 * PI);
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= sin(x_[aux] * 0.5 * PI);
		}
	}
}


const double DTLZ4::PI = 3.141592653589793;
DTLZ4::DTLZ4(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ4";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
}
DTLZ4::~DTLZ4() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void DTLZ4::evaluate_solution(Solution* solution) {
	int k = number_of_variables_ - number_of_objectives_ + 1;
	double alpha = 100.0;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	double g = 0.0;
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += (x_[i] - 0.5) * (x_[i] - 0.5);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = 1.0 + g;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= cos(pow(x_[j], alpha) * (PI / 2.0));
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= sin(pow(x_[aux], alpha) * (PI / 2.0));
		}
	}
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}


const double DTLZ5::PI = 3.141592653589793;
DTLZ5::DTLZ5(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ5";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
	theta_ = new double[number_of_objectives_ - 1];
}
DTLZ5::~DTLZ5() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] theta_;
}
void DTLZ5::evaluate_solution(Solution* solution) {
	double g = 0.0;
	int k = number_of_variables_ - number_of_objectives_ + 1;
	double alpha = 100.0;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += (x_[i] - 0.5) * (x_[i] - 0.5);
	double t = PI / (4.0 * (1.0 + g));
	theta_[0] = x_[0] * PI / 2.0;
	for (int i = 1; i < (number_of_objectives_ - 1); i++)
		theta_[i] = t * (1.0 + 2.0 * g * x_[i]);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = 1.0 + g;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= cos(theta_[j]);
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= sin(theta_[aux]);
		}
	}
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}


const double DTLZ6::PI = 3.141592653589793;
DTLZ6::DTLZ6(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ6";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
	theta_ = new double[number_of_objectives_ - 1];
}
DTLZ6::~DTLZ6() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
	delete[] theta_;
}
void DTLZ6::evaluate_solution(Solution* solution) {
	double g = 0.0;
	int k = number_of_variables_ - number_of_objectives_ + 1;
	double alpha = 100.0;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += pow(x_[i], 0.1);
	double t = PI / (4.0 * (1.0 + g));
	theta_[0] = x_[0] * PI / 2.0;
	for (int i = 1; i < (number_of_objectives_ - 1); i++)
		theta_[i] = t * (1.0 + 2.0 * g * x_[i]);
	for (int i = 0; i < number_of_objectives_; i++)
		fx_[i] = 1.0 + g;
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_objectives_ - (i + 1); j++)
			fx_[i] *= cos(theta_[j]);
		if (i != 0) {
			int aux = number_of_objectives_ - (i + 1);
			fx_[i] *= sin(theta_[aux]);
		}
	}
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}


const double DTLZ7::PI = 3.141592653589793;
DTLZ7::DTLZ7(int number_of_variables, int number_of_objectives) {
	number_of_variables_ = number_of_variables;
	number_of_objectives_ = number_of_objectives;
	number_of_constraints_ = 0;
	problem_name_ = "DTLZ7";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
	fx_ = new double[number_of_objectives_];
	x_ = new double[number_of_variables_];
}
DTLZ7::~DTLZ7() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
void DTLZ7::evaluate_solution(Solution* solution) {
	double g = 0.0;
	int k = number_of_variables_ - number_of_objectives_ + 1;
	double alpha = 100.0;
	for (int i = 0; i < number_of_variables_; i++)
		x_[i] = solution->get_value(i);
	for (int i = number_of_variables_ - k; i < number_of_variables_; i++)
		g += x_[i];
	g = 1 + (9.0 * g) / k;
	for (int i = 0; i < number_of_objectives_ - 1; i++)
		fx_[i] = x_[i];
	double h = 0.0;
	for (int i = 0; i < number_of_objectives_ - 1; i++) {
		h += (fx_[i] / (1.0 + g)) * (1 + sin(3.0 * PI * fx_[i]));
	}
	h = number_of_objectives_ - h;
	fx_[number_of_objectives_ - 1] = (1 + g) * h;
	for (int i = 0; i < number_of_objectives_; i++)
		solution->objectives_[i] = fx_[i];
}
