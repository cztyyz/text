#include "SOBinaryArrayProblem.h"

OneMax::OneMax(int number_of_bits, int number_of_strings) {
	number_of_variables_ = number_of_strings;
	number_of_objectives_ = 1;
	number_of_constraints_ = 0;
	problem_name_ = "OneMax";
	length_ = new int[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		length_[i] = number_of_bits;
	}
}
OneMax::~OneMax() {
	delete[] length_;
	length_ = NULL;
}
void OneMax::evaluate_solution(Solution* solution) {
	BinaryArray* variable;
	int counter = 0;
	for (int i = 0; i < number_of_variables_; i++) {
		variable = (BinaryArray*)(solution->variables_[i]);
		counter += variable->cardinality();
	}
	/*
	variable = (BinaryArray*)(solution->variables_[0]) ;
	counter = 0 ;
	for (int i = 0; i < variable->get_number_of_bits() ; i++)
	if (variable->get_ith(i) == true)
		counter ++ ;
  */
  // OneMax is a maximization problem: multiply by -1 to minimize
	solution->objectives_[0] = -1.0 * counter;
}
