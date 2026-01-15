#include "PointerOperator.h"

PointerOperator::PointerOperator() {
}
PointerOperator::~PointerOperator() {
}
std::vector<int>PointerOperator::pointer_to_vector(int* numbers, int size) {
	std::vector<int>vector_numbers;
	for (int i = 0; i < size; i++) {
		vector_numbers.push_back(numbers[i]);
	}
	return vector_numbers;
}
std::vector<double>PointerOperator::pointer_to_vector(double* numbers, int size) {
	std::vector<double>vector_numbers;
	for (int i = 0; i < size; i++) {
		vector_numbers.push_back(numbers[i]);
	}
	return vector_numbers;
}
int* PointerOperator::vector_to_pointer(std::vector<int>numbers) {
	int* pointer_numbers = new int[numbers.size()];
	for (int i = 0; i < numbers.size(); i++) {
		pointer_numbers[i] = numbers[i];
	}
	return pointer_numbers;
}
double* PointerOperator::vector_to_pointer(std::vector<double>numbers) {
	double* pointer_numbers = new double[numbers.size()];
	for (int i = 0; i < numbers.size(); i++) {
		pointer_numbers[i] = numbers[i];
	}
	return pointer_numbers;
}
void PointerOperator::clear(Solution* solution) {
	delete solution;
	solution = NULL;
}
void PointerOperator::clear(std::vector<Solution*>solutions) {
	for (int j = 0; j < solutions.size(); j++) {
		delete solutions[j];
		solutions[j] = NULL;
	}
}
Solution* PointerOperator::deep_copy(Solution* solution) {
	Solution* new_solution = solution->__copy__();
	return new_solution;
}
std::vector<Solution*>PointerOperator::deep_copy(std::vector<Solution*>solutions) {
	std::vector<Solution*>new_solutions;
	for (int j = 0; j < solutions.size(); j++) {
		new_solutions.push_back(solutions[j]->__copy__());
	}
	return new_solutions;
}
std::vector<Solution*>PointerOperator::join(std::vector<Solution*>population1, std::vector<Solution*>population2) {
	std::vector<Solution*>join_population = deep_copy(population1);
	std::vector<Solution*>new_offsprings = deep_copy(population2);
	join_population.insert(join_population.end(), new_offsprings.begin(), new_offsprings.end());
	return join_population;
}
