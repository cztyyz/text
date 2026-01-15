#ifndef __PointerOperator__
#define __PointerOperator__
#include <vector>
#include "Solution.h"
class PointerOperator {
public:
	PointerOperator();
	~PointerOperator();
	static std::vector<int>pointer_to_vector(int* numbers, int size);
	static std::vector<double>pointer_to_vector(double* numbers, int size);
	static int* vector_to_pointer(std::vector<int>numbers);
	static double* vector_to_pointer(std::vector<double>numbers);
	static void clear(Solution* solution);
	static void clear(std::vector<Solution*>solutions);
	static Solution* deep_copy(Solution* solution);
	static std::vector<Solution*>deep_copy(std::vector<Solution*>solutions);
	static std::vector<Solution*>join(std::vector<Solution*>population1, std::vector<Solution*>population2);
};
#endif