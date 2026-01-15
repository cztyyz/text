#ifndef __Neighborhood__
#define __Neighborhood__
#include <string>
#include "Solution.h"
class Neighborhood {
public:
	int number_of_weight_vectors_;
	int neighborhood_size_;
	int weight_vector_size_;
	std::string weights_path_;
	std::vector<std::vector<int>>neighborhood_;
	std::vector<std::vector<double>>weight_vectors_;
	Neighborhood();
	~Neighborhood();
	virtual std::vector<Solution*>get_neighbors(int index, std::vector<Solution*>solution_list) = 0;
	virtual std::vector<std::vector<int>>get_neighborhood() = 0;
};
#endif


#ifndef __WeightNeighborhood__
#define __WeightNeighborhood__
#include <string>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include "Solution.h"
class WeightNeighborhood :public Neighborhood {
public:
	WeightNeighborhood(int number_of_weight_vectors, int neighborhood_size, int weight_vector_size, std::string weights_path);
	virtual std::vector<Solution*>get_neighbors(int index, std::vector<Solution*>solution_list);
	virtual std::vector<std::vector<int>>get_neighborhood();
};
#endif


#ifndef __WeightVectorNeighborhood__
#define __WeightVectorNeighborhood__
#include <string>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include "Solution.h"
class WeightVectorNeighborhood :public WeightNeighborhood {
public:
	WeightVectorNeighborhood(int number_of_weight_vectors, int neighborhood_size, int weight_vector_size, std::string weights_path);
	double dist_vector(std::vector<double>vector1, std::vector<double>vector2);
	void min_fast_sort(double* x_list, int* idx_list, int number_of_weight_vectors, int neighborhood_size);
	void initialize_uniform_weight(int weight_vector_size, int number_of_weight_vectors);
	void initialize_neighborhood();
	std::vector<Solution*>get_neighbors(int index, std::vector<Solution*>solution_list);
	std::vector<std::vector<int>>get_neighborhood();
};
#endif