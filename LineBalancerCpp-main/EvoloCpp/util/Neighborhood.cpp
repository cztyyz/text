#include "Neighborhood.h"

Neighborhood::Neighborhood() {
}
Neighborhood::~Neighborhood() {
	for (int i = 0; i < neighborhood_.size(); i++) {
		neighborhood_[i].clear();
	}
	neighborhood_.clear();
	for (int i = 0; i < weight_vectors_.size(); i++) {
		weight_vectors_[i].clear();
	}
	weight_vectors_.clear();
}


WeightNeighborhood::WeightNeighborhood(int number_of_weight_vectors, int neighborhood_size, int weight_vector_size, std::string weights_path) {
	number_of_weight_vectors_ = number_of_weight_vectors;
	neighborhood_size_ = neighborhood_size;
	weight_vector_size_ = weight_vector_size;
	weights_path_ = weights_path;
}
std::vector<Solution*>WeightNeighborhood::get_neighbors(int index, std::vector<Solution*>solution_list) {
	return solution_list;
}
std::vector<std::vector<int>>WeightNeighborhood::get_neighborhood() {
	return neighborhood_;
}


WeightVectorNeighborhood::WeightVectorNeighborhood(int number_of_weight_vectors, int neighborhood_size, int weight_vector_size, std::string weights_path) :WeightNeighborhood(number_of_weight_vectors, neighborhood_size, weight_vector_size, weights_path) {
	neighborhood_.resize(number_of_weight_vectors);
	weight_vectors_.resize(number_of_weight_vectors);
	initialize_uniform_weight(weight_vector_size, number_of_weight_vectors);
	initialize_neighborhood();
}
double WeightVectorNeighborhood::dist_vector(std::vector<double>vector1, std::vector<double>vector2) {
	double sum = 0;
	for (int i = 0; i < vector1.size(); i++) {
		sum += (vector1[i] - vector2[i]) * (vector1[i] - vector2[i]);
	}
	return sqrt(sum);
}
void WeightVectorNeighborhood::min_fast_sort(double* x_list, int* idx_list, int number_of_weight_vectors, int neighborhood_size) {
	for (int i = 0; i < neighborhood_size; i++) {
		for (int j = i + 1; j < number_of_weight_vectors; j++) {
			if (x_list[i] > x_list[j]) {
				double temp = x_list[i];
				x_list[i] = x_list[j];
				x_list[j] = temp;
				int id = idx_list[i];
				idx_list[i] = idx_list[j];
				idx_list[j] = id;
			}
		}
	}
}
void WeightVectorNeighborhood::initialize_uniform_weight(int weight_vector_size, int number_of_weight_vectors) {
	if ((weight_vector_size == 2) && (number_of_weight_vectors <= 300)) {
		for (int i = 0; i < number_of_weight_vectors; i++) {
			weight_vectors_[i].resize(weight_vector_size);
			double v = 1.0 * i / (number_of_weight_vectors - 1);
			weight_vectors_[i][0] = v;
			weight_vectors_[i][1] = 1 - v;
		}
	}
	else {
		std::ostringstream os;
		os << weights_path_ + "/" << "W" << weight_vector_size << "D_" << number_of_weight_vectors << ".dat";
		std::string data_file_name = os.str();
		std::ifstream in(data_file_name.c_str());
		if (!in) {
			std::cout << "init_uniform_weight: failed when reading from file: : " << data_file_name << std::endl;
			exit(-1);
		}
		int i = 0, j = 0;
		std::string aux;
		while (getline(in, aux)) {
			std::istringstream iss(aux);
			j = 0;
			weight_vectors_[i].resize(weight_vector_size);
			while (iss) {
				std::string token;
				iss >> token;
				if (token.compare("") != 0) {
					double value = atof(token.c_str());
					weight_vectors_[i][j] = value;
					j += 1;
				}
			}
			i += 1;
		}
		in.close();
	}
}
void WeightVectorNeighborhood::initialize_neighborhood() {
	double* x_list = new double[number_of_weight_vectors_];
	int* idx_list = new int[number_of_weight_vectors_];
	for (int i = 0; i < number_of_weight_vectors_; i++) {
		for (int j = 0; j < number_of_weight_vectors_; j++) {
			x_list[j] = dist_vector(weight_vectors_[i], weight_vectors_[j]);
			idx_list[j] = j;
		}
		min_fast_sort(x_list, idx_list, number_of_weight_vectors_, neighborhood_size_);
		neighborhood_[i].resize(neighborhood_size_);
		for (int k = 0; k < neighborhood_size_; k++) {
			neighborhood_[i][k] = idx_list[k];
		}
	}
	delete[] x_list;
	delete[] idx_list;
}
std::vector<Solution*>WeightVectorNeighborhood::get_neighbors(int index, std::vector<Solution*>solution_list) {
	std::vector<int>neighbors_indexes = neighborhood_[index];
	std::vector<Solution*>selected_solutions;
	for (int i = 0; i < neighborhood_size_; i++) {
		selected_solutions.push_back(solution_list[neighbors_indexes[i]]);
	}
	return selected_solutions;
}
std::vector<std::vector<int>>WeightVectorNeighborhood::get_neighborhood() {
	return neighborhood_;
}
