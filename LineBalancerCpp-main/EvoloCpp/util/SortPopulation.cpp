#include "SortPopulation.h"

SortPopulation::SortPopulation() {
	comparator_ = NULL;
}
SortPopulation::SortPopulation(Comparator* comparator) {
	comparator_ = comparator;
}
SortPopulation::~SortPopulation() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
}
std::vector<Solution*>SortPopulation::execute(std::vector<Solution*>front) {
	if (comparator_ == NULL) {
		std::cout << "Error. No criterium for compare exist" << std::endl;
		exit(-1);
	}
	std::vector<Solution*>sorted_population = front;
	for (int i = 0; i < sorted_population.size() - 1; i++) {
		for (int j = i + 1; j < sorted_population.size(); j++) {
			if ((comparator_->compare(sorted_population[i], sorted_population[j])) == 1) {
				std::swap(sorted_population[i], sorted_population[j]);
			}
		}
	}
	return sorted_population;
}
std::string SortPopulation::get_name() {
	return "Sort population";
}

