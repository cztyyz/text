#include "DensityEstimator.h"
#include "QualityIndicator.h"

DensityEstimator::DensityEstimator() {
}
DensityEstimator::~DensityEstimator() {
}
double** DensityEstimator::distance_matrix(std::vector<Solution*>solutions) {
	double** distance;
	for (int i = 0; i < solutions.size(); i++) {
		distance[i] = new double[solutions.size()];
	}
	for (int i = 0; i < solutions.size(); i++) {
		distance[i][i] = 0.0;
		for (int j = i + 1; j < solutions.size(); j++) {
			distance[i][j] = distance_between_objectives(solutions[i], solutions[j]);
			distance[j][i] = distance[i][j];
		}
	}
	return distance;
}
double DensityEstimator::distance_to_solution_set_in_objective_space(Solution* solution, std::vector<Solution*>solutions) {
	double distance = std::numeric_limits<double>::max();
	for (int i = 0; i < solutions.size(); i++) {
		double aux = distance_between_objectives(solution, solutions[i]);
		if (aux < distance) {
			distance = aux;
		}
	}
	return distance;
}
double DensityEstimator::distance_to_solution_set_in_solution_space(Solution* solution, std::vector<Solution*>solutions) {
	double distance = std::numeric_limits<double>::max();
	for (int i = 0; i < solutions.size(); i++) {
		double aux = distance_between_solutions(solution, solutions[i]);
		if (aux < distance) {
			distance = aux;
		}
	}
	return distance;
}
double DensityEstimator::distance_between_solutions(Solution* solution1, Solution* solution2) {
	Variable** variables1 = solution1->variables_;
	Variable** variables2 = solution2->variables_;
	double distance = 0.0;
	for (int i = 0; i < solution1->number_of_variables_; i++) {
		double diff = variables1[i]->get_value() - variables2[i]->get_value();
		distance += pow(diff, 2.0);
	}
	return sqrt(distance);
}
double DensityEstimator::distance_between_objectives(Solution* solution1, Solution* solution2) {
	double distance = 0.0;
	for (int i = 0; i < solution1->number_of_objectives_; i++) {
		double diff = solution1->objectives_[i] - solution2->objectives_[i];
		distance += pow(diff, 2.0);
	}
	return sqrt(distance);
}


CrowdingDistance::CrowdingDistance() :DensityEstimator() {
}
void CrowdingDistance::compute_density_estimator(std::vector<Solution*>solutions) {
	int size = (int)solutions.size();
	if (size == 0) {
		return;
	}
	if (size == 1) {
		solutions[0]->crowding_distance_ = std::numeric_limits<double>::max();
		return;
	}
	if (size == 2) {
		solutions[0]->crowding_distance_ = std::numeric_limits<double>::max();
		solutions[1]->crowding_distance_ = std::numeric_limits<double>::max();
		return;
	}
	std::vector<Solution*>front;
	for (int i = 0; i < size; i++) {
		front.push_back(solutions[i]);
	}
	for (int i = 0; i < size; i++) {
		front[i]->crowding_distance_ = 0.0;
	}
	int number_of_objectives = front[0]->number_of_objectives_;
	double objective_max, objective_min, distance;
	for (int i = 0; i < number_of_objectives; i++) {
		SortPopulation* sort_population = new SortPopulation(new ObjectiveComparator(i));
		front = sort_population->execute(front);
		objective_min = front[0]->objectives_[i];
		objective_max = front[front.size() - 1]->objectives_[i];
		front[0]->crowding_distance_ = std::numeric_limits<double>::max();
		front[size - 1]->crowding_distance_ = std::numeric_limits<double>::max();
		for (int j = 1; j < size - 1; j++) {
			distance = front[j + 1]->objectives_[i] - front[j - 1]->objectives_[i];
			if (objective_max - objective_min == 0) {
			}
			else {
				distance = distance / (objective_max - objective_min);
			}
			distance += front[j]->crowding_distance_;
			front[j]->crowding_distance_ = distance;
		}
		delete sort_population;
	}
	front.clear();
}
std::vector<Solution*>CrowdingDistance::sort(std::vector<Solution*>solutions) {
	Comparator* comparator = get_comparator();
	std::vector<Solution*>sorted_population = solutions;
	for (int i = 0; i < sorted_population.size() - 1; i++) {
		for (int j = i + 1; j < sorted_population.size(); j++) {
			if ((comparator->compare(sorted_population[i], sorted_population[j])) == 1) {
				std::swap(sorted_population[i], sorted_population[j]);
			}
		}
	}
	if (comparator != NULL) {
		delete comparator;
		comparator = NULL;
	}
	return sorted_population;
}
Comparator* CrowdingDistance::get_comparator() {
	return new SolutionAttributeComparator("crowding_distance", false);
}


ModifiedCrowdingDistance::ModifiedCrowdingDistance() :DensityEstimator() {
}
void ModifiedCrowdingDistance::compute_density_estimator(std::vector<Solution*>solutions) {
	int size = (int)solutions.size();
	if (size == 0) {
		return;
	}
	if (size == 1) {
		solutions[0]->modified_crowding_distance_ = 1.0;
		return;
	}
	if (size == 2) {
		solutions[0]->modified_crowding_distance_ = 1.0;
		solutions[1]->modified_crowding_distance_ = 1.0;
		return;
	}
	std::vector<Solution*>front;
	for (int i = 0; i < size; i++) {
		front.push_back(solutions[i]);
	}
	for (int i = 0; i < size; i++) {
		front[i]->modified_crowding_distance_ = 0.0;
	}
	int number_of_objectives = front[0]->number_of_objectives_;
	double objective_max, objective_min, distance;
	for (int i = 0; i < number_of_objectives; i++) {
		SortPopulation* sort_population = new SortPopulation(new ObjectiveComparator(i));
		front = sort_population->execute(front);
		objective_min = front[0]->objectives_[i];
		objective_max = front[front.size() - 1]->objectives_[i];
		front[0]->modified_crowding_distance_ = 1.0;
		front[size - 1]->modified_crowding_distance_ = 1.0;
		for (int j = 1; j < size - 1; j++) {
			distance = front[j + 1]->objectives_[i] - front[j - 1]->objectives_[i];
			if (objective_max - objective_min == 0) {
			}
			else {
				distance = distance / (objective_max - objective_min);
			}
			distance += front[j]->modified_crowding_distance_;
			front[j]->modified_crowding_distance_ = distance;
		}
		delete sort_population;
	}
	/*
	for (int i = 0; i < size; i++) {
		front[i]->modified_crowding_distance_ = front[i]->modified_crowding_distance_ / (front[i]->survive_time_ + 1.0);
	}
	*/
	for (int i = 0; i < size; i++) {
		front[i]->modified_crowding_distance_ = front[i]->modified_crowding_distance_ * pow(0.5, front[i]->survive_time_);
	}
	front.clear();
}
std::vector<Solution*>ModifiedCrowdingDistance::sort(std::vector<Solution*>solutions) {
	Comparator* comparator = get_comparator();
	std::vector<Solution*>sorted_population = solutions;
	for (int i = 0; i < sorted_population.size() - 1; i++) {
		for (int j = i + 1; j < sorted_population.size(); j++) {
			if ((comparator->compare(sorted_population[i], sorted_population[j])) == 1) {
				std::swap(sorted_population[i], sorted_population[j]);
			}
		}
	}
	if (comparator != NULL) {
		delete comparator;
		comparator = NULL;
	}
	return sorted_population;
}
Comparator* ModifiedCrowdingDistance::get_comparator() {
	return new SolutionAttributeComparator("modified_crowding_distance", false);
}


FastHyperVolumeContribution::FastHyperVolumeContribution() :DensityEstimator() {
}
void FastHyperVolumeContribution::compute_density_estimator(std::vector<Solution*>solutions) {
	int size = (int)solutions.size();
	if (size == 0) {
		return;
	}
	if (size == 1) {
		solutions[0]->hv_contribution_ = std::numeric_limits<double>::max();
		return;
	}
	std::vector<Solution*>front;
	for (int i = 0; i < size; i++) {
		front.push_back(solutions[i]);
	}
	for (int i = 0; i < size; i++) {
		front[i]->hv_contribution_ = 0.0;
	}
	FastHyperVolume* fast_hyper_volume = new FastHyperVolume();
	fast_hyper_volume->compute_hv_contributions(front);
	delete fast_hyper_volume;
	fast_hyper_volume = NULL;
	front.clear();
}
std::vector<Solution*>FastHyperVolumeContribution::sort(std::vector<Solution*>solutions) {
	Comparator* comparator = get_comparator();
	std::vector<Solution*>sorted_population = solutions;
	for (int i = 0; i < sorted_population.size() - 1; i++) {
		for (int j = i + 1; j < sorted_population.size(); j++) {
			if ((comparator->compare(sorted_population[i], sorted_population[j])) == 1) {
				std::swap(sorted_population[i], sorted_population[j]);
			}
		}
	}
	if (comparator != NULL) {
		delete comparator;
		comparator = NULL;
	}
	return sorted_population;
}
Comparator* FastHyperVolumeContribution::get_comparator() {
	return new SolutionAttributeComparator("hv_contribution", false);
}


HyperVolumeContribution::HyperVolumeContribution(double offset) :DensityEstimator() {
	offset_ = offset;
}
std::vector<double>HyperVolumeContribution::hv_contributions(std::vector<std::vector<double>>front, int number_of_objectives) {
	std::vector<std::vector<double>>reference_front_;
	HyperVolume* hyper_volume_ = new HyperVolume(reference_front_);
	std::vector<double>contributions;
	double hv;
	double** front_sub_set;
	std::vector<std::vector<double>>front_copy;
	double** total_front = new double* [front.size()];
	for (int i = 0; i < front.size(); i++) {
		front_copy.push_back(std::vector<double>());
		total_front[i] = new double[front[i].size()];
		for (int j = 0; j < front[i].size(); j++) {
			front_copy[i].push_back(front[i][j]);
			total_front[i][j] = front[i][j];
		}
	}
	double total_volume = hyper_volume_->calculate_hypervolume(total_front, (int)front.size(), number_of_objectives);
	for (int i = 0; i < front.size(); i++) {
		std::vector<double>evaluated_point;
		for (int j = 0; j < front_copy[i].size(); j++) {
			evaluated_point.push_back(front_copy[i][j]);
		}
		front_copy.erase(front_copy.begin() + i);
		/*
		Makes a copy in pointer of pointer format
		*/
		front_sub_set = new double* [front_copy.size()];
		for (int f = 0; f < front_copy.size(); f++) {
			front_sub_set[f] = new double[front_copy[f].size()];
			for (int c = 0; c < front_copy[f].size(); c++) {
				front_sub_set[f][c] = front_copy[f][c];
			}
		}
		// Step4. The hypervolume
		hv = hyper_volume_->calculate_hypervolume(front_sub_set, (int)front_copy.size(), number_of_objectives);
		contributions.push_back(total_volume - hv);
		// put point back position i
		front_copy.insert(front_copy.begin() + i, evaluated_point);
		for (int y = 0; y < front_copy.size() - 1; y++) {
			delete[] front_sub_set[y];
		}
		delete[] front_sub_set;
	}
	for (int y = 0; y < front.size(); y++) {
		delete[] total_front[y];
	}
	delete[] total_front;
	delete hyper_volume_;
	hyper_volume_ = NULL;
	return contributions;
}
void HyperVolumeContribution::compute_density_estimator(std::vector<Solution*>solutions, std::vector<double>maximum_values, std::vector<double>minimum_values) {
	int size = (int)solutions.size();
	if (size == 0) {
		return;
	}
	if (size == 1) {
		solutions[0]->hv_contribution_ = std::numeric_limits<double>::max();
		return;
	}
	std::vector<Solution*>front;
	for (int i = 0; i < size; i++) {
		front.push_back(solutions[i]);
	}
	for (int i = 0; i < size; i++) {
		front[i]->hv_contribution_ = 0.0;
	}
	QualityIndicator* quality_indicator_ = new QualityIndicator();
	int number_of_objectives = (int)maximum_values.size();
	std::vector<std::vector<double>>front_values = write_objectives_to_matrix(front);
	// Step 1. Obtain the maximum and minimum values of the Pareto front
	// Step 2. Get the normalized front
	std::vector<std::vector<double>>normalized_front = quality_indicator_->get_normalized_front(front_values, maximum_values, minimum_values);
	// compute offsets for reference point in normalized space
	std::vector<double>offsets;
	for (int i = 0; i < maximum_values.size(); i++) {
		offsets.push_back(offset_ / (maximum_values[i] - minimum_values[i]));
	}
	// Step 3. Inverse the pareto front. This is needed because the original
	// metric by Zitzler is for maximization problems
	std::vector<std::vector<double>>inverted_front = quality_indicator_->get_inverted_front(normalized_front);
	// shift away from origin, so that boundary points also get a contribution > 0
	for (int i = 0; i < inverted_front.size(); i++) {
		for (int j = 0; j < inverted_front[i].size(); j++) {
			inverted_front[i][j] = inverted_front[i][j] + offsets[j];
		}
	}
	std::vector<double>contributions = hv_contributions(inverted_front, number_of_objectives);
	for (int i = 0; i < contributions.size(); i++) {
		front[i]->hv_contribution_ = contributions[i];
	}
	delete quality_indicator_;
	quality_indicator_ = NULL;
}
std::vector<Solution*>HyperVolumeContribution::sort(std::vector<Solution*>solutions) {
	Comparator* comparator = get_comparator();
	std::vector<Solution*>sorted_population = solutions;
	for (int i = 0; i < sorted_population.size() - 1; i++) {
		for (int j = i + 1; j < sorted_population.size(); j++) {
			if ((comparator->compare(sorted_population[i], sorted_population[j])) == 1) {
				std::swap(sorted_population[i], sorted_population[j]);
			}
		}
	}
	if (comparator != NULL) {
		delete comparator;
		comparator = NULL;
	}
	return sorted_population;
}
Comparator* HyperVolumeContribution::get_comparator() {
	return new SolutionAttributeComparator("hv_contribution", false);
}