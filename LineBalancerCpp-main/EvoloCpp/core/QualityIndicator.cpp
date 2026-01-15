#include "QualityIndicator.h"
#include "InputOutput.h"

// This method returns the distance (taken the euclidean distance) between two points
double QualityIndicator::get_distance(std::vector<double>point1, std::vector<double>point2) {
	double distance = 0.0;
	for (int i = 0; i < point1.size(); i++) {
		distance += pow(point1[i] - point2[i], 2.0);
	}
	return sqrt(distance);
}
// Gets the maximum values for each objectives in a given pareto front
std::vector<double>QualityIndicator::get_maximum_values(std::vector<std::vector<double>>front, int number_of_variables) {
	std::vector<double>maximum_value;
	for (int i = 0; i < number_of_variables; i++) {
		maximum_value.push_back(-std::numeric_limits<double>::max());
	}
	for (int i = 0; i < front.size(); i++) {
		for (int j = 0; j < front[i].size(); j++) {
			if (front[i][j] > maximum_value[j]) {
				maximum_value[j] = front[i][j];
			}
		}
	}
	return maximum_value;
}
// Gets the minimum values for each objectives in a given pareto front
std::vector<double>QualityIndicator::get_minimum_values(std::vector<std::vector<double>>front, int number_of_variables) {
	std::vector<double>minimum_value;
	for (int i = 0; i < number_of_variables; i++) {
		minimum_value.push_back(std::numeric_limits<double>::max());
	}
	for (int i = 0; i < front.size(); i++) {
		for (int j = 0; j < front[i].size(); j++) {
			if (front[i][j] < minimum_value[j]) {
				minimum_value[j] = front[i][j];
			}
		}
	}
	return minimum_value;
}
// Gets the distance between a point and the nearest one in a given front
double QualityIndicator::get_distance_to_closed_point(std::vector<double>point, std::vector<std::vector<double>>front) {
	double min_distance = get_distance(point, front[0]);
	for (int i = 1; i < front.size(); i++) {
		double aux = get_distance(point, front[i]);
		if (aux < min_distance) {
			min_distance = aux;
		}
	}
	return min_distance;
}
// Gets the distance between a pointand the nearest one in a given front, and this distance is greater than 0.0
double QualityIndicator::get_distance_to_nearest_point(std::vector<double>point, std::vector<std::vector<double>>front) {
	double min_distance = std::numeric_limits<double>::max();
	for (int i = 0; i < front.size(); i++) {
		double aux = get_distance(point, front[i]);
		if ((aux < min_distance) && (aux > 0.0)) {
			min_distance = aux;
		}
	}
	return min_distance;
}
// This method returns the normalized pareto front
std::vector<std::vector<double>>QualityIndicator::get_normalized_front(std::vector<std::vector<double>>front, std::vector<double>maximum_value, std::vector<double>minimum_value) {
	std::vector<std::vector<double>>normalized_front;
	for (int i = 0; i < front.size(); i++) {
		std::vector<double>list;
		for (int j = 0; j < front[i].size(); j++) {
			list.push_back((front[i][j] - minimum_value[j]) / (maximum_value[j] - minimum_value[j]));
		}
		normalized_front.push_back(list);
		list.clear();
	}
	return normalized_front;
}
// This method receives a normalized pareto front and return the inverted one.
std::vector<std::vector<double>>QualityIndicator::get_inverted_front(std::vector<std::vector<double>>front) {
	std::vector<std::vector<double>>inverted_front;
	for (int i = 0; i < front.size(); i++) {
		std::vector<double>list;
		for (int j = 0; j < front[i].size(); j++) {
			if (front[i][j] <= 1.0 && front[i][j] >= 0.0) {
				list.push_back(1.0 - front[i][j]);
			}
			else if (front[i][j] > 1.0) {
				list.push_back(0.0);
			}
			else if (front[i][j] < 0.0) {
				list.push_back(1.0);
			}
		}
		inverted_front.push_back(list);
	}
	return inverted_front;
}


FitnessValue::FitnessValue() {
}
FitnessValue::~FitnessValue() {
}
void FitnessValue::output(std::vector<std::vector<double>>front, std::string file) {
	std::fstream out(file.c_str(), std::ios::out | std::ios::app);
	for (int i = 0; i < front.size(); i++) {
		for (int j = 0; j < front[i].size(); j++) {
			if (j != 0) {
				out << " ";
			}
			out << front[i][j];
		}
		out << std::endl;
	}
	out.close();
}
double* FitnessValue::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)front[0].size();
	int number_of_points = (int)front.size();
	double* objective_average = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		objective_average[i] = 0.0;
	}
	for (int i = 0; i < number_of_objectives_; i++) {
		for (int j = 0; j < number_of_points; j++) {
			objective_average[i] += front[j][i] / number_of_points;
		}
	}
	return objective_average;
}


const double GenerationalDistance::pow_ = 2.0;
GenerationalDistance::GenerationalDistance(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
}
GenerationalDistance::~GenerationalDistance() {
}
double GenerationalDistance::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)front[0].size();
	std::vector<double>maximum_value;
	std::vector<double>minimum_value;
	std::vector<std::vector<double>>normalized_front;
	std::vector<std::vector<double>>normalized_reference_front;
	// Step 1. Obtain the maximum and minimum values of the Pareto front
	maximum_value = get_maximum_values(reference_front_, number_of_objectives_);
	minimum_value = get_minimum_values(reference_front_, number_of_objectives_);
	// Step 2. Get the normalized front and true Pareto fronts
	normalized_front = get_normalized_front(front, maximum_value, minimum_value);
	normalized_reference_front = get_normalized_front(reference_front_, maximum_value, minimum_value);
	// Step 3. Sum the distances between each point of the front and the nearest point in the true Pareto front
	double sum = 0.0;
	for (int i = 0; i < front.size(); i++) {
		sum += pow(get_distance_to_closed_point(normalized_front[i], normalized_reference_front), pow_);
	}
	// Step 4. Obtain the sqrt of the sum
	sum = pow(sum, 1.0 / pow_);
	// Step 5. Divide the sum by the maximum number of points of the front
	double generational_distance = sum / normalized_front.size();
	return generational_distance;
}
std::string GenerationalDistance::get_short_name() {
	return "GD";
}
std::string GenerationalDistance::get_name() {
	return "Generational Distance";
}


const double InvertedGenerationalDistance::pow_ = 2.0;
InvertedGenerationalDistance::InvertedGenerationalDistance(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
}
InvertedGenerationalDistance::~InvertedGenerationalDistance() {
}
double InvertedGenerationalDistance::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)front[0].size();
	std::vector<double>maximum_value;
	std::vector<double>minimum_value;
	std::vector<std::vector<double>>normalized_front;
	std::vector<std::vector<double>>normalized_reference_front;
	// Step 1. Obtain the maximum and minimum values of the Pareto front
	maximum_value = get_maximum_values(reference_front_, number_of_objectives_);
	minimum_value = get_minimum_values(reference_front_, number_of_objectives_);
	// Step 2. Get the normalized front and true Pareto fronts
	normalized_front = get_normalized_front(front, maximum_value, minimum_value);
	normalized_reference_front = get_normalized_front(reference_front_, maximum_value, minimum_value);
	// Step 3. Sum the distances between each point of the true Pareto front and
	// the nearest point in the true Pareto front
	double sum = 0.0;
	for (int i = 0; i < normalized_reference_front.size(); i++)
		sum += pow(get_distance_to_closed_point(normalized_reference_front[i], normalized_front), pow_);
	// Step 4. Obtain the sqrt of the sum
	sum = pow(sum, 1.0 / pow_);
	// Step 5. Divide the sum by the maximum number of points of the front
	double inverted_generational_distance = sum / normalized_reference_front.size();
	return inverted_generational_distance;
}
std::string InvertedGenerationalDistance::get_short_name() {
	return "IGD";
}
std::string InvertedGenerationalDistance::get_name() {
	return "Inverted Generational Distance";
}


EpsilonIndicator::EpsilonIndicator(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
}
EpsilonIndicator::~EpsilonIndicator() {
}
double EpsilonIndicator::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)reference_front_[0].size();
	double eps, eps_j = 0.0, eps_k = 0.0, eps_temp;
	method_ = 0;
	objective_direction_ = new int[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		objective_direction_[i] = 0;
	}
	if (method_ == 0) {
		eps = -std::numeric_limits<double>::max();
	}
	else {
		eps = 0;
	}
	for (int i = 0; i < reference_front_.size(); i++) {
		for (int j = 0; j < front.size(); j++) {
			for (int k = 0; k < number_of_objectives_; k++) {
				switch (method_) {
				case 0:
					if (objective_direction_[k] == 0) {
						eps_temp = front[j][k] - reference_front_[i][k];
					}
					else {
						eps_temp = reference_front_[i][k] - front[j][k];
					}
					break;
				default:
					if ((reference_front_[i][k] < 0 && front[j][k] > 0) || (reference_front_[i][k] > 0 && front[j][k] < 0) || (reference_front_[i][k] == 0 || front[j][k] == 0)) {
						std::cout << "error in data file" << std::endl;
						exit(-1);
					}
					if (objective_direction_[k] == 0) {
						eps_temp = front[j][k] / reference_front_[i][k];
					}
					else {
						eps_temp = reference_front_[i][k] / front[j][k];
					}
					break;
				}
				if (k == 0) {
					eps_k = eps_temp;
				}
				else if (eps_k < eps_temp) {
					eps_k = eps_temp;
				}
			}
			if (j == 0) {
				eps_j = eps_k;
			}
			else if (eps_j > eps_k) {
				eps_j = eps_k;
			}
		}
		if (i == 0) {
			eps = eps_j;
		}
		else if (eps < eps_j) {
			eps = eps_j;
		}
	}
	delete[] objective_direction_;
	return eps;
}
std::string EpsilonIndicator::get_short_name() {
	return "EP";
}
std::string EpsilonIndicator::get_name() {
	return "Additive Epsilon";
}


SpreadIndicator::SpreadIndicator(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
}
SpreadIndicator::~SpreadIndicator() {
}
bool SpreadIndicator::compare(std::vector<double>point1, std::vector<double>point2) {
	int index = 0;
	while ((index < point1.size()) && (index < point2.size()) && point1[index] == point2[index]) {
		index += 1;
	}
	if ((index >= point1.size()) || (index >= point2.size())) {
		return false;
	}
	else if (point1[index] < point2[index]) {
		return true;
	}
	else if (point1[index] > point2[index]) {
		return false;
	}
	return false;
}
double SpreadIndicator::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)front[0].size();
	std::vector<double>maximum_value;
	std::vector<double>minimum_value;
	std::vector<std::vector<double>>normalized_front;
	std::vector<std::vector<double>>normalized_reference_front;
	// Step 1. Obtain the maximum and minimum values of the Pareto front
	maximum_value = get_maximum_values(reference_front_, number_of_objectives_);
	minimum_value = get_minimum_values(reference_front_, number_of_objectives_);
	// Step 2. Get the normalized front and true Pareto fronts
	normalized_front = get_normalized_front(front, maximum_value, minimum_value);
	normalized_reference_front = get_normalized_front(reference_front_, maximum_value, minimum_value);
	// Step 3. Sort normalized_front and normalized_reference_front;
	sort(normalized_front.begin(), normalized_front.end(), SpreadIndicator::compare);
	sort(normalized_reference_front.begin(), normalized_reference_front.end(), SpreadIndicator::compare);
	int number_of_points = (int)normalized_front.size();
	// Step 4. Compute df and dl 
	double df = get_distance(normalized_front[0], normalized_reference_front[0]);
	double dl = get_distance(normalized_front[normalized_front.size() - 1], normalized_reference_front[normalized_reference_front.size() - 1]);
	double mean = 0.0;
	double diversity_sum = df + dl;
	// Step 5. Calculate the mean of distances between points i and (i - 1)
	for (int i = 0; i < (normalized_front.size() - 1); i++) {
		mean += get_distance(normalized_front[i], normalized_front[i + 1]);
	}
	mean = mean / (double)(number_of_points - 1);
	// Step 6. If there are more than a single point, continue computing the metric. 
	if (number_of_points > 1) {
		for (int i = 0; i < (number_of_points - 1); i++) {
			diversity_sum += fabs(get_distance(normalized_front[i], normalized_front[i + 1]) - mean);
		}
		return diversity_sum / (df + dl + (number_of_points - 1) * mean);
	}
	else {
		return 1.0;
	}
}
std::string SpreadIndicator::get_short_name() {
	return "Spread";
}
std::string SpreadIndicator::get_name() {
	return "Spread quality indicator";
}


FastHyperVolume::FastHyperVolume() {
	reference_point_ = NULL;
	number_of_objectives_ = 0;
}
FastHyperVolume::FastHyperVolume(double offset) {
	reference_point_ = NULL;
	number_of_objectives_ = 0;
	offset_ = offset;
}
FastHyperVolume::~FastHyperVolume() {
}
double FastHyperVolume::compute_Hypervolume(std::vector<Solution*>solutions) {
	double hv;
	if (solutions.size() == 0) {
		hv = 0.0;
	}
	else {
		update_reference_point(solutions);
		if (number_of_objectives_ == 2) {
			SortPopulation* sort_population = new SortPopulation(new ObjectiveComparator(number_of_objectives_ - 1, true));
			solutions = sort_population->execute(solutions);
			hv = get_2D_HV(solutions);
		}
		else {
			std::cerr << "Fast HyperVolume only works with two objectives for now." << std::endl;
		}
	}
	return hv;
}
void FastHyperVolume::update_reference_point(std::vector<Solution*>solutions) {
	double* max_objectives = new double[number_of_objectives_];
	for (int i = 0; i < number_of_objectives_; i++) {
		max_objectives[i] = solutions[0]->objectives_[i];
	}
	for (int i = 0; i < solutions.size(); i++) {
		for (int j = 0; j < number_of_objectives_; j++) {
			if (max_objectives[j] < solutions[i]->objectives_[j]) {
				max_objectives[j] = solutions[i]->objectives_[j];
			}
		}
	}
	for (int i = 0; i < reference_point_->number_of_objectives_; i++) {
		reference_point_->objectives_[i] = max_objectives[i] + offset_;
	}
	delete[] max_objectives;
}
double FastHyperVolume::get_2D_HV(std::vector<Solution*>solutions) {
	double hv = 0.0;
	if (solutions.size() > 0) {
		hv = fabs((solutions[0]->objectives_[0] - reference_point_->objectives_[0]) *
			(solutions[0]->objectives_[1] - reference_point_->objectives_[1]));
		for (int i = 1; i < solutions.size(); i++) {
			double tmp =
				fabs((solutions[i]->objectives_[0] - reference_point_->objectives_[0]) *
					(solutions[i]->objectives_[1] - solutions[i - 1]->objectives_[1]));
			hv += tmp;
		}
	}
	return hv;
}
void FastHyperVolume::compute_hv_contributions(std::vector<Solution*>solutions) {
	double* contributions = new double[solutions.size()];
	number_of_objectives_ = solutions[0]->number_of_objectives_;
	reference_point_ = new Solution(number_of_objectives_);

	double solution_set_HV = compute_Hypervolume(solutions);
	for (int i = 0; i < solutions.size(); i++) {
		Solution* currentPoint = solutions[i];
		solutions.erase(solutions.begin() + i);
		if (number_of_objectives_ == 2) {
			contributions[i] = solution_set_HV - get_2D_HV(solutions);
		}
		else {
			std::cerr << "Fast HyperVolume only works with two objectives for now." << std::endl;
		}
		solutions.insert(solutions.begin() + i, currentPoint);
	}
	for (int i = 0; i < solutions.size(); i++) {
		solutions[i]->hv_contribution_ = contributions[i];
	}
	delete[] contributions;
	delete reference_point_;
}


HyperVolume::HyperVolume(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
}
HyperVolume::~HyperVolume() {
}
bool HyperVolume::dominates(double* point1, double* point2, int number_of_objectives) {
	int i;
	bool better_in_any_objective = false;
	for (i = 0; i < number_of_objectives && point1[i] >= point2[i]; i++) {
		if (point1[i] > point2[i]) {
			better_in_any_objective = true;
		}
	}
	return ((i >= number_of_objectives) && better_in_any_objective);
}
void HyperVolume::swap(double** front, int i, int j) {
	double* temp = front[i];
	front[i] = front[j];
	front[j] = temp;
}
/*
* all nondominated points regarding the first 'number_of_objectives' dimensions
* are collected; the points referenced by 'front[0..no_points-1]' are
* considered; 'front' is resorted, such that 'front[0..n-1]' contains
* the nondominated points; n is returned
*/
int HyperVolume::filter_nondominated_set(double** front, int no_points, int number_of_objectives) {
	int i, j;
	int n;
	n = no_points;
	i = 0;
	while (i < n) {
		j = i + 1;
		while (j < n) {
			if (dominates(front[i], front[j], number_of_objectives)) {
				/* remove point 'j'*/
				n -= 1;
				swap(front, j, n);
			}
			else if (dominates(front[j], front[i], number_of_objectives)) {
				/* remove point 'i'; ensure that the point copied to index 'i'
				is considered in the next outer loop (thus, decrement i)*/
				n -= 1;
				swap(front, i, n);
				i -= 1;
				break;
			}
			else {
				j += 1;
			}
		}
		i += 1;
	}
	return n;
}
/*
* calculate next value regarding dimension 'objective_idx'; consider
* points referenced in 'front[0..no_points-1]'
*/
double HyperVolume::surface_unchanged_to(double** front, int no_points, int objective_idx) {
	double min_value, value;
	if (no_points < 1) {
		std::cout << "run-time error" << std::endl;
		exit(-1);
	}
	min_value = front[0][objective_idx];
	for (int i = 1; i < no_points; i++) {
		value = front[i][objective_idx];
		if (value < min_value) {
			min_value = value;
		}
	}
	return min_value;
}
/*
* remove all points which have a value <= 'threshold' regarding the
* dimension 'objective_idx'; the points referenced by
* 'front[0..no_points-1]' are considered; 'front' is resorted, such that
* 'front[0..n-1]' contains the remaining points; 'n' is returned
*/
int HyperVolume::reduce_nondominated_set(double** front, int no_points, int objective_idx, double threshold) {
	int n = no_points;
	for (int i = 0; i < n; i++) {
		if (front[i][objective_idx] <= threshold) {
			n -= 1;
			swap(front, i, n);
		}
	}
	return n;
}
double HyperVolume::calculate_hypervolume(double** front, int no_points, int number_of_objectives) {
	int n = no_points;
	double volume = 0, distance = 0;
	while (n > 0) {
		int no_nondominated_points;
		double temp_volume, temp_distance;
		no_nondominated_points = filter_nondominated_set(front, n, number_of_objectives - 1);
		temp_volume = 0;
		if (number_of_objectives < 3) {
			if (no_nondominated_points < 1) {
				std::cout << "run-time error" << std::endl;
				exit(-1);
			}
			temp_volume = front[0][0];
		}
		else {
			temp_volume = calculate_hypervolume(front, no_nondominated_points, number_of_objectives - 1);
		}
		temp_distance = surface_unchanged_to(front, n, number_of_objectives - 1);
		volume += temp_volume * (temp_distance - distance);
		distance = temp_distance;
		n = reduce_nondominated_set(front, n, number_of_objectives - 1, distance);
	}
	return volume;
}
/*
* Returns the hypervolume value of the front. This method call to the
* calculate hipervolume one
* @param front The pareto front
* @param reference_front The true pareto front
* @param number_of_objectives Number of objectives of the pareto front
*/
double HyperVolume::compute(std::vector<std::vector<double>>front) {
	number_of_objectives_ = (int)front[0].size();
	std::vector<double>maximum_values;
	std::vector<double>minimum_values;
	std::vector<std::vector<double>>normalized_front;
	std::vector<std::vector<double>>inverted_front;
	// Step 1. Obtain the maximum and minimum values of the Pareto front
	maximum_values = get_maximum_values(reference_front_, number_of_objectives_);
	minimum_values = get_minimum_values(reference_front_, number_of_objectives_);
	// Step 2. Get the normalized front
	normalized_front = get_normalized_front(front, maximum_values, minimum_values);
	// Step 3. Inverse the pareto front. This is needed because of the original
	// metric by Zitzler is for maximization problems
	inverted_front = get_inverted_front(normalized_front);
	/*Makes a copy of inverted_front in pointer of pointer format*/
	double** inverted_front2 = new double* [inverted_front.size()];
	for (int i = 0; i < inverted_front.size(); i++) {
		inverted_front2[i] = new double[inverted_front[i].size()];
		for (int j = 0; j < inverted_front[i].size(); j++) {
			inverted_front2[i][j] = inverted_front[i][j];
		}
	}
	// Step4. The hypervolume (control is passed to java version of Zitzler code)
	double result = calculate_hypervolume(inverted_front2, (int)inverted_front.size(), number_of_objectives_);
	for (int y = 0; y < inverted_front.size(); y++) {
		delete[] inverted_front2[y];
	}
	delete[] inverted_front2;
	return result;
}


const double NormalizedHyperVolume::__EPS = 1.0e-14;
NormalizedHyperVolume::NormalizedHyperVolume(std::vector<std::vector<double>>reference_front) {
	reference_front_ = reference_front;
	_hv = new HyperVolume(reference_front = reference_front);
	_reference_hypervolume = _hv->compute(reference_front) + __EPS;
}
NormalizedHyperVolume::~NormalizedHyperVolume() {
	delete _hv;
}
double NormalizedHyperVolume::compute(std::vector<std::vector<double>>front) {
	double hv = _hv->compute(front);
	return 1 - (hv / _reference_hypervolume);
}
std::string NormalizedHyperVolume::get_short_name() {
	return "NHV";
}
std::string NormalizedHyperVolume::get_name() {
	return "Normalized Hypervolume";
}


IndicatorFactory::IndicatorFactory(std::string pareto_front_file) {
	reference_front_solutions_ = read_non_dominated_solution_set(pareto_front_file);
}
IndicatorFactory::~IndicatorFactory() {
}
double IndicatorFactory::get_IGD(std::vector<Solution*>solutions) {
	InvertedGenerationalDistance* indicator = new InvertedGenerationalDistance(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
double IndicatorFactory::get_GD(std::vector<Solution*>solutions) {
	GenerationalDistance* indicator = new GenerationalDistance(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
double IndicatorFactory::get_Spread(std::vector<Solution*>solutions) {
	SpreadIndicator* indicator = new SpreadIndicator(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
double IndicatorFactory::get_Epsilon(std::vector<Solution*>solutions) {
	EpsilonIndicator* indicator = new EpsilonIndicator(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
double IndicatorFactory::get_HV(std::vector<Solution*>solutions) {
	HyperVolume* indicator = new HyperVolume(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
double IndicatorFactory::get_NHV(std::vector<Solution*>solutions) {
	NormalizedHyperVolume* indicator = new NormalizedHyperVolume(write_objectives_to_matrix(reference_front_solutions_));
	double result = indicator->compute(write_objectives_to_matrix(solutions));
	delete indicator;
	return result;
}
