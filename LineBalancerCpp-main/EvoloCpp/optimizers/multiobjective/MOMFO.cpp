#include "MOMFO.h"
#define _USE_MATH_DEFINES
#include <math.h>

MOMFO::MOMFO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : MFOBase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Multi-objective moth-flame optimization";
	dominance_comparator_ = new DominanceWithConstraintsComparator();

	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new MultiComparator({ new SolutionAttributeComparator("dominance_ranking", true) ,
		new SolutionAttributeComparator("crowding_distance", false) });
	if (sort_population_ != NULL) {
		delete sort_population_;
		sort_population_ = NULL;
	}
	sort_population_ = new SortPopulation(comparator_->__copy__());
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOMFO::~MOMFO() {
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
void MOMFO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	for (int j = 0; j < population_size_; j++) {
		local_best_solutions_.push_back(solutions_[j]->__copy__());
	}
	local_best_solutions_ = RankingAndDensityEstimatorSelection(population_size_).execute(local_best_solutions_);
	local_best_solutions_ = sort_population_->execute(local_best_solutions_);
}
std::vector<Solution*>MOMFO::reproduction(std::vector<Solution*>population) {
	local_best_solutions_ = sort_population_->execute(local_best_solutions_);
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	int num_flame = (int)round(population_size_ - (iterations_ + 1) * ((double)(population_size_ - 1) / (double)max_iterations_));
	double a = -1.0 + (double)(iterations_ + 1) * (-1.0 / (double)max_iterations_);
	double b = 1.0;
	for (int j = 0; j < population_size_; j++) {
		if (j <= num_flame) {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double distance_to_flame = fabs(local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i));
				double t = (a - 1.0) * random_->rand_double(0.0, 1.0) + 1.0;
				offsprings[j]->set_value(i, distance_to_flame * exp(b * t) * cos(t * 2.0 * M_PI) + local_best_solutions_[j]->get_value(i));
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double distance_to_flame = fabs(local_best_solutions_[num_flame]->get_value(i) - offsprings[j]->get_value(i));
				double t = (a - 1.0) * random_->rand_double(0.0, 1.0) + 1.0;
				offsprings[j]->set_value(i, distance_to_flame * exp(b * t) * cos(t * 2.0 * M_PI) + local_best_solutions_[num_flame]->get_value(i));
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>MOMFO::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void MOMFO::after_initialization() {
	// Optional: Implementation if needed
}
void MOMFO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOMFO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
