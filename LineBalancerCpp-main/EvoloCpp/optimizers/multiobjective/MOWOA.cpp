#include "MOWOA.h"
#define _USE_MATH_DEFINES
#include <math.h>

MOWOA::MOWOA(Problem* problem, int population_size, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : WOABase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Multi-objective whale optimization algorithm";
	leaders_archive_ = leaders_archive;
	dominance_comparator_ = new DominanceWithConstraintsComparator();

	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new MultiComparator({ new SolutionAttributeComparator("dominance_ranking", true) ,
		new SolutionAttributeComparator("crowding_distance", false) });
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOWOA::~MOWOA() {
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
void MOWOA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	for (int j = 0; j < solutions_.size(); j++) {
		leaders_archive_->add(solutions_[j]);
	}
	leaders_archive_->compute_density_estimator();
}
std::vector<Solution*>MOWOA::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double alpha = 2.0 - (double)iterations_ * (2.0 / max_iterations_);
	for (int j = 0; j < population_size_; j++) {
		double r1 = random_->rand_double(0.0, 1.0);
		double r2 = random_->rand_double(0.0, 1.0);
		double a = 2.0 * alpha * r1 - alpha; // Eq. (2.3) in the paper
		double c = 2.0 * r2; // Eq. (2.4) in the paper
		double b = 1.0; // parameters in Eq. (2.5)
		double l = -2.0 * random_->rand_double(0.0, 1.0) + 1.0;
		double p = random_->rand_double(0.0, 1.0); // p in Eq. (2.6)
		Solution* g_best = select_global_best();
		for (int i = 0; i < offsprings[j]->size(); i++) {
			if (p < 0.5) {
				if (fabs(a) < 1.0) {
					double d_leader = fabs(c * g_best->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, g_best->get_value(i) - a * d_leader);
				}
				else {
					int idx = random_->rand_int(0, population_size_ - 1);
					double d_idx = fabs(c * solutions_[idx]->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, offsprings[idx]->get_value(i) - a * d_idx);
				}
			}
			else {
				double d_leader2 = fabs(g_best->get_value(i) - offsprings[j]->get_value(i));
				offsprings[j]->set_value(i, d_leader2 * exp(b * l) * cos(l * 2.0 * M_PI) + g_best->get_value(i));
			}
		}
		delete g_best;
		g_best = NULL;
	}
	return offsprings;
}
std::vector<Solution*>MOWOA::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
Solution* MOWOA::select_global_best() {
	Solution* g_best;
	if (leaders_archive_->solution_list_.size() > 2) {
		int idx1 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		int idx2 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		Solution* solution1 = leaders_archive_->solution_list_[idx1];
		Solution* solution2 = leaders_archive_->solution_list_[idx2];
		if (leaders_archive_->comparator_->compare(solution1, solution2) < 1) {
			g_best = solution1->__copy__();
		}
		else {
			g_best = solution2->__copy__();
		}
	}
	else {
		g_best = leaders_archive_->solution_list_[0]->__copy__();
	}
	return g_best;
}
void MOWOA::evolve() {
	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = reproduction(selected_solutions);
	evaluate(offsprings);
	for (int j = 0; j < offsprings.size(); j++) {
		leaders_archive_->add(offsprings[j]);
	}
	leaders_archive_->compute_density_estimator();
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();
}
void MOWOA::after_initialization() {
	// Optional: Implementation if needed
}
void MOWOA::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOWOA::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}

