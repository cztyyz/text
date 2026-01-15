#include "MODE.h"

GDE3::GDE3(Problem* problem, int population_size, Selection* selection, Crossover* crossover, Comparator* dominance_comparator, TerminationCriterion* termination_criterion) : DEBase(problem, population_size, selection, crossover, termination_criterion) {
	algorithm_name_ = "Generalized differential evolution";
	dominance_comparator_ = dominance_comparator;
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
GDE3::~GDE3() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
std::vector<Solution*>GDE3::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void GDE3::after_initialization() {
	// Optional: Implementation if needed
}
void GDE3::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>GDE3::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
