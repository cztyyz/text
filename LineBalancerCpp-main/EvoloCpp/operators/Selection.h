#ifndef __RandomSolutionSelection__
#define __RandomSolutionSelection__
#include "PseudoRandom.h"
#include "Operator.h"
class RandomSolutionSelection : public Selection {
public:
	RandomSolutionSelection();
	~RandomSolutionSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __NaryRandomSolutionSelection__
#define __NaryRandomSolutionSelection__
#include "PseudoRandom.h"
#include "Operator.h"
class NaryRandomSolutionSelection : public Selection {
private:
	int number_of_returned_solutions_;
public:
	NaryRandomSolutionSelection(int number_of_returned_solutions);
	~NaryRandomSolutionSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __BestSolutionSelection__
#define __BestSolutionSelection__
#include "Operator.h"
#include "Comparator.h"
class BestSolutionSelection : public Selection {
public:
	BestSolutionSelection(Comparator* comparator);
	~BestSolutionSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	int return_index(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __WorstSolutionSelection__
#define __WorstSolutionSelection__
#include "Operator.h"
#include "Comparator.h"
class WorstSolutionSelection : public Selection {
public:
	WorstSolutionSelection(Comparator* comparator);
	~WorstSolutionSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	int return_index(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __RouletteWheelSelection__
#define __RouletteWheelSelection__
#include "PseudoRandom.h"
#include "Operator.h"
class RouletteWheelSelection : public Selection {
private:
	static const double __EPS;
	int objective_index_;
public:
	RouletteWheelSelection(int objective_index_ = 0);
	~RouletteWheelSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	int return_index(std::vector<Solution*>front);
	int return_index_from_scores(int size, double* score_list);
	int return_index_from_scores(std::vector<double>score_list);
	int return_element_from_probabilities(std::vector<double>probability, std::vector<int>element_set);
	std::string get_name();
};
#endif


#ifndef __BinaryTournamentSelection__
#define __BinaryTournamentSelection__
#include "PseudoRandom.h"
#include "Operator.h"
#include "Comparator.h"
class BinaryTournamentSelection : public Selection {
public:
	BinaryTournamentSelection(Comparator* comparator);
	~BinaryTournamentSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	int return_index(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __BinaryTournament2Selection__
#define __BinaryTournament2Selection__
#include "Operator.h"
#include "Comparator.h"
class BinaryTournament2Selection : public Selection {
private:
	std::vector<Comparator*>comparator_list_;
public:
	BinaryTournament2Selection(std::vector<Comparator*>comparator_list);
	~BinaryTournament2Selection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	int return_index(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __KwayTournamentSelection__
#define __KwayTournamentSelection__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class KwayTournamentSelection : public Selection {
private:
	double percentage_;
	int number_of_returned_solutions_;
public:
	KwayTournamentSelection(Comparator* comparator, double percentage = 0.2, int number_of_returned_solutions = 2);
	~KwayTournamentSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __DifferentialEvolutionSelection__
#define __DifferentialEvolutionSelection__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class DifferentialEvolutionSelection : public Selection {
private:
	int index_to_exclude_;
public:
	DifferentialEvolutionSelection();
	~DifferentialEvolutionSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __RankingAndCrowdingDistanceSelection__
#define __RankingAndCrowdingDistanceSelection__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
#include "SortPopulation.h"
#include "Ranking.h"
#include "DensityEstimator.h"
class RankingAndCrowdingDistanceSelection : public Selection {
private:
	int max_population_size_;
	Comparator* dominance_comparator_;
	Ranking* ranking_;
	DensityEstimator* density_estimator_;
public:
	RankingAndCrowdingDistanceSelection(int max_population_size,
		Comparator* dominance_comparator = new DominanceWithConstraintsComparator()
	);
	~RankingAndCrowdingDistanceSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif


#ifndef __RankingAndDensityEstimatorSelection__
#define __RankingAndDensityEstimatorSelection__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
#include "SortPopulation.h"
#include "Ranking.h"
#include "DensityEstimator.h"
class RankingAndDensityEstimatorSelection : public Selection {
private:
	int max_population_size_;
	Ranking* ranking_;
	DensityEstimator* density_estimator_;
public:
	RankingAndDensityEstimatorSelection(int max_population_size, Ranking* ranking = new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), DensityEstimator* density_estimator = new CrowdingDistance());
	~RankingAndDensityEstimatorSelection();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif