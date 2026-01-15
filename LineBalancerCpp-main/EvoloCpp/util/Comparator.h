#ifndef __Comparator__
#define __Comparator__
#include "Solution.h"
class Comparator {
public:
	Comparator();
	virtual ~Comparator();
	virtual int compare(Solution* solution1, Solution* solution2);
	virtual Comparator* __copy__();
};
#endif


#ifndef __MultiComparator__
#define __MultiComparator__
#include "Solution.h"
class MultiComparator : public Comparator {
private:
	std::vector<Comparator*>comparator_list_;
public:
	MultiComparator(std::vector<Comparator*>comparator_list);
	~MultiComparator();
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __OverallConstraintViolationComparator__
#define __OverallConstraintViolationComparator__
#include "Solution.h"
class OverallConstraintViolationComparator : public Comparator {
public:
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __ObjectiveComparator__
#define __ObjectiveComparator__
#include "Solution.h"
class ObjectiveComparator : public Comparator {
private:
	int objective_index_;
	bool ascending_order_;
public:
	ObjectiveComparator(int objective_index, bool descending_order = false);
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __EpsilonObjectiveComparator__
#define __EpsilonObjectiveComparator__
#include "Solution.h"
class EpsilonObjectiveComparator : public Comparator {
private:
	int objective_index_;
	double __EPS_;
public:
	EpsilonObjectiveComparator(int objective_index, double __EPS);
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __EqualSolutionsComparator__
#define __EqualSolutionsComparator__
#include "Solution.h"
class EqualSolutionsComparator : public Comparator {
public:
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __EpsilonEqualSolutionComparator__
#define __EpsilonEqualSolutionComparator__
#include "Solution.h"
class EpsilonEqualSolutionComparator : public Comparator {
private:
	static double __EPS;
public:
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __IdenticalSolutionsComparator__
#define __IdenticalSolutionsComparator__
#include "Solution.h"
class IdenticalSolutionsComparator : public Comparator {
public:
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __SolutionAttributeComparator__
#define __SolutionAttributeComparator__
#include <string>
#include "Solution.h"
class SolutionAttributeComparator : public Comparator {
private:
	std::string key_;
	bool lowest_is_best_;
public:
	SolutionAttributeComparator(std::string key, bool lowest_is_best = true);
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __RankingAndCrowdingDistanceComparator__
#define __RankingAndCrowdingDistanceComparator__
#include "Solution.h"
class RankingAndCrowdingDistanceComparator : public Comparator {
public:
	RankingAndCrowdingDistanceComparator();
	~RankingAndCrowdingDistanceComparator();
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __RankingAndKNNDistanceComparator__
#define __RankingAndKNNDistanceComparator__
#include "Solution.h"
class RankingAndKNNDistanceComparator : public Comparator {
public:
	RankingAndKNNDistanceComparator();
	~RankingAndKNNDistanceComparator();
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __DominanceComparator__
#define __DominanceComparator__
#include <vector>
#include "Solution.h"
class DominanceComparator : public Comparator {
public:
	int compare(Solution* solution1, Solution* solution2);
	int __dominance_test(Solution* solution1, Solution* solution2);
	int dominance_test(std::vector<double>vector1, std::vector<double>vector2);
	int dominance_test(double* objectives1, double* objectives2, int number_of_objectives);
	Comparator* __copy__();
};
#endif


#ifndef __DominanceWithConstraintsComparator__
#define __DominanceWithConstraintsComparator__
#include <vector>
#include "Solution.h"
class DominanceWithConstraintsComparator : public Comparator {
public:
	Comparator* constraint_comparator_;
	DominanceComparator* dominance_comparator_;
	DominanceWithConstraintsComparator(Comparator* constraint_comparator = new OverallConstraintViolationComparator());
	~DominanceWithConstraintsComparator();
	int compare(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __EpsilonDominanceComparator__
#define __EpsilonDominanceComparator__
#include <math.h>
#include "Solution.h"
class EpsilonDominanceComparator : public Comparator {
private:
	double __EPS_;
public:
	Comparator* constraint_comparator_;
	EpsilonDominanceComparator(double __EPS,
		Comparator* constraint_comparator = new OverallConstraintViolationComparator());
	~EpsilonDominanceComparator();
	int compare(Solution* solution1, Solution* solution2);
	int __dominance_test(Solution* solution1, Solution* solution2);
	Comparator* __copy__();
};
#endif


#ifndef __GDominanceComparator__
#define __GDominanceComparator__
#include <math.h>
#include "Solution.h"
class GDominanceComparator : public DominanceComparator {
private:
	std::vector<double>reference_point_;
public:
	GDominanceComparator(std::vector<double>reference_point);
	~GDominanceComparator();
	int compare(Solution* solution1, Solution* solution2);
	int __flag(Solution* solution);
	Comparator* __copy__();
};
#endif