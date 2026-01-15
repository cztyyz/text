#ifndef __Ranking__
#define __Ranking__
#include <vector>
#include "Solution.h"
#include "Comparator.h"
class Ranking {
public:
	int number_of_comparisons_;
	std::vector<std::vector<Solution*>>ranked_sub_lists_;
	Comparator* comparator_;
public:
	Ranking(Comparator* comparator = new DominanceWithConstraintsComparator());
	~Ranking();
	virtual void compute_ranking(std::vector<Solution*>solutions) = 0;
	virtual std::vector<Solution*>get_nondominated();
	virtual std::vector<Solution*>get_sub_front(int rank);
	virtual int get_number_of_subfronts();
	virtual Comparator* get_comparator() = 0;
};
#endif


#ifndef __FastNonDominatedRanking__
#define __FastNonDominatedRanking__
#include <vector>
#include "Solution.h"
#include "Comparator.h"
class FastNonDominatedRanking : public Ranking {
public:
	FastNonDominatedRanking(Comparator* comparator = new DominanceWithConstraintsComparator());
	~FastNonDominatedRanking();
	void compute_ranking(std::vector<Solution*>solutions);
	Comparator* get_comparator();
};
#endif