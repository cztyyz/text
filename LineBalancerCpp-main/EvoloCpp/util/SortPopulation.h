#ifndef __SortPopulation__
#define __SortPopulation__
#include "PointerOperator.h"
#include "Solution.h"
#include "Comparator.h"
class SortPopulation {
public:
	Comparator* comparator_;
	SortPopulation();
	SortPopulation(Comparator* comparator);
	~SortPopulation();
	std::vector<Solution*>execute(std::vector<Solution*>front);
	std::string get_name();
};
#endif