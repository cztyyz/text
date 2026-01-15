#ifndef __Restart__
#define __Restart__
#include "Solution.h"
class Restart {
public:
	Restart();
	~Restart();
	virtual std::vector<Solution*>execute(std::vector<Solution*>solution_list) = 0;
	virtual std::string get_name();
};
#endif


#ifndef __SimpleReplaceDuplicatedSolution__
#define __SimpleReplaceDuplicatedSolution__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class SimpleReplaceDuplicatedSolution :public Restart {
private:
	Comparator* identical_solutions_comparator_;
public:
	SimpleReplaceDuplicatedSolution();
	~SimpleReplaceDuplicatedSolution();
	std::vector<Solution*>execute(std::vector<Solution*>solution_list);
	std::string get_name();
};
#endif


#ifndef __ReplaceDuplicatedSolutionWithNewSolution__
#define __ReplaceDuplicatedSolutionWithNewSolution__
#include "Problem.h"
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class ReplaceDuplicatedSolutionWithNewSolution :public Restart {
private:
	Comparator* identical_solutions_comparator_;
	Problem* problem_;
public:
	ReplaceDuplicatedSolutionWithNewSolution(Problem* problem);
	~ReplaceDuplicatedSolutionWithNewSolution();
	std::vector<Solution*>execute(std::vector<Solution*>solution_list);
	std::string get_name();
};
#endif