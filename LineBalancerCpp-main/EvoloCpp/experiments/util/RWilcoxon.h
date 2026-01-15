
#ifndef __RWilcoxon__
#define __RWilcoxon__
#include <string>
#include "ExperimentReport.h"
class ExperimentReport;
/*
* Class producing R scripts that generate latex tables including the Wilcoxon rank-sum test
*/
class RWilcoxon {
public:
	static void generate_scripts(std::vector<std::string>problem_name_list, std::string prefix, ExperimentReport* experiment);
};
#endif