#ifndef __RBoxplot__
#define __RBoxplot__
#include <string>
#include <FileUtils.h>
#include "ExperimentReport.h"
class ExperimentReport;
/*
* Class for generating results in form of boxplots
*/
class RBoxplot {
public:
	static void generate_scripts(int rows, int cols, std::vector<std::string>problem_name_list, std::string prefix, bool notch, ExperimentReport* experiment);
};
#endif