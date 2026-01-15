#ifndef __ExperimentReport__
#define __ExperimentReport__
#include <map>
#include <string>
#include <vector>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>
#include <limits>
#include <iostream>
#include <sstream>
#include <stddef.h>
#include <fstream>
#include "FileUtils.h"
#include "RBoxplot.h"
#include "QualityIndicator.h"
#include "RWilcoxon.h"
#include "Statistics.h"
#include "Experiment.h"
#include "InputOutput.h"
class ExperimentReport : public Experiment {
protected:
	static const double __EPS;
private:
	void generate_reference_fronts();
	void calculate_statistics(std::vector<double>vector_, std::map<std::string, double>* values);
	void print_header_latex_commands(std::string fileName);
	void printEndLatexCommands(std::string fileName);
	void printMeanStdDev(std::string fileName, int indicator, double*** mean, double*** stdDev);
	void printMedianIQR(std::string fileName, int indicator, double*** median, double*** IQR);
public:
	std::vector<std::string>pareto_front_file_; // List of the files containing the pareto	
	std::string pareto_front_directory_; // Directory containing the Pareto front files
	std::string reference_front_directory_; // Directory containing the Pareto front files	
	std::vector<std::string>indicator_name_list_; // List of the quality indicators to be applied
	std::map<std::string, bool> indicator_minimize_; // To indicate whether an indicator
	std::string latex_directory_; // Directory to store the latex files
	ExperimentReport();
	void generate_quality_indicators();
	void generate_latex_tables();
	void generate_RBoxplot_scripts(int rows, int cols, std::vector<std::string>problem_name_list, std::string prefix, bool notch, ExperimentReport* experiment);
	void generate_RWilcoxon_scripts(std::vector<std::string>problem_name_list, std::string prefix, ExperimentReport* experiment);
};
#endif