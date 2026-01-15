#include "ExperimentReport.h"

const double ExperimentReport::__EPS = 1.0e-14;
ExperimentReport::ExperimentReport() {
	experiment_name_ = "no_name";
	experiment_base_directory_ = "";
	pareto_front_directory_ = "";
	is_single_objective_ = false;
	indicator_minimize_["HV"] = false;
	indicator_minimize_["NHV"] = true;
	indicator_minimize_["EPSILON"] = true;
	indicator_minimize_["SPREAD"] = true;
	indicator_minimize_["GD"] = true;
	indicator_minimize_["IGD"] = true;
	indicator_minimize_["FIT"] = true;

	num_of_runs_ = 0;
	latex_directory_ = "latex";
}
void ExperimentReport::generate_quality_indicators() {
	if ((!is_single_objective_) && (pareto_front_file_.size() == 0)) {
		generate_reference_fronts();
	}
	std::string quality_indicator_summary_path = experiment_base_directory_ + "/" + "QualityIndicatorSummary.txt";
	std::fstream out(quality_indicator_summary_path.c_str(), std::ios::out | std::ios::app);

	//out << "Algorithm,Problem,ExecutionId,IndicatorName,IndicatorValue" << std::endl;

	out.close();

	for (int algorithm_index = 0; algorithm_index < algorithm_name_list_.size(); algorithm_index++) {
		std::string algorithm_directory = experiment_base_directory_ + "/data/" + algorithm_name_list_[algorithm_index] + "/";
		for (int problem_index = 0; problem_index < problem_name_list_.size(); problem_index++) {
			std::string problem_directory = algorithm_directory + problem_name_list_[problem_index];
			std::string pareto_front_path;
			if (!is_single_objective_) {
				if (pareto_front_file_.size() == 0) {
					pareto_front_path = reference_front_directory_ + "/" + problem_name_list_[problem_index] + ".rf";
				}
				else {
					pareto_front_path = pareto_front_directory_ + "/" + pareto_front_file_[problem_index];
				}
			}
			for (int num_run = 0; num_run < num_of_runs_; num_run++) {
				std::string quality_indicator_file = problem_directory + "/" + "TIME";
				std::stringstream output_pareto_front_file_path;
				output_pareto_front_file_path << problem_directory << "/TIME." << num_run;
				std::string front_solutions_file = output_pareto_front_file_path.str();
				std::vector<std::vector<double>>front_solutions = read_front(front_solutions_file);
				double indicator_value = front_solutions[0][0];
				std::cout << "ExperimentReport: Quality indicator file: " << quality_indicator_file << std::endl;
				if (quality_indicator_file.compare(problem_directory) != 0) {
					std::fstream out(quality_indicator_file.c_str(), std::ios::out | std::ios::app);
					out << indicator_value << std::endl;
					out.close();
				}
				std::fstream out(quality_indicator_summary_path.c_str(), std::ios::out | std::ios::app);

				//out << algorithm_name_list_[algorithm_index] << ',' << problem_name_list_[problem_index] << ',' << num_run << ',' << "TIME" << ',' << indicator_value << std::endl;
				//out << algorithm_name_list_[algorithm_index] << '\t' << problem_name_list_[problem_index] << '\t' << num_run << '\t' << "TIME" << '\t' << indicator_value << '\t' << std::endl;

				out.close();
			}
			for (int indicator_index = 0; indicator_index < indicator_name_list_.size(); indicator_index++) {
				std::string quality_indicator_file = problem_directory + "/" + indicator_name_list_[indicator_index];
				reset_file(problem_directory + "/" + indicator_name_list_[indicator_index]);
				for (int num_run = 0; num_run < num_of_runs_; num_run++) {
					std::stringstream output_pareto_front_file_path;
					output_pareto_front_file_path << problem_directory << "/FUN." << num_run;
					std::string front_solutions_file = output_pareto_front_file_path.str();
					std::vector<std::vector<double>>front_solutions = read_front(front_solutions_file);
					double indicator_value = 0.0;
					std::vector<double>indicator_values;
					std::cout << "ExperimentReport: Quality indicator file: " << quality_indicator_file << std::endl;
					if (is_single_objective_) {
						if (indicator_name_list_[indicator_index].compare("FIT") == 0) {
							FitnessValue* indicator = new FitnessValue();

							indicator_value = front_solutions[0][0];
							//indicator_value = front_solutions[0][1];
							indicator_values = front_solutions[0];

							delete indicator;
							indicator = NULL;
						}
					}
					else {
						std::vector<std::vector<double>>reference_front = read_front(pareto_front_path);
						if (indicator_name_list_[indicator_index].compare("GD") == 0) {
							GenerationalDistance* indicator = new GenerationalDistance(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
						if (indicator_name_list_[indicator_index].compare("IGD") == 0) {
							InvertedGenerationalDistance* indicator = new InvertedGenerationalDistance(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
						if (indicator_name_list_[indicator_index].compare("SPREAD") == 0) {
							SpreadIndicator* indicator = new SpreadIndicator(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
						if (indicator_name_list_[indicator_index].compare("EPSILON") == 0) {
							EpsilonIndicator* indicator = new EpsilonIndicator(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
						if (indicator_name_list_[indicator_index].compare("HV") == 0) {
							HyperVolume* indicator = new HyperVolume(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
						if (indicator_name_list_[indicator_index].compare("NHV") == 0) {
							NormalizedHyperVolume* indicator = new NormalizedHyperVolume(reference_front);
							indicator_value = indicator->compute(front_solutions);
							delete indicator;
							indicator = NULL;
						}
					}
					if (quality_indicator_file.compare(problem_directory) != 0) {
						std::fstream out(quality_indicator_file.c_str(), std::ios::out | std::ios::app);
						out << indicator_value << std::endl;
						out.close();
					}
					std::fstream out(quality_indicator_summary_path.c_str(), std::ios::out | std::ios::app);

					//out << algorithm_name_list_[algorithm_index] << ',' << problem_name_list_[problem_index] << ',' << num_run << ',' << indicator_name_list_[indicator_index] << ',' << indicator_value << std::endl;
					//out << algorithm_name_list_[algorithm_index] << '\t' << problem_name_list_[problem_index] << '\t' << num_run << '\t' << indicator_name_list_[indicator_index] << '\t' << indicator_value << '\t' << std::endl;

					// utilized for BBR
					if (algorithm_name_list_[algorithm_index] == "BBR") {
						out << algorithm_name_list_[algorithm_index] << '\t' << problem_name_list_[problem_index] << '\t' << num_run << '\t' << indicator_name_list_[indicator_index] << '\t' << indicator_values[0] << '\t' << indicator_values[1] << '\t' << indicator_values[2] << '\t' << std::endl;
					}
					else {
						out << algorithm_name_list_[algorithm_index] << '\t' << problem_name_list_[problem_index] << '\t' << num_run << '\t' << indicator_name_list_[indicator_index] << '\t' << indicator_value << '\t' << std::endl;
					}
					// utilized for BBR
					out.close();
				}
			}
		}
	}
}
void ExperimentReport::generate_reference_fronts() {
	if (FileUtils::exists_path(reference_front_directory_.c_str()) != 1) {
		FileUtils::create_directory(reference_front_directory_);
		std::cout << "Creating " << reference_front_directory_ << std::endl;
	}
	for (int problem_index = 0; problem_index < problem_name_list_.size(); problem_index++) {
		std::string pareto_front_path = reference_front_directory_ + "/" + problem_name_list_[problem_index] + ".rf";
		NonDominatedSolutionsArchive* non_dominated_solutions_archive = new NonDominatedSolutionsArchive();
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list_.size(); algorithm_index++) {
			std::string problem_directory = experiment_base_directory_ + "/data/" + algorithm_name_list_[algorithm_index] + "/" + problem_name_list_[problem_index];
			for (int num_run = 0; num_run < num_of_runs_; num_run++) {
				std::stringstream output_pareto_front_file_path;
				output_pareto_front_file_path << problem_directory << "/FUN." << num_run;
				read_non_dominated_solution_set(output_pareto_front_file_path.str(), non_dominated_solutions_archive);
			}
		}
		print_objectives_to_file(non_dominated_solutions_archive->solution_list_, pareto_front_path);
		delete non_dominated_solutions_archive;
		non_dominated_solutions_archive = NULL;
	}
}
void ExperimentReport::generate_latex_tables() {
	latex_directory_ = experiment_base_directory_ + "/" + latex_directory_;
	std::cout << "latex directory: " << latex_directory_ << std::endl;
	std::vector<double>*** data = new std::vector<double>**[indicator_name_list_.size()];
	for (int indicator = 0; indicator < indicator_name_list_.size(); indicator++) {
		// A data vector per problem
		data[indicator] = new std::vector<double>*[problem_name_list_.size()];
		for (int problem = 0; problem < problem_name_list_.size(); problem++) {
			data[indicator][problem] = new std::vector<double>[algorithm_name_list_.size()];
			for (int algorithm = 0; algorithm < algorithm_name_list_.size(); algorithm++) {
				std::string directory = experiment_base_directory_;
				directory += "/data/";
				directory += "/" + algorithm_name_list_[algorithm];
				directory += "/" + problem_name_list_[problem];
				directory += "/" + indicator_name_list_[indicator];
				// Read values from data files
				std::ifstream in(directory.c_str());
				if (!in) {
					std::cout << "Error trying to read quality indicator file: " << directory << std::endl;
					exit(-1);
				}
				std::string aux;
				while (getline(in, aux)) {
					data[indicator][problem][algorithm].push_back(atof(aux.c_str()));
				}
			}
		}
	}
	double*** mean;
	double*** median;
	double*** stdDeviation;
	double*** iqr;
	double*** max;
	double*** min;
	int*** numberOfValues;
	std::map<std::string, double>stat_values;
	stat_values["mean"] = 0.0;
	stat_values["median"] = 0.0;
	stat_values["stdDeviation"] = 0.0;
	stat_values["iqr"] = 0.0;
	stat_values["max"] = 0.0;
	stat_values["min"] = 0.0;
	mean = new double** [indicator_name_list_.size()];
	median = new double** [indicator_name_list_.size()];
	stdDeviation = new double** [indicator_name_list_.size()];
	iqr = new double** [indicator_name_list_.size()];
	min = new double** [indicator_name_list_.size()];
	max = new double** [indicator_name_list_.size()];
	numberOfValues = new int** [indicator_name_list_.size()];
	for (int indicator = 0; indicator < indicator_name_list_.size(); indicator++) {
		// A data vector per problem
		mean[indicator] = new double* [problem_name_list_.size()];
		median[indicator] = new double* [problem_name_list_.size()];
		stdDeviation[indicator] = new double* [problem_name_list_.size()];
		iqr[indicator] = new double* [problem_name_list_.size()];
		min[indicator] = new double* [problem_name_list_.size()];
		max[indicator] = new double* [problem_name_list_.size()];
		numberOfValues[indicator] = new int* [problem_name_list_.size()];
		for (int problem = 0; problem < problem_name_list_.size(); problem++) {
			mean[indicator][problem] = new double[algorithm_name_list_.size()];
			median[indicator][problem] = new double[algorithm_name_list_.size()];
			stdDeviation[indicator][problem] = new double[algorithm_name_list_.size()];
			iqr[indicator][problem] = new double[algorithm_name_list_.size()];
			min[indicator][problem] = new double[algorithm_name_list_.size()];
			max[indicator][problem] = new double[algorithm_name_list_.size()];
			numberOfValues[indicator][problem] = new int[algorithm_name_list_.size()];
			for (int algorithm = 0; algorithm < algorithm_name_list_.size(); algorithm++) {
				sort(data[indicator][problem][algorithm].begin(), data[indicator][problem][algorithm].end());
				std::string directory = experiment_base_directory_;
				directory += "/" + algorithm_name_list_[algorithm];
				directory += "/" + problem_name_list_[problem];
				directory += "/" + indicator_name_list_[indicator];
				// std::cout <<"----" <<directory <<"-----" <<endl;
				// calculate_statistics(data[indicator][problem][algorithm], meanV, medianV, minV, maxV, stdDeviationV, iqrV);
				calculate_statistics(data[indicator][problem][algorithm], &stat_values);
				/*
				std::cout <<"Mean: " <<stat_values["mean"] <<endl;
				std::cout <<"Median : " <<stat_values["median"] <<endl;
				std::cout <<"Std : " <<stat_values["stdDeviation"] <<endl;
				std::cout <<"IQR : " <<stat_values["iqr"] <<endl;
				std::cout <<"Min : " <<stat_values["min"] <<endl;
				std::cout <<"Max : " <<stat_values["max"] <<endl;
				std::cout <<"N_values: " <<data[indicator][problem][algorithm].size() <<endl;
				*/
				mean[indicator][problem][algorithm] = stat_values["mean"];
				median[indicator][problem][algorithm] = stat_values["median"];
				stdDeviation[indicator][problem][algorithm] = stat_values["stdDeviation"];
				iqr[indicator][problem][algorithm] = stat_values["iqr"];
				min[indicator][problem][algorithm] = stat_values["min"];
				max[indicator][problem][algorithm] = stat_values["max"];
				numberOfValues[indicator][problem][algorithm] = (int)data[indicator][problem][algorithm].size();
			}
		}
	}
	if (FileUtils::exists_path(latex_directory_.c_str()) != 1) {
		if (FileUtils::create_directory(latex_directory_) == -1) {
			std::cout << "Error creating directory: " << latex_directory_ << std::endl;
			exit(-1);
		}
		std::cout << "Creating " << latex_directory_ << " directory" << std::endl;
	}
	std::cout << "Experiment name: " << experiment_name_ << std::endl;
	std::string latexFile = latex_directory_ + "/" + experiment_name_ + ".tex";
	print_header_latex_commands(latexFile);
	for (int i = 0; i < indicator_name_list_.size(); i++) {
		printMeanStdDev(latexFile, i, mean, stdDeviation);
		printMedianIQR(latexFile, i, median, iqr);
	}
	printEndLatexCommands(latexFile);
	for (int indicator = 0; indicator < indicator_name_list_.size(); indicator++) {
		for (int problem = 0; problem < problem_name_list_.size(); problem++) {
			delete[] data[indicator][problem];
			delete[] mean[indicator][problem];
			delete[] median[indicator][problem];
			delete[] stdDeviation[indicator][problem];
			delete[] iqr[indicator][problem];
			delete[] max[indicator][problem];
			delete[] min[indicator][problem];
			delete[] numberOfValues[indicator][problem];
		}
		delete[] data[indicator];
		delete[] mean[indicator];
		delete[] median[indicator];
		delete[] stdDeviation[indicator];
		delete[] iqr[indicator];
		delete[] max[indicator];
		delete[] min[indicator];
		delete[] numberOfValues[indicator];
	}
	delete[] data;
	delete[] mean;
	delete[] median;
	delete[] stdDeviation;
	delete[] iqr;
	delete[] max;
	delete[] min;
	delete[] numberOfValues;
}
void ExperimentReport::calculate_statistics(std::vector<double>vector, std::map<std::string, double>* values) {
	if (vector.size() > 0) {
		double sum, sqsum, min, max, median, mean, stdDeviation;
		sqsum = 0.0;
		sum = 0.0;
		min = 1E300;
		max = -1E300;
		median = 0;
		for (int i = 0; i < vector.size(); i++) {
			double val = vector[i];
			sqsum += val * val;
			sum += val;
			if (val < min) {
				min = val;
			}
			if (val > max) {
				max = val;
			}
		}
		// Mean
		mean = sum / vector.size();
		// Standard deviation
		if (sqsum / vector.size() - mean * mean < 0.0) {
			stdDeviation = 0.0;
		}
		else {
			stdDeviation = sqrt(sqsum / vector.size() - mean * mean);
		}
		(*values)["mean"] = mean;
		(*values)["median"] = Statistics::calculate_median(vector, 0, (int)vector.size() - 1);
		(*values)["iqr"] = Statistics::calculate_IQR(vector);
		(*values)["stdDeviation"] = stdDeviation;
		(*values)["min"] = min;
		(*values)["max"] = max;
	}
	else {
		(*values)["mean"] = std::numeric_limits<double>::quiet_NaN();
		(*values)["median"] = std::numeric_limits<double>::quiet_NaN();
		(*values)["iqr"] = std::numeric_limits<double>::quiet_NaN();
		(*values)["stdDeviation"] = std::numeric_limits<double>::quiet_NaN();
		(*values)["min"] = std::numeric_limits<double>::quiet_NaN();
		(*values)["max"] = std::numeric_limits<double>::quiet_NaN();
	}
}
void ExperimentReport::print_header_latex_commands(std::string fileName) {
	std::ofstream out(fileName.c_str());
	out << "\\documentclass{article}" << std::endl;
	out << "\\title{" << experiment_name_ << "}" << std::endl;
	out << "\\usepackage{colortbl}" << std::endl;
	out << "\\usepackage[table*]{xcolor}" << std::endl;
	out << "\\xdefinecolor{gray95}{gray}{0.65}" << std::endl;
	out << "\\xdefinecolor{gray25}{gray}{0.8}" << std::endl;
	out << "\\author{}" << std::endl;
	out << "\\begin{document}" << std::endl;
	out << "\\maketitle" << std::endl;
	out << "\\section{Tables}" << std::endl;
	out.close();
}
void ExperimentReport::printEndLatexCommands(std::string fileName) {
	std::fstream out(fileName.c_str(), std::ios::out | std::ios::app);
	out << "\\end{document}" << std::endl;
	out.close();
}
void ExperimentReport::printMeanStdDev(std::string fileName, int indicator, double*** mean, double*** stdDev) {
	std::fstream out(fileName.c_str(), std::ios::out | std::ios::app);
	out << "\\" << std::endl;
	out << "\\begin{table}" << std::endl;
	out << "\\caption{" << indicator_name_list_[indicator] << ". Mean and standard deviation}" << std::endl;
	out << "\\label{table:mean." << indicator_name_list_[indicator] << "}" << std::endl;
	out << "\\centering" << std::endl;
	out << "\\begin{scriptsize}" << std::endl;
	out << "\\begin{tabular}{l";
	// calculate the number of columns
	for (int i = 0; i < algorithm_name_list_.size(); i++) {
		out << "l";
	}
	out << "}" << std::endl;
	out << "\\hline";
	// write table head
	for (int i = -1; i < (algorithm_name_list_.size()); i++) {
		if (i == -1) {
			out << " & ";
		}
		else if (i == (algorithm_name_list_.size() - 1)) {
			out << " " << algorithm_name_list_[i] << "\\\\" << std::endl;
		}
		else {
			out << "" << algorithm_name_list_[i] << " & ";
		}
	}
	out << "\\hline" << std::endl;
	char m[20], s[20];
	// write lines
	for (int i = 0; i < problem_name_list_.size(); i++) {
		// find the best value and second best value
		double bestValue;
		double bestValueIQR;
		double secondBestValue;
		double secondBestValueIQR;
		int bestIndex = -1;
		int secondBestIndex = -1;
		if (indicator_minimize_[indicator_name_list_[indicator]] == true) {// minimize by default
			bestValue = std::numeric_limits<double>::max();
			bestValueIQR = std::numeric_limits<double>::max();
			secondBestValue = std::numeric_limits<double>::max();
			secondBestValueIQR = std::numeric_limits<double>::max();
			for (int j = 0; j < algorithm_name_list_.size(); j++) {
				if ((mean[indicator][i][j] < bestValue) ||
					((mean[indicator][i][j] == bestValue) && (stdDev[indicator][i][j] < bestValueIQR))) {
					secondBestIndex = bestIndex;
					secondBestValue = bestValue;
					secondBestValueIQR = bestValueIQR;
					bestValue = mean[indicator][i][j];
					bestValueIQR = stdDev[indicator][i][j];
					bestIndex = j;
				}
				else if ((mean[indicator][i][j] < secondBestValue) || ((mean[indicator][i][j] == secondBestValue) && (stdDev[indicator][i][j] < secondBestValueIQR))) {
					secondBestIndex = j;
					secondBestValue = mean[indicator][i][j];
					secondBestValueIQR = stdDev[indicator][i][j];
				}
			}
		}
		else { // indicator to maximize e.g., the HV
			bestValue = -std::numeric_limits<double>::max();
			bestValueIQR = -std::numeric_limits<double>::max();
			secondBestValue = -std::numeric_limits<double>::max();
			secondBestValueIQR = -std::numeric_limits<double>::max();
			for (int j = 0; j < algorithm_name_list_.size(); j++) {
				if ((mean[indicator][i][j] > bestValue) ||
					((mean[indicator][i][j] == bestValue) && (stdDev[indicator][i][j] < bestValueIQR))) {
					secondBestIndex = bestIndex;
					secondBestValue = bestValue;
					secondBestValueIQR = bestValueIQR;
					bestValue = mean[indicator][i][j];
					bestValueIQR = stdDev[indicator][i][j];
					bestIndex = j;
				}
				else if ((mean[indicator][i][j] > secondBestValue) || ((mean[indicator][i][j] == secondBestValue) && (stdDev[indicator][i][j] < secondBestValueIQR))) {
					secondBestIndex = j;
					secondBestValue = mean[indicator][i][j];
					secondBestValueIQR = stdDev[indicator][i][j];
				}
			}
		}
		out << problem_name_list_[i] << " & ";
		for (int j = 0; j < algorithm_name_list_.size() - 1; j++) {
			if (j == bestIndex) {
				out << "\\cellcolor{gray95}";
			}
			if (j == secondBestIndex) {
				out << "\\cellcolor{gray25}";
			}
			sprintf(m, "%10.2e", mean[indicator][i][j]);
			sprintf(s, "%8.1e", stdDev[indicator][i][j]);
			out << "$" << m << "_{" << s << "}$ & ";
		}
		if (bestIndex == (algorithm_name_list_.size() - 1)) {
			out << "\\cellcolor{gray95}";
		}
		sprintf(m, "%10.2e", mean[indicator][i][algorithm_name_list_.size() - 1]);
		sprintf(s, "%8.1e", stdDev[indicator][i][algorithm_name_list_.size() - 1]);
		out << "$" << m << "_{" << s << "}$ \\\\" << std::endl;
	}
	out << "\\hline" << std::endl;
	out << "\\end{tabular}" << std::endl;
	out << "\\end{scriptsize}" << std::endl;
	out << "\\end{table}" << std::endl;
	out.close();
}
void ExperimentReport::printMedianIQR(std::string fileName, int indicator, double*** median, double*** IQR) {
	std::fstream out(fileName.c_str(), std::ios::out | std::ios::app);
	out << "\\" << std::endl;
	out << "\\begin{table}" << std::endl;
	out << "\\caption{" << indicator_name_list_[indicator] << ". Median and IQR}" << std::endl;
	out << "\\label{table:median." << indicator_name_list_[indicator] << "}" << std::endl;
	out << "\\begin{scriptsize}" << std::endl;
	out << "\\centering" << std::endl;
	out << "\\begin{tabular}{l";
	// calculate the number of columns
	for (int i = 0; i < algorithm_name_list_.size(); i++) {
		out << "l";
	}
	out << "}" << std::endl;
	out << "\\hline";
	// write table head
	for (int i = -1; i < (algorithm_name_list_.size()); i++) {
		if (i == -1) {
			out << " & ";
		}
		else if (i == (algorithm_name_list_.size() - 1)) {
			out << " " << algorithm_name_list_[i] << "\\\\" << std::endl;
		}
		else {
			out << "" << algorithm_name_list_[i] << " & ";
		}
	}
	out << "\\hline" << std::endl;
	char m[20], s[20];
	// write lines
	for (int i = 0; i < problem_name_list_.size(); i++) {
		// find the best value and second best value
		double bestValue;
		double bestValueIQR;
		double secondBestValue;
		double secondBestValueIQR;
		int bestIndex = -1;
		int secondBestIndex = -1;
		if (indicator_minimize_[indicator_name_list_[indicator]] == true) {// minimize by default
			bestValue = std::numeric_limits<double>::max();
			bestValueIQR = std::numeric_limits<double>::max();
			secondBestValue = std::numeric_limits<double>::max();
			secondBestValueIQR = std::numeric_limits<double>::max();
			for (int j = 0; j < algorithm_name_list_.size(); j++) {
				if ((median[indicator][i][j] < bestValue) ||
					((median[indicator][i][j] == bestValue) && (IQR[indicator][i][j] < bestValueIQR))) {
					secondBestIndex = bestIndex;
					secondBestValue = bestValue;
					secondBestValueIQR = bestValueIQR;
					bestValue = median[indicator][i][j];
					bestValueIQR = IQR[indicator][i][j];
					bestIndex = j;
				}
				else if ((median[indicator][i][j] < secondBestValue) || ((median[indicator][i][j] == secondBestValue) && (IQR[indicator][i][j] < secondBestValueIQR))) {
					secondBestIndex = j;
					secondBestValue = median[indicator][i][j];
					secondBestValueIQR = IQR[indicator][i][j];
				}
			}
		}
		else { // indicator to maximize e.g., the HV
			bestValue = -std::numeric_limits<double>::max();
			bestValueIQR = -std::numeric_limits<double>::max();
			secondBestValue = -std::numeric_limits<double>::max();
			secondBestValueIQR = -std::numeric_limits<double>::max();
			for (int j = 0; j < algorithm_name_list_.size(); j++) {
				if ((median[indicator][i][j] > bestValue) ||
					((median[indicator][i][j] == bestValue) && (IQR[indicator][i][j] < bestValueIQR))) {
					secondBestIndex = bestIndex;
					secondBestValue = bestValue;
					secondBestValueIQR = bestValueIQR;
					bestValue = median[indicator][i][j];
					bestValueIQR = IQR[indicator][i][j];
					bestIndex = j;
				}
				else if ((median[indicator][i][j] > secondBestValue) || ((median[indicator][i][j] == secondBestValue) && (IQR[indicator][i][j] < secondBestValueIQR))) {
					secondBestIndex = j;
					secondBestValue = median[indicator][i][j];
					secondBestValueIQR = IQR[indicator][i][j];
				}
			}
		}
		out << problem_name_list_[i] + " & ";
		for (int j = 0; j < algorithm_name_list_.size() - 1; j++) {
			if (j == bestIndex) {
				out << "\\cellcolor{gray95}";
			}
			if (j == secondBestIndex) {
				out << "\\cellcolor{gray25}";
			}
			sprintf(m, "%10.2e", median[indicator][i][j]);
			sprintf(s, "%8.1e", IQR[indicator][i][j]);
			out << "$" << m << "_{" << s << "}$ & ";
		}
		if (bestIndex == (algorithm_name_list_.size() - 1)) {
			out << "\\cellcolor{gray95}";
		}
		sprintf(m, "%10.2e", median[indicator][i][algorithm_name_list_.size() - 1]);
		sprintf(s, "%8.1e", IQR[indicator][i][algorithm_name_list_.size() - 1]);
		out << "$" << m << "_{" << s << "}$ \\\\" << std::endl;
	}
	out << "\\hline" << std::endl;
	out << "\\end{tabular}" << std::endl;
	out << "\\end{scriptsize}" << std::endl;
	out << "\\end{table}" << std::endl;
	out.close();
}
/*
* Invoking the generate_scripts method on the RBoxplot class
*/
void ExperimentReport::generate_RBoxplot_scripts(int rows, int cols, std::vector<std::string>problem_name_list, std::string prefix, bool notch, ExperimentReport* experiment) {
	RBoxplot::generate_scripts(rows, cols, problem_name_list, prefix, notch, this);
}
/*
* Invoking the generate_scripts method on the RWilcoxon class
*/
void ExperimentReport::generate_RWilcoxon_scripts(std::vector<std::string>problem_name_list, std::string prefix, ExperimentReport* experiment) {
	RWilcoxon::generate_scripts(problem_name_list, prefix, this);
}