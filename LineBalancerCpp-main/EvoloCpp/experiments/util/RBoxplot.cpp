#include <RBoxplot.h>

void RBoxplot::generate_scripts(int rows, int cols, std::vector<std::string>problem_name_list, std::string prefix,
	bool notch, ExperimentReport* experiment) {
	// Step 1. Creating R output directory
	std::string r_directory = "R";
	r_directory = experiment->experiment_base_directory_ + "/" + r_directory;
	std::cout << "R: " << r_directory << std::endl;
	if (FileUtils::exists_path(r_directory.c_str()) == 0) {
		FileUtils::create_directory(r_directory);
		std::cout << "Creating " << r_directory << " directory" << std::endl;
	}
	for (int indicator = 0; indicator < experiment->indicator_name_list_.size(); indicator++) {
		std::cout << "Indicator: " << experiment->indicator_name_list_[indicator] << std::endl;
		std::string rFile = r_directory + "/" + prefix + "." + experiment->indicator_name_list_[indicator] + ".Boxplot.R";
		std::ofstream out(rFile.c_str());
		out << "postscript(\"" << prefix << "." << experiment->indicator_name_list_[indicator] <<
			".Boxplot.eps\", horizontal=FALSE, onefile=FALSE, height=8, width=12, pointsize=10)" << std::endl;
		out << "resultDirectory<-\"../data/" << "\"" << std::endl;
		out << "qIndicator <- function(indicator, problem)" << std::endl;
		out << "{" << std::endl;
		for (int i = 0; i < experiment->algorithm_name_list_.size(); i++) {
			out << "file" << experiment->algorithm_name_list_[i] << "<-paste(resultDirectory, \"" <<
				experiment->algorithm_name_list_[i] << "\", sep=\"/\")" << std::endl;
			out << "file" << experiment->algorithm_name_list_[i] << "<-paste(file" <<
				experiment->algorithm_name_list_[i] << ", " << "problem, sep=\"/\")" << std::endl;
			out << "file" << experiment->algorithm_name_list_[i] << "<-paste(file" <<
				experiment->algorithm_name_list_[i] << ", " << "indicator, sep=\"/\")" << std::endl;
			out << experiment->algorithm_name_list_[i] << "<-scan(" << "file" <<
				experiment->algorithm_name_list_[i] << ")" << std::endl;
			out << std::endl;
		}
		out << "algs<-c(";
		for (int i = 0; i < experiment->algorithm_name_list_.size() - 1; i++) {
			out << "\"" << experiment->algorithm_name_list_[i] << "\",";
		}
		out << "\"" << experiment->algorithm_name_list_[experiment->algorithm_name_list_.size() - 1] <<
			"\")" << std::endl;
		out << "boxplot(";
		for (int i = 0; i < experiment->algorithm_name_list_.size(); i++) {
			out << experiment->algorithm_name_list_[i] << ",";
		}
		if (notch) {
			out << "names=algs, notch = TRUE)" << std::endl;
		}
		else {
			out << "names=algs, notch = FALSE)" << std::endl;
		}
		out << "titulo <-paste(indicator, problem, sep=\":\")" << std::endl;
		out << "title(main=titulo)" << std::endl;
		out << "}" << std::endl;
		out << "par(mfrow=c(" << rows << "," << cols << "))" << std::endl;
		out << "indicator<-\"" << experiment->indicator_name_list_[indicator] << "\"" << std::endl;
		for (int i = 0; i < problem_name_list.size(); i++) {
			out << "qIndicator(indicator, \"" << problem_name_list[i] << "\")" << std::endl;
		}
		out.close();
	}
}
