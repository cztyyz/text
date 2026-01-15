#include "TerminationCriterion.h"

TerminationCriterion::TerminationCriterion() {
}
void TerminationCriterion::update(std::map<std::string, void*>observable_data) {
}
bool TerminationCriterion::is_met() {
	return false;
}
std::string TerminationCriterion::name() {
	return "TerminationCriterion";
};


StoppingByEvaluations::StoppingByEvaluations(int max_evaluations) {
	max_evaluations_ = max_evaluations;
	evaluations_ = 0;
}
void StoppingByEvaluations::update(std::map<std::string, void*>observable_data) {
	if (observable_data["EVALUATIONS"] != NULL) {
		evaluations_ = *(int*)observable_data["EVALUATIONS"];
	}
	else {
		std::cout << "Error in StoppingByEvaluations" << std::endl;
	}
}
bool StoppingByEvaluations::is_met() {
	if (evaluations_ >= max_evaluations_) {
		return true;
	}
	else {
		return false;
	}
}
std::string StoppingByEvaluations::name() {
	return "StoppingByEvaluations";
};


StoppingByIterations::StoppingByIterations(int max_iterations) {
	max_iterations_ = max_iterations;
	iterations_ = 0;
}
void StoppingByIterations::update(std::map<std::string, void*>observable_data) {
	if (observable_data["ITERATIONS"] != NULL) {
		iterations_ = *(int*)observable_data["ITERATIONS"];
	}
	else {
		std::cout << "Error in StoppingByEvaluations" << std::endl;
	}
}
bool StoppingByIterations::is_met() {
	if (iterations_ >= max_iterations_) {
		return true;
	}
	else {
		return false;
	}
}
std::string StoppingByIterations::name() {
	return "StoppingByIterations";
};


StoppingByTime::StoppingByTime(double max_seconds) {
	max_seconds_ = max_seconds;
	seconds_ = 0.0;
}
void StoppingByTime::update(std::map<std::string, void*>observable_data) {
	if (observable_data["TOTAL_TIME"] != NULL) {
		seconds_ = *(double*)observable_data["TOTAL_TIME"];
	}
	else {
		std::cout << "Error in StoppingByEvaluations" << std::endl;
	}
}
bool StoppingByTime::is_met() {
	if (seconds_ >= max_seconds_) {
		return true;
	}
	else {
		return false;
	}
}
std::string StoppingByTime::name() {
	return "StoppingByTime";
};
