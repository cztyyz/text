#include "Operator.h"

Operator::Operator() {
	random_ = new PseudoRandom();
}
Operator::Operator(std::map<std::string, void*>parameters) {
	parameters_ = parameters;
	random_ = new PseudoRandom();
}
Operator::~Operator() {
	parameters_.clear();
	delete random_;
	random_ = NULL;
}
void Operator::set_parameter(std::string name, void* value) {
	parameters_[name] = value;
}
void* Operator::get_parameter(std::string name) {
	return parameters_[name];
}
Solution* Operator::execute(Solution* solution) {
	return solution;
}
std::vector<Solution*>Operator::execute(std::vector<Solution*>parents) {
	return parents;
}
std::string Operator::get_name() {
	return "Operator";
}


Mutation::Mutation() {
}
Mutation::Mutation(double probability) : Operator() {
	probability_ = probability;
}
Mutation::~Mutation() {
}
Solution* Mutation::execute(Solution* solution) {
	return solution;
}
std::string Mutation::get_name() {
	return "Mutation";
}


Crossover::Crossover() :Operator() {
}
Crossover::Crossover(double probability) : Operator() {
	probability_ = probability;
}
Crossover::~Crossover() {
}
std::vector<Solution*>Crossover::execute(std::vector<Solution*>parents) {
	return parents;
}
Solution* Crossover::execute(Solution* current, std::vector<Solution*>parents) {
	return current;
}
int Crossover::get_number_of_parents() {
	return 2;
}
int Crossover::get_number_of_children() {
	return 2;
}
std::string Crossover::get_name() {
	return "Crossover";
}


Selection::Selection() :Operator() {
	comparator_ = NULL;
}
Selection::Selection(Comparator* comparator) : Operator() {
	comparator_ = comparator;
}
Selection::~Selection() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
}
std::vector<Solution*>Selection::execute(std::vector<Solution*>front) {
	return front;
}
std::vector<Solution*>Selection::execute(std::vector<Solution*>front, int index_to_exclude) {
	return front;
}
int Selection::return_index(std::vector<Solution*>front) {
	return 0;
}
std::string Selection::get_name() {
	return "Selection";
}
