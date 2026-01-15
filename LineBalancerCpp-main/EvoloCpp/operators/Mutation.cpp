#include "Mutation.h"

NullMutation::NullMutation() :Mutation(probability_ = 0.0) {
}
NullMutation::~NullMutation() {
}
Solution* NullMutation::execute(Solution* parent) {
	return parent->__copy__();
}
std::string NullMutation::get_name() {
	return "Null mutation";
}


FloatPermutationIntegerSwapMutation::FloatPermutationIntegerSwapMutation(double probability) :Mutation(probability) {
}
FloatPermutationIntegerSwapMutation::~FloatPermutationIntegerSwapMutation() {
}
Solution* FloatPermutationIntegerSwapMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() < probability_) {
		if (parent->number_of_variables_ >= 2) {
			int idx1 = random_->rand_int(0, parent->number_of_variables_ - 1);
			int idx2 = random_->rand_int(0, parent->number_of_variables_ - 1);
			int number_of_times = 0;
			while (parent->variables_[idx1]->get_value() == parent->variables_[idx2]->get_value()) {
				idx1 = random_->rand_int(0, parent->number_of_variables_ - 1);
				idx2 = random_->rand_int(0, parent->number_of_variables_ - 1);
				number_of_times += 1;
				if (number_of_times > parent->number_of_variables_) {
					break;
				}
			}
			child->variables_[idx1]->set_value(parent->variables_[idx2]->get_value());
			child->variables_[idx2]->set_value(parent->variables_[idx1]->get_value());
		}
	}
	return child;
}
std::string FloatPermutationIntegerSwapMutation::get_name() {
	return "Swap mutation";
}


FloatPermutationIntegerInsertionMutation::FloatPermutationIntegerInsertionMutation(double probability) :Mutation(probability) {
}
FloatPermutationIntegerInsertionMutation::~FloatPermutationIntegerInsertionMutation() {
}
Solution* FloatPermutationIntegerInsertionMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() < probability_) {
		int number_of_variables = parent->number_of_variables_;
		if (number_of_variables <= 2) {
			Solution* temp_solution = child->__copy__();
			int old_idx = random_->rand_int(0, parent->number_of_variables_ - 1);
			int new_idx = random_->rand_int(0, parent->number_of_variables_ - 1);
			int number_of_times = 0;
			while (parent->variables_[old_idx]->get_value() == parent->variables_[new_idx]->get_value()) {
				old_idx = random_->rand_int(0, parent->number_of_variables_ - 1);
				new_idx = random_->rand_int(0, parent->number_of_variables_ - 1);
				number_of_times += 1;
				if (number_of_times > parent->number_of_variables_) {
					break;
				}
			}
			for (int i = old_idx; i < number_of_variables; ++i) {
				if (i + 1 < number_of_variables) {
					temp_solution->variables_[i]->set_value(parent->variables_[i + 1]->get_value());
				}
			}
			child->variables_[new_idx]->set_value(parent->variables_[old_idx]->get_value());
			for (int i = 0; i < number_of_variables; ++i) {
				if (i < new_idx) {
					child->variables_[i]->set_value(temp_solution->variables_[i]->get_value());
				}
				if (i > new_idx) {
					child->variables_[i]->set_value(temp_solution->variables_[i - 1]->get_value());
				}
			}
			delete temp_solution;
			temp_solution = NULL;
		}
	}
	return child;
}
std::string FloatPermutationIntegerInsertionMutation::get_name() {
	return "Insertion mutation";
}


FloatPermutationIntegerInversionMutation::FloatPermutationIntegerInversionMutation(double probability) :Mutation(probability) {
}
FloatPermutationIntegerInversionMutation::~FloatPermutationIntegerInversionMutation() {
}
Solution* FloatPermutationIntegerInversionMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() < probability_) {
		if (parent->number_of_variables_ >= 2) {
			int idx1 = random_->rand_int(0, parent->number_of_variables_ - 1);
			int idx2 = random_->rand_int(0, parent->number_of_variables_ - 1);
			while (idx1 == idx2 || idx2 < idx1) {
				idx1 = random_->rand_int(0, parent->number_of_variables_ - 1);
				idx2 = random_->rand_int(0, parent->number_of_variables_ - 1);
			}
			for (int i = idx1; i < parent->number_of_variables_; ++i) {
				child->variables_[i]->set_value(parent->variables_[idx2]->get_value());
				idx2 -= 1;
				if (idx2 < idx1) {
					break;
				}
			}
		}
	}
	return child;
}
std::string FloatPermutationIntegerInversionMutation::get_name() {
	return "Inversion mutation";
}


FloatPermutationIntegerScrambleMutation::FloatPermutationIntegerScrambleMutation(double probability) :Mutation(probability) {
}
FloatPermutationIntegerScrambleMutation::~FloatPermutationIntegerScrambleMutation() {
}
Solution* FloatPermutationIntegerScrambleMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() < probability_) {
		if (parent->number_of_variables_ > 2) {
			int point1 = random_->rand_int(0, parent->number_of_variables_ - 1);
			int point2 = random_->rand_int(0, parent->number_of_variables_ - 2);
			if (point2 >= point1) {
				point2 += 1;
			}
			else {
				int temp = point1;
				point1 = point2;
				point2 = temp;
			}
			if (point2 - point1 >= 20) {
				point2 = point1 + 20;
			}
			std::vector<int>idx_list;
			for (int i = point1; i < point2; ++i) {
				idx_list.push_back(i);
			}
			std::random_shuffle(idx_list.begin(), idx_list.end());
			for (int i = 0; i < point2 - point1; ++i) {
				child->variables_[point1 + i]->set_value(parent->variables_[idx_list[i]]->get_value());
			}
			idx_list.clear();
		}
	}
	return child;
}
std::string FloatPermutationIntegerScrambleMutation::get_name() {
	return "Permutation scramble mutation";
}


FloatPolynomialMutation::FloatPolynomialMutation(double probability, double distribution_index) :Mutation(probability) {
	distribution_index_ = distribution_index;
}
FloatPolynomialMutation::~FloatPolynomialMutation() {
}
Solution* FloatPolynomialMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	double y, yl, yu, rnd, delta1, delta2, mut_pow, val, xy, deltaq;
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() <= probability_) {
			y = child->get_value(i);
			yl = child->get_lower_bound(i);
			yu = child->get_upper_bound(i);
			if (yl == yu) {
				y = yl;
			}
			else {
				rnd = random_->rand_double();
				delta1 = (y - yl) / (yu - yl);
				delta2 = (yu - y) / (yu - yl);
				mut_pow = 1.0 / (distribution_index_ + 1.0);
				if (rnd <= 0.5) {
					xy = 1.0 - delta1;
					val = 2.0 * rnd + (1.0 - 2.0 * rnd) * (pow(xy, (distribution_index_ + 1.0)));
					deltaq = pow(val, mut_pow) - 1.0;
				}
				else {
					xy = 1.0 - delta2;
					val = 2.0 * (1.0 - rnd) + 2.0 * (rnd - 0.5) * (pow(xy, (distribution_index_ + 1.0)));
					deltaq = 1.0 - (pow(val, mut_pow));
				}
				y = y + deltaq * (yu - yl);
				if (y < yl) {
					y = yl;
				}
				if (y > yu) {
					y = yu;
				}
			}
			child->set_value(i, y);
		}
	}
	return child;
}
std::string FloatPolynomialMutation::get_name() {
	return "Float polynomial mutation";
}


FloatUniformMutation::FloatUniformMutation(double probability, double perturbation) :Mutation(probability) {
	perturbation_ = perturbation;
}
Solution* FloatUniformMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			double rand = random_->rand_double();
			double value = (rand - 0.5) * perturbation_;
			value += child->get_value(i);
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, value);
		}
	}
	return child;
}
std::string FloatUniformMutation::get_name() {
	return "Float uniform mutation";
}


FloatNonUniformMutation::FloatNonUniformMutation(double probability, double perturbation, int max_iterations) :Mutation(probability) {
	perturbation_ = perturbation;
	max_iterations_ = max_iterations;
}
double FloatNonUniformMutation::__delta(double y, double b_mutation_parameter) {
	double rand = random_->rand_double();
	return (y * (1.0 - pow(rand, pow((1.0 - current_iteration_ / (double)max_iterations_), b_mutation_parameter))));
}
Solution* FloatNonUniformMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (get_parameter("current_iteration") != NULL) {
		current_iteration_ = *(int*)get_parameter("current_iteration");
	}
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			double rand = random_->rand_double();
			double value;
			if (rand <= 0.5) {
				value = __delta(child->get_upper_bound(i) - child->get_value(i), perturbation_);
				value += child->get_value(i);
			}
			else {
				value = __delta(child->get_lower_bound(i) - child->get_value(i), perturbation_);
				value += child->get_value(i);
			}
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, value);
		}
	}
	return child;
}
std::string FloatNonUniformMutation::get_name() {
	return "Float non-uniform mutation";
}


FloatSimpleFlipMutation::FloatSimpleFlipMutation(double probability) :Mutation(probability) {
}
FloatSimpleFlipMutation::~FloatSimpleFlipMutation() {
}
Solution* FloatSimpleFlipMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() <= probability_) {
		int i = random_->rand_int(0, parent->number_of_variables_ - 1);
		child->set_value(i, random_->rand_double(child->get_lower_bound(i), child->get_upper_bound(i)));
	}
	return child;
}
std::string FloatSimpleFlipMutation::get_name() {
	return "Float simple flip mutation";
}


FloatSimpleRandomMutation::FloatSimpleRandomMutation(double probability) :Mutation(probability) {
}
FloatSimpleRandomMutation::~FloatSimpleRandomMutation() {
}
Solution* FloatSimpleRandomMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			child->set_value(i, random_->rand_double(child->get_lower_bound(i), child->get_upper_bound(i)));
		}
	}
	return child;
}
std::string FloatSimpleRandomMutation::get_name() {
	return "Float simple random mutation";
}


FloatOppositionMutation::FloatOppositionMutation(double probability) :Mutation(probability) {
}
Solution* FloatOppositionMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (get_parameter("best_solution") != NULL) {
		best_solution_ = (Solution*)get_parameter("best_solution");
	}
	if (random_->rand_double() < probability_) {
		for (int i = 0; i < parent->number_of_variables_; i++) {
			child->set_value(i, parent->get_lower_bound(i) + parent->get_upper_bound(i) - best_solution_->get_value(i) + random_->rand_double() * (best_solution_->get_value(i) - parent->get_value(i)));
		}
	}
	return child;
}
std::string FloatOppositionMutation::get_name() {
	return "Float opposition mutation";
}


IntegerPolynomialMutation::IntegerPolynomialMutation(double probability, double distribution_index) :Mutation(probability) {
	distribution_index_ = distribution_index;
}
IntegerPolynomialMutation::~IntegerPolynomialMutation() {
}
Solution* IntegerPolynomialMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	double y, yl, yu, rnd, delta1, delta2, mut_pow, val, xy, deltaq;
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() <= probability_) {
			y = child->get_value(i);
			yl = child->get_lower_bound(i);
			yu = child->get_upper_bound(i);
			if (yl == yu) {
				y = yl;
			}
			else {
				rnd = random_->rand_double();
				delta1 = (y - yl) / (yu - yl);
				delta2 = (yu - y) / (yu - yl);
				mut_pow = 1.0 / (distribution_index_ + 1.0);
				if (rnd <= 0.5) {
					xy = 1.0 - delta1;
					val = 2.0 * rnd + (1.0 - 2.0 * rnd) * (pow(xy, (distribution_index_ + 1.0)));
					deltaq = pow(val, mut_pow) - 1.0;
				}
				else {
					xy = 1.0 - delta2;
					val = 2.0 * (1.0 - rnd) + 2.0 * (rnd - 0.5) * (pow(xy, (distribution_index_ + 1.0)));
					deltaq = 1.0 - (pow(val, mut_pow));
				}
				y = y + deltaq * (yu - yl);
				if (y < yl) {
					y = yl;
				}
				if (y > yu) {
					y = yu;
				}
			}
			child->set_value(i, round(y));
		}
	}
	return child;
}
std::string IntegerPolynomialMutation::get_name() {
	return "Integer polynomial mutation";
}


IntegerUniformMutation::IntegerUniformMutation(double probability, double perturbation) :Mutation(probability) {
	perturbation_ = perturbation;
}
Solution* IntegerUniformMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			double rand = random_->rand_double();
			double value = (rand - 0.5) * perturbation_;
			value += child->get_value(i);
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, round(value));
		}
	}
	return child;
}
std::string IntegerUniformMutation::get_name() {
	return "Integer uniform mutation";
}


IntegerNonUniformMutation::IntegerNonUniformMutation(double probability, double perturbation, int max_iterations) :Mutation(probability) {
	perturbation_ = perturbation;
	max_iterations_ = max_iterations;
}
double IntegerNonUniformMutation::__delta(double y, double b_mutation_parameter) {
	double rand = random_->rand_double();
	return (y * (1.0 - pow(rand, pow((1.0 - current_iteration_ / (double)max_iterations_), b_mutation_parameter))));
}
Solution* IntegerNonUniformMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (get_parameter("current_iteration") != NULL) {
		current_iteration_ = *(int*)get_parameter("current_iteration");
	}
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			double rand = random_->rand_double();
			double value;
			if (rand <= 0.5) {
				value = __delta(child->get_upper_bound(i) - child->get_value(i), perturbation_);
				value += child->get_value(i);
			}
			else {
				value = __delta(child->get_lower_bound(i) - child->get_value(i), perturbation_);
				value += child->get_value(i);
			}
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, round(value));
		}
	}
	return child;
}
std::string IntegerNonUniformMutation::get_name() {
	return "Integer non-uniform mutation";
}


IntegerSimpleFlipMutation::IntegerSimpleFlipMutation(double probability) :Mutation(probability) {
}
IntegerSimpleFlipMutation::~IntegerSimpleFlipMutation() {
}
Solution* IntegerSimpleFlipMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (random_->rand_double() <= probability_) {
		int i = random_->rand_int(0, parent->number_of_variables_ - 1);
		double value = random_->rand_double(child->get_lower_bound(i), child->get_upper_bound(i));
		if (value < child->get_lower_bound(i)) {
			value = child->get_lower_bound(i);
		}
		else if (value > child->get_upper_bound(i)) {
			value = child->get_upper_bound(i);
		}
		child->set_value(i, round(value));
	}
	return child;
}
std::string IntegerSimpleFlipMutation::get_name() {
	return "Integer simple flip mutation";
}


IntegerSimpleRandomMutation::IntegerSimpleRandomMutation(double probability) :Mutation(probability) {
}
IntegerSimpleRandomMutation::~IntegerSimpleRandomMutation() {
}
Solution* IntegerSimpleRandomMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			double value = random_->rand_double(child->get_lower_bound(i), child->get_upper_bound(i));
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, round(value));
		}
	}
	return child;

}
std::string IntegerSimpleRandomMutation::get_name() {
	return "Integer simple random mutation";
}


IntegerOppositionMutation::IntegerOppositionMutation(double probability) :Mutation(probability) {
}
Solution* IntegerOppositionMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	if (get_parameter("best_solution") != NULL) {
		best_solution_ = (Solution*)get_parameter("best_solution");
	}
	if (random_->rand_double() < probability_) {
		for (int i = 0; i < parent->number_of_variables_; i++) {
			double value = parent->get_lower_bound(i) + parent->get_upper_bound(i) - best_solution_->get_value(i) + random_->rand_double() * (best_solution_->get_value(i) - parent->get_value(i));
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			else if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, round(value));
		}
	}
	return child;
}
std::string IntegerOppositionMutation::get_name() {
	return "Integer opposition mutation";
}


BitFlipMutation::BitFlipMutation(double probability) :Mutation(probability) {
}
BitFlipMutation::~BitFlipMutation() {
}
Solution* BitFlipMutation::execute(Solution* parent) {
	Solution* child = parent->__copy__();
	for (int i = 0; i < parent->number_of_variables_; i++) {
		if (random_->rand_double() < probability_) {
			BinaryArray* variable = (BinaryArray*)(child->variables_[i]);
			for (int j = 0; j < variable->get_number_of_bits(); j++) {
				if (random_->rand_double() <= probability_) {
					variable->flip(j);
				}
			}
		}
	}
	return child;
}
std::string BitFlipMutation::get_name() {
	return "Bit flip mutation";
}


AlternativeMutation::AlternativeMutation(std::vector<Mutation*>mutation_operator_list) :Mutation(probability_ = 1.0) {
	mutation_operator_list_ = mutation_operator_list;
}
AlternativeMutation::~AlternativeMutation() {
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		delete mutation_operator_list_[i];
		mutation_operator_list_[i] = NULL;
	}
	mutation_operator_list_.clear();
}
Solution* AlternativeMutation::execute(Solution* parent) {
	std::vector<double>probability_list(mutation_operator_list_.size());
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		probability_list[i] = mutation_operator_list_[i]->probability_;
	}
	double maximum = 0.0, value = 0.0;
	for (int i = 0; i < probability_list.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = random_->rand_double(0.0, maximum);
	for (int i = 0; i < probability_list.size(); i++) {
		value += probability_list[i];
		if (value >= rand_num) {
			return mutation_operator_list_[i]->execute(parent);
		}
	}
	return parent->__copy__();
}
std::string AlternativeMutation::get_name() {
	return "AlternativeMutation";
}


CompositeMutation::CompositeMutation(std::vector<Mutation*>mutation_operator_list) :Mutation(probability_ = 1.0) {
	mutation_operator_list_ = mutation_operator_list;
}
CompositeMutation::~CompositeMutation() {
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		delete mutation_operator_list_[i];
		mutation_operator_list_[i] = NULL;
	}
	mutation_operator_list_.clear();
}
Solution* CompositeMutation::execute(Solution* parent) {
	std::vector<Solution*>mutated_parent_components;
	for (int i = 0; i < parent->number_of_variables_; i++) {
		mutated_parent_components.push_back(mutation_operator_list_[i]->execute(parent->sub_solutions[i]));
	}
	return new CompositeSolution(mutated_parent_components);
}
std::string CompositeMutation::get_name() {
	return "Composite mutation";
}


AlternativeCompositeMutation::AlternativeCompositeMutation(std::vector<Mutation*>mutation_operator_list) :Mutation(probability_ = 1.0) {
	mutation_operator_list_ = mutation_operator_list;
}
AlternativeCompositeMutation::~AlternativeCompositeMutation() {
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		delete mutation_operator_list_[i];
		mutation_operator_list_[i] = NULL;
	}
	mutation_operator_list_.clear();
}
Solution* AlternativeCompositeMutation::execute(Solution* parent) {
	std::vector<double>probability_list(mutation_operator_list_.size());
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		probability_list[i] = mutation_operator_list_[i]->probability_;
	}
	double maximum = 0.0, value = 0.0;
	for (int i = 0; i < probability_list.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = random_->rand_double(0.0, maximum);
	std::vector<Solution*>mutated_parent_components;
	for (int i = 0; i < probability_list.size(); i++) {
		value += probability_list[i];
		if (value >= rand_num) {
			mutated_parent_components.push_back(mutation_operator_list_[i]->execute(parent->sub_solutions[i]));
			rand_num = std::numeric_limits<double>::max();
		}
		else {
			mutated_parent_components.push_back(parent->sub_solutions[i]->__copy__());
		}
	}
	return new CompositeSolution(mutated_parent_components);
}
std::string AlternativeCompositeMutation::get_name() {
	return "AlternativeCompositeMutation";
}