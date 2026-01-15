#include "Crossover.h"
#include "PointerOperator.h"

NullCrossover::NullCrossover() : Crossover(probability_ = 0.0) {
}
NullCrossover::~NullCrossover() {
}
std::vector<Solution*>NullCrossover::execute(std::vector<Solution*>parents) {
	return PointerOperator::deep_copy(parents);
}
int NullCrossover::get_number_of_parents() {
	return 2;
}
int NullCrossover::get_number_of_children() {
	return 2;
}
std::string NullCrossover::get_name() {
	return "Null crossover";
}


FloatDifferentialEvolutionCrossover::FloatDifferentialEvolutionCrossover(double CR, double F, double K, std::string DE_Variant) : Crossover(probability_ = 1.0) {
	CR_ = CR;
	F_ = F;
	K_ = K;
	DE_Variant_ = DE_Variant;
}
FloatDifferentialEvolutionCrossover::~FloatDifferentialEvolutionCrossover() {
}
Solution* FloatDifferentialEvolutionCrossover::execute(Solution* current, std::vector<Solution*>parents) {
	Solution* child = current->__copy__();
	int idx = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
	if ((DE_Variant_.compare("rand/1/bin") == 0) || (DE_Variant_.compare("best/1/bin") == 0)) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			if (random_->rand_double(0, 1) < CR_ || i == idx) {
				double value = parents[2]->get_value(i) + F_ * (parents[0]->get_value(i) - parents[1]->get_value(i));
				if (value < child->get_lower_bound(i)) {
					value = child->get_lower_bound(i);
				}
				if (value > child->get_upper_bound(i)) {
					value = child->get_upper_bound(i);
				}
				child->set_value(i, value);
			}
			else {
				double value = current->get_value(i);
				child->set_value(i, value);
			}
		}
	}
	else if ((DE_Variant_.compare("rand/1/exp") == 0) || (DE_Variant_.compare("best/1/exp") == 0)) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			if (random_->rand_double(0, 1) < CR_ || i == idx) {
				double value = parents[2]->get_value(i) + F_ * (parents[0]->get_value(i) - parents[1]->get_value(i));
				if (value < child->get_lower_bound(i)) {
					value = child->get_lower_bound(i);
				}
				if (value > child->get_upper_bound(i)) {
					value = child->get_upper_bound(i);
				}
				child->set_value(i, value);
			}
			else {
				CR_ = 0.0;
				double value = current->get_value(i);
				child->set_value(i, value);
			}
		}
	}
	else if ((DE_Variant_.compare("current-to-rand/1") == 0) || (DE_Variant_.compare("current-to-best/1") == 0)) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			double value = current->get_value(i) + K_ * (parents[2]->get_value(i) - current->get_value(i)) +
				F_ * (parents[0]->get_value(i) - parents[1]->get_value(i));
			if (value < child->get_lower_bound(i)) {
				value = child->get_lower_bound(i);
			}
			if (value > child->get_upper_bound(i)) {
				value = child->get_upper_bound(i);
			}
			child->set_value(i, value);
		}
	}
	else if ((DE_Variant_.compare("current-to-rand/1/bin") == 0) || (DE_Variant_.compare("current-to-best/1/bin") == 0)) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			if (random_->rand_double(0, 1) < CR_ || i == idx) {
				double value = current->get_value(i) + K_ * (parents[2]->get_value(i) - current->get_value(i)) +
					F_ * (parents[0]->get_value(i) - parents[1]->get_value(i));
				if (value < child->get_lower_bound(i)) {
					value = child->get_lower_bound(i);
				}
				if (value > child->get_upper_bound(i)) {
					value = child->get_upper_bound(i);
				}
				child->set_value(i, value);
			}
			else {
				double value = current->get_value(i);
				child->set_value(i, value);
			}
		}
	}
	else if ((DE_Variant_.compare("current-to-rand/1/exp") == 0) || (DE_Variant_.compare("current-to-best/1/exp") == 0)) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			if (random_->rand_double(0, 1) < CR_ || i == idx) {
				double value = current->get_value(i) + K_ * (parents[2]->get_value(i) - current->get_value(i)) +
					F_ * (parents[0]->get_value(i) - parents[1]->get_value(i));
				if (value < child->get_lower_bound(i)) {
					value = child->get_lower_bound(i);
				}
				if (value > child->get_upper_bound(i)) {
					value = child->get_upper_bound(i);
				}
				child->set_value(i, value);
			}
			else {
				CR_ = 0.0;
				double value = current->get_value(i);
				child->set_value(i, value);
			}
		}
	}
	else {
		std::cerr << "FloatDifferentialEvolutionCrossover.execute: " << " unknown DE variant" << std::endl;
		exit(-1);
	}
	return child;
}
int FloatDifferentialEvolutionCrossover::get_number_of_parents() {
	return 3;
}
int FloatDifferentialEvolutionCrossover::get_number_of_children() {
	return 1;
}
std::string FloatDifferentialEvolutionCrossover::get_name() {
	return "Float differential evolution crossover";
}


FloatIntegerOnePointCrossover::FloatIntegerOnePointCrossover(double probability) : Crossover(probability) {
}
FloatIntegerOnePointCrossover::~FloatIntegerOnePointCrossover() {
}
std::vector<Solution*>FloatIntegerOnePointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() <= probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			for (int i = 0; i < crossover_point; i++) {
				offsprings[0]->set_value(i, parents[0]->get_value(i));
				offsprings[1]->set_value(i, parents[1]->get_value(i));
			}
			for (int i = crossover_point; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, parents[1]->get_value(i));
				offsprings[1]->set_value(i, parents[0]->get_value(i));
			}
		}
	}
	return offsprings;
}
int FloatIntegerOnePointCrossover::get_number_of_parents() {
	return 2;
}
int FloatIntegerOnePointCrossover::get_number_of_children() {
	return 2;
}
std::string FloatIntegerOnePointCrossover::get_name() {
	return "One-point crossover";
}


FloatIntegerTwoPointCrossover::FloatIntegerTwoPointCrossover(double probability) : Crossover(probability) {
}
FloatIntegerTwoPointCrossover::~FloatIntegerTwoPointCrossover() {
}
std::vector<Solution*>FloatIntegerTwoPointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() <= probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int idx1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			int idx2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			if (idx1 == idx2) {
				idx1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
				idx2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			}
			int crossover_point1 = std::min(idx1, idx2);
			int crossover_point2 = std::max(idx1, idx2);
			for (int i = 0; i < crossover_point1; i++) {
				offsprings[0]->set_value(i, parents[0]->get_value(i));
				offsprings[1]->set_value(i, parents[1]->get_value(i));
			}
			for (int i = crossover_point1; i < crossover_point2; i++) {
				offsprings[0]->set_value(i, parents[1]->get_value(i));
				offsprings[1]->set_value(i, parents[0]->get_value(i));
			}
			for (int i = crossover_point2; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, parents[0]->get_value(i));
				offsprings[1]->set_value(i, parents[1]->get_value(i));
			}
		}
	}
	return offsprings;
}
int FloatIntegerTwoPointCrossover::get_number_of_parents() {
	return 2;
}
int FloatIntegerTwoPointCrossover::get_number_of_children() {
	return 2;
}
std::string FloatIntegerTwoPointCrossover::get_name() {
	return "Two-point crossover";
}


FloatIntegerUniformCrossover::FloatIntegerUniformCrossover(double probability) : Crossover(probability) {
}
FloatIntegerUniformCrossover::~FloatIntegerUniformCrossover() {
}
std::vector<Solution*>FloatIntegerUniformCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() <= probability_) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			if (random_->rand_double() < 0.5) {
				offsprings[0]->set_value(i, parents[0]->get_value(i));
				offsprings[1]->set_value(i, parents[1]->get_value(i));
			}
			else {
				offsprings[0]->set_value(i, parents[1]->get_value(i));
				offsprings[1]->set_value(i, parents[0]->get_value(i));
			}
		}
	}
	return offsprings;
}
int FloatIntegerUniformCrossover::get_number_of_parents() {
	return 2;
}
int FloatIntegerUniformCrossover::get_number_of_children() {
	return 2;
}
std::string FloatIntegerUniformCrossover::get_name() {
	return "Float uniform crossover";
}


FloatArithmeticCrossover::FloatArithmeticCrossover(double probability) : Crossover(probability) {
}
FloatArithmeticCrossover::~FloatArithmeticCrossover() {
}
std::vector<Solution*>FloatArithmeticCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() <= probability_) {
		double r = random_->rand_double();
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			offsprings[0]->set_value(i, parents[0]->get_value(i) * r + parents[1]->get_value(i) * (1.0 - r));
			offsprings[1]->set_value(i, parents[1]->get_value(i) * r + parents[0]->get_value(i) * (1.0 - r));
		}
	}
	return offsprings;
}
int FloatArithmeticCrossover::get_number_of_parents() {
	return 2;
}
int FloatArithmeticCrossover::get_number_of_children() {
	return 2;
}
std::string FloatArithmeticCrossover::get_name() {
	return "Float arithmetic crossover";
}


const double FloatSimulatedBinaryCrossover::__EPS = 1.0e-14;
FloatSimulatedBinaryCrossover::FloatSimulatedBinaryCrossover(double probability, double distribution_index) : Crossover(probability) {
	distribution_index_ = distribution_index;
}
FloatSimulatedBinaryCrossover::~FloatSimulatedBinaryCrossover() {
}
std::vector<Solution*>FloatSimulatedBinaryCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	double value_x1, value_x2, value_x1_initial, value_x2_initial;
	double y1, y2, lower_bound, upper_bound, rand, c1, c2, alpha, beta, betaq;
	if (random_->rand_double() <= probability_) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			value_x1 = parents[0]->get_value(i);
			value_x2 = parents[1]->get_value(i);
			value_x1_initial = value_x1;
			value_x2_initial = value_x2;
			if (random_->rand_double() <= 0.5) {
				if (fabs(value_x1 - value_x2) > __EPS) {
					if (value_x1 < value_x2) {
						y1 = value_x1;
						y2 = value_x2;
					}
					else {
						y1 = value_x2;
						y2 = value_x1;
					}
					lower_bound = parents[0]->get_lower_bound(i);
					upper_bound = parents[0]->get_upper_bound(i);
					rand = random_->rand_double();
					beta = 1.0 + 2.0 * (y1 - lower_bound) / (y2 - y1);
					alpha = 2.0 - pow(beta, -(distribution_index_ + 1.0));
					if (rand <= 1.0 / alpha) {
						betaq = pow(rand * alpha, 1.0 / (distribution_index_ + 1.0));
					}
					else {
						betaq = pow(1.0 / (2.0 - rand * alpha), 1.0 / (distribution_index_ + 1.0));
					}
					c1 = 0.5 * (y1 + y2 - betaq * (y2 - y1));
					beta = 1.0 + 2.0 * (upper_bound - y2) / (y2 - y1);
					alpha = 2.0 - pow(beta, -(distribution_index_ + 1.0));
					if (rand <= 1.0 / alpha) {
						betaq = pow(rand * alpha, 1.0 / (distribution_index_ + 1.0));
					}
					else {
						betaq = pow(1.0 / (2.0 - rand * alpha), 1.0 / (distribution_index_ + 1.0));
					}
					c2 = 0.5 * ((y1 + y2) + betaq * (y2 - y1));
					if (c1 < lower_bound) {
						c1 = lower_bound;
					}
					if (c2 < lower_bound) {
						c2 = lower_bound;
					}
					if (c1 > upper_bound) {
						c1 = upper_bound;
					}
					if (c2 > upper_bound) {
						c2 = upper_bound;
					}
					if (random_->rand_double() <= 0.5) {
						if (std::isnan(c2) || std::isnan(c1)) {
							c2 = value_x1_initial;
							c1 = value_x2_initial;
						}
						offsprings[0]->set_value(i, c2);
						offsprings[1]->set_value(i, c1);
					}
					else {
						if (std::isnan(c2) || std::isnan(c1)) {
							c1 = value_x1_initial;
							c2 = value_x2_initial;
						}
						offsprings[0]->set_value(i, c1);
						offsprings[1]->set_value(i, c2);
					}
				}
				else {
					offsprings[0]->set_value(i, value_x1);
					offsprings[1]->set_value(i, value_x2);
				}
			}
			else {
				offsprings[0]->set_value(i, value_x1);
				offsprings[1]->set_value(i, value_x2);
			}
		}
	}
	return offsprings;
}
int FloatSimulatedBinaryCrossover::get_number_of_parents() {
	return 2;
}
int FloatSimulatedBinaryCrossover::get_number_of_children() {
	return 2;
}
std::string FloatSimulatedBinaryCrossover::get_name() {
	return "Float simulated binary crossover";
}


PermutationOnePointCrossover::PermutationOnePointCrossover(double probability) : Crossover(probability) {
}
PermutationOnePointCrossover::~PermutationOnePointCrossover() {
}
std::vector<Solution*>PermutationOnePointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			for (int i = 0; i < crossover_point; ++i) {
				offsprings[0]->variables_[i]->set_value(parents[0]->variables_[i]->get_value());
			}
			int index_of_current_gen_to_change = crossover_point;
			for (int i = 0; i < parents[1]->number_of_variables_; ++i) {
				bool is_in_the_sub_string_of_parent1 = false;
				for (int h = 0; h < crossover_point; ++h) {
					if (parents[1]->variables_[i]->get_value() == parents[0]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent1 = true;
					}
				}
				if (!is_in_the_sub_string_of_parent1) {
					offsprings[0]->variables_[index_of_current_gen_to_change]->set_value(parents[1]->variables_[i]->get_value());
					index_of_current_gen_to_change += 1;
				}
			}
			for (int i = 0; i < crossover_point; ++i) {
				offsprings[1]->variables_[i]->set_value(parents[1]->variables_[i]->get_value());
			}
			index_of_current_gen_to_change = crossover_point;
			for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
				bool is_in_the_sub_string_of_parent2 = false;
				for (int h = 0; h < crossover_point; ++h) {
					if (parents[0]->variables_[i]->get_value() == parents[1]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent2 = true;
					}
				}
				if (!is_in_the_sub_string_of_parent2) {
					offsprings[1]->variables_[index_of_current_gen_to_change]->set_value(parents[0]->variables_[i]->get_value());
					index_of_current_gen_to_change += 1;
				}
			}
		}
	}
	return offsprings;

	/*
	std::vector<Solution*>offsprings = {parents[0]->__copy__() ,parents[1]->__copy__()};
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			std::vector<int>dad_variables, mom_variables;
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			dad_variables.erase(dad_variables.begin() + crossover_point, dad_variables.end());
			for (int i = 0; i < dad_variables.size(); i++) {
				mom_variables.erase(find(mom_variables.begin(), mom_variables.end(), dad_variables[i]));
			}
			dad_variables.insert(dad_variables.end(), mom_variables.begin(), mom_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, dad_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			mom_variables.erase(mom_variables.begin() + crossover_point, mom_variables.end());
			for (int i = 0; i < mom_variables.size(); i++) {
				dad_variables.erase(find(dad_variables.begin(), dad_variables.end(), mom_variables[i]));
			}
			mom_variables.insert(mom_variables.end(), dad_variables.begin(), dad_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[1]->set_value(i, mom_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
		}
	}
	return offsprings;
	*/
}
int PermutationOnePointCrossover::get_number_of_parents() {
	return 2;
}
int PermutationOnePointCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationOnePointCrossover::get_name() {
	return "Permutation one-point crossover";
}


PermutationTwoPointCrossover::PermutationTwoPointCrossover(double probability) : Crossover(probability) {
}
PermutationTwoPointCrossover::~PermutationTwoPointCrossover() {
}
std::vector<Solution*>PermutationTwoPointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			int crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			while (crossover_point1 == crossover_point2 || crossover_point2 < crossover_point1) {
				crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
				crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			}
			for (int i = 0; i < crossover_point1; ++i) {
				offsprings[0]->variables_[i]->set_value(parents[0]->variables_[i]->get_value());
			}
			for (int i = crossover_point2; i < parents[0]->number_of_variables_; ++i) {
				offsprings[0]->variables_[i]->set_value(parents[0]->variables_[i]->get_value());
			}
			int index_of_current_gen_to_change = crossover_point1;
			for (int i = 0; i < parents[1]->number_of_variables_; ++i) {
				bool is_in_the_sub_string_of_parent1 = false;
				for (int h = 0; h < crossover_point1; ++h) {
					if (parents[1]->variables_[i]->get_value() == parents[0]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent1 = true;
					}
				}
				for (int h = crossover_point2; h < parents[0]->number_of_variables_; ++h) {
					if (parents[1]->variables_[i]->get_value() == parents[0]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent1 = true;
					}
				}
				if (!is_in_the_sub_string_of_parent1) {
					offsprings[0]->variables_[index_of_current_gen_to_change]->set_value(parents[1]->variables_[i]->get_value());
					index_of_current_gen_to_change += 1;
				}
			}
			for (int i = 0; i < crossover_point1; ++i) {
				offsprings[1]->variables_[i]->set_value(parents[1]->variables_[i]->get_value());
			}
			for (int i = crossover_point2; i < parents[1]->number_of_variables_; ++i) {
				offsprings[1]->variables_[i]->set_value(parents[1]->variables_[i]->get_value());
			}
			index_of_current_gen_to_change = crossover_point1;
			for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
				bool is_in_the_sub_string_of_parent2 = false;
				for (int h = 0; h < crossover_point1; ++h) {
					if (parents[0]->variables_[i]->get_value() == parents[1]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent2 = true;
					}
				}
				for (int h = crossover_point2; h < parents[1]->number_of_variables_; ++h) {
					if (parents[0]->variables_[i]->get_value() == parents[1]->variables_[h]->get_value()) {
						is_in_the_sub_string_of_parent2 = true;
					}
				}
				if (!is_in_the_sub_string_of_parent2) {
					offsprings[1]->variables_[index_of_current_gen_to_change]->set_value(parents[0]->variables_[i]->get_value());
					index_of_current_gen_to_change += 1;
				}
			}
		}
	}
	return offsprings;


	/*
	std::vector<Solution*>offsprings = {parents[0]->__copy__() ,parents[1]->__copy__()};
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			int crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			while (crossover_point1 == crossover_point2 || crossover_point2 < crossover_point1) {
				crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
				crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			}
			std::vector<int>dad_variables, mom_variables;
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			dad_variables.erase(dad_variables.begin() + crossover_point1, dad_variables.begin() + crossover_point2);
			for (int i = 0; i < dad_variables.size(); i++) {
				mom_variables.erase(find(mom_variables.begin(), mom_variables.end(), dad_variables[i]));
			}
			dad_variables.insert(dad_variables.begin() + crossover_point1, mom_variables.begin(), mom_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, dad_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			mom_variables.erase(mom_variables.begin() + crossover_point1, mom_variables.begin() + crossover_point2);
			for (int i = 0; i < mom_variables.size(); i++) {
				dad_variables.erase(find(dad_variables.begin(), dad_variables.end(), mom_variables[i]));
			}
			mom_variables.insert(mom_variables.begin() + crossover_point1, dad_variables.begin(), dad_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[1]->set_value(i, mom_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
		}
	}
	return offsprings;
	*/
}
int PermutationTwoPointCrossover::get_number_of_parents() {
	return 2;
}
int PermutationTwoPointCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationTwoPointCrossover::get_name() {
	return "Permutation order crossover";
}


PermutationOrderCrossover::PermutationOrderCrossover(double probability) : Crossover(probability) {
}
PermutationOrderCrossover::~PermutationOrderCrossover() {
}
std::vector<Solution*>PermutationOrderCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		int crossover_point1 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		int crossover_point2 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		while (crossover_point1 == crossover_point2 || crossover_point2 < crossover_point1) {
			crossover_point1 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
			crossover_point2 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		}
		int index_of_current_gen_to_change = 0;
		if (index_of_current_gen_to_change == crossover_point1) {
			index_of_current_gen_to_change = crossover_point2;
		}
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			bool is_in_the_sub_string_of_parent1 = false;
			for (int h = crossover_point1; h < crossover_point2; ++h) {
				if (parents[1]->variables_[i]->get_value() == parents[0]->variables_[h]->get_value())
					is_in_the_sub_string_of_parent1 = true;
			}
			if (is_in_the_sub_string_of_parent1 == false) {
				offsprings[0]->variables_[index_of_current_gen_to_change]->set_value(parents[1]->variables_[i]->get_value());
				index_of_current_gen_to_change += 1;
			}
			if (index_of_current_gen_to_change == crossover_point1) {
				index_of_current_gen_to_change = crossover_point2;
			}
		}
		index_of_current_gen_to_change = 0;
		if (index_of_current_gen_to_change == crossover_point1) {
			index_of_current_gen_to_change = crossover_point2;
		}
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			bool is_in_the_sub_string_of_parent2 = false;
			for (int h = crossover_point1; h < crossover_point2; ++h) {
				if (parents[0]->variables_[i]->get_value() == parents[1]->variables_[h]->get_value()) {
					is_in_the_sub_string_of_parent2 = true;
				}
			}
			if (is_in_the_sub_string_of_parent2 == false) {
				offsprings[1]->variables_[index_of_current_gen_to_change]->set_value(parents[0]->variables_[i]->get_value());
				index_of_current_gen_to_change += 1;
			}
			if (index_of_current_gen_to_change == crossover_point1) {
				index_of_current_gen_to_change = crossover_point2;
			}
		}
	}
	return offsprings;
}
int PermutationOrderCrossover::get_number_of_parents() {
	return 2;
}
int PermutationOrderCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationOrderCrossover::get_name() {
	return "Permutation order crossover";
}


PermutationCycleCrossover::PermutationCycleCrossover(double probability) : Crossover(probability) {
}
PermutationCycleCrossover::~PermutationCycleCrossover() {
}
std::vector<Solution*>PermutationCycleCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		int idx = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		int curr_idx = idx;
		std::vector<int>cycle;
		while (true) {
			cycle.push_back(curr_idx);
			for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
				if (parents[0]->get_value(i) == parents[1]->get_value(curr_idx)) {
					curr_idx = i;
					break;
				}
			}
			if (curr_idx == idx) {
				break;
			}
		}
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			if ((find(cycle.begin(), cycle.end(), i) != cycle.end())) {
				offsprings[0]->set_value(i, parents[0]->get_value(i));
				offsprings[1]->set_value(i, parents[1]->get_value(i));
			}
		}
		cycle.clear();
	}
	return offsprings;
}
int PermutationCycleCrossover::get_number_of_parents() {
	return 2;
}
int PermutationCycleCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationCycleCrossover::get_name() {
	return "Permutation cycle crossover";
}


PermutationPartiallyMatchedCrossover::PermutationPartiallyMatchedCrossover(double probability) : Crossover(probability) {
}
PermutationPartiallyMatchedCrossover::~PermutationPartiallyMatchedCrossover() {
}
bool PermutationPartiallyMatchedCrossover::_repeated(int element, std::vector<int>collection) {
	int c = 0;
	for (int i = 0; i < collection.size(); i++) {
		if (collection[i] == element) {
			c += 1;
		}
	}
	return c > 1;
}
std::vector<std::vector<int>>PermutationPartiallyMatchedCrossover::_swap(std::vector<int>data_a, std::vector<int>data_b, std::vector<int>cross_points) {
	int c1 = cross_points[0];
	int c2 = cross_points[1];
	std::vector<int>new_a(data_a);
	std::vector<int>new_b(data_b);
	for (int i = 0; i < c1; i++) {
		new_a[i] = data_a[i];
		new_b[i] = data_b[i];
	}
	for (int i = c1; i < c2; i++) {
		new_a[i] = data_b[i];
		new_b[i] = data_a[i];
	}
	for (int i = c2; i < data_a.size(); i++) {
		new_a[i] = data_a[i];
		new_b[i] = data_b[i];
	}
	std::vector<std::vector<int>>new_a_b;
	new_a_b.push_back(new_a);
	new_a_b.push_back(new_b);
	return new_a_b;
}
std::vector<std::vector<int>>PermutationPartiallyMatchedCrossover::_map(std::vector<std::vector<int>>swapped, std::vector<int>cross_points) {
	int n = (int)swapped[0].size();
	int c1 = cross_points[0];
	int c2 = cross_points[1];
	std::vector<std::vector<int>>map_(2);
	for (int i = c1; i < c2; i++) {
		map_[0].push_back(swapped[0][i]);
		map_[1].push_back(swapped[1][i]);
	}
	for (int i_chromosome = 0; i_chromosome < n; i_chromosome++) {
		if (!((c1 < i_chromosome) && (i_chromosome < c2))) {
			for (int i_son = 0; i_son < 2; i_son++) {
				while (_repeated(swapped[i_son][i_chromosome], swapped[i_son])) {
					int map_index = 0;
					for (int i = 0; i < map_[i_son].size(); i++) {
						if (map_[i_son][i] == swapped[i_son][i_chromosome]) {
							map_index = i;
							break;
						}
					}
					swapped[i_son][i_chromosome] = map_[1 - i_son][map_index];
				}
			}
		}
	}
	return swapped;
}
std::vector<Solution*>PermutationPartiallyMatchedCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		std::vector<int>dad_variables, mom_variables;
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			dad_variables.push_back((int)parents[0]->get_value(i));
			mom_variables.push_back((int)parents[1]->get_value(i));
		}
		int idx1 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		int idx2 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		if (idx1 == idx2) {
			idx1 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
			idx2 = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		}
		int crossover_point1 = std::min(idx1, idx2);
		int crossover_point2 = std::max(idx1, idx2);
		std::vector<int>cross_points;
		cross_points.push_back(crossover_point1);
		cross_points.push_back(crossover_point2);
		std::vector<std::vector<int>>swapped = _swap(dad_variables, mom_variables, cross_points);
		std::vector<std::vector<int>>mapped = _map(swapped, cross_points);
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			offsprings[0]->set_value(i, mapped[0][i]);
			offsprings[1]->set_value(i, mapped[1][i]);
		}
	}
	return offsprings;
}
int PermutationPartiallyMatchedCrossover::get_number_of_parents() {
	return 2;
}
int PermutationPartiallyMatchedCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationPartiallyMatchedCrossover::get_name() {
	return "Permutation partially matched crossover";
}


PermutationPositionBasedCrossover::PermutationPositionBasedCrossover(double probability) : Crossover(probability) {
}
PermutationPositionBasedCrossover::~PermutationPositionBasedCrossover() {
}
std::vector<Solution*>PermutationPositionBasedCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		std::vector<int>selected_indexes;
		int number_of_random_genes = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
		for (int i = 0; i < number_of_random_genes; ++i) {
			int random_index = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
			while (std::find(selected_indexes.begin(), selected_indexes.end(), random_index) != selected_indexes.end()) {
				random_index = random_->rand_int(0, parents[0]->number_of_variables_ - 1);
			}
			selected_indexes.push_back(random_index);
		}
		std::vector<int>empty_indexes;
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			if (!(find(selected_indexes.begin(), selected_indexes.end(), i) != selected_indexes.end())) {
				empty_indexes.push_back(i);
			}
		}
		int idx_of_empty_indexes = 0;
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			bool found = false;
			for (int h = 0; h < selected_indexes.size(); ++h) {
				if (parents[1]->variables_[i]->get_value() == parents[0]->variables_[selected_indexes[h]]->get_value()) {
					found = true;
					break;
				}
			}
			if (found == false) {
				offsprings[0]->variables_[empty_indexes[idx_of_empty_indexes]]->set_value(parents[1]->variables_[i]->get_value());
				idx_of_empty_indexes += 1;
			}
		}
		idx_of_empty_indexes = 0;
		for (int i = 0; i < parents[0]->number_of_variables_; ++i) {
			bool found = false;
			for (int h = 0; h < selected_indexes.size(); ++h) {
				if (parents[0]->variables_[i]->get_value() == parents[1]->variables_[selected_indexes[h]]->get_value()) {
					found = true;
					break;
				}
			}
			if (found == false) {
				offsprings[1]->variables_[empty_indexes[idx_of_empty_indexes]]->set_value(parents[0]->variables_[i]->get_value());
				idx_of_empty_indexes += 1;
			}
		}
	}
	return offsprings;
}
int PermutationPositionBasedCrossover::get_number_of_parents() {
	return 2;
}
int PermutationPositionBasedCrossover::get_number_of_children() {
	return 2;
}
std::string PermutationPositionBasedCrossover::get_name() {
	return "Permutation position based crossover";
}


RepeatedPermutationOnePointCrossover::RepeatedPermutationOnePointCrossover(double probability) : Crossover(probability) {
}
RepeatedPermutationOnePointCrossover::~RepeatedPermutationOnePointCrossover() {
}
std::vector<Solution*>RepeatedPermutationOnePointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			std::vector<int>dad_variables, mom_variables;
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			dad_variables.erase(dad_variables.begin() + crossover_point, dad_variables.end());
			for (int i = 0; i < dad_variables.size(); i++) {
				mom_variables.erase(find(mom_variables.begin(), mom_variables.end(), dad_variables[i]));
			}
			dad_variables.insert(dad_variables.end(), mom_variables.begin(), mom_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, dad_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			mom_variables.erase(mom_variables.begin() + crossover_point, mom_variables.end());
			for (int i = 0; i < mom_variables.size(); i++) {
				dad_variables.erase(find(dad_variables.begin(), dad_variables.end(), mom_variables[i]));
			}
			mom_variables.insert(mom_variables.end(), dad_variables.begin(), dad_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[1]->set_value(i, mom_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
		}
	}
	return offsprings;
}
int RepeatedPermutationOnePointCrossover::get_number_of_parents() {
	return 2;
}
int RepeatedPermutationOnePointCrossover::get_number_of_children() {
	return 2;
}
std::string RepeatedPermutationOnePointCrossover::get_name() {
	return "RepeatedPermutation one-point crossover";
}


RepeatedPermutationTwoPointCrossover::RepeatedPermutationTwoPointCrossover(double probability) : Crossover(probability) {
}
RepeatedPermutationTwoPointCrossover::~RepeatedPermutationTwoPointCrossover() {
}
std::vector<Solution*>RepeatedPermutationTwoPointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		if (parents[0]->number_of_variables_ > 2) {
			int crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			int crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			while (crossover_point1 == crossover_point2 || crossover_point2 < crossover_point1) {
				crossover_point1 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
				crossover_point2 = random_->rand_int(1, parents[0]->number_of_variables_ - 2);
			}
			std::vector<int>dad_variables, mom_variables;
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			dad_variables.erase(dad_variables.begin() + crossover_point1, dad_variables.begin() + crossover_point2);
			for (int i = 0; i < dad_variables.size(); i++) {
				mom_variables.erase(find(mom_variables.begin(), mom_variables.end(), dad_variables[i]));
			}
			dad_variables.insert(dad_variables.begin() + crossover_point1, mom_variables.begin(), mom_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[0]->set_value(i, dad_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				dad_variables.push_back((int)parents[0]->get_value(i));
				mom_variables.push_back((int)parents[1]->get_value(i));
			}
			mom_variables.erase(mom_variables.begin() + crossover_point1, mom_variables.begin() + crossover_point2);
			for (int i = 0; i < mom_variables.size(); i++) {
				dad_variables.erase(find(dad_variables.begin(), dad_variables.end(), mom_variables[i]));
			}
			mom_variables.insert(mom_variables.begin() + crossover_point1, dad_variables.begin(), dad_variables.end());
			for (int i = 0; i < parents[0]->number_of_variables_; i++) {
				offsprings[1]->set_value(i, mom_variables[i]);
			}
			dad_variables.clear();
			mom_variables.clear();
		}
	}
	return offsprings;
}
int RepeatedPermutationTwoPointCrossover::get_number_of_parents() {
	return 2;
}
int RepeatedPermutationTwoPointCrossover::get_number_of_children() {
	return 2;
}
std::string RepeatedPermutationTwoPointCrossover::get_name() {
	return "RepeatedPermutation order crossover";
}


IntegerArithmeticCrossover::IntegerArithmeticCrossover(double probability) : Crossover(probability) {
}
IntegerArithmeticCrossover::~IntegerArithmeticCrossover() {
}
std::vector<Solution*>IntegerArithmeticCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() <= probability_) {
		double r = random_->rand_double();
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			double value = parents[0]->get_value(i) * r + parents[1]->get_value(i) * (1.0 - r);
			offsprings[0]->set_value(i, round(value));
			value = parents[1]->get_value(i) * r + parents[0]->get_value(i) * (1.0 - r);
			offsprings[1]->set_value(i, round(value));
		}
	}
	return offsprings;
}
int IntegerArithmeticCrossover::get_number_of_parents() {
	return 2;
}
int IntegerArithmeticCrossover::get_number_of_children() {
	return 2;
}
std::string IntegerArithmeticCrossover::get_name() {
	return "Integer arithmetic crossover";
}


const double IntegerSimulatedBinaryCrossover::__EPS = 1.0e-14;
IntegerSimulatedBinaryCrossover::IntegerSimulatedBinaryCrossover(double probability, double distribution_index) : Crossover(probability) {
	distribution_index_ = distribution_index;
}
IntegerSimulatedBinaryCrossover::~IntegerSimulatedBinaryCrossover() {
}
std::vector<Solution*>IntegerSimulatedBinaryCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	double value_x1, value_x2, value_x1_initial, value_x2_initial;
	double y1, y2, lower_bound, upper_bound, rand, c1, c2, alpha, beta, betaq;
	if (random_->rand_double() <= probability_) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			value_x1 = parents[0]->get_value(i);
			value_x2 = parents[1]->get_value(i);
			value_x1_initial = value_x1;
			value_x2_initial = value_x2;
			if (random_->rand_double() <= 0.5) {
				if (fabs(value_x1 - value_x2) > __EPS) {
					if (value_x1 < value_x2) {
						y1 = value_x1;
						y2 = value_x2;
					}
					else {
						y1 = value_x2;
						y2 = value_x1;
					}
					lower_bound = parents[0]->get_lower_bound(i);
					upper_bound = parents[0]->get_upper_bound(i);
					rand = random_->rand_double();
					beta = 1.0 + 2.0 * (y1 - lower_bound) / (y2 - y1);
					alpha = 2.0 - pow(beta, -(distribution_index_ + 1.0));
					if (rand <= 1.0 / alpha) {
						betaq = pow(rand * alpha, 1.0 / (distribution_index_ + 1.0));
					}
					else {
						betaq = pow(1.0 / (2.0 - rand * alpha), 1.0 / (distribution_index_ + 1.0));
					}
					c1 = 0.5 * (y1 + y2 - betaq * (y2 - y1));
					beta = 1.0 + 2.0 * (upper_bound - y2) / (y2 - y1);
					alpha = 2.0 - pow(beta, -(distribution_index_ + 1.0));
					if (rand <= 1.0 / alpha) {
						betaq = pow(rand * alpha, 1.0 / (distribution_index_ + 1.0));
					}
					else {
						betaq = pow(1.0 / (2.0 - rand * alpha), 1.0 / (distribution_index_ + 1.0));
					}
					c2 = 0.5 * ((y1 + y2) + betaq * (y2 - y1));
					if (c1 < lower_bound) {
						c1 = lower_bound;
					}
					if (c2 < lower_bound) {
						c2 = lower_bound;
					}
					if (c1 > upper_bound) {
						c1 = upper_bound;
					}
					if (c2 > upper_bound) {
						c2 = upper_bound;
					}
					if (random_->rand_double() <= 0.5) {
						if (std::isnan(c2) || std::isnan(c1)) {
							c2 = value_x1_initial;
							c1 = value_x2_initial;
						}
						offsprings[0]->set_value(i, (int)c2);
						offsprings[1]->set_value(i, (int)c1);
					}
					else {
						if (std::isnan(c2) || std::isnan(c1)) {
							c1 = value_x1_initial;
							c2 = value_x2_initial;
						}
						offsprings[0]->set_value(i, (int)c1);
						offsprings[1]->set_value(i, (int)c2);
					}
				}
				else {
					offsprings[0]->set_value(i, value_x1);
					offsprings[1]->set_value(i, value_x2);
				}
			}
			else {
				offsprings[0]->set_value(i, value_x1);
				offsprings[1]->set_value(i, value_x2);
			}
		}
	}
	return offsprings;
}
int IntegerSimulatedBinaryCrossover::get_number_of_parents() {
	return 2;
}
int IntegerSimulatedBinaryCrossover::get_number_of_children() {
	return 2;
}
std::string IntegerSimulatedBinaryCrossover::get_name() {
	return "Integer simulated binary crossover";
}


BinaryArraySinglePointCrossover::BinaryArraySinglePointCrossover(double probability) : Crossover(probability) {
}
BinaryArraySinglePointCrossover::~BinaryArraySinglePointCrossover() {
}
std::vector<Solution*>BinaryArraySinglePointCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		int total_number_of_bits = 0;
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			total_number_of_bits += ((BinaryArray*)(parents[0]->variables_[i]))->get_number_of_bits();
		}
		int crossover_point = random_->rand_int(0, total_number_of_bits - 1);
		int variable_to_cut = 0;
		int bits_count = ((BinaryArray*)(parents[0]->variables_[variable_to_cut]))->get_number_of_bits();
		while (bits_count < (crossover_point + 1)) {
			variable_to_cut += 1;
			bits_count += ((BinaryArray*)(parents[0]->variables_[variable_to_cut]))->get_number_of_bits();
		}
		int diff = bits_count - crossover_point;
		int crossover_point_in_variable = ((BinaryArray*)(parents[0]->variables_[variable_to_cut]))->get_number_of_bits() - diff;
		BinaryArray* bitset1, * bitset2;
		bitset1 = (BinaryArray*)((parents[0]->variables_[variable_to_cut]))->__copy__();
		bitset2 = (BinaryArray*)((parents[1]->variables_[variable_to_cut]))->__copy__();
		for (int i = crossover_point_in_variable; i < bitset1->get_number_of_bits(); i++) {
			bool swap = bitset1->get_ith(i);
			bitset1->set_ith(i, bitset2->get_ith(i));
			bitset2->set_ith(i, swap);
		}
		delete offsprings[0]->variables_[variable_to_cut];
		delete offsprings[1]->variables_[variable_to_cut];
		offsprings[0]->variables_[variable_to_cut] = bitset1;
		offsprings[1]->variables_[variable_to_cut] = bitset2;
		for (int i = variable_to_cut + 1; i < parents[0]->number_of_variables_; i++) {
			delete offsprings[0]->variables_[i];
			offsprings[0]->variables_[i] = parents[1]->variables_[i]->__copy__();
			delete offsprings[1]->variables_[i];
			offsprings[1]->variables_[i] = parents[0]->variables_[i]->__copy__();
		}
	}
	return offsprings;
}
int BinaryArraySinglePointCrossover::get_number_of_parents() {
	return 2;
}
int BinaryArraySinglePointCrossover::get_number_of_children() {
	return 2;
}
std::string BinaryArraySinglePointCrossover::get_name() {
	return "Binary array single point crossover";
}


BinaryArrayHalfUniformCrossover::BinaryArrayHalfUniformCrossover(double probability) : Crossover(probability) {
}
BinaryArrayHalfUniformCrossover::~BinaryArrayHalfUniformCrossover() {
}
std::vector<Solution*>BinaryArrayHalfUniformCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			BinaryArray* bitset1 = (BinaryArray*)parents[0]->variables_[i];
			BinaryArray* bitset2 = (BinaryArray*)parents[1]->variables_[i];
			for (int bit = 0; bit < bitset1->get_number_of_bits(); bit++) {
				if (random_->rand_double() < 0.5) {
					BinaryArray* offspring_bitset1, * offspring_bitset2;
					offspring_bitset1 = (BinaryArray*)offsprings[0]->variables_[i];
					offspring_bitset2 = (BinaryArray*)offsprings[1]->variables_[i];
					offspring_bitset1->set_ith(bit, bitset2->get_ith(bit));
					offspring_bitset2->set_ith(bit, bitset1->get_ith(bit));
				}
			}
		}
	}
	return offsprings;
}
int BinaryArrayHalfUniformCrossover::get_number_of_parents() {
	return 2;
}
int BinaryArrayHalfUniformCrossover::get_number_of_children() {
	return 2;
}
std::string BinaryArrayHalfUniformCrossover::get_name() {
	return "Binary array half uniform crossover";
}


BinaryRealArrayHalfUniformCrossover::BinaryRealArrayHalfUniformCrossover(double probability) : Crossover(probability) {
}
BinaryRealArrayHalfUniformCrossover::~BinaryRealArrayHalfUniformCrossover() {
}
std::vector<Solution*>BinaryRealArrayHalfUniformCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offsprings = { parents[0]->__copy__() ,parents[1]->__copy__() };
	if (random_->rand_double() < probability_) {
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			BinaryArray* bitset1 = (BinaryArray*)parents[0]->variables_[i];
			BinaryArray* bitset2 = (BinaryArray*)parents[1]->variables_[i];
			for (int bit = 0; bit < bitset1->get_number_of_bits(); bit++) {
				if (random_->rand_double() < 0.5) {
					BinaryArray* offspring_bitset1, * offspring_bitset2;
					offspring_bitset1 = (BinaryArray*)offsprings[0]->variables_[i];
					offspring_bitset2 = (BinaryArray*)offsprings[1]->variables_[i];
					offspring_bitset1->set_ith(bit, bitset2->get_ith(bit));
					offspring_bitset2->set_ith(bit, bitset1->get_ith(bit));
				}
			}
		}
		for (int i = 0; i < parents[0]->number_of_variables_; i++) {
			((BinaryArray*)offsprings[0]->variables_[i])->decode();
			((BinaryArray*)offsprings[1]->variables_[i])->decode();
		}
	}
	return offsprings;
}
int BinaryRealArrayHalfUniformCrossover::get_number_of_parents() {
	return 2;
}
int BinaryRealArrayHalfUniformCrossover::get_number_of_children() {
	return 2;
}
std::string BinaryRealArrayHalfUniformCrossover::get_name() {
	return "Binary real array half uniform crossover";
}


const double AlternativeCrossover::__EPS = 1.0e-14;
AlternativeCrossover::AlternativeCrossover(std::vector<Crossover*>crossover_operator_list) : Crossover(probability_ = 1.0) {
	crossover_operator_list_ = crossover_operator_list;
}
AlternativeCrossover::~AlternativeCrossover() {
	for (int i = 0; i < crossover_operator_list_.size(); i++) {
		delete crossover_operator_list_[i];
		crossover_operator_list_[i] = NULL;
	}
	crossover_operator_list_.clear();
}
std::vector<Solution*>AlternativeCrossover::execute(std::vector<Solution*>parents) {
	std::vector<double>probability_list(crossover_operator_list_.size());
	for (int i = 0; i < crossover_operator_list_.size(); i++) {
		probability_list[i] = crossover_operator_list_[i]->probability_;
	}
	double maximum = 0.0, value = 0.0;
	for (int i = 0; i < probability_list.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = random_->rand_double(0.0, maximum);
	for (int i = 0; i < probability_list.size(); i++) {
		value += probability_list[i];
		if (value >= rand_num) {
			return crossover_operator_list_[i]->execute(parents);
		}
	}
	return parents;
}
int AlternativeCrossover::get_number_of_parents() {
	return 2;
}
int AlternativeCrossover::get_number_of_children() {
	return 2;
}
std::string AlternativeCrossover::get_name() {
	return "Composite crossover";
}


const double CompositeCrossover::__EPS = 1.0e-14;
CompositeCrossover::CompositeCrossover(std::vector<Crossover*>crossover_operator_list) : Crossover(probability_ = 1.0) {
	crossover_operator_list_ = crossover_operator_list;
}
CompositeCrossover::~CompositeCrossover() {
	for (int i = 0; i < crossover_operator_list_.size(); i++) {
		delete crossover_operator_list_[i];
		crossover_operator_list_[i] = NULL;
	}
	crossover_operator_list_.clear();
}
std::vector<Solution*>CompositeCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offspring1, offspring2;
	int number_of_solutions_in_composite_solution = parents[0]->number_of_variables_;
	for (int i = 0; i < number_of_solutions_in_composite_solution; i++) {
		std::vector<Solution*>solutions = { parents[0]->sub_solutions[i] ,parents[1]->sub_solutions[i] };
		std::vector<Solution*>children = crossover_operator_list_[i]->execute(solutions);
		offspring1.push_back(children[0]);
		offspring2.push_back(children[1]);
		children.clear();
		solutions.clear();
	}
	std::vector<Solution*>offsprings = { new CompositeSolution(offspring1) ,new CompositeSolution(offspring2) };
	offspring1.clear();
	offspring2.clear();
	return offsprings;
}
int CompositeCrossover::get_number_of_parents() {
	return 2;
}
int CompositeCrossover::get_number_of_children() {
	return 2;
}
std::string CompositeCrossover::get_name() {
	return "Composite crossover";
}


const double AlternativeCompositeCrossover::__EPS = 1.0e-14;
AlternativeCompositeCrossover::AlternativeCompositeCrossover(std::vector<Crossover*>crossover_operator_list) : Crossover(probability_ = 1.0) {
	crossover_operator_list_ = crossover_operator_list;
}
AlternativeCompositeCrossover::~AlternativeCompositeCrossover() {
	for (int i = 0; i < crossover_operator_list_.size(); i++) {
		delete crossover_operator_list_[i];
		crossover_operator_list_[i] = NULL;
	}
	crossover_operator_list_.clear();
}
std::vector<Solution*>AlternativeCompositeCrossover::execute(std::vector<Solution*>parents) {
	std::vector<Solution*>offspring1, offspring2;
	std::vector<double>probability_list(crossover_operator_list_.size());
	for (int i = 0; i < crossover_operator_list_.size(); i++) {
		probability_list[i] = crossover_operator_list_[i]->probability_;
	}
	double maximum = 0.0, value = 0.0;
	for (int i = 0; i < probability_list.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = random_->rand_double(0.0, maximum);
	for (int i = 0; i < probability_list.size(); i++) {
		value += probability_list[i];
		if (value >= rand_num) {
			std::vector<Solution*>solutions = { parents[0]->sub_solutions[i] ,parents[1]->sub_solutions[i] };
			std::vector<Solution*>children = crossover_operator_list_[i]->execute(solutions);
			offspring1.push_back(children[0]);
			offspring2.push_back(children[1]);
			children.clear();
			solutions.clear();
			rand_num = std::numeric_limits<double>::max();
		}
		else {
			offspring1.push_back(parents[0]->sub_solutions[i]->__copy__());
			offspring2.push_back(parents[1]->sub_solutions[i]->__copy__());
		}
	}
	std::vector<Solution*>offsprings = { new CompositeSolution(offspring1) ,new CompositeSolution(offspring2) };
	offspring1.clear();
	offspring2.clear();
	return offsprings;
}
int AlternativeCompositeCrossover::get_number_of_parents() {
	return 2;
}
int AlternativeCompositeCrossover::get_number_of_children() {
	return 2;
}
std::string AlternativeCompositeCrossover::get_name() {
	return "AlternativeCompositeCrossover";
}