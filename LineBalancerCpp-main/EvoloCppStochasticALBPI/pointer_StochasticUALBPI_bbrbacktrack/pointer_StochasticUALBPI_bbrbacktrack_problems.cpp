#include "pointer_StochasticUALBPI_bbrbacktrack_problems.h"

PointerStochasticUALBPIBbrbacktrackBaseProblem::PointerStochasticUALBPIBbrbacktrackBaseProblem(std::string file_path, std::string filename, int variance_type, double z_alpha) :PointerStochasticALBPIBase() {
	problem_name_ = "SimpleALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	reverse_direction = 0;
	seed = 3.1567;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;
	__read_instance_from_file(file_path, filename);
}
PointerStochasticUALBPIBbrbacktrackBaseProblem::~PointerStochasticUALBPIBbrbacktrackBaseProblem() {
	for (int j = 1; j <= n_tasks; j++) {
		delete[] imm_precedence_matrix[j];
		delete[] all_precedence_matrix[j];
		delete[] dominates[j];
		delete[] rev_dominates[j];
		delete[] successors[j];
		delete[] predecessors[j];
	}
	delete[] imm_precedence_matrix;
	delete[] all_precedence_matrix;
	delete[] dominates;
	delete[] rev_dominates;
	delete[] predecessors;
	delete[] successors;
	delete[] t;
	delete[] variance;
	delete[] n_successors;
	delete[] n_predecessors;
	delete[] positional_weight;
	delete[] rev_positional_weight;
	delete[] hash_values;
	delete[] lb2_values;
	delete[] lb3_values;
	delete[] sorted_task_times;
	delete[] descending_order;
	delete[] root_degrees;
	delete[] rev_root_degrees;
}
void PointerStochasticUALBPIBbrbacktrackBaseProblem::__read_instance_from_file(std::string file_path, std::string filename) {
	file_path_ = file_path; 
	filename_ = filename;
	std::string file_path_and_name = file_path_ + filename;
	std::ifstream input(file_path_and_name);
	if (!input) {
		printf("Unable to open for input\n"); exit(1);
	}
	std::string line;
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> n_tasks;
		printf("task number=%d\n", n_tasks);
		break;
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> ct;
		printf("cycle time=%d\n", ct);
		break;
	}
	/*while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		break;
	}*/
	//Shielded Read OS ÆÁ±Î¶ÁÈ¡OSÐÅÏ¢
	t = new int[n_tasks + 1];
	t[0] = n_tasks;
	variance = new double[n_tasks + 1];
	variance[0] = n_tasks;
	for (int i = 1; i <= n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		if (variance_type == 1) {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i];
		}
		else {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i] >> variance[i];
		}
	}
	imm_precedence_matrix = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		imm_precedence_matrix[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			imm_precedence_matrix[i][j] = 0;
		}
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream sline(line);
		int i, j;
		sline >> i; sline.ignore(); sline >> j;
		if ((i == j) || (i < 1) || (i > n_tasks) || (j < 1) || (j > n_tasks)) {
			fprintf(stderr, "Error reading predecessors.\n");
			return;
		}
		imm_precedence_matrix[i][j] = 1;
	}
	seed = 3.1567;
	hash_values = new int[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		hash_values[i] = randomize(Hash_Size) - 1;
	}
	//input_true_low_bound();
	close_precedence();
	find_successors();
	compute_potentially_dominates();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	compute_descending_order();
}
void PointerStochasticUALBPIBbrbacktrackBaseProblem::input_true_low_bound(void) {
}

