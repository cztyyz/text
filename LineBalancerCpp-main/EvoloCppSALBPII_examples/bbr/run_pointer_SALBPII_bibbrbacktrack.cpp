#include "pointer_SALBPII_bbr_problems.h"
#include "pointer_SALBPI_bbr.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name) {
	clock_t start_computing_time = clock();
	double total_cpu;
	char ct_optimality_verified = 0;
	int search_decide = 0;
	PointerSALBPIIBbrProblem* problem = new PointerSALBPIIBbrProblem(file_path, problem_name);
	int t_sum = 0;
	for (int i = 1; i <= problem->n_tasks; i++) {
		t_sum += problem->t[i];
	}
	int root_ct_lb = (int)ceil(t_sum / (problem->max_n_stations * 1.0));
	for (int i = 1; i <= problem->n_tasks; i++) {
		if (root_ct_lb < problem->t[i]) {
			root_ct_lb = problem->t[i];
		}
	}
	printf("CT lowerbound=%d\n", (int)root_ct_lb);	
	int initial_gap = 0;
	int ct_ub = root_ct_lb + initial_gap;
	int ct = (int)root_ct_lb + initial_gap;
	printf("Cycle time=%d\n", ct);
	problem->ct = ct;
	problem->close_precedence();
	problem->select_search_direction();
	problem->find_successors();
	problem->compute_potentially_dominates();
	problem->compute_positional_weights();
	problem->compute_lb2_values();
	problem->compute_lb3_values();
	problem->compute_descending_order();
	PointerSALBPIBbrBase* branch_and_bound = new PointerSALBPIBbrBase(problem);
	branch_and_bound->run_branch_bound_and_remember(problem->max_n_stations + 1, problem->max_n_stations);
	int ns_ub = branch_and_bound->ns_ub;
	delete branch_and_bound;
	branch_and_bound = NULL;
	problem_ = NULL;
	while (ns_ub > problem->max_n_stations) {
		initial_gap += 1;
		PointerSALBPIIBbrProblem* problem_ = new PointerSALBPIIBbrProblem(file_path, problem_name);
		ct_ub = root_ct_lb + initial_gap;
		ct = root_ct_lb + initial_gap;
		printf("Cycle time=%d\n", ct);
		problem_->ct = ct;
		problem_->close_precedence();
		problem_->select_search_direction();
		problem_->find_successors();
		problem_->compute_potentially_dominates();
		problem_->compute_positional_weights();
		problem_->compute_lb2_values();
		problem_->compute_lb3_values();
		problem_->compute_descending_order();
		PointerSALBPIBbrBase* branch_and_bound = new PointerSALBPIBbrBase(problem_, 10);
		branch_and_bound->run_branch_bound_and_remember(problem_->max_n_stations + 1, problem_->max_n_stations);
		ns_ub = branch_and_bound->ns_ub;
		delete branch_and_bound;
		branch_and_bound = NULL;
		problem_ = NULL;
	}
	search_decide = 1;
	while (1) {
		if (initial_gap > 0) { initial_gap -= 1; }
		else {
			ct_optimality_verified = 1;
			break;
		}
		if (ct_optimality_verified) {
			break;
		}
		PointerSALBPIIBbrProblem* problem_ = new PointerSALBPIIBbrProblem(file_path, problem_name);
		ct = root_ct_lb + initial_gap;
		printf("Cycle time=%d\n", ct);
		problem_->ct = ct;
		problem_->close_precedence();
		problem_->select_search_direction();
		problem_->find_successors();
		problem_->compute_potentially_dominates();
		problem_->compute_positional_weights();
		problem_->compute_lb2_values();
		problem_->compute_lb3_values();
		problem_->compute_descending_order();
		PointerSALBPIBbrBase* branch_and_bound = new PointerSALBPIBbrBase(problem_, 3600, 1, 2, 1, 100000);
		branch_and_bound->run_branch_bound_and_remember(problem_->max_n_stations + 1, problem_->max_n_stations);
		ns_ub = branch_and_bound->ns_ub;
		delete branch_and_bound;
		branch_and_bound = NULL;
		problem_ = NULL;
		if (ns_ub <= problem_->max_n_stations) {
			ct_ub = ct;
			if (ct == root_ct_lb) {
				ct_optimality_verified = 1;
				delete problem_;
				problem_ = NULL;
				break;
			}
		}
		else {
			if (branch_and_bound->optimality_verified_ == 1) {
				if (root_ct_lb < ct + 1) root_ct_lb = ct + 1;
				if (ct_ub == (ct + 1)) ct_optimality_verified = 1;
				delete problem_;
				problem_ = NULL;
				break;
			}
			delete problem_;
			problem_ = NULL;
			break;
		}
		if (ct <= root_ct_lb) {
			delete problem_;
			problem_ = NULL;
			break;
		}
		delete problem_;
		problem_ = NULL;
	}
	total_cpu = (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%d\t%d\t%d\t%d\t%d\t%.4f\n", problem->n_tasks, problem->max_n_stations, (int)root_ct_lb, ct_ub, ct_optimality_verified, total_cpu);
	fclose(fs);
	delete problem;
	problem = NULL;
}

int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP2_by_Scholl/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"BBR","BS",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int num_run = 0; num_run < num_of_runs; num_run++) {
				select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index]);
			}
		}
	}
}


