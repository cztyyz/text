#include "SALBPI_bbrbacktrack.h"

SALBPIMemoryBase::SALBPIMemoryBase(ALBPIBase* problem) :SwarmRoot(problem) {
	problem_ = (ALBPIBase*)problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	dominates = problem_->dominates;
	descending_order = problem_->descending_order;
	sorted_task_times = problem_->sorted_task_times;
}
SALBPIMemoryBase::~SALBPIMemoryBase() {
}
void SALBPIMemoryBase::initialize_bbr_memory() {	
	first_state_ = 0;
	last_state_ = -1;
	beam_time_num_ = 0;
	selected_station_ = 0;
	n_in_hash_table_ = 0;
	state_space_exceeded_ = 0;
	optimality_verified_ = 1;
	hash_table_.resize(Hash_Size);
	for (int i = 0; i < Hash_Size; i++) {
		hash_table_[i].state_index = -1;
	}
	switch (search_strategy_) {
	case 1:
		cbfs_heaps_.resize(n_tasks + 1);
		break;
	case 2:
		cbfs_heaps_.resize(n_tasks + 1);
		break;
	case 3:
		cbfs_heaps_.resize(n_tasks + 1);
		break;
	case 4:
		break;
	case 5:
		break;
	case 6:
		break;
	default:
		std::cout << "Unknown search strategy" << std::endl;
		exit(1);
		break;
	}
}
void SALBPIMemoryBase::free_bbr_memory() {
	first_state_ = 0;
	last_state_ = -1;
	states_.clear();
	hash_table_.clear();
	switch (search_strategy_) {
	case 1:
		for (int i = 0; i < cbfs_heaps_.size(); i++) { cbfs_heaps_[i].clear(); }
		cbfs_heaps_.clear();
		break;
	case 2:
		for (int i = 0; i < cbfs_heaps_.size(); i++) { cbfs_heaps_[i].clear(); }
		cbfs_heaps_.clear();
		break;
	case 3:
		for (int i = 0; i < cbfs_heaps_.size(); i++) { cbfs_heaps_[i].clear(); }
		cbfs_heaps_.clear();
		break;
	case 4:
		bfs_heap_.clear();
		break;
	case 5:
		bfs_heap_.clear();
		break;
	case 6:
		break;
	default:
		std::cout << "Unknown search strategy" << std::endl; exit(1);
		break;
	}
}
void SALBPIMemoryBase::store_state(BacktrackInformation partial_solution) {
	last_state_ += 1;
	if ((int)states_.size() >= State_Space) {
		optimality_verified_ = 0;
		state_space_exceeded_ = 1;
		std::cout << "Out of space for states_" << std::endl;
		return;
	}
	num_of_stored_states_ += 1;
	State state_temp;
	state_temp.open = partial_solution.open;
	state_temp.ns_lb = partial_solution.ns_lb;
	state_temp.previous = partial_solution.previous;
	state_temp.n_stations = partial_solution.n_stations;
	state_temp.assigned_tasks = partial_solution.assigned_tasks;
	states_.push_back(state_temp);
}
BacktrackInformation SALBPIMemoryBase::get_partial_solution_information(int state_index) {
	BacktrackInformation partial_solution;
	partial_solution.degrees = problem_->root_degrees;
	partial_solution.hash_value = 0;
	partial_solution.idle_time = 0;
	uint64_t sub_hash_value = 0;
	int used_time, task;
	while (states_[state_index].previous >= 0) {
		used_time = 0;
		for (int i = 0; i < states_[state_index].assigned_tasks.size(); i++) {
			task = states_[state_index].assigned_tasks[i];
			partial_solution.degrees[task] = -1;
			used_time += t[task];
			sub_hash_value += hash_values[task];
			sub_hash_value = sub_hash_value % Hash_Size;
			for (int j = 0; j < successors[task].size(); j++) {
				if (partial_solution.degrees[successors[task][j]] != -1) {
					partial_solution.degrees[successors[task][j]] -= 1;
				}
			}
		}
		partial_solution.idle_time += (ct - used_time);
		state_index = states_[state_index].previous;
	}
	partial_solution.hash_value = sub_hash_value % Hash_Size;
	return partial_solution;
}
int SALBPIMemoryBase::find_or_insert_state(BacktrackInformation partial_solution) {
	if (n_in_hash_table_ >= Hash_Size - 1) {
		optimality_verified_ = 0;
		std::cout << "Hash table is full" << std::endl;
		exit(1);
	}
	int state_index_copy = partial_solution.hash_value, state_index;
	while ((state_index = hash_table_[state_index_copy].state_index) != -1) {
		BacktrackInformation backtrack_info = get_partial_solution_information(state_index);
		if (backtrack_info.degrees == partial_solution.degrees) {
			if (partial_solution.n_stations < states_[state_index].n_stations) {
				states_[state_index].n_stations = partial_solution.n_stations;
				states_[state_index].ns_lb = partial_solution.ns_lb;
				states_[state_index].previous = partial_solution.previous;
				states_[state_index].assigned_tasks = partial_solution.assigned_tasks;
				state_status_ = 3;
				if (states_[state_index].open == 0) {
					states_[state_index].open = partial_solution.open;
					switch (search_strategy_) {
					case 1:
						insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 0);
						break;
					case 2:
						insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 0);
						break;
					case 3:
						insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 0);
						break;
					case 4:
						insert_into_hash_table_and_store_state(0, partial_solution, 0);
						break;
					case 5:
						insert_into_hash_table_and_store_state(0, partial_solution, 0);
						break;
					case 6:
						break;
					default:
						std::cout << "Unknown search strategy" << std::endl; exit(1);
						break;
					}
				}
			}
			else if (partial_solution.n_stations == states_[state_index].n_stations) {
				state_status_ = 2;
			}
			else {
				state_status_ = 1;
			}
			return state_index;
		}
		else {
			state_index_copy = (state_index_copy + 1) % Hash_Size;
		}
	}
	switch (search_strategy_) {
	case 1:
		insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 1);
		break;
	case 2:
		insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 1);
		break;
	case 3:
		insert_into_hash_table_and_store_state(partial_solution.n_stations, partial_solution, 1);
		break;
	case 4:
		insert_into_hash_table_and_store_state(0, partial_solution, 1);
		break;
	case 5:
		insert_into_hash_table_and_store_state(0, partial_solution, 1);
		break;
	case 6:
		store_state(partial_solution);
		break;
	default:
		std::cout << "Unknown search strategy" << std::endl;
		exit(1);
		break;
	}
	state_status_ = 0;
	state_index = (int)states_.size() - 1;
	hash_table_[state_index_copy].state_index = state_index;
	n_in_hash_table_ += 1;
	return state_index;
}
int SALBPIMemoryBase::select_best_state_return_index() {
	int state_index;
	switch (search_strategy_) {
	case 1: state_index = -1;
		if (beam_time_num_ >= beam_width_) {
			selected_station_ = (selected_station_ + 1) % ns_ub_;
			beam_time_num_ = 0;
		}
		for (int i = 1; i <= 2 * ns_ub_; i++) {
			if (cbfs_heaps_[selected_station_].size() > 0) {
				state_index = delete_min_state(selected_station_);
				return state_index;
			}
			else {
				selected_station_ = (selected_station_ + 1) % ns_ub_;
				beam_time_num_ = 0;
			}
		}
		return state_index;
		break;
	case 2: state_index = -1;
		if (beam_time_num_ >= beam_width_) {
			selected_station_ = (selected_station_ + 1) % ns_ub_;
			beam_time_num_ = 0;
		}
		for (int i = 1; i <= 2 * ns_ub_; i++) {
			if (cbfs_heaps_[(selected_station_ + 1) % ns_ub_].size() > 100000) {
				selected_station_ = (selected_station_ + 1) % ns_ub_;
			}
			else
				if (cbfs_heaps_[selected_station_].size() > 0) {
					state_index = delete_min_state(selected_station_);
					return state_index;
				}
				else {
					selected_station_ = (selected_station_ + 1) % ns_ub_;
					beam_time_num_ = 0;
				}
		}
		return state_index;
		break;
	case 3: state_index = -1;
		if (beam_time_num_ >= beam_width_) {
			selected_station_ = (selected_station_ + 1) % ns_ub_;
			beam_time_num_ = 0;
		}
		for (int i = 1; i <= 2 * ns_ub_; i++) {
			if (cbfs_heaps_[selected_station_].size() > 0) {
				state_index = delete_min_state(selected_station_);
				return state_index;
			}
			else {
				selected_station_ = (selected_station_ + 1) % ns_ub_;
				beam_time_num_ = 0;
			}
		}
		return state_index;
		break;
	case 4: state_index = -1;
		if (bfs_heap_.size() > 0) {
			state_index = delete_min_state(0);
		}
		return state_index;
		break;
	case 5: state_index = -1;
		if (bfs_heap_.size() > 0) {
			state_index = delete_min_state(0);
		}
		return state_index;
		break;
	case 6:
		if (first_state_ > last_state_) {
			state_index = -1;
		}
		else {
			state_index = first_state_;
			first_state_ += 1;
		}
		return state_index;
		break;
	default:
		std::cout << "Unknown search strategy" << std::endl;
		exit(1);
		break;
	}
}
void SALBPIMemoryBase::insert_into_hash_table_and_store_state(int m, BacktrackInformation partial_solution, int add_to_states) {
	heap_record heap_record_temp;
	switch (search_strategy_) {
	case 1:
		store_state(partial_solution);
		heap_record_temp.state_index = (int)states_.size() - 1;
		heap_record_temp.state_score = partial_solution.state_score;
		cbfs_heaps_[m].push_back(heap_record_temp);
		sift_up_state(m, (int)cbfs_heaps_[m].size());
		break;
	case 2:
		store_state(partial_solution);
		heap_record_temp.state_index = (int)states_.size() - 1;
		heap_record_temp.state_score = partial_solution.state_score;
		cbfs_heaps_[m].push_back(heap_record_temp);
		sift_up_state(m, (int)cbfs_heaps_[m].size());
		break;
	case 3:
		store_state(partial_solution);
		heap_record_temp.state_index = (int)states_.size() - 1;
		heap_record_temp.state_score = partial_solution.state_score;
		cbfs_heaps_[m].push_back(heap_record_temp);
		sift_up_state(m, (int)cbfs_heaps_[m].size());
		break;
	case 4:
		store_state(partial_solution);
		heap_record_temp.state_index = (int)states_.size() - 1;
		heap_record_temp.state_score = partial_solution.state_score;
		bfs_heap_.push_back(heap_record_temp);
		sift_up_state(m, (int)bfs_heap_.size());
		break;
	case 5:
		store_state(partial_solution);
		heap_record_temp.state_index = (int)states_.size() - 1;
		heap_record_temp.state_score = partial_solution.state_score;
		bfs_heap_.push_back(heap_record_temp);
		sift_up_state(m, (int)bfs_heap_.size());
		break;
	case 6:
		break;
	default:
		std::cout << "Unknown search strategy" << std::endl;
		exit(1);
		break;
	}
}
int SALBPIMemoryBase::delete_min_state(int m) {
	int state_index;
	switch (search_strategy_) {
	case 1:
		if ((int)cbfs_heaps_[m].size() <= 0) { return -1; }
		state_index = cbfs_heaps_[m].front().state_index;
		cbfs_heaps_[m].front() = cbfs_heaps_[m].back();
		cbfs_heaps_[m].pop_back();
		sift_down_state(m, 1);
		return state_index;
		break;
	case 2:
		if ((int)cbfs_heaps_[m].size() <= 0) { return -1; }
		state_index = cbfs_heaps_[m].front().state_index;
		cbfs_heaps_[m].front() = cbfs_heaps_[m].back();
		cbfs_heaps_[m].pop_back();
		sift_down_state(m, 1);
		return state_index;
		break;
	case 3:
		if ((int)cbfs_heaps_[m].size() <= 0) { return -1; }
		state_index = cbfs_heaps_[m].front().state_index;
		cbfs_heaps_[m].front() = cbfs_heaps_[m].back();
		cbfs_heaps_[m].pop_back();
		sift_down_state(m, 1);
		return state_index;
		break;
	case 4:
		if ((int)bfs_heap_.size() <= 0) return -1;
		state_index = bfs_heap_.front().state_index;
		bfs_heap_.front() = bfs_heap_.back();
		bfs_heap_.pop_back();
		sift_down_state(0, 1);
		return state_index;
		break;
	case 5:
		if ((int)bfs_heap_.size() <= 0) return -1;
		state_index = bfs_heap_.front().state_index;
		bfs_heap_.front() = bfs_heap_.back();
		bfs_heap_.pop_back();
		sift_down_state(0, 1);
		return state_index;
		break;
	case 6:
		return 0;
		break;
	default:
		return 0;
		exit(1);
		break;
	}
}
void SALBPIMemoryBase::sift_up_state(int m, int k) {
	int k2;
	switch (search_strategy_) {
	case 1:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k - 1].state_score)) {
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k / 2;
		}
		break;
	case 2:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k - 1].state_score)) {
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k / 2;
		}
		break;
	case 3:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k - 1].state_score)) {
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k / 2;
		}
		break;
	case 4:
		k2 = k / 2;
		while ((k > 1) && (bfs_heap_[k2 - 1].state_score > bfs_heap_[k - 1].state_score)) {
			std::swap(bfs_heap_[k - 1], bfs_heap_[k2 - 1]);
			k = k2;
			k2 = k / 2;
		};
		break;
	case 5:
		k2 = k / 2;
		while ((k > 1) && (bfs_heap_[k2 - 1].state_score > bfs_heap_[k - 1].state_score)) {
			std::swap(bfs_heap_[k - 1], bfs_heap_[k2 - 1]);
			k = k2;
			k2 = k / 2;
		};
		break;
	case 6:
		break;
	default:
		exit(1);
		break;
	}
}
void SALBPIMemoryBase::sift_down_state(int m, int k) {
	int k2, n_in_heap;
	switch (search_strategy_) {
	case 1:
		n_in_heap = (int)cbfs_heaps_[m].size();
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k2].state_score)) { k2 += 1; }
			if (!(cbfs_heaps_[m][k - 1].state_score > cbfs_heaps_[m][k2 - 1].state_score)) { break; }
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k + k;
		}
		break;
	case 2:
		n_in_heap = (int)cbfs_heaps_[m].size();
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k2].state_score)) { k2 += 1; }
			if (!(cbfs_heaps_[m][k - 1].state_score > cbfs_heaps_[m][k2 - 1].state_score)) { break; }
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k + k;
		}
		break;
	case 3:
		n_in_heap = (int)cbfs_heaps_[m].size();
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2 - 1].state_score > cbfs_heaps_[m][k2].state_score)) { k2 += 1; }
			if (!(cbfs_heaps_[m][k - 1].state_score > cbfs_heaps_[m][k2 - 1].state_score)) { break; }
			std::swap(cbfs_heaps_[m][k - 1], cbfs_heaps_[m][k2 - 1]);
			k = k2;
			k2 = k + k;
		}
		break;
	case 4:
		n_in_heap = (int)bfs_heap_.size();
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (bfs_heap_[k2 - 1].state_score > bfs_heap_[k2].state_score)) { k2 += 1; }
			if (!(bfs_heap_[k - 1].state_score > bfs_heap_[k2 - 1].state_score)) { break; }
			std::swap(bfs_heap_[k - 1], bfs_heap_[k2 - 1]);
			k = k2;
			k2 = k + k;
		}
		break;
	case 5:
		n_in_heap = (int)bfs_heap_.size();
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (bfs_heap_[k2 - 1].state_score > bfs_heap_[k2].state_score)) { k2 += 1; }
			if (!(bfs_heap_[k - 1].state_score > bfs_heap_[k2 - 1].state_score)) { break; }
			std::swap(bfs_heap_[k - 1], bfs_heap_[k2 - 1]);
			k = k2;
			k2 = k + k;
		}
		break;
	case 6:
		break;
	default:
		exit(1);
		break;
	}
}


SALBPIBbrbacktrackBase::SALBPIBbrbacktrackBase(ALBPIBase* problem, double max_seconds, char search_strategy, int beam_width, int max_n_full_loads) :SALBPIMemoryBase(problem) {	
	max_seconds_ = max_seconds;
	//search_strategy = 1 when cyclic_best_first_search;
	//search_strategy = 2 when modified cyclic_best_first_search;
	//search_strategy = 3 when beam search;
	//search_strategy = 4 when best_first_search;
	//search_strategy = 5 when depth_first_search;
	//search_strategy =6 when breadth_first_search;
	search_strategy_ = search_strategy;
	beam_width_ = beam_width;
	max_n_full_loads_ = max_n_full_loads;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	lower_bounding_ = new SALBPILowerBounding(problem);

	int max_successor_num = 0, max_predecessor_num = 0;
	double min_probability, max_probability;
	task_probability.resize(n_tasks);
	rev_task_probability.resize(n_tasks);
	normalized_task_probability.resize(n_tasks);
	rev_normalized_task_probability.resize(n_tasks);
	max_successor_num = *max_element(n_successors.begin(), n_successors.end());
	max_predecessor_num = *max_element(n_predecessors.begin(), n_predecessors.end());
	for (int i = 0; i < n_tasks; i++) {
		task_probability[i] = t[i] / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 0; i < n_tasks; i++) {
		rev_task_probability[i] = t[i] / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
	}
	min_probability = *min_element(task_probability.begin(), task_probability.end());
	max_probability = *max_element(task_probability.begin(), task_probability.end());
	for (int i = 0; i < n_tasks; i++) {
		normalized_task_probability[i] = (task_probability[i] - min_probability + 1) / max_probability;
	}
	min_probability = *min_element(rev_task_probability.begin(), rev_task_probability.end());
	max_probability = *max_element(rev_task_probability.begin(), rev_task_probability.end());
	for (int i = 0; i < n_tasks; i++) {
		rev_normalized_task_probability[i] = (rev_task_probability[i] - min_probability + 1) / max_probability;
	}
}
SALBPIBbrbacktrackBase::~SALBPIBbrbacktrackBase() {
}
void SALBPIBbrbacktrackBase::run_beam_search_with_hoffman_initilization(int ns_ub_copy, int ns_lb_copy) {
	start_computing_time_ = clock();
	hoffman_computing_time_ = 0.0;
	best_first_computing_time_ = 0.0;
	breadth_first_computing_time_ = 0.0;
	beam_search_computing_time_ = 0.0;
	SALBPIHoffmanHeuristic* SALBPI_hoffman_heuristic = new SALBPIHoffmanHeuristic(problem_);
	g_best_ = SALBPI_hoffman_heuristic->modified_hoffman();
	ns_ub_ = (int)g_best_->objectives_[0];
	hoffman_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	delete SALBPI_hoffman_heuristic;
	printf("MHH ns_ub_:%d\tTime:%0.2fs\n", ns_ub_, hoffman_computing_time_);
	if (ns_ub_copy != -1) {
		ns_ub_ = min(ns_ub_, ns_ub_copy);
	}
	if (ns_lb_copy != -1) {
		problem_->root_ns_lb = max(problem_->root_ns_lb, ns_lb_copy);
	}
	if (problem_->root_ns_lb < ns_ub_) {
		if (n_tasks < 1000) {
			beam_width_ = 10;
			max_n_full_loads_ = 5;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 150;
			max_n_full_loads_ = 50;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 50;
			max_n_full_loads_ = 500;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 1500;
			max_n_full_loads_ = 500;
		}
		else {
			beam_width_ = 10;
			max_n_full_loads_ = 5;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 100;
			max_n_full_loads_ = 50;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 50;
			max_n_full_loads_ = 100;
			if (problem_->root_ns_lb < ns_ub_) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
		}
		total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
		if ((total_computing_time_ < max_seconds_) && (problem_->root_ns_lb < ns_ub_)) {
			while (1) {
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
				total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
				if (total_computing_time_ > max_seconds_) {
					break;
				}
				if (problem_->root_ns_lb >= ns_ub_) {
					break;
				}
			}
		}
		printf("End of beam search heuristic\n");
	}
	total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	printf("optimality_verified_ = %d; value = %d; \n", optimality_verified_, ns_ub_);
	if (check_best_solution() == 1) {
		std::cout << "********Feasible best solution********" << std::endl;
	}
	else {
		std::cout << "********Infeasible best solution********" << std::endl;
	}
}
void SALBPIBbrbacktrackBase::run_branch_bound_and_remember(int ns_ub_copy, int ns_lb_copy) {
	start_computing_time_ = clock();
	hoffman_computing_time_ = 0.0;
	best_first_computing_time_ = 0.0;
	breadth_first_computing_time_ = 0.0;
	beam_search_computing_time_ = 0.0;
	SALBPIHoffmanHeuristic* SALBPI_hoffman_heuristic = new SALBPIHoffmanHeuristic(problem_);
	g_best_ = SALBPI_hoffman_heuristic->modified_hoffman();
	ns_ub_ = (int)g_best_->objectives_[0];
	hoffman_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	delete SALBPI_hoffman_heuristic;
	printf("MHH ns_ub_:%d\tTime:%0.2fs\n", ns_ub_, hoffman_computing_time_);
	if (ns_ub_copy != -1) {
		ns_ub_ = min(ns_ub_, ns_ub_copy);
	}
	if (ns_lb_copy != -1) {
		problem_->root_ns_lb = max(problem_->root_ns_lb, ns_lb_copy);
	}
	if (problem_->root_ns_lb < ns_ub_) {
		search_strategy_ = 2;
		beam_width_ = 1;
		best_first_search(ns_ub_);
		printf("End of CBFS exploration\n");
		if (optimality_verified_ == 0) {
			breadth_first_search(ns_ub_);
			printf("End of BrFS exploration\n");
		}
	}
	total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	printf("optimality_verified_ = %d; value = %d; \n", optimality_verified_, ns_ub_);
	if (check_best_solution() == 1) {
		std::cout << "********Feasible best solution********" << std::endl;
	}
	else {
		std::cout << "********Infeasible best solution********" << std::endl;
	}
	if (problem_->reverse_direction == 1) {
		for (int i = 0; i < n_tasks; i++) {
			g_best_->set_value(n_tasks - 1 - i, (short)g_best_->objectives_[0] - (int)g_best_->get_value(i));
		}
	}
}
void SALBPIBbrbacktrackBase::beam_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	optimality_verified_ = 0;
	int state_index_copy, i, ns_lb;
	BacktrackInformation partial_solution;
	partial_solution.open = 1;
	partial_solution.state_score = 0.0;
	partial_solution.n_stations = 0;
	partial_solution.ns_lb = problem_->root_ns_lb;
	partial_solution.idle_time = 0;
	partial_solution.previous = -1;
	partial_solution.hash_value = 0;
	partial_solution.degrees = problem_->root_degrees;
	state_index_copy = find_or_insert_state(partial_solution);
	state_index_copy = select_best_state_return_index();
	for (int m = 1; m <= ns_ub_; m++) {
		beam_time_num_ = 0;
		while (1) {
			beam_time_num_ += 1;
			if (state_index_copy >= 0) {
				BacktrackInformation partial_solution = get_partial_solution_information(state_index_copy);
				states_[state_index_copy].open = 0;
				if (states_[state_index_copy].ns_lb < ns_ub_) {
					num_of_explored_states_ += 1;
					station = states_[state_index_copy].n_stations + 1;
					idle_time = partial_solution.idle_time;
					previous = state_index_copy;
					hash_value = partial_solution.hash_value;
					degrees = partial_solution.degrees;
					if (states_[state_index_copy].ns_lb < ns_ub_) {
						list_of_items.clear();
						for (i = 0; i < n_tasks; i++) {
							if (degrees[i] >= 0) {
								list_of_items.push_back(i);
							}
						}
						ns_lb = states_[state_index_copy].n_stations + lower_bounding_->calculate_lb6(list_of_items);
						states_[state_index_copy].ns_lb = max(ns_lb, states_[state_index_copy].ns_lb);
					}
					if (states_[state_index_copy].ns_lb < ns_ub_) {
						//beam_time_num_ += 1;
						eligible_tasks.clear();
						for (i = 0; i < n_tasks; i++) {
							if (degrees[i] == 0) {
								eligible_tasks.push_back(i);
							}
						}
						assigned_tasks.clear();
						n_full_loads = 0;
						obtain_heuristic_loads_with_bounds_with_number_limit(ct, 0, (int)eligible_tasks.size());
					}
				}
			}
			state_index_copy = -1;
			if (cbfs_heaps_[m].size() > 0) {
				state_index_copy = delete_min_state(m);
			}
			else {
				break;
			}
			if (beam_time_num_ >= beam_width_) {
				break;
			}
		}
		if (problem_->root_ns_lb >= ns_ub_) {
			optimality_verified_ = 1;
			break;
		}
	}
	free_bbr_memory();
	best_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void SALBPIBbrbacktrackBase::best_first_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	int count = 0, state_index_copy, i, ns_lb;
	BacktrackInformation partial_solution;
	partial_solution.open = 1;
	partial_solution.state_score = 0.0;
	partial_solution.n_stations = 0;
	partial_solution.ns_lb = problem_->root_ns_lb;
	partial_solution.idle_time = 0;
	partial_solution.previous = -1;
	partial_solution.hash_value = 0;
	partial_solution.degrees = problem_->root_degrees;
	state_index_copy = find_or_insert_state(partial_solution);
	state_index_copy = select_best_state_return_index();
	while (state_index_copy >= 0) {
		count += 1;
		BacktrackInformation partial_solution = get_partial_solution_information(state_index_copy);
		if (clock() - start_computing_time_ > max_seconds_ * CLOCKS_PER_SEC) {
			std::cout << "Time limit reached" << std::endl;
			optimality_verified_ = 0;
			break;
		}
		if (state_space_exceeded_ == 1) {
			optimality_verified_ = 0;
			break;
		}
		if (count % 10000 == 0) {
			int n_unassigned = 0;
			for (i = 0; i < n_tasks; i++) {
				if (partial_solution.degrees[i] >= 0) {
					n_unassigned += 1;
				}
			}
			printf("%10d, State number:%10d, Unassigned number:%d\n", count, last_state_ + 1, n_unassigned);
		}
		states_[state_index_copy].open = 0;
		if (states_[state_index_copy].ns_lb < ns_ub_) {
			num_of_explored_states_ += 1;
			station = states_[state_index_copy].n_stations + 1;
			idle_time = partial_solution.idle_time;
			previous = state_index_copy;
			hash_value = partial_solution.hash_value;
			degrees = partial_solution.degrees;
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				list_of_items.clear();
				for (i = 0; i < n_tasks; i++) {
					if (degrees[i] >= 0) {
						list_of_items.push_back(i);
					}
				}
				ns_lb = states_[state_index_copy].n_stations + lower_bounding_->calculate_lb6(list_of_items);
				states_[state_index_copy].ns_lb = max(ns_lb, states_[state_index_copy].ns_lb);
			}
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				beam_time_num_ += 1;
				eligible_tasks.clear();
				for (i = 0; i < n_tasks; i++) {
					if (degrees[i] == 0) {
						eligible_tasks.push_back(i);
					}
				}
				assigned_tasks.clear();
				n_full_loads = 0;
				obtain_reduced_loads_with_bounds_with_number_limit(ct, 0, (int)eligible_tasks.size());
			}
		}
		if (problem_->root_ns_lb >= ns_ub_) {
			optimality_verified_ = 1;
			break;
		}
		state_index_copy = select_best_state_return_index();
	}
	free_bbr_memory();
	best_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void SALBPIBbrbacktrackBase::breadth_first_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	search_strategy_ = 6;
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	int count = 0, state_index_copy, i, level = 0, ns_lb;
	BacktrackInformation partial_solution;
	partial_solution.open = 1;
	partial_solution.state_score = 0.0;
	partial_solution.n_stations = 0;
	partial_solution.ns_lb = problem_->root_ns_lb;
	partial_solution.idle_time = 0;
	partial_solution.previous = -1;
	partial_solution.hash_value = 0;
	partial_solution.degrees = problem_->root_degrees;
	state_index_copy = find_or_insert_state(partial_solution);
	state_index_copy = select_best_state_return_index();
	while (state_index_copy >= 0) {
		BacktrackInformation partial_solution = get_partial_solution_information(state_index_copy);
		if (clock() - start_computing_time_ > max_seconds_ * CLOCKS_PER_SEC) {
			std::cout << "Time limit reached" << std::endl;
			optimality_verified_ = 0;
			break;
		}
		if (state_space_exceeded_ == 1) {
			optimality_verified_ = 0;
			break;
		}
		if (states_[state_index_copy].n_stations > level) {
			level = states_[state_index_copy].n_stations;
			printf("BrFS:%2d %10d %10d\n", level, count, last_state_ - first_state_ + 2);
			count = 0;
		}
		if (states_[state_index_copy].open == 1) {
			count += 1;
			num_of_explored_states_ += 1;
			states_[state_index_copy].open = 0;
			station = states_[state_index_copy].n_stations + 1;
			idle_time = partial_solution.idle_time;
			previous = state_index_copy;
			hash_value = partial_solution.hash_value;
			degrees = partial_solution.degrees;
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				list_of_items.clear();
				for (i = 0; i < n_tasks; i++) {
					if (degrees[i] >= 0) {
						list_of_items.push_back(i);
					}
				}
				ns_lb = states_[state_index_copy].n_stations + lower_bounding_->calculate_lb6(list_of_items);
				states_[state_index_copy].ns_lb = max(ns_lb, states_[state_index_copy].ns_lb);
			}
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				eligible_tasks.clear();
				for (i = 0; i < n_tasks; i++) {
					if (degrees[i] == 0) { eligible_tasks.push_back(i); }
				}
				assigned_tasks.clear();
				n_full_loads = 0;
				obtain_reduced_loads_with_bounds_without_number_limit(ct, 0, (int)eligible_tasks.size());
			}
		}
		state_index_copy = select_best_state_return_index();
	}
	free_bbr_memory();
	breadth_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void SALBPIBbrbacktrackBase::obtain_heuristic_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	std::vector<short>sub_degrees;
	uint64_t sub_hash_value;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;
	std::vector<short>eligible_task_set, elite_task_set;
	optimality_verified_ = 0;
	while (n_full_loads < max_n_full_loads_) {
		int sub_remaining_time = remaining_time;
		sub_degrees = degrees;
		assigned_tasks.clear();
		while (1) {
			for (int i = 0; i < n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (t[i] <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if ((n_tasks > 70) && (t[i] == sub_remaining_time)) {
						elite_task_set.push_back(i);
					}
				}
			}
			if ((int)eligible_task_set.size() == 0) {
				break;
			}
			else if ((int)elite_task_set.size() > 0) {
				eligible_task_set = elite_task_set;
			}
			int selected_task;
			if (PseudoRandom::rand_double(0.0, 1.0) < 0.5) {
				selected_task = eligible_task_set[0];
				for (int task_index = 1; task_index < (int)eligible_task_set.size(); task_index++) {
					int j = eligible_task_set[task_index];
					if (normalized_task_probability[selected_task] < normalized_task_probability[j]) {
						selected_task = j;
					}
				}
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int j = eligible_task_set[task_index];
					task_select_probability.push_back(normalized_task_probability[j]);
					task_select_set.push_back(j);
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			eligible_task_set.clear();
			elite_task_set.clear();
			sub_remaining_time = sub_remaining_time - t[selected_task];
			assigned_tasks.push_back(selected_task);
			sub_degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				sub_degrees[j] -= 1;
			}
		}
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (sub_degrees[i] >= 0) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += (int)successors[i].size();
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = idle_time + sub_remaining_time;
			BacktrackInformation partial_solution;
			partial_solution.open = 0;
			partial_solution.state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
			partial_solution.n_stations = station;
			partial_solution.previous = previous;
			partial_solution.ns_lb = ns_ub_;
			partial_solution.degrees = sub_degrees;
			partial_solution.idle_time = sub_idle_time;
			sub_hash_value = hash_value;
			for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
				int i = assigned_tasks[task_index];
				sub_hash_value += hash_values[i];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			partial_solution.hash_value = (unsigned int)sub_hash_value;
			partial_solution.assigned_tasks = assigned_tasks;
			int state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		list_of_items.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (sub_degrees[i] >= 0) list_of_items.push_back(i);
		}
		short ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			continue;
		}
		// Check if a task in this station is potentially dominated by an available task.
		int ii = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (sub_degrees[i] == 0) {
				for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] - t[j] <= sub_remaining_time)) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				break;
			}
		}
		if (ii == 1) {
			continue;
		}
		// Check if there exists a task in the station that has a successor.
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int j = assigned_tasks[task_index];
			if ((int)successors[j].size() > 0) {
				ii = 1;
				break;
			}
		}
		if (ii == 0) {
			for (int i = 0; i < n_tasks; i++) {
				if (sub_degrees[i] >= 0) {
					if ((int)successors[i].size() > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				continue;
			}
		}
		int sub_idle_time = idle_time + sub_remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
		state_score += 0.001 * positional_unassigned + 0.001 * successors_unassigned;
		state_score += (ns_lb - station);
		partial_solution.open = 1;
		partial_solution.state_score = state_score;
		partial_solution.n_stations = station;
		partial_solution.ns_lb = ns_lb;
		partial_solution.previous = previous;
		partial_solution.degrees = sub_degrees;
		partial_solution.idle_time = sub_idle_time;
		sub_hash_value = hash_value;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution.hash_value = (unsigned int)sub_hash_value;
		partial_solution.assigned_tasks = assigned_tasks;
		int state_index = find_or_insert_state(partial_solution);
		if (check_state(state_index) != 1) exit(1);
	}
}
void SALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start_index; ii < end_index; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if (degrees[j] == 0) {
					eligible_tasks.push_back(j);
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			obtain_reduced_loads_with_bounds_with_number_limit(sub_remaining_time, ii + 1, (int)eligible_tasks.size());
			assigned_tasks.pop_back();
			eligible_tasks.erase(eligible_tasks.begin() + end_index, eligible_tasks.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
		if (n_full_loads >= max_n_full_loads_) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		if ((int)assigned_tasks.size() == 0) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += (int)successors[i].size();
				if ((degrees[i] == 0) && (t[i] <= remaining_time)) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = idle_time + remaining_time;
			BacktrackInformation partial_solution;
			partial_solution.open = 0;
			partial_solution.state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
			partial_solution.n_stations = station;
			partial_solution.previous = previous;
			partial_solution.ns_lb = ns_ub_;
			partial_solution.degrees = degrees;
			partial_solution.idle_time = sub_idle_time;
			sub_hash_value = hash_value;
			for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
				int i = assigned_tasks[task_index];
				sub_hash_value += hash_values[i];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			partial_solution.hash_value = (unsigned int)sub_hash_value;
			partial_solution.assigned_tasks = assigned_tasks;
			int state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		list_of_items.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) list_of_items.push_back(i);
		}
		short ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int j = assigned_tasks[task_index];
			if ((int)successors[j].size() > 0) {
				ii = 1;
				break;
			}
		}
		if (ii == 0) {
			for (int i = 0; i < n_tasks; i++) {
				if (degrees[i] >= 0) {
					if ((int)successors[i].size() > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
		state_score += 0.001 * positional_unassigned + 0.001 * successors_unassigned;
		state_score += (ns_lb - station);
		partial_solution.open = 1;
		partial_solution.state_score = state_score;
		partial_solution.n_stations = station;
		partial_solution.ns_lb = ns_lb;
		partial_solution.previous = previous;
		partial_solution.degrees = degrees;
		partial_solution.idle_time = sub_idle_time;
		sub_hash_value = hash_value;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution.hash_value = (unsigned int)sub_hash_value;
		partial_solution.assigned_tasks = assigned_tasks;
		int state_index = find_or_insert_state(partial_solution);
		if (check_state(state_index) != 1) exit(1);
	}
}
void SALBPIBbrbacktrackBase::obtain_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start_index; ii < end_index; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 0; j < n_tasks; j++) {
				if (degrees[j] == 0) { eligible_tasks.push_back(j); }
			}
			int sub_remaining_time = remaining_time - t[i];
			obtain_reduced_loads_with_bounds_without_number_limit(sub_remaining_time, end_index, (int)eligible_tasks.size());
			assigned_tasks.pop_back();
			eligible_tasks.erase(eligible_tasks.begin() + end_index, eligible_tasks.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
		if (n_full_loads >= max_n_full_loads_) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		if ((int)assigned_tasks.size() == 0) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += (int)successors[i].size();
				if ((degrees[i] == 0) && (t[i] <= remaining_time)) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = idle_time + remaining_time;
			BacktrackInformation partial_solution;
			partial_solution.open = 0;
			partial_solution.state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
			partial_solution.n_stations = station;
			partial_solution.previous = previous;
			partial_solution.ns_lb = ns_ub_;
			partial_solution.degrees = degrees;
			partial_solution.idle_time = sub_idle_time;
			sub_hash_value = hash_value;
			for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
				int i = assigned_tasks[task_index];
				sub_hash_value += hash_values[i];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			partial_solution.hash_value = (unsigned int)sub_hash_value;
			partial_solution.assigned_tasks = assigned_tasks;
			int state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		list_of_items.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) list_of_items.push_back(i);
		}
		short ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int j = assigned_tasks[task_index];
			if ((int)successors[j].size() > 0) {
				ii = 1;
				break;
			}
		}
		if (ii == 0) {
			for (int i = 0; i < n_tasks; i++) {
				if (degrees[i] >= 0) {
					if ((int)successors[i].size() > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
		state_score += 0.001 * positional_unassigned + 0.001 * successors_unassigned;
		state_score += (ns_lb - station);
		partial_solution.open = 1;
		partial_solution.state_score = state_score;
		partial_solution.n_stations = station;
		partial_solution.ns_lb = ns_lb;
		partial_solution.previous = previous;
		partial_solution.degrees = degrees;
		partial_solution.idle_time = sub_idle_time;
		sub_hash_value = hash_value;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution.hash_value = (unsigned int)sub_hash_value;
		partial_solution.assigned_tasks = assigned_tasks;
		int state_index = find_or_insert_state(partial_solution);
		if (check_state(state_index) != 1) exit(1);
	}
}
void SALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_without_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start_index; ii < end_index; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if (degrees[j] == 0) {
					eligible_tasks.push_back(j);
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			obtain_reduced_loads_with_bounds_without_number_limit(sub_remaining_time, ii + 1, (int)eligible_tasks.size());
			assigned_tasks.pop_back();
			eligible_tasks.erase(eligible_tasks.begin() + end_index, eligible_tasks.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		if ((int)assigned_tasks.size() == 0) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += (int)successors[i].size();
				if ((degrees[i] == 0) && (t[i] <= remaining_time)) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = idle_time + remaining_time;
			BacktrackInformation partial_solution;
			partial_solution.open = 0;
			partial_solution.state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
			partial_solution.n_stations = station;
			partial_solution.previous = previous;
			partial_solution.ns_lb = ns_ub_;
			partial_solution.degrees = degrees;
			partial_solution.idle_time = sub_idle_time;
			sub_hash_value = hash_value;
			for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
				int i = assigned_tasks[task_index];
				sub_hash_value += hash_values[i];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			partial_solution.hash_value = (unsigned int)sub_hash_value;
			partial_solution.assigned_tasks = assigned_tasks;
			int state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		list_of_items.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) list_of_items.push_back(i);
		}
		short ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int j = assigned_tasks[task_index];
			if ((int)successors[j].size() > 0) {
				ii = 1;
				break;
			}
		}
		if (ii == 0) {
			for (int i = 0; i < n_tasks; i++) {
				if (degrees[i] >= 0) {
					if ((int)successors[i].size() > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
		state_score += 0.001 * positional_unassigned + 0.001 * successors_unassigned;
		state_score += (ns_lb - station);
		partial_solution.open = 1;
		partial_solution.state_score = state_score;
		partial_solution.n_stations = station;
		partial_solution.ns_lb = ns_lb;
		partial_solution.previous = previous;
		partial_solution.degrees = degrees;
		partial_solution.idle_time = sub_idle_time;
		sub_hash_value = hash_value;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution.hash_value = (unsigned int)sub_hash_value;
		partial_solution.assigned_tasks = assigned_tasks;
		int state_index = find_or_insert_state(partial_solution);
		if (check_state(state_index) != 1) exit(1);
	}
}
void SALBPIBbrbacktrackBase::obtain_loads_with_bounds_without_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start_index; ii < end_index; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 0; j < n_tasks; j++) {
				if (degrees[j] == 0) { eligible_tasks.push_back(j); }
			}
			int sub_remaining_time = remaining_time - t[i];
			obtain_loads_with_bounds_without_number_limit(sub_remaining_time, end_index, (int)eligible_tasks.size());
			assigned_tasks.pop_back();
			eligible_tasks.erase(eligible_tasks.begin() + end_index, eligible_tasks.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		if ((int)assigned_tasks.size() == 0) { return; }
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += (int)successors[i].size();
				if ((degrees[i] == 0) && (t[i] <= remaining_time)) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = idle_time + remaining_time;
			BacktrackInformation partial_solution;
			partial_solution.open = 0;
			partial_solution.state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
			partial_solution.n_stations = station;
			partial_solution.previous = previous;
			partial_solution.ns_lb = ns_ub_;
			partial_solution.degrees = degrees;
			partial_solution.idle_time = sub_idle_time;
			sub_hash_value = hash_value;
			for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
				int i = assigned_tasks[task_index];
				sub_hash_value += hash_values[i];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			partial_solution.hash_value = (unsigned int)sub_hash_value;
			partial_solution.assigned_tasks = assigned_tasks;
			int state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		list_of_items.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) list_of_items.push_back(i);
		}
		short ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int j = assigned_tasks[task_index];
			if ((int)successors[j].size() > 0) {
				ii = 1;
				break;
			}
		}
		if (ii == 0) {
			for (int i = 0; i < n_tasks; i++) {
				if (degrees[i] >= 0) {
					if ((int)successors[i].size() > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.1 * n_unassigned;
		state_score += 0.001 * positional_unassigned + 0.001 * successors_unassigned;
		state_score += (ns_lb - station);
		partial_solution.open = 1;
		partial_solution.state_score = state_score;
		partial_solution.n_stations = station;
		partial_solution.ns_lb = ns_lb;
		partial_solution.previous = previous;
		partial_solution.degrees = degrees;
		partial_solution.idle_time = sub_idle_time;
		sub_hash_value = hash_value;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution.hash_value = (unsigned int)sub_hash_value;
		partial_solution.assigned_tasks = assigned_tasks;
		int state_index = find_or_insert_state(partial_solution);
		if (check_state(state_index) != 1) exit(1);
	}
}
int SALBPIBbrbacktrackBase::check_state(int state_index) {
	int t_assigned = 0;
	uint64_t sub_hash_value = 0;
	BacktrackInformation backtrack_info = get_partial_solution_information(state_index);
	for (int i = 0; i < n_tasks; i++) {
		if (backtrack_info.degrees[i] == -1) {
			t_assigned += t[i];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
	}
	if (sub_hash_value != backtrack_info.hash_value) {
		printf("********hash_value is incorrect********\n");
		return 0;
	}
	for (int i = 0; i < n_tasks; i++) {
		if (backtrack_info.degrees[i] >= 0) {
			short degree = 0;
			for (int jj = 0; jj < (int)predecessors[i].size(); jj++) {
				int j = predecessors[i][jj];
				if (backtrack_info.degrees[j] >= 0) {
					degree += 1;
				}
			}
			if (backtrack_info.degrees[i] != degree) {
				printf("********degree of node %d is incorrect********\n", i);
				return 0;
			}
		}
	}
	return 1;
}
void SALBPIBbrbacktrackBase::update_best_solution(int state_index) {
	g_best_->objectives_[0] = states_[state_index].n_stations;
	while (states_[state_index].previous >= 0) {
		int m = states_[state_index].n_stations - 1;
		for (int i = 0; i < states_[state_index].assigned_tasks.size(); i++) {
			int task = states_[state_index].assigned_tasks[i];
			g_best_->set_value(task, m);
		}
		state_index = states_[state_index].previous;
	}
}
int SALBPIBbrbacktrackBase::check_best_solution() {
	int n_stations = (short)g_best_->objectives_[0] - 1;
	std::vector<short>task_station;
	for (int i = 0; i < g_best_->number_of_variables_; i++) {
		task_station.push_back((int)g_best_->get_value(i));
	}
	std::vector<int>ct_times(n_tasks, 0);
	for (int i = 0; i < n_tasks; i++) {
		if ((task_station[i] > n_stations) || (task_station[i] < 0)) {
			printf("task %d is assigned to wrong station\n", i);
			return 0;
		}
	}
	for (int i = 0; i < n_tasks; i++) {
		int m = task_station[i];
		ct_times[m] += t[i];
		for (int task_index = 0; task_index < successors[i].size(); task_index++) {
			int j = successors[i][task_index];
			if (task_station[j] < task_station[i]) {
				printf("Successor of %d is assigned to an earlier station\n", i);
				return 0;
			}
		}
	}
	for (int m = 0; m < n_stations; m++) {
		if (ct_times[m] > ct) {
			std::cout << "********ct time is violated********" << std::endl;
			return 0;
		}
	}
	task_station.clear();
	ct_times.clear();
	return 1;
}