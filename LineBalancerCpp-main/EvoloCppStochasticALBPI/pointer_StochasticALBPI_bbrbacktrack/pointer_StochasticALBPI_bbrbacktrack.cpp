#include "pointer_StochasticALBPI_bbrbacktrack.h"

PointerStochasticALBPIBbrbacktrackBaseMemoryBase::PointerStochasticALBPIBbrbacktrackBaseMemoryBase(PointerStochasticALBPIBase* problem) :SwarmRoot(problem) {
	problem_ = problem;
	z_alpha = problem_->z_alpha;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	dominates = problem_->dominates;
	rev_dominates = problem_->rev_dominates;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	lb2_values = problem_->lb2_values;
	lb3_values = problem_->lb3_values;
	descending_order = problem_->descending_order;
	sorted_task_times = problem_->sorted_task_times;
}
PointerStochasticALBPIBbrbacktrackBaseMemoryBase::~PointerStochasticALBPIBbrbacktrackBaseMemoryBase() {
}
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::initialize_bbr_memory() {
	first_state_ = 0;
	last_state_ = -1;
	beam_time_num_ = 0;
	selected_station_ = 0;
	n_in_hash_table_ = 0;
	state_space_exceeded_ = 0;
	optimality_verified_ = 1;
	states_ = new BackState[State_Space + 1];
	hash_table_ = new hash_record[Hash_Size];
	for (int i = 0; i < Hash_Size; i++) {
		hash_table_[i].state_index = -1;
	}

	int initial_heap_size = 100000;
	switch (search_strategy_) {
	case 1:
		cbfs_heaps_ = new heap_record * [n_tasks + 1];
		heap_sizes_ = new int[n_tasks + 1];
		for (int i = 0; i <= ns_ub_; i++) {
			heap_sizes_[i] = initial_heap_size;
			cbfs_heaps_[i] = new heap_record[initial_heap_size + 1];
			cbfs_heaps_[i][0].state_index = 0;
		}
		for (int i = ns_ub_ + 1; i <= n_tasks; i++) {
			cbfs_heaps_[i] = new heap_record[1];
		}
		break;
	case 2:
		cbfs_heaps_ = new heap_record * [n_tasks + 1];
		heap_sizes_ = new int[n_tasks + 1];
		for (int i = 0; i <= ns_ub_; i++) {
			heap_sizes_[i] = initial_heap_size;
			cbfs_heaps_[i] = new heap_record[initial_heap_size + 1];
			cbfs_heaps_[i][0].state_index = 0;
		}
		for (int i = ns_ub_ + 1; i <= n_tasks; i++) {
			cbfs_heaps_[i] = new heap_record[1];
		}
		break;
	case 3:
		cbfs_heaps_ = new heap_record * [n_tasks + 1];
		heap_sizes_ = new int[n_tasks + 1];
		for (int i = 0; i <= ns_ub_; i++) {
			heap_sizes_[i] = initial_heap_size;
			cbfs_heaps_[i] = new heap_record[initial_heap_size + 1];
			cbfs_heaps_[i][0].state_index = 0;
		}
		for (int i = ns_ub_ + 1; i <= n_tasks; i++) {
			cbfs_heaps_[i] = new heap_record[1];
		}
		break;
	case 4:
		heap_sizes_ = new int[1];
		bfs_heap_ = new heap_record[State_Space + 1];
		heap_sizes_[0] = initial_heap_size;
		bfs_heap_[0].state_index = 0;
		break;
	case 5:
		heap_sizes_ = new int[1];
		bfs_heap_ = new heap_record[State_Space + 1];
		heap_sizes_[0] = initial_heap_size;
		bfs_heap_[0].state_index = 0;
		break;
	case 6:
		break;
	default:
		exit(1);
		break;
	}
}
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::free_bbr_memory() {
	first_state_ = 0;
	last_state_ = -1;
	for (int i = 0; i <= last_state_; ++i) {
		delete[] states_[i].assigned_tasks;
		delete[] states_[i].assigned_tasks_side;
	}
	delete[] states_;
	delete[] hash_table_;

	switch (search_strategy_) {
	case 1:
		for (int i = 0; i <= n_tasks; i++) {
			delete cbfs_heaps_[i];
		}
		delete[] cbfs_heaps_;
		delete[] heap_sizes_;
		break;
	case 2:
		for (int i = 0; i <= n_tasks; i++) {
			delete cbfs_heaps_[i];
		}
		delete[] cbfs_heaps_;
		delete[] heap_sizes_;
		break;
	case 3:
		for (int i = 0; i <= n_tasks; i++) {
			delete cbfs_heaps_[i];
		}
		delete[] cbfs_heaps_;
		delete[] heap_sizes_;
		break;
	case 4:
		delete bfs_heap_;
		delete[] heap_sizes_;
		break;
	case 5:
		delete bfs_heap_;
		delete[] heap_sizes_;
		break;
	case 6:
		break;
	default:
		exit(1);
		break;
	}
}
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::store_state(PartialSolution* partial_solution) {
	last_state_ += 1;
	if (last_state_ >= State_Space) {
		optimality_verified_ = 0;
		state_space_exceeded_ = 1;
		fprintf(stderr, "Out of space for states_\n");
		printf("Verified_optimality = %d; value = %d\n", optimality_verified_, ns_ub_);
		return;
	}
	num_of_stored_states_ += 1;
	states_[last_state_].open = partial_solution->open;
	states_[last_state_].n_stations = partial_solution->n_stations;
	states_[last_state_].ns_lb = partial_solution->ns_lb;
	states_[last_state_].previous = partial_solution->previous;
	states_[last_state_].assigned_tasks = new short[(int)partial_solution->assigned_tasks[0] + 1];
	states_[last_state_].assigned_tasks_side = new char[(int)partial_solution->assigned_tasks[0] + 1];
	for (int i = 0; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
		states_[last_state_].assigned_tasks[i] = partial_solution->assigned_tasks[i];
	}
	for (int i = 1; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
		states_[last_state_].assigned_tasks_side[i] = partial_solution->task_side[partial_solution->assigned_tasks[i]];
	}
}
BacktrackInformation* PointerStochasticALBPIBbrbacktrackBaseMemoryBase::get_partial_solution_information(int state_index) {
	BacktrackInformation* backtrack_info = new BacktrackInformation;
	backtrack_info->degrees = new short[n_tasks + 1];
	backtrack_info->rev_degrees = new short[n_tasks + 1];
	backtrack_info->task_side = new char[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		backtrack_info->degrees[i] = problem_->root_degrees[i];
		backtrack_info->rev_degrees[i] = problem_->rev_root_degrees[i];
		backtrack_info->task_side[i] = -1;
	}
	backtrack_info->hash_value = 0;
	backtrack_info->idle_time = 0;
	uint64_t sub_hash_value = 0;
	while (states_[state_index].previous >= 0) {
		int used_time = 0;
		for (int i = 1; i <= states_[state_index].assigned_tasks[0]; ++i) {
			int task = states_[state_index].assigned_tasks[i];
			backtrack_info->task_side[task] = states_[state_index].assigned_tasks_side[i];
			used_time += t[task];
			sub_hash_value += hash_values[task];
			sub_hash_value = sub_hash_value % Hash_Size;
			if (backtrack_info->task_side[task] == 1) {
				backtrack_info->degrees[task] -= 1;
				for (int task_index = 1; task_index <= successors[task][0]; ++task_index) {
					--backtrack_info->degrees[successors[task][task_index]];
				}
			}
			else {
				backtrack_info->rev_degrees[task] -= 1;
				for (int task_index = 1; task_index <= predecessors[task][0]; ++task_index) {
					--backtrack_info->rev_degrees[predecessors[task][task_index]];
				}
			}
		}
		backtrack_info->idle_time += (ct - used_time);
		state_index = states_[state_index].previous;
	}
	backtrack_info->hash_value = sub_hash_value % Hash_Size;
	return backtrack_info;
}
int PointerStochasticALBPIBbrbacktrackBaseMemoryBase::find_or_insert_state(PartialSolution* partial_solution) {
	if (n_in_hash_table_ >= Hash_Size - 1) {
		optimality_verified_ = 0;
		fprintf(stderr, "Hash table is full\n");
		exit(1);
	}
	int state_index, state_index_copy = partial_solution->hash_value;
	while ((state_index = hash_table_[state_index_copy].state_index) != -1) {
		BacktrackInformation* backtrack_info = get_partial_solution_information(state_index);
		if ((memcmp(backtrack_info->degrees + 1, partial_solution->degrees + 1, n_tasks * sizeof(short)) == 0) && (memcmp(backtrack_info->rev_degrees + 1, partial_solution->rev_degrees + 1, n_tasks * sizeof(short)) == 0)) {
			if (partial_solution->n_stations < states_[state_index].n_stations) {
				states_[state_index].n_stations = partial_solution->n_stations;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				states_[state_index].previous = partial_solution->previous;
				delete[] states_[state_index].assigned_tasks;
				delete[] states_[state_index].assigned_tasks_side;
				states_[state_index].assigned_tasks = new short[(int)partial_solution->assigned_tasks[0] + 1];
				states_[state_index].assigned_tasks_side = new char[(int)partial_solution->assigned_tasks[0] + 1];
				for (int i = 0; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
					states_[state_index].assigned_tasks[i] = partial_solution->assigned_tasks[i];
				}
				for (int i = 1; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
					states_[state_index].assigned_tasks_side[i] = partial_solution->task_side[partial_solution->assigned_tasks[i]];
				}
				state_status_ = 3;
				if (states_[state_index].open == 0) {
					states_[state_index].open = partial_solution->open;
					switch (search_strategy_) {
					case 1:
						insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 0);
						break;
					case 2:
						insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 0);
						break;
					case 3:
						insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 0);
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
						fprintf(stderr, "Unknown search_strategy_ in find_or_insert_state\n");
						exit(1);
						break;
					}
				}
			}
			else if (partial_solution->n_stations == states_[state_index].n_stations) {
				state_status_ = 2;
			}
			else {
				state_status_ = 1;
			}
			delete backtrack_info;
			return state_index;
		}
		else {
			state_index_copy = (state_index_copy + 1) % Hash_Size;
		}
		delete backtrack_info;
	}
	switch (search_strategy_) {
	case 1:
		insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 1);
		break;
	case 2:
		insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 1);
		break;
	case 3:
		insert_into_hash_table_and_store_state(partial_solution->n_stations, partial_solution, 1);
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
		fprintf(stderr, "Unknown search_strategy_ in find_or_insert_state\n");
		exit(1);
		break;
	}
	state_status_ = 0;
	state_index = last_state_;
	hash_table_[state_index_copy].state_index = state_index;
	n_in_hash_table_ += 1;
	return state_index;
}
int PointerStochasticALBPIBbrbacktrackBaseMemoryBase::select_best_state_return_index() {
	int state_index;
	switch (search_strategy_) {
	case 1: state_index = -1;
		if (beam_time_num_ >= beam_width_) {
			selected_station_ = (selected_station_ + 1) % ns_ub_;
			beam_time_num_ = 0;
		}
		for (int i = 1; i <= 2 * ns_ub_; i++) {
			if (cbfs_heaps_[selected_station_][0].state_index > 0) {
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
			if (cbfs_heaps_[(selected_station_ + 1) % ns_ub_][0].state_index > 100000) {
				selected_station_ = (selected_station_ + 1) % ns_ub_;
			}
			else
				if (cbfs_heaps_[selected_station_][0].state_index > 0) {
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
			if (cbfs_heaps_[selected_station_][0].state_index > 0) {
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
		if (bfs_heap_[0].state_index > 0) {
			state_index = delete_min_state(0);
		}
		return state_index;
		break;
	case 5: state_index = -1;
		if (bfs_heap_[0].state_index > 0) {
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
		exit(1);
		break;
	}
}
int PointerStochasticALBPIBbrbacktrackBaseMemoryBase::delete_min_state(int m) {
	int state_index, n_in_heap;
	switch (search_strategy_) {
	case 1:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap <= 0) {
			return -1;
		}
		state_index = cbfs_heaps_[m][1].state_index;
		cbfs_heaps_[m][1] = cbfs_heaps_[m][n_in_heap];
		n_in_heap -= 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		sift_down_state(m, 1);
		return state_index;
		break;
	case 2:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap <= 0) {
			return -1;
		}
		state_index = cbfs_heaps_[m][1].state_index;
		cbfs_heaps_[m][1] = cbfs_heaps_[m][n_in_heap];
		n_in_heap -= 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		sift_down_state(m, 1);
		return state_index;
		break;
	case 3:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap <= 0) {
			return -1;
		}
		state_index = cbfs_heaps_[m][1].state_index;
		cbfs_heaps_[m][1] = cbfs_heaps_[m][n_in_heap];
		n_in_heap -= 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		sift_down_state(m, 1);
		return state_index;
		break;
	case 4:
		n_in_heap = bfs_heap_[0].state_index;
		if (n_in_heap <= 0) {
			return -1;
		}
		state_index = bfs_heap_[1].state_index;
		bfs_heap_[1] = bfs_heap_[n_in_heap];
		n_in_heap -= 1;
		bfs_heap_[0].state_index = n_in_heap;
		sift_down_state(0, 1);
		return state_index;
		break;
	case 5:
		n_in_heap = bfs_heap_[0].state_index;
		if (n_in_heap <= 0) {
			return -1;
		}
		state_index = bfs_heap_[1].state_index;
		bfs_heap_[1] = bfs_heap_[n_in_heap];
		n_in_heap -= 1;
		bfs_heap_[0].state_index = n_in_heap;
		sift_down_state(0, 1);
		return state_index;
		break;
	case 6:
		return 0;
		break;
	default:
		exit(1);
		return 0;
		break;
	}
}
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::insert_into_hash_table_and_store_state(int m, PartialSolution* partial_solution, int add_to_states) {
	int n_in_heap;
	switch (search_strategy_) {
	case 1:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap >= heap_sizes_[m]) {
			if (heap_sizes_[m] + 100000 > State_Space) {
				if (optimality_verified_ == 1) {
					printf("heap full\n");
				}
				optimality_verified_ = 0;
				return;
			}
			else {
				heap_sizes_[m] += 100000;
				cbfs_heaps_[m] = (heap_record*)realloc(cbfs_heaps_[m], (heap_sizes_[m] + 1) * sizeof(heap_record));
			}
		}
		n_in_heap += 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		cbfs_heaps_[m][n_in_heap].state_score = partial_solution->state_score;
		store_state(partial_solution);
		cbfs_heaps_[m][n_in_heap].state_index = last_state_;
		sift_up_state(m, n_in_heap);
		break;
	case 2:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap >= heap_sizes_[m]) {
			if (heap_sizes_[m] + 100000 > State_Space) {
				if (optimality_verified_ == 1) {
					printf("heap full\n");
				}
				optimality_verified_ = 0;
				return;
			}
			else {
				heap_sizes_[m] += 100000;
				cbfs_heaps_[m] = (heap_record*)realloc(cbfs_heaps_[m], (heap_sizes_[m] + 1) * sizeof(heap_record));
			}
		}
		n_in_heap += 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		cbfs_heaps_[m][n_in_heap].state_score = partial_solution->state_score;
		store_state(partial_solution);
		cbfs_heaps_[m][n_in_heap].state_index = last_state_;
		sift_up_state(m, n_in_heap);
		break;
	case 3:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		if (n_in_heap >= heap_sizes_[m]) {
			if (heap_sizes_[m] + 100000 > State_Space) {
				if (optimality_verified_ == 1) {
					printf("heap full\n");
				}
				optimality_verified_ = 0;
				return;
			}
			else {
				heap_sizes_[m] += 100000;
				cbfs_heaps_[m] = (heap_record*)realloc(cbfs_heaps_[m], (heap_sizes_[m] + 1) * sizeof(heap_record));
			}
		}
		n_in_heap += 1;
		cbfs_heaps_[m][0].state_index = n_in_heap;
		cbfs_heaps_[m][n_in_heap].state_score = partial_solution->state_score;
		store_state(partial_solution);
		cbfs_heaps_[m][n_in_heap].state_index = last_state_;
		sift_up_state(m, n_in_heap);
		break;
	case 4:
		n_in_heap = bfs_heap_[0].state_index;
		if (n_in_heap >= heap_sizes_[0]) {
			if (heap_sizes_[0] + 100000 > State_Space) {
				if (optimality_verified_ == 1) {
					printf("heap full\n");
				}
				optimality_verified_ = 0;
				return;
			}
			else {
				heap_sizes_[0] += 100000;
				bfs_heap_ = (heap_record*)realloc(bfs_heap_, (heap_sizes_[0] + 1) * sizeof(heap_record));
			}
		}
		n_in_heap += 1;
		bfs_heap_[0].state_index = n_in_heap;
		bfs_heap_[n_in_heap].state_score = partial_solution->state_score;
		store_state(partial_solution);
		bfs_heap_[n_in_heap].state_index = last_state_;
		sift_up_state(m, n_in_heap);
		break;
	case 5:
		n_in_heap = bfs_heap_[0].state_index;
		if (n_in_heap >= heap_sizes_[0]) {
			if (heap_sizes_[0] + 100000 > State_Space) {
				if (optimality_verified_ == 1) {
					printf("heap full\n");
				}
				optimality_verified_ = 0;
				return;
			}
			else {
				heap_sizes_[0] += 100000;
				bfs_heap_ = (heap_record*)realloc(bfs_heap_, (heap_sizes_[0] + 1) * sizeof(heap_record));
			}
		}
		n_in_heap += 1;
		bfs_heap_[0].state_index = n_in_heap;
		bfs_heap_[n_in_heap].state_score = partial_solution->state_score;
		store_state(partial_solution);
		bfs_heap_[n_in_heap].state_index = last_state_;
		sift_up_state(m, n_in_heap);
		break;
	case 6:
		break;
	default:
		exit(1);
		break;
	}
}
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::sift_up_state(int m, int k) {
	int k2;
	heap_record heap_record_temp;
	switch (search_strategy_) {
	case 1:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k].state_score)) {
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k / 2;
		}
		break;
	case 2:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k].state_score)) {
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k / 2;
		}
		break;
	case 3:
		k2 = k / 2;
		while ((k > 1) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k].state_score)) {
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k / 2;
		}
		break;
	case 4:
		k2 = k / 2;
		while ((k > 1) && (bfs_heap_[k2].state_score > bfs_heap_[k].state_score)) {
			heap_record_temp = bfs_heap_[k2];
			bfs_heap_[k2] = bfs_heap_[k];
			bfs_heap_[k] = heap_record_temp;
			k = k2;
			k2 = k / 2;
		};
		break;
	case 5:
		k2 = k / 2;
		while ((k > 1) && (bfs_heap_[k2].state_score > bfs_heap_[k].state_score)) {
			heap_record_temp = bfs_heap_[k2];
			bfs_heap_[k2] = bfs_heap_[k];
			bfs_heap_[k] = heap_record_temp;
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
void PointerStochasticALBPIBbrbacktrackBaseMemoryBase::sift_down_state(int m, int k) {
	int k2, n_in_heap;
	heap_record heap_record_temp;
	switch (search_strategy_) {
	case 1:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k2 + 1].state_score)) {
				k2 += 1;
			}
			if (!(cbfs_heaps_[m][k].state_score > cbfs_heaps_[m][k2].state_score)) {
				break;
			}
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k + k;
		}
		break;
	case 2:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k2 + 1].state_score)) {
				k2 += 1;
			}
			if (!(cbfs_heaps_[m][k].state_score > cbfs_heaps_[m][k2].state_score)) {
				break;
			}
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k + k;
		}
		break;
	case 3:
		n_in_heap = cbfs_heaps_[m][0].state_index;
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (cbfs_heaps_[m][k2].state_score > cbfs_heaps_[m][k2 + 1].state_score)) {
				k2 += 1;
			}
			if (!(cbfs_heaps_[m][k].state_score > cbfs_heaps_[m][k2].state_score)) {
				break;
			}
			heap_record_temp = cbfs_heaps_[m][k2];
			cbfs_heaps_[m][k2] = cbfs_heaps_[m][k];
			cbfs_heaps_[m][k] = heap_record_temp;
			k = k2;
			k2 = k + k;
		}
		break;
	case 4:
		n_in_heap = bfs_heap_[0].state_index;
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (bfs_heap_[k2].state_score > bfs_heap_[k2 + 1].state_score)) {
				k2 += 1;
			}
			if (!(bfs_heap_[k].state_score > bfs_heap_[k2].state_score)) {
				break;
			}
			heap_record_temp = bfs_heap_[k2];
			bfs_heap_[k2] = bfs_heap_[k];
			bfs_heap_[k] = heap_record_temp;
			k = k2;
			k2 = k + k;
		}
		break;
	case 5:
		n_in_heap = bfs_heap_[0].state_index;
		k2 = k + k;
		while (k2 <= n_in_heap) {
			if ((k2 < n_in_heap) && (bfs_heap_[k2].state_score > bfs_heap_[k2 + 1].state_score)) {
				k2 += 1;
			}
			if (!(bfs_heap_[k].state_score > bfs_heap_[k2].state_score)) {
				break;
			}
			heap_record_temp = bfs_heap_[k2];
			bfs_heap_[k2] = bfs_heap_[k];
			bfs_heap_[k] = heap_record_temp;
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


PointerStochasticALBPIBbrbacktrackBase::PointerStochasticALBPIBbrbacktrackBase(PointerStochasticALBPIBase* problem, double max_seconds, int bin_pack_lb, char search_strategy, int beam_width, int max_n_full_loads) :PointerStochasticALBPIBbrbacktrackBaseMemoryBase(problem) {
	max_seconds_ = max_seconds;
	bin_pack_lb_ = bin_pack_lb;
	bin_pack_flag_ = -1;
	//search_strategy = 1 when cyclic_best_first_search;
	//search_strategy = 2 when modified cyclic_best_first_search;
	//search_strategy = 3 when beam search;
	//search_strategy = 4 when best_first_search;
	//search_strategy = 5 when depth_first_search;
	//search_strategy =6 when breadth_first_search;
	search_strategy_ = search_strategy;
	beam_width_ = beam_width;
	max_n_full_loads_ = max_n_full_loads;
	partial_solution = new PartialSolution;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	lower_bounding_ = new PointerStochasticALBPILowerBounding(problem);
	bin_packing_bbr_ = new PointerBinPackingBBR(problem);

	list_of_items = new short[n_tasks + 1];
	degrees = new short[n_tasks + 1];
	rev_degrees = new short[n_tasks + 1];
	task_side = new char[n_tasks + 1];
	eligible_tasks = new short[(n_tasks + 1) * n_tasks];
	assigned_tasks = new short[n_tasks + 1];
	task_probability = new double[n_tasks + 1];
	rev_task_probability = new double[n_tasks + 1];
	normalized_task_probability = new double[n_tasks + 1];
	rev_normalized_task_probability = new double[n_tasks + 1];
	int max_successor_num = 0, max_predecessor_num = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if (max_successor_num < n_successors[i]) max_successor_num = n_successors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	double min_probability = task_probability[1], max_probability = task_probability[1];
	for (int i = 2; i <= n_tasks; i++) {
		if (min_probability > task_probability[i]) min_probability = task_probability[i];
		if (max_probability < task_probability[i]) max_probability = task_probability[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		normalized_task_probability[i] = (task_probability[i] - min_probability + 1) / max_probability;
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (max_predecessor_num < n_predecessors[i]) max_predecessor_num = n_predecessors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
	}
	min_probability = rev_task_probability[1], max_probability = rev_task_probability[1];
	for (int i = 2; i <= n_tasks; i++) {
		if (min_probability > rev_task_probability[i]) min_probability = rev_task_probability[i];
		if (max_probability < rev_task_probability[i]) max_probability = rev_task_probability[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_normalized_task_probability[i] = (rev_task_probability[i] - min_probability + 1) / max_probability;
	}
}
PointerStochasticALBPIBbrbacktrackBase::~PointerStochasticALBPIBbrbacktrackBase() {
	delete[] list_of_items;
	delete[] degrees;
	delete[] rev_degrees;
	delete[] task_side;
	delete[] eligible_tasks;
	delete[] assigned_tasks;
	delete[] task_probability;
	delete[] rev_task_probability;
	delete[] normalized_task_probability;
	delete[] rev_normalized_task_probability;
	delete partial_solution;
	delete roulette_wheel_selection_;
	delete lower_bounding_;
	delete bin_packing_bbr_;
}
void PointerStochasticALBPIBbrbacktrackBase::run_beam_search_with_hoffman_initilization(int ns_ub_copy, int ns_lb_copy) {
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((problem_->root_degrees[i] >= 0) && (problem_->rev_root_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;
	problem_->root_ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items);
	printf("root_ns_lb: %d\n", problem_->root_ns_lb);

	start_computing_time_ = clock();
	hoffman_computing_time_ = 0.0;
	best_first_computing_time_ = 0.0;
	breadth_first_computing_time_ = 0.0;
	beam_search_computing_time_ = 0.0;
	/*int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 3;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_ + 1, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_ + 1];
	for (int i = 0; i <= number_of_variables_; i++) {
		variables[i] = new Int(1, number_of_variables_);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_tasks + 1;
	g_best_ = new_solution;
	ns_ub_ = (int)g_best_->objectives_[0];*/

	ns_ub_ = n_tasks + 1;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			problem_->root_ns_lb = 1000;
			ns_ub_ = 1000;
			ns_ub_ = 1000;
			break;
		}
	}
	PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic* hoffman_heuristic = new PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic(problem_);
	g_best_ = hoffman_heuristic->modified_hoffman();
	ns_ub_ = (int)g_best_->objectives_[0];
	hoffman_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	delete hoffman_heuristic;
	printf("MHH ns_ub_:%d\tTime:%0.2fs\n", ns_ub_, hoffman_computing_time_);
	if (problem_->root_ns_lb >= ns_ub_) {
		optimality_verified_ = 1;
		printf("Optimality proved by ns_lb\n");
	}
	else {
		if (bin_pack_lb_ == 1) {
			bin_packing_bbr_->initialize_bin_packing();
		}
		bin_pack_flag_ = bin_pack_lb_;
		if ((bin_pack_flag_ == 1) && (problem_->root_ns_lb < ns_ub_)) {
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				list_of_items[i] = j;
			}
			list_of_items[0] = n_tasks;
			short ns_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (ns_lb < 0) {
				bin_pack_flag_ = 0;
			}
			else {
				if (ns_lb > problem_->root_ns_lb) {
					problem_->root_ns_lb = ns_lb;
				}
			}
			printf("Bin-packing ns_lb %d\n", problem_->root_ns_lb);
		}
		if (problem_->root_ns_lb >= ns_ub_) {
			optimality_verified_ = 1;
			if (bin_pack_lb_ == 1) {
				bin_packing_bbr_->free_bin_packing();
			}
			printf("Optimality proved by BPLB\n");
		}
	}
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
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 150;
			max_n_full_loads_ = 50;
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 50;
			max_n_full_loads_ = 500;
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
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
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 100;
			max_n_full_loads_ = 50;
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			beam_width_ = 50;
			max_n_full_loads_ = 100;
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 1;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
			if (problem_->root_ns_lb < ns_ub_) {
				selected_direction = 2;
				beam_search(ns_ub_);
				printf("%d ", ns_ub_);
			}
		}
		total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
		if ((total_computing_time_ < max_seconds_) && (problem_->root_ns_lb < ns_ub_)) {
			while (1) {
				if (problem_->root_ns_lb < ns_ub_) {
					selected_direction = 1;
					beam_search(ns_ub_);
					printf("%d ", ns_ub_);
				}
				if (problem_->root_ns_lb < ns_ub_) {
					selected_direction = 2;
					beam_search(ns_ub_);
					printf("%d ", ns_ub_);
				}
				total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
				if (total_computing_time_ > max_seconds_) {
					break;
				}
				if (problem_->root_ns_lb >= ns_ub_) {
					break;
				}
			}
		}
		if (bin_pack_lb_ == 1) {
			bin_packing_bbr_->free_bin_packing();
		}
		printf("End of beam search heuristic\n");
	}
	total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	printf("Total CPU:%0.2fs\n", total_computing_time_);
	printf("optimality_verified_ = %d; value = %d; \n", optimality_verified_, ns_ub_);
	if (check_best_solution() == 1) {
		std::cout << "********Feasible best solution********" << std::endl;
	}
	else {
		std::cout << "********Infeasible best solution********" << std::endl;
	}
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), ns_ub_, optimality_verified_, total_computing_time_);
	fclose(fs);
}
void PointerStochasticALBPIBbrbacktrackBase::run_branch_bound_and_remember(int ns_ub_copy, int ns_lb_copy) {
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((problem_->root_degrees[i] >= 0) && (problem_->rev_root_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;
	problem_->root_ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items);
	printf("root_ns_lb: %d\n", problem_->root_ns_lb);
	ns_ub_ = n_tasks + 1;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			problem_->root_ns_lb = 1000;
			ns_ub_ = 1000;
			ns_ub_ = 1000;
			break;
		}
	}

	start_computing_time_ = clock();
	hoffman_computing_time_ = 0.0;
	best_first_computing_time_ = 0.0;
	breadth_first_computing_time_ = 0.0;
	beam_search_computing_time_ = 0.0;
	PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic* hoffman_heuristic = new PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic(problem_);
	g_best_ = hoffman_heuristic->modified_hoffman();
	ns_ub_ = (int)g_best_->objectives_[0];
	hoffman_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	delete hoffman_heuristic;
	printf("MHH ns_ub_:%d\tTime:%0.2fs\n", ns_ub_, hoffman_computing_time_);
	if (problem_->root_ns_lb >= ns_ub_) {
		optimality_verified_ = 1;
		printf("Optimality proved by ns_lb\n");
	}
	else {
		if (bin_pack_lb_ == 1) {
			bin_packing_bbr_->initialize_bin_packing();
		}
		bin_pack_flag_ = bin_pack_lb_;
		if ((bin_pack_flag_ == 1) && (problem_->root_ns_lb < ns_ub_)) {
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				list_of_items[i] = j;
			}
			list_of_items[0] = n_tasks;
			short ns_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (ns_lb < 0) {
				bin_pack_flag_ = 0;
			}
			else {
				if (ns_lb > problem_->root_ns_lb) {
					problem_->root_ns_lb = ns_lb;
				}
			}
			printf("Bin-packing ns_lb %d\n", problem_->root_ns_lb);
		}
		if (problem_->root_ns_lb >= ns_ub_) {
			optimality_verified_ = 1;
			if (bin_pack_lb_ == 1) {
				bin_packing_bbr_->free_bin_packing();
			}
			printf("Optimality proved by BPLB\n");
		}
	}
	if (ns_ub_copy != -1) {
		ns_ub_ = min(ns_ub_, ns_ub_copy);
	}
	if (ns_lb_copy != -1) {
		problem_->root_ns_lb = max(problem_->root_ns_lb, ns_lb_copy);
	}
	if (problem_->root_ns_lb < ns_ub_) {
		selected_direction = 1;
		search_strategy_ = 2;
		beam_width_ = 1;
		best_first_search(ns_ub_);
		printf("End of CBFS exploration\n");
		if (optimality_verified_ == 0) {
			breadth_first_search(ns_ub_);
			printf("End of BrFS exploration\n");
		}
		if (bin_pack_lb_ == 1) {
			bin_packing_bbr_->free_bin_packing();
		}
	}
	total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	printf("Total CPU:%0.2fs\n", total_computing_time_);
	printf("optimality_verified_ = %d; value = %d; \n", optimality_verified_, ns_ub_);
	if (check_best_solution() == 1) {
		std::cout << "********Feasible best solution********" << std::endl;
	}
	else {
		std::cout << "********Infeasible best solution********" << std::endl;
	}
}
void PointerStochasticALBPIBbrbacktrackBase::beam_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	initialize_bbr_strategy();
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
	}
	partial_solution->open = 1;
	partial_solution->state_score = 0.0;
	partial_solution->n_stations = 0;
	partial_solution->ns_lb = 0;
	partial_solution->idle_time = 0;
	partial_solution->hash_value = 0;
	partial_solution->previous = -1;
	partial_solution->degrees = degrees;
	partial_solution->rev_degrees = rev_degrees;
	partial_solution->task_side = task_side;
	partial_solution->assigned_tasks = assigned_tasks;
	partial_solution->assigned_tasks[0] = 0;
	int state_index_copy = find_or_insert_state(partial_solution);
	state_index_copy = delete_min_state(0);
	for (int m = 1; m <= ns_ub_; m++) {
		beam_time_num_ = 0;
		while (1) {
			beam_time_num_ += 1;
			if (state_index_copy >= 0) {
				BacktrackInformation* backtrack_info = get_partial_solution_information(state_index_copy);
				states_[state_index_copy].open = 0;
				if (states_[state_index_copy].ns_lb < ns_ub_) {
					num_of_explored_states_ += 1;
					station = states_[state_index_copy].n_stations + 1;
					idle_time = backtrack_info->idle_time;
					hash_value = backtrack_info->hash_value;
					previous = state_index_copy;
					for (int i = 1; i <= n_tasks; i++) {
						degrees[i] = backtrack_info->degrees[i];
						rev_degrees[i] = backtrack_info->rev_degrees[i];
						task_side[i] = backtrack_info->task_side[i];
					}
					if ((states_[state_index_copy].ns_lb < ns_ub_) && ((n_tasks >= 300) || (bin_pack_flag_ == 0))) {
						short n = 0;
						for (int i = 1; i <= n_tasks; i++) {
							if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
								list_of_items[++n] = i;
							}
						}
						list_of_items[0] = n;
						short ns_lb = lower_bounding_->calculate_lb6(list_of_items) + states_[state_index_copy].n_stations;
						if (states_[state_index_copy].ns_lb < ns_lb) {
							states_[state_index_copy].ns_lb = ns_lb;
						}
					}
					if ((states_[state_index_copy].ns_lb < ns_ub_) && (n_tasks < 300) && (bin_pack_flag_ == 1)) {
						short n = 0;
						for (int i = 1; i <= n_tasks; i++) {
							int j = descending_order[i];
							if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
								list_of_items[++n] = j;
							}
						}
						list_of_items[0] = n;
						short ns_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
						if (ns_lb < 0) {
							bin_pack_flag_ = 0;
						}
						ns_lb += states_[state_index_copy].n_stations;
						if (states_[state_index_copy].ns_lb < ns_lb) {
							states_[state_index_copy].ns_lb = ns_lb;
						}
					}
					if (states_[state_index_copy].ns_lb < ns_ub_) {
						int n_eligible = 0;
						if (selected_direction == 1) {
							for (int i = 1; i <= n_tasks; i++) {
								if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
									eligible_tasks[++n_eligible] = i;
								}
							}
							n_full_loads = 0;
							optimality_verified_ = 0;
							obtain_heuristic_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0);
						}
						else {
							for (int i = n_tasks; i >= 1; i--) {
								if ((rev_degrees[i] == 0) && (degrees[i] >= 0)) {
									eligible_tasks[++n_eligible] = i;
								}
							}
							n_full_loads = 0;
							optimality_verified_ = 0;
							rev_obtain_heuristic_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0);
						}
					}
				}
				delete backtrack_info;
			}
			state_index_copy = -1;
			if (cbfs_heaps_[m][0].state_index > 0) {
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
	free_bbr_strategy();
	free_bbr_memory();
	best_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void PointerStochasticALBPIBbrbacktrackBase::best_first_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	initialize_bbr_strategy();
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	int count = 0;
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
	}
	partial_solution->open = 1;
	partial_solution->state_score = 0.0;
	partial_solution->n_stations = 0;
	partial_solution->ns_lb = 0;
	partial_solution->idle_time = 0;
	partial_solution->hash_value = 0;
	partial_solution->previous = -1;
	partial_solution->degrees = degrees;
	partial_solution->rev_degrees = rev_degrees;
	partial_solution->task_side = task_side;
	partial_solution->assigned_tasks = assigned_tasks;
	partial_solution->assigned_tasks[0] = 0;
	int state_index_copy = find_or_insert_state(partial_solution);
	state_index_copy = select_best_state_return_index();
	while (state_index_copy >= 0) {
		count += 1;
		BacktrackInformation* backtrack_info = get_partial_solution_information(state_index_copy);
		if ((double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC) > max_seconds_) {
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
			for (int i = 1; i <= n_tasks; i++) {
				if ((backtrack_info->degrees[i] >= 0) && (backtrack_info->rev_degrees[i] >= 0)) {
					n_unassigned += 1;
				}
			}
			printf("%10d, State number:%10d, Unassigned number:%d\n", count, last_state_ + 1, n_unassigned);
		}
		states_[state_index_copy].open = 0;
		if (states_[state_index_copy].ns_lb < ns_ub_) {
			num_of_explored_states_ += 1;
			station = states_[state_index_copy].n_stations + 1;
			idle_time = backtrack_info->idle_time;
			hash_value = backtrack_info->hash_value;
			previous = state_index_copy;
			for (int i = 1; i <= n_tasks; i++) {
				degrees[i] = backtrack_info->degrees[i];
				rev_degrees[i] = backtrack_info->rev_degrees[i];
				task_side[i] = backtrack_info->task_side[i];
			}
			if ((states_[state_index_copy].ns_lb < ns_ub_) && ((n_tasks >= 300) || (bin_pack_flag_ == 0))) {
				short n = 0;
				for (int i = 1; i <= n_tasks; i++) {
					if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
						list_of_items[++n] = i;
					}
				}
				list_of_items[0] = n;
				short ns_lb = lower_bounding_->calculate_lb6(list_of_items) + states_[state_index_copy].n_stations;
				if (states_[state_index_copy].ns_lb < ns_lb) {
					states_[state_index_copy].ns_lb = ns_lb;
				}
			}
			if ((states_[state_index_copy].ns_lb < ns_ub_) && (n_tasks < 300) && (bin_pack_flag_ == 1)) {
				short  n = 0;
				for (int i = 1; i <= n_tasks; i++) {
					int j = descending_order[i];
					if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
						list_of_items[++n] = j;
					}
				}
				list_of_items[0] = n;
				short ns_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
				if (ns_lb < 0) {
					bin_pack_flag_ = 0;
				}
				ns_lb += states_[state_index_copy].n_stations;
				if (states_[state_index_copy].ns_lb < ns_lb) {
					states_[state_index_copy].ns_lb = ns_lb;
				}
			}
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				beam_time_num_ += 1;
				int n_eligible = 0;
				if (selected_direction == 1) {
					for (int i = 1; i <= n_tasks; i++) {
						if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
							eligible_tasks[++n_eligible] = i;
						}
					}
					n_full_loads = 0;
					obtain_reduced_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0);
				}
				else {
					for (int i = n_tasks; i >= 1; i--) {
						if ((rev_degrees[i] == 0) && (degrees[i] >= 0)) {
							eligible_tasks[++n_eligible] = i;
						}
					}
					n_full_loads = 0;
					rev_obtain_reduced_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0);
				}
			}
		}
		if (problem_->root_ns_lb >= ns_ub_) {
			optimality_verified_ = 1;
			break;
		}
		delete backtrack_info;
		state_index_copy = select_best_state_return_index();
	}
	free_bbr_strategy();
	free_bbr_memory();
	best_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void PointerStochasticALBPIBbrbacktrackBase::breadth_first_search(int ns_ub_copy) {
	clock_t start_computing_time = clock();
	search_strategy_ = 6;
	initialize_bbr_strategy();
	initialize_bbr_memory();
	ns_ub_ = ns_ub_copy;
	int count = 0, level = 0;
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
	}
	partial_solution->open = 1;
	partial_solution->state_score = 0.0;
	partial_solution->n_stations = 0;
	partial_solution->ns_lb = problem_->root_ns_lb;
	partial_solution->idle_time = 0;
	partial_solution->hash_value = 0;
	partial_solution->previous = -1;
	partial_solution->degrees = degrees;
	partial_solution->rev_degrees = rev_degrees;
	partial_solution->task_side = task_side;
	partial_solution->assigned_tasks = assigned_tasks;
	partial_solution->assigned_tasks[0] = 0;
	int state_index_copy = find_or_insert_state(partial_solution);
	if (bin_pack_flag_ == -1) {
		bin_pack_flag_ = bin_pack_lb_;
	}
	state_index_copy = select_best_state_return_index();
	while (state_index_copy >= 0) {
		BacktrackInformation* backtrack_info = get_partial_solution_information(state_index_copy);
		if ((double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC) > max_seconds_) {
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
			idle_time = backtrack_info->idle_time;
			hash_value = backtrack_info->hash_value;
			previous = state_index_copy;
			for (int i = 1; i <= n_tasks; i++) {
				degrees[i] = backtrack_info->degrees[i];
				rev_degrees[i] = backtrack_info->rev_degrees[i];
				task_side[i] = backtrack_info->task_side[i];
			}
			if ((states_[state_index_copy].ns_lb < ns_ub_) && ((n_tasks >= 300) || (bin_pack_flag_ == 0))) {
				short n = 0;
				for (int i = 1; i <= n_tasks; i++) {
					if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
						list_of_items[++n] = i;
					}
				}
				list_of_items[0] = n;
				short ns_lb = lower_bounding_->calculate_lb6(list_of_items) + states_[state_index_copy].n_stations;
				if (states_[state_index_copy].ns_lb < ns_lb) {
					states_[state_index_copy].ns_lb = ns_lb;
				}
			}
			if ((states_[state_index_copy].ns_lb < ns_ub_) && (n_tasks < 300) && (bin_pack_flag_ == 1)) {
				short  n = 0;
				for (int i = 1; i <= n_tasks; i++) {
					int j = descending_order[i];
					if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
						list_of_items[++n] = j;
					}
				}
				list_of_items[0] = n;
				short ns_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
				if (ns_lb < 0) {
					bin_pack_flag_ = 0;
				}
				ns_lb += states_[state_index_copy].n_stations;
				if (states_[state_index_copy].ns_lb < ns_lb) {
					states_[state_index_copy].ns_lb = ns_lb;
				}
			}
			if (states_[state_index_copy].ns_lb < ns_ub_) {
				int n_eligible = 0;
				if (selected_direction == 1) {
					for (int i = 1; i <= n_tasks; i++) {
						if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
							eligible_tasks[++n_eligible] = i;
						}
					}
					obtain_reduced_loads_with_bounds_without_number_limit(1, ct, 1, n_eligible, 0.0);
				}
				else {
					for (int i = n_tasks; i >= 1; i--) {
						if ((rev_degrees[i] == 0) && (degrees[i] >= 0)) {
							eligible_tasks[++n_eligible] = i;
						}
					}
					rev_obtain_reduced_loads_with_bounds_without_number_limit(1, ct, 1, n_eligible, 0.0);
				}
			}
		}
		delete backtrack_info;
		state_index_copy = select_best_state_return_index();
	}
	free_bbr_strategy();
	free_bbr_memory();
	breadth_first_computing_time_ += (double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC);
}
void PointerStochasticALBPIBbrbacktrackBase::initialize_bbr_strategy() {
	num_of_generated_states_ = 0;
	num_of_explored_states_ = 0;
	num_of_stored_states_ = 0;
}
void PointerStochasticALBPIBbrbacktrackBase::free_bbr_strategy() {
}
void PointerStochasticALBPIBbrbacktrackBase::obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {	
	short* sub_degrees = new short[n_tasks + 1];
	short* sub_rev_degrees = new short[n_tasks + 1];
	char* sub_task_side = new char[n_tasks + 1];
	uint64_t sub_hash_value;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;
	std::vector<short>eligible_task_set, elite_task_set;
	while (n_full_loads < max_n_full_loads_) {
		int sub_remaining_time = remaining_time, sub_depth = depth;
		double sub_var = total_var;
		for (int i = 1; i <= n_tasks; i++) {
			sub_degrees[i] = degrees[i];
			sub_rev_degrees[i] = rev_degrees[i];
			sub_task_side[i] = task_side[i];
		}
		while (1) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (sub_rev_degrees[i] >= 0) && (t[i] + z_alpha * sqrt(sub_var + variance[i]) <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if (t[i] + z_alpha * sqrt(sub_var + variance[i]) > sub_remaining_time - 1) {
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
				}
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				task_select_set.clear();
				task_select_probability.clear();
			}
			eligible_task_set.clear();
			elite_task_set.clear();
			assigned_tasks[sub_depth] = selected_task;
			sub_depth += 1;
			sub_remaining_time -= t[selected_task];
			sub_var += variance[selected_task];
			sub_task_side[selected_task] = 1;
			sub_degrees[selected_task] -= 1;
			for (int i = 1; i <= successors[selected_task][0]; i++) {
				int j = successors[selected_task][i];
				sub_degrees[j] -= 1;
			}
		}
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += successors[i][0];
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + sub_remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= sub_depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = sub_degrees;
			partial_solution->rev_degrees = sub_rev_degrees;
			partial_solution->task_side = sub_task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = sub_depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		short ns_lb = lower_bounding_->calculate_lb1(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		// Check if a task in this station is potentially dominated by an available task.
		int ii = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] == 0) && (sub_rev_degrees[i] >= 0)) {
				for (int task_index = 1; task_index <= sub_depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(sub_var + variance[i] - variance[j]) - t[j] <= sub_remaining_time)) {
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
		for (int task_index = 1; task_index <= sub_depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (sub_degrees[j] == -1) {
				if (successors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
					if (successors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				continue;
			}
		}
		int sub_idle_time = (int)idle_time + sub_remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= sub_depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = sub_degrees;
		partial_solution->rev_degrees = sub_rev_degrees;
		partial_solution->task_side = sub_task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = sub_depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
	delete[] sub_degrees;
	sub_degrees = NULL;
	delete sub_rev_degrees;
	sub_rev_degrees = NULL;
	delete sub_task_side;
	sub_task_side = NULL;
}
void PointerStochasticALBPIBbrbacktrackBase::rev_obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {	
	short* sub_degrees = new short[n_tasks + 1];
	short* sub_rev_degrees = new short[n_tasks + 1];
	char* sub_task_side = new char[n_tasks + 1];
	uint64_t sub_hash_value;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;
	std::vector<short>eligible_task_set, elite_task_set;
	while (n_full_loads < max_n_full_loads_) {
		int sub_remaining_time = remaining_time, sub_depth = depth;
		double sub_var = total_var;
		for (int i = 1; i <= n_tasks; i++) {
			sub_degrees[i] = degrees[i];
			sub_rev_degrees[i] = rev_degrees[i];
			sub_task_side[i] = task_side[i];
		}
		while (1) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] == 0) && (t[i] + z_alpha * sqrt(sub_var + variance[i]) <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if (t[i] + z_alpha * sqrt(sub_var + variance[i]) > sub_remaining_time - 1) {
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
					if (rev_normalized_task_probability[selected_task] < rev_normalized_task_probability[j]) {
						selected_task = j;
					}
				}
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int j = eligible_task_set[task_index];
					task_select_probability.push_back(rev_normalized_task_probability[j]);
					task_select_set.push_back(j);
				}
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				task_select_set.clear();
				task_select_probability.clear();
			}
			eligible_task_set.clear();
			elite_task_set.clear();
			assigned_tasks[sub_depth] = selected_task;
			sub_depth += 1;
			sub_remaining_time -= t[selected_task];
			sub_var += variance[selected_task];
			sub_task_side[selected_task] = 2;
			sub_rev_degrees[selected_task] -= 1;
			for (int i = 1; i <= predecessors[selected_task][0]; i++) {
				int j = predecessors[selected_task][i];
				sub_rev_degrees[j] -= 1;
			}
		}
		n_full_loads += 1;
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += rev_positional_weight[i] / (ct * 1.0);
				successors_unassigned += predecessors[i][0];
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("new ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + sub_remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= sub_depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = sub_degrees;
			partial_solution->rev_degrees = sub_rev_degrees;
			partial_solution->task_side = sub_task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = sub_depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		short ns_lb = lower_bounding_->calculate_lb1(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			continue;
		}
		// Check if a task in this station is potentially dominated by an available task.
		int ii = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] == 0)) {
				for (int task_index = 1; task_index <= sub_depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((rev_dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(sub_var + variance[i] - variance[j]) - t[j] <= sub_remaining_time)) {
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
		for (int task_index = 1; task_index <= sub_depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (sub_rev_degrees[j] == -1) {
				if (predecessors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((sub_degrees[i] >= 0) && (sub_rev_degrees[i] >= 0)) {
					if (predecessors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				continue;
			}
		}
		int sub_idle_time = (int)idle_time + sub_remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= sub_depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = sub_degrees;
		partial_solution->rev_degrees = sub_rev_degrees;
		partial_solution->task_side = sub_task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = sub_depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
	delete[] sub_degrees;
	sub_degrees = NULL;
	delete sub_rev_degrees;
	sub_rev_degrees = NULL;
	delete sub_task_side;
	sub_task_side = NULL;
}
void PointerStochasticALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			obtain_reduced_loads_with_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= 10000) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += successors[i][0];
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (degrees[j] == -1) {
				if (successors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
}
void PointerStochasticALBPIBbrbacktrackBase::obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			obtain_loads_with_bounds_with_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= 10000) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += positional_weight[i] / (ct * 1.0);
				successors_unassigned += successors[i][0];
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (degrees[j] == -1) {
				if (successors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
}
void PointerStochasticALBPIBbrbacktrackBase::rev_obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			rev_obtain_reduced_loads_with_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= 10000) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += rev_positional_weight[i] / (ct * 1.0);
				successors_unassigned += predecessors[i][0];
				if ((degrees[i] >= 0) && (rev_degrees[i] == 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] == 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((rev_dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (rev_degrees[j] == -1) {
				if (predecessors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (predecessors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
}
void PointerStochasticALBPIBbrbacktrackBase::rev_obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			rev_obtain_loads_with_bounds_with_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= 10000) {
			if (optimality_verified_ == 1) {
				printf("Exceeded max_n_full_loads_\n");
			}
			optimality_verified_ = 0;
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		double positional_unassigned = 0, successors_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				positional_unassigned += rev_positional_weight[i] / (ct * 1.0);
				successors_unassigned += predecessors[i][0];
				if ((degrees[i] >= 0) && (rev_degrees[i] == 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb6_simplified(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] == 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((rev_dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (rev_degrees[j] == -1) {
				if (predecessors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (predecessors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		//state_score = ((double)sub_idle_time / (double)station) - 0.1 *n_unassigned + 0.001 *positional_unassigned + 0.001 *successors_unassigned;
		//state_score += (ns_lb - station);
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
	}
}
void PointerStochasticALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			obtain_reduced_loads_with_bounds_without_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
	}
	if (full_load == 1) {
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (degrees[j] == -1) {
				if (successors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
		/*if (((state_status_ == 0) || (state_status_ == 3)) && (bin_pack_flag_ == 1)) {
			n = 0;
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
					list_of_items[++n] = j;
				}
			}
			list_of_items[0] = n;
			short sub_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (sub_lb < 0) {
				bin_pack_flag_ = 0;
			}
			sub_lb += station;
			if (sub_lb > ns_lb) {
				ns_lb = sub_lb;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				if (ns_lb >= ns_ub_) {
					states_[state_index].open = 0;
				}
			}
		}*/
	}
}
void PointerStochasticALBPIBbrbacktrackBase::obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			obtain_loads_with_bounds_without_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
	}
	if (full_load == 1) {
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (degrees[j] == -1) {
				if (successors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
		/*if (((state_status_ == 0) || (state_status_ == 3)) && (bin_pack_flag_ == 1)) {
			n = 0;
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
					list_of_items[++n] = j;
				}
			}
			list_of_items[0] = n;
			short sub_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (sub_lb < 0) {
				bin_pack_flag_ = 0;
			}
			sub_lb += station;
			if (sub_lb > ns_lb) {
				ns_lb = sub_lb;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				if (ns_lb >= ns_ub_) {
					states_[state_index].open = 0;
				}
			}
		}*/
	}
}
void PointerStochasticALBPIBbrbacktrackBase::rev_obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			rev_obtain_reduced_loads_with_bounds_without_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
	}
	if (full_load == 1) {
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				if ((degrees[i] >= 0) && (rev_degrees[i] == 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] == 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((rev_dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (rev_degrees[j] == -1) {
				if (predecessors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (predecessors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
		/*if (((state_status_ == 0) || (state_status_ == 3)) && (bin_pack_flag_ == 1)) {
			n = 0;
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
					list_of_items[++n] = j;
				}
			}
			list_of_items[0] = n;
			short sub_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (sub_lb < 0) {
				bin_pack_flag_ = 0;
			}
			sub_lb += station;
			if (sub_lb > ns_lb) {
				ns_lb = sub_lb;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				if (ns_lb >= ns_ub_) {
					states_[state_index].open = 0;
				}
			}
		}*/
	}
}
void PointerStochasticALBPIBbrbacktrackBase::rev_obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var) {
	int full_load = 1;
	uint64_t sub_hash_value;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			rev_obtain_loads_with_bounds_without_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
	}
	if (full_load == 1) {
		if (depth == 1) {
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;
			return;
		}
		num_of_generated_states_ += 1;
		int n_unassigned = 0, t_unassigned = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;
				t_unassigned += t[i];
				if ((degrees[i] >= 0) && (rev_degrees[i] == 0) && (t[i] + z_alpha * sqrt(total_var + variance[i]) <= double(remaining_time))) {
					return;
				}
			}
		}
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
			sub_hash_value = hash_value;
			for (int i = 1; i <= depth - 1; i++) {
				sub_hash_value += hash_values[assigned_tasks[i]];
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			short ns_lb = ns_ub_;
			partial_solution->open = 1;
			partial_solution->state_score = state_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = sub_idle_time;
			partial_solution->hash_value = (unsigned int)sub_hash_value;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = depth - 1;
			state_index = find_or_insert_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = max(lower_bounding_->calculate_lb1(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb2(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = max(lower_bounding_->calculate_lb3(list_of_items) + station, ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// Check if a task in this station is potentially dominated by an available task.
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] == 0)) {
				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					if ((rev_dominates[i][j] == 1) && (t[i] + z_alpha * sqrt(total_var + variance[i] - variance[j]) - t[j] <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			int j = assigned_tasks[task_index];
			if (rev_degrees[j] == -1) {
				if (predecessors[j][0] > 0) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
					if (predecessors[i][0] > 0) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = ((double)sub_idle_time / (double)station) - 0.02 * n_unassigned;
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		partial_solution->state_score = state_score;
		partial_solution->n_stations = station;
		partial_solution->ns_lb = ns_lb;
		partial_solution->idle_time = sub_idle_time;
		partial_solution->hash_value = (unsigned int)sub_hash_value;
		partial_solution->previous = previous;
		partial_solution->degrees = degrees;
		partial_solution->rev_degrees = rev_degrees;
		partial_solution->task_side = task_side;
		partial_solution->assigned_tasks = assigned_tasks;
		partial_solution->assigned_tasks[0] = depth - 1;
		state_index = find_or_insert_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
		/*if (((state_status_ == 0) || (state_status_ == 3)) && (bin_pack_flag_ == 1)) {
			n = 0;
			for (int i = 1; i <= n_tasks; i++) {
				int j = descending_order[i];
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0)) {
					list_of_items[++n] = j;
				}
			}
			list_of_items[0] = n;
			short sub_lb = bin_packing_bbr_->bin_dfs_bbr(list_of_items);
			if (sub_lb < 0) {
				bin_pack_flag_ = 0;
			}
			sub_lb += station;
			if (sub_lb > ns_lb) {
				ns_lb = sub_lb;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				if (ns_lb >= ns_ub_) {
					states_[state_index].open = 0;
				}
			}
		}*/
	}
}
int PointerStochasticALBPIBbrbacktrackBase::check_state(int state_index) {
	int t_assigned = 0;
	uint64_t sub_hash_value = 0;
	BacktrackInformation* backtrack_info = get_partial_solution_information(state_index);
	for (int i = 1; i <= n_tasks; i++) {
		if ((backtrack_info->degrees[i] == -1) || (backtrack_info->rev_degrees[i] == -1)) {
			t_assigned += t[i];
			sub_hash_value += hash_values[i];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
	}
	if (sub_hash_value != backtrack_info->hash_value) {
		printf("********hash_value is incorrect********\n");
		delete backtrack_info;
		return 0;
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (backtrack_info->degrees[i] >= 0) {
			short degree = 0;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				if (backtrack_info->degrees[j] >= 0) {
					degree += 1;
				}
			}
			if (backtrack_info->degrees[i] != degree) {
				printf("********degree of node %d is incorrect********\n", i);
				delete backtrack_info;
				return 0;
			}
		}
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (backtrack_info->rev_degrees[i] >= 0) {
			short degree = 0;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				if (backtrack_info->rev_degrees[j] >= 0) {
					degree += 1;
				}
			}
			if (backtrack_info->rev_degrees[i] != degree) {
				printf("rev_degree of node %d is incorrect\n", i);
				delete backtrack_info;
				return 0;
			}
		}
	}
	delete backtrack_info;
	return 1;
}
void PointerStochasticALBPIBbrbacktrackBase::update_best_solution(int state_index) {
	short* task_station = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = 0;
	}
	int n_stations = states_[state_index].n_stations;
	int previous = states_[state_index].previous;
	while (previous >= 0) {
		int m = states_[state_index].n_stations;
		for (int i = 1; i <= states_[state_index].assigned_tasks[0]; ++i) {
			int task = states_[state_index].assigned_tasks[i];
			task_station[task] = m;
		}
		state_index = previous;
		previous = states_[state_index].previous;
	}
	if (g_best_->objectives_[0] > n_stations) {
		g_best_->objectives_[0] = n_stations;
		for (int i = 1; i <= n_tasks; i++) {
			g_best_->set_value(i, task_station[i]);
		}
	}
	delete[] task_station;
}
int PointerStochasticALBPIBbrbacktrackBase::check_best_solution() {
	int n_stations = (short)g_best_->objectives_[0];
	short* task_station = new short[n_tasks + 1];
	int* ct_times = new int[n_stations + 1];
	double* station_var = new double[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = (int)g_best_->get_value(i);
	}
	for (int m = 1; m <= n_stations; m++) {
		ct_times[m] = 0;
		station_var[m] = 0.0;
	}
	int change_task_station_to_satisify_precedence = 1;
	while (change_task_station_to_satisify_precedence) {
		change_task_station_to_satisify_precedence = 0;
		for (int i = 1; i <= n_tasks; i++) {
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				if (task_station[j] < task_station[i]) {
					change_task_station_to_satisify_precedence = 1;
					int m = task_station[i];
					int n = task_station[j];
					for (int k = 1; k <= n_tasks; k++) {
						if (task_station[k] == m) {
							task_station[k] = n + n_stations;
						}
						if (task_station[k] == n) {
							task_station[k] = m + n_stations;
						}
					}
					for (int k = 1; k <= n_tasks; k++) {
						if (task_station[k] > n_stations) {
							task_station[k] -= n_stations;
						}
					}
				}
			}
		}
	}
	for (int i = 1; i <= n_tasks; i++) {
		int m = task_station[i];
		ct_times[m] += t[i];
		station_var[m] += variance[i];
		for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
			int j = successors[i][task_index];
			if (task_station[j] < task_station[i]) {
				printf("********Successor of %d assigned to an earlier station********\n", i);
				return 0;
			}
		}
	}
	for (int m = 1; m <= n_stations; m++) {
		if (ct_times[m] + z_alpha * sqrt(station_var[m]) > ct) {
			std::cout << "********ct time is violated********" << std::endl;
			return 0;
		}
	}
	delete[] ct_times;
	delete[] task_station;
	delete[] station_var;
	return 1;
}
void PointerStochasticALBPIBbrbacktrackBase::generate_quality_indicators() {
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), ns_ub_, optimality_verified_, total_computing_time_);
	fclose(fs);

	/*FILE* fs1;
	errno_t err1 = fopen_s(&fs1, "F:/SSALBPI_lb.txt", "a");
	fprintf(fs1, "%d %d %.3f ", n_tasks, ct, z_alpha);
	if (problem_->reverse_direction == 0) fprintf(fs1, "%d %d %d %.4f %.4f %.4f ", t[1], t[2], t[3], variance[1], variance[2], variance[3]);
	else fprintf(fs1, "%d %d %d %.4f %.4f %.4f ", t[n_tasks], t[n_tasks - 1], t[n_tasks - 2], variance[n_tasks], variance[n_tasks - 1], variance[n_tasks - 2]);
	if (optimality_verified_ == 1) fprintf(fs1, "%d\n", ns_ub);
	else fprintf(fs1, "%d\n", problem_->root_ns_lb);
	fclose(fs1);*/
}