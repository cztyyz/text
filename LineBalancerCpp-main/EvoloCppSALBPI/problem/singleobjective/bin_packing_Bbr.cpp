#include "bin_packing_Bbr.h"

/*
1. These functions solve a bin packing problem to be used as a lower bound for the
assembly line balancing problem.
2. The algorithm_result is based on An Improved Recorder for Optimal Bin Packing by Korf.
a. He uses memory in a limited fashion to keep a nogood list to reduce the number
of bin completions. These functions do not keep such a list. Instead, it keeps
a list of all the states_ encountered in the branch and bound tree.
b. These functions do not use Korf's special method of generating pairs of nondominated items.
This could be beneficial in speeding up the program.
3. If int on memory, then it is not necessary to store states_ where the Best Fit Decreasing (BFD)
heuristic equals the local lower bound.
4. The depth first search (DFS) function is designed to find the optimal solution for every subproblem
on which it is called. It does not use global lower and upper bounds for pruning. It only uses
local bounds for pruning. The reason for doing this is that it is desired to build a database
of states_ as the overall BBR algorithm_result for the assembly line balancing problem proceeds. In
order to reuse the states_ from one call of bin_dfs_bbr to the next, we need to know the optimal
number of bins for each State. If a State was pruned using global bounds, then we do not know
its optimal value, hence cannot reuse it.
a. It should be possible to store a lower bound for states_ that were pruned using global bounds.
Then the State's lower bound could be reused for other subproblems. If the State's lower bound
is inadequate to prune a different subproblem, then the State would need to be solved again.
I did not use this approach because in this particular application the local bounds should
usually be as good as the global bounds. The local lower bounds are identical to the global
lower bounds. The local upper bound is from the Best Fit Decreasing heuristic, which should
seldom produce a solution with more than one extra bin, so it should seldom differ from the
global upper bound.
5. Hash Table
a. The hash table for bin packing is separate from the hash table for the assembly line problem.
b. Since we are using DFS, all the information for a State is kept in the hash table.
We do not need to keep a separate list of states_ nor any heaps for choosing the next State
to explore.
c. A character array is used as a bit vector in the hash table to indicate which items
still need to be assigned to a bin. Bit i = 1 if item i has not yet been assigned to a bin.
Note that if bit i = 0, then item i may have been already assigned to a bin, or it may
have been assigned to station in the assembly line problem.
d. Hashing is performed on the sizes of items rather than the items themselves. Due to duplicate
sizes, two bin packing states_ may be identical, even though they have different sets of items.
*/

PointerBinPackingBBR::PointerBinPackingBBR(PointerALBPIBase* problem) {
	problem_ = problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	lb2_values = problem_->lb2_values;
	lb3_values = problem_->lb3_values;
	descending_order = problem_->descending_order;
	sorted_task_times = problem_->sorted_task_times;
	seed = 3.1567;
}
// 新增构造函数：支持人机协作数据
PointerBinPackingBBR::PointerBinPackingBBR(PointerALBPIBase* problem,
	int* custom_t,
	int* custom_descending_order,
	int* custom_sorted_task_times) {
	// 基础信息从problem获取
	problem_ = problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	lb2_values = problem_->lb2_values;
	lb3_values = problem_->lb3_values;
	seed = 3.1567;

	// 使用传入的人机协作数据
	t = custom_t;
	descending_order = custom_descending_order;
	sorted_task_times = custom_sorted_task_times;
}

double PointerBinPackingBBR::ggubfs() {
	double product = 16807.0 * seed;
	int div = int(product / 2147483647.0);
	seed = product - (div * 2147483647.0);
	return (seed / 2147483648.0);
}
int PointerBinPackingBBR::randomize(int n) {
	int truncate = (int)(n * ggubfs()) + 1;
	return truncate;
}
int PointerBinPackingBBR::sum_int(int* x, short* indices) {
	int i, sum = 0;
	for (i = 1; i <= indices[0]; i++) {
		assert((0 < indices[i]) && (indices[i] <= x[0]));
		sum += x[indices[i]];
	}
	return (sum);
}
double PointerBinPackingBBR::sum_double(double* x, short* indices) {
	double sum = 0;
	for (int i = 1; i <= indices[0]; i++) {
		assert((0 < indices[i]) && (indices[i] <= x[0]));
		sum += x[indices[i]];
	}
	return (sum);
}
void PointerBinPackingBBR::initialize_bin_packing() {
	clock_t start_computing_time = clock();
	int i, j, max_n_items_in_load, sum;	
	capacity = ct;
	n_items = n_tasks;
	sizes = t;
	loads = new int** [n_items + 1];
	sum = 0;
	for (i = n_items; i >= 1; i--) {
		sum += sorted_task_times[i];
		if (sum > capacity) {
			break;
		}
	}
	max_n_items_in_load = n_items - i;
	for (i = 0; i <= n_items; i++) {
		loads[i] = new int* [MAX_N_LOADS + 1];
		loads[i][0] = NULL;
		for (j = 1; j <= MAX_N_LOADS; j++) {
			loads[i][j] = new int[max_n_items_in_load + 1];
		}
	}
	n_loads = new int[n_items + 1];
	included = new short[n_items + 1];
	for (i = 1; i <= n_items; i++) included[i] = 0;
	max_size = 0;
	for (i = 1; i <= n_items; i++) {
		if (sizes[i] > max_size) max_size = sizes[i];
	}
	excluded_sizes = new int[max_size + 1];
	sizes_in_key = new int[max_size + 1];
	excluded_sizes[0] = max_size;
	for (i = 1; i <= max_size; i++) {
		excluded_sizes[i] = 0;
		sizes_in_key[i] = 0;
	}
	remaining_items = new short[n_items + 1];
	sum_remaining_items = new int[n_items + 1];
	bin_hash_values = new int[max_size + 1];
	for (i = 1; i <= max_size; i++) {
		bin_hash_values[i] = randomize(Bin_Hash_Size - 1);
	}
	initialize_bin_hash_table();
}
void PointerBinPackingBBR::free_bin_packing() {
	clock_t start_computing_time = clock();
	for (int i = 0; i <= n_items; i++) {
		for (int j = 0; j <= MAX_N_LOADS; j++) {
			if (loads[i][j] != NULL) delete[] loads[i][j];
		}
		delete[] loads[i];
	}
	delete[] loads;
	delete n_loads;
	delete included;
	delete excluded_sizes;
	delete remaining_items;
	delete sum_remaining_items;
	delete bin_hash_values;
	delete sizes_in_key;
	for (int i = 0; i < Bin_Hash_Size; i++) {
		if (bin_hash_table[i].key != NULL) delete bin_hash_table[i].key;
	}
}
// This function uses depth first search(DFS) branch, bound, and remember(BBR) to find an optimal solution
int PointerBinPackingBBR::bin_dfs_bbr(short* list_of_items) {
	int bin_hash_value, state_index, n_preprocessed_bins, opt_n_bins, opt_n_bins_backtrack;
	short* remaining_items = new short[n_items + 1];
	start_computing_time = clock();
	remaining_items[0] = 0;
	n_preprocessed_bins = bin_preprocess(list_of_items, remaining_items);
	bin_hash_value = hash_items(remaining_items);
	bin_status = 0;
	opt_n_bins = dfs_bbr(1, remaining_items, bin_hash_value, sum_int(sizes, remaining_items),
		sum_double(lb2_values, remaining_items), sum_double(lb3_values, remaining_items), &state_index);
	if (bin_status == 0 && state_index >= 0) {
		if (opt_n_bins > 0) {
			opt_n_bins_backtrack = bin_backtrack(state_index);
			assert(opt_n_bins_backtrack == opt_n_bins);
		}
		opt_n_bins += n_preprocessed_bins;
	}
	else { opt_n_bins = -1; }
	delete remaining_items;
	return (opt_n_bins);
}
/*
1. This function performs depth first search (DFS) branch, bound, and remember to find an optimal solution for the bin packing problem.
2. This function is designed to find the optimal solution for every subproblem on which it is called.
It does not use global lower and upper bounds for pruning. It only uses local bounds for pruning.
The reason for doing this is that it is desired to build a database of states_ as the overall BBR algorithm_result
for the assembly line balancing problem is used. In order to reuse the states_ from one call of
bin_dfs_bbr to the next, we need to know the optimal number of bins for each State. If a State
was pruned using global bounds, then we do not know its optimal value, hence cannot reuse it.
a. It should be possible to store a lower bound for states_ that were pruned using global bounds.
Then the State's lower bound could be reused for other subproblems. If the State's lower bound
is inadequate to prune a different subproblem, then the State would need to be solved again.
I did not use this approach because in this particular application the local bounds should
usually be as good as the global bounds. The local lower bounds are identical to the global
lower bounds. The local upper bound is from the Best Fit Decreasing heuristic, which should
seldom produce a solution with more than one extra bin, so it should seldom differ from the
global upper bound.
*/
int PointerBinPackingBBR::dfs_bbr(int depth, short* eligible_tasks, int bin_hash_value, int lb1_sum, double lb2_sum, double lb3_sum, int* state_index) {
	int best_child, i, j, k, lb, lb1, lb2, lb3, n_eligible, n_items_in_load, * solution, opt_n_bins;
	int n_sub_items, sub_hash_value, sub_state_index, sub_lb1_sum, sum_hash_values, z_sub;
	short* items, * sub_eligible;
	double sub_lb2_sum, sub_lb3_sum;
	if ((double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC) > 1.0) bin_status = 2;
	if (bin_status > 0) return -1;
	n_eligible = eligible_tasks[0];
	if (n_eligible == 0) {
		*state_index = -1;
		return 0;
	}
	assert((n_eligible <= 1) || (sizes[eligible_tasks[1]] >= sizes[eligible_tasks[2]]));
	// Check memory to see if this State has been previously encountered. If so, return the answer.
	assert(hash_items(eligible_tasks) == bin_hash_value);
	*state_index = find_in_bin_hash(eligible_tasks, bin_hash_value);
	if (*state_index >= 0) {
		return (bin_hash_table[*state_index].opt_n_bins);
	}
	// Use the best fit decreasing heuristic to find a solution.		
	solution = new int[n_items + 1];
	solution[0] = n_items;
	opt_n_bins = best_fit_decreasing(eligible_tasks, solution);
	// Compute lower bounds (lb1, lb2, lb3 from Scholl and Becker (2006)) for this problem.
	lb1 = (int)ceil((double)lb1_sum / (double)capacity);
	if (lb2_sum - floor(lb2_sum) > pow(10, -8))	lb2 = (int)ceil(lb2_sum);
	else lb2 = (int)floor(lb2_sum);
	if (lb3_sum - floor(lb3_sum) > pow(10, -8)) lb3 = (int)ceil(lb3_sum);
	else lb3 = (int)floor(lb3_sum);
	lb = max(lb1, lb2);
	lb = max(lb, lb3);
	assert(lb <= opt_n_bins);
	if (lb == opt_n_bins) {
		*state_index = insert_in_bin_hash(eligible_tasks, bin_hash_value, -1, opt_n_bins);
		delete solution;
		return (opt_n_bins);
	}
	// Generate the loads for the bin at depth d. The largest item is put into the bin.
	n_loads[depth] = 0;
	bin_gen_nondominated_loads(depth, eligible_tasks, eligible_tasks[1], lb1_sum, lb2_sum, lb3_sum, opt_n_bins);
	best_child = -1;
	items = new short[n_items + 1];
	sub_eligible = new short[n_items + 1];
	for (i = 1; i <= n_loads[depth]; i++) {
		n_items_in_load = loads[depth][i][0];
		sub_lb1_sum = lb1_sum;
		sub_lb2_sum = lb2_sum;
		sub_lb3_sum = lb3_sum;
		sum_hash_values = 0;
		for (j = 1; j <= n_items_in_load; j++) {
			k = items[j] = loads[depth][i][j];
			sum_hash_values += bin_hash_values[sizes[k]];
			sub_lb1_sum -= sizes[k];
			sub_lb2_sum -= lb2_values[k];
			sub_lb3_sum -= lb3_values[k];
		}
		sub_hash_value = (bin_hash_value - sum_hash_values) % Bin_Hash_Size;
		if (sub_hash_value < 0) sub_hash_value += Bin_Hash_Size;
		n_sub_items = 0;
		items[n_items_in_load + 1] = n_items + 1;
		for (j = 1, k = 1; j <= n_eligible; j++) {
			if (eligible_tasks[j] != items[k]) {
				sub_eligible[++n_sub_items] = eligible_tasks[j];
			}
			else {
				k += 1;
			}
		}
		sub_eligible[0] = n_sub_items;
		assert(n_sub_items == n_eligible - n_items_in_load);
		z_sub = dfs_bbr(depth + 1, sub_eligible, sub_hash_value, sub_lb1_sum, sub_lb2_sum, sub_lb3_sum, &sub_state_index);
		if (bin_status > 0) { delete solution; delete[] items; delete sub_eligible; return -1; }
		if (1 + z_sub < opt_n_bins) {
			opt_n_bins = 1 + z_sub;
			best_child = sub_state_index;
			if (check_child(eligible_tasks, best_child) == 1) {
			}
			if (lb == opt_n_bins) {
				*state_index = insert_in_bin_hash(eligible_tasks, bin_hash_value, best_child, opt_n_bins);
				delete solution;
				delete[] items;
				delete sub_eligible;
				return (opt_n_bins);
			}
		}
	}
	*state_index = insert_in_bin_hash(eligible_tasks, bin_hash_value, best_child, opt_n_bins);
	delete solution;
	delete[] items;
	delete sub_eligible;
	return (opt_n_bins);
}
// This routine constructs a solution by backtracking through the states_ and calls check_solution to check it.
int PointerBinPackingBBR::bin_backtrack(int state_index) {
	int* bfd_solution, best_child, flag, i, * in_items, j, n, n_assigned, n_bfd_bins, n_bins, n_remaining;
	int s, * sizes_in_child, * sizes_in_parent, * solution;
	short* items, * remaining_items;
	assert((0 <= state_index) && (state_index < Bin_Hash_Size));
	solution = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) solution[i] = 0;
	// Create the list of items in the problem.
	items = new short[n_items + 1];
	n = 0;
	for (i = 1; i <= n_items; i++) {
		if (IN_SET(bin_hash_table[state_index].key, i)) {
			items[++n] = i;
		}
	}
	items[0] = n;
	// Determine which sizes are used.		
	sizes_in_child = new int[max_size + 1];
	sizes_in_parent = new int[max_size + 1];
	for (s = 1; s <= max_size; s++) {
		sizes_in_child[s] = 0;
		sizes_in_parent[s] = 0;
	}
	in_items = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) in_items[i] = 0;
	for (i = 1; i <= n; i++) {
		assert(in_items[items[i]] == 0);
		in_items[items[i]] = 1;
		sizes_in_parent[sizes[items[i]]] += 1;
	}
	// Backtrack.
	n_bins = 0;
	n_assigned = 0;
	best_child = bin_hash_table[state_index].best_child;
	while (best_child >= 0) {
		n_bins += 1;
		// Determine which sizes are in the parent.
		for (s = 1; s <= max_size; s++) sizes_in_parent[s] = 0;
		for (i = 1; i <= n_tasks; ++i) {
			if (IN_SET(bin_hash_table[state_index].key, i)) {
				sizes_in_parent[sizes[i]] += 1;
			}
		}
		// Determine which sizes are in the child.
		for (s = 1; s <= max_size; s++) sizes_in_child[s] = 0;
		for (i = 1; i <= n_tasks; i++) {
			if (IN_SET(bin_hash_table[best_child].key, i)) {
				sizes_in_child[sizes[i]] += 1;
			}
		}
		// Assign the sizes that are in the parent but not in the child to the current bin.
		for (s = 1; s <= max_size; s++) {
			assert(sizes_in_parent[s] >= sizes_in_child[s]);
			while (sizes_in_parent[s] > sizes_in_child[s]) {
				// Search for an item of size s that has not yet been assigned to a bin.
				flag = 0;
				for (i = 1; i <= n; i++) {
					if ((sizes[items[i]] == s) && (solution[items[i]] == 0)) {
						solution[items[i]] = n_bins;
						n_assigned += 1;
						flag = 1;
						break;
					}
				}
				if (flag == 0) {
					fprintf(stderr, "Unable to find an item of the correct size to assign to the current bin\n");
					exit(1);
				}
				sizes_in_parent[s] -= 1;
			}
		}
		state_index = best_child;
		best_child = bin_hash_table[state_index].best_child;
	}
	// Use the BFD heuristic to assign the remaining items to bins.
	remaining_items = new short[n_items + 1];
	n_remaining = 0;
	for (i = 1; i <= n_items; i++) {
		j = descending_order[i];
		if ((in_items[j] > 0) && (solution[j] == 0)) {
			remaining_items[++n_remaining] = j;
		}
	}
	remaining_items[0] = n_remaining;
	assert(n_assigned + n_remaining == n);
	bfd_solution = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) bfd_solution[i] = 0;
	n_bfd_bins = best_fit_decreasing(remaining_items, bfd_solution);
	for (i = 1; i <= n_remaining; i++) solution[remaining_items[i]] = n_bins + bfd_solution[remaining_items[i]];
	n_bins += n_bfd_bins;
	check_bin_solution(items, solution, n_bins);
	delete solution;
	delete[] items;
	delete remaining_items;
	delete bfd_solution;
	delete sizes_in_child;
	delete sizes_in_parent;
	delete in_items;
	return (n_bins);
}
// This routine checks that solution represents a feasible assignment of items to bins.
void PointerBinPackingBBR::check_bin_solution(short* items, int* solution, int n_bins) {
	int b, i, j, * in_items, n, * sizes_in_items, * sizes_in_solution, * sum_sizes_in_bin;
	assert((1 <= n_bins) && (n_bins <= n_items));
	// Check that the set of sizes of the items in items is the same as the set of sizes of the items in solution.
	// Note that the solution does not have to use the same set of items as in items, it just has to use the same set of sizes.
	in_items = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) in_items[i] = 0;
	sizes_in_items = new int[max_size + 1];
	sizes_in_solution = new int[max_size + 1];
	for (i = 1; i <= max_size; i++) {
		sizes_in_items[i] = 0;
		sizes_in_solution[i] = 0;
	}
	n = items[0];
	for (i = 1; i <= n; i++) {
		assert((1 <= items[i]) && (items[i] <= n_items));
		assert(in_items[items[i]] == 0);
		in_items[items[i]] = 1;
		sizes_in_items[sizes[items[i]]] += 1;
	}
	for (i = 1; i <= n_items; i++) {
		if (solution[i] > 0) {
			assert((0 < solution[i]) && (solution[i] <= n_bins));
			sizes_in_solution[sizes[i]] += 1;
		}
	}
	for (i = 1; i <= max_size; i++) {
		if (sizes_in_items[i] != sizes_in_solution[i]) {
			fprintf(stderr, "The set of sizes of the items in items is not the same as the set of the sizes of solution\n");
			for (j = 1; j <= n_items; j++) {
				if (solution[j] > 0) printf("%2d ", j);
			}
			printf("\n");
			for (j = 1; j <= n_items; j++) {
				if (solution[j] > 0) printf("%2d ", sizes[j]);
			}
			printf("\n");
			exit(1);
		}
	}
	// Compute the amount of space used in each bin.		
	sum_sizes_in_bin = new int[n_bins + 1];
	for (b = 1; b <= n_bins; b++) sum_sizes_in_bin[b] = 0;
	for (i = 1; i <= n_items; i++) {
		b = solution[i];
		assert(0 <= b);
		if (b > 0) {
			assert(b <= n_bins);
			sum_sizes_in_bin[b] += sizes[i];
		}
	}
	// Check that none of the bins are overloaded.
	for (b = 1; b <= n_bins; b++) {
		if (sum_sizes_in_bin[b] > capacity) {
			fprintf(stderr, "capacity is violated\n");
			exit(1);
		}
	}
	delete sum_sizes_in_bin;
	delete in_items;
	delete sizes_in_items;
	delete sizes_in_solution;
}
/*
1. This routine checks if the set of the sizes of the items in best_child is a subset of the set of
sizes of the items in items.
2. Input Variables
a. items = list of items that must be assigned to bins.
The number of items in items should be stored in items[0].
This function assumes sizes[items[1]] >= sizes[items[2] >= ...
b. state_index = state_index of the child State (in bin_hash_table).
3. 1 is returned if the set of items in best_child is not a subset of the items in items.
0 o.w.
*/
int PointerBinPackingBBR::check_child(short* items, int best_child) {
	if (best_child == -1) {
		return 0;
	}
	int i, * in_items, n, * sizes_in_best_child, * sizes_in_items, sum_sizes;
	assert((0 <= best_child) && (best_child < Bin_Hash_Size));
	in_items = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) in_items[i] = 0;
	sizes_in_items = new int[max_size + 1];
	sizes_in_best_child = new int[max_size + 1];
	for (i = 1; i <= max_size; i++) {
		sizes_in_items[i] = 0;
		sizes_in_best_child[i] = 0;
	}
	n = items[0];
	for (i = 1; i <= n; i++) {
		assert((1 <= items[i]) && (items[i] <= n_items));
		assert(in_items[items[i]] == 0);
		in_items[items[i]] = 1;
		sizes_in_items[sizes[items[i]]] += 1;
	}
	for (i = 1; i <= n_items; i++) {
		if (IN_SET(bin_hash_table[best_child].key, i)) {
			sizes_in_best_child[sizes[i]] += 1;
		}
	}
	for (i = 1; i <= max_size; i++) {
		if (sizes_in_items[i] < sizes_in_best_child[i]) {
			fprintf(stderr, "The set of sizes of the items in best_child is not a subset of the sizes of the parent\n");
			return 1;
		}
	}
	// Check if the sizes that are in the parent but not the child will fit into a single bin.
	sum_sizes = 0;
	for (i = 1; i <= max_size; i++) {
		sum_sizes += i * (sizes_in_items[i] - sizes_in_best_child[i]);
	}
	if (sum_sizes > capacity) {
		fprintf(stderr, "The sizes that are in the parent but not the child will fit into a single bin\n");
		return 1;
	}
	delete in_items;
	delete sizes_in_items;
	delete sizes_in_best_child;
	return 0;
}
/*
1. This function sets up the data to call feasible, which generates full loads for a bin in a
bin packing problem.
2. Based on Korf's generation algorithm_result in An Improved Recorder for Optimal Bin Packing.
a. Korf assumes that the largest eligible_tasks item will be fixed in the bin.
I permit the user to specify which item should be fixed in the bin.
b. I compute the initial lower_sum differntly than Korf.
3. This function differs from obtain_reduced_loads_with_bounds_without_number_limit in that it creates a list of loads that can be used in a depth first
search without adding states_ to memory.
4. Input Variables
a. depth = depth in the B&B tree = the number of the bin that is being loaded.
b. eligible_tasks = list of items that are eligible_tasks to be assigned to this bin.
The number of items in eligible_tasks should be stored in eligible_tasks[0].
This function assumes sizes[eligible_tasks[1]] >= sizes[eligible_tasks[2] >= ...
c. fixed_item = item that should be fixed in the bin. I.e., search for all nondominated loads
that contain the fixed item.
g. ns_ub = upper bound on the number of bins needed for all the unassigned items.
*/
void PointerBinPackingBBR::bin_gen_nondominated_loads(int depth, short* eligible_tasks, int fixed_item, int lb1_sum, double lb2_sum, double lb3_sum, int ns_ub) {
	int i, j, lower_sum, n_eligible, remaining_size;
	bin_data bin_data;
	if ((double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC) > 1.0) bin_status = 2;
	if (bin_status > 0) {
		return;
	}
	for (i = 1; i <= excluded_sizes[0]; i++) excluded_sizes[i] = 0;
	assert((0 < fixed_item) && (fixed_item <= n_items));
	n_included = 1;
	included[1] = fixed_item;
	remaining_size = capacity - sizes[fixed_item];
	// Construct the list of remaining items.
	n_remaining_items = 0;
	n_eligible = eligible_tasks[0];
	for (i = 1; i <= n_eligible; i++) {
		j = eligible_tasks[i];
		if ((j != fixed_item) && (sizes[j] <= remaining_size)) {
			remaining_items[++n_remaining_items] = j;
		}
	}
	// Compute the cumulative sum of the sizes of the remaining items, starting from the end of the list.
	// sum_remaining_items[j] = sum_int(k = j, j+1, ..., n_remaining_items} sizes[remaining_items[k]].
	if (n_remaining_items > 0) {
		sum_remaining_items[n_remaining_items] = sizes[remaining_items[n_remaining_items]];
		for (i = n_remaining_items - 1; i > 0; i--) sum_remaining_items[i] = sum_remaining_items[i + 1] + sizes[remaining_items[i]];
	}
	else {
		sum_remaining_items[1] = 0;
	}
	// Load data into bin_data.
	bin_data.bin = depth;
	bin_data.eligible_tasks = eligible_tasks;
	bin_data.lb1_sum = lb1_sum;
	bin_data.lb2_sum = lb2_sum;
	bin_data.lb3_sum = lb3_sum;
	bin_data.ns_ub = ns_ub;
	// Compute a lower bound on the sum of the sizes of the remaining items put into the bin.
	// NotD: Korf uses "The largest single element that can feasibly be added to the bin, plus one."
	// I do not think the plus one is correct. This would prevent any loads from being
	// generated if only one more item can fit in the bin.
	// I use a second lower bound based on the maximum amount of wasted space in this bin.
	lower_sum = capacity - sizes[fixed_item] - (capacity * (ns_ub - 1) - lb1_sum);
	if (lower_sum < 0) lower_sum = 0;
	if (n_remaining_items > 0) lower_sum = max(lower_sum, sizes[remaining_items[1]]);
	// Call feasible to generate the loads.
	if (n_remaining_items > 0) {
		feasible(1, lower_sum, remaining_size, &bin_data);
	}
	else {
		feasible(1, 0, remaining_size, &bin_data);
	}
}
/*
1. This function recursively generates feasible loads for the bin packing problem.
2. Based on Korf's generation algorithm_result in An Improved Recorder for Optimal Bin Packing.
a. Korf's pseudocode did not specify how the lower_sum is used. I use it to
prune if the sum of the sizes of the remaining items is less than lower_sum.
b. I did not write a function to generate all nondominated pairs of items in linear time.
Such a fucntion might speed up this function.
c. I included several tests to prune during the generation process that Korf either did not
use or waited until the load was full to test.
d. It should be possible to compute the subset sums during the generation process and perform
some of the domination testing during the generation process.
3. It recursively adds items to the current bin until it is full (or there are no more items).
To be eligible_tasks to be added, an item j must satisfy the following:
a. sizes(j) <= remaining_size. There is still room for item j in the current bin.
b. excluded(j) = 0. At the root call, excluded should be set to all zeros. After this function loads
item k, it will exclude k from further consideration. This is to avoid enumeration of redundant loads.
3. It calls test_domination to eliminate dominated loads.
5. When a full load is generated, this function will add the corresponding subproblem to the list of loads.
4. Input Variables
a. state_index = state_index of next item to consider putting into the bin.
b. lower_sum is a lower bound on the sum of the sizes of the remaining items put into the bin.
NotD: I cannot see how lower_sum is used in the algorithm_result presented in the paper.
c. upper_sum is an upper bound on the sum of the sizes of the remaining items put into the bin.
*/
void PointerBinPackingBBR::feasible(int state_index, int lower_sum, int upper_sum, bin_datapnt bin_data) {
	int bin, dominated, i, j, k, lb, lb1, lb2, lb3, lb1_sum_unassigned, size_j;
	double lb2_sum_unassigned, lb3_sum_unassigned;
	if ((double)(clock() - start_computing_time) / double(CLOCKS_PER_SEC) > 1.0) bin_status = 2;
	if (bin_status > 0) {
		return;
	}
	//printf("%2d %2d %2d\n", state_index, lower_sum, upper_sum);
	if ((state_index > n_remaining_items) || (upper_sum < sizes[remaining_items[n_remaining_items]])) {
		included[0] = n_included;
		// Compute lower bounds (lb1, lb2, lb3 from Scholl and Becker (2006)) for this load.
		lb1_sum_unassigned = bin_data->lb1_sum;
		lb2_sum_unassigned = bin_data->lb2_sum;
		lb3_sum_unassigned = bin_data->lb3_sum;
		for (j = 1; j <= n_included; j++) {
			k = included[j];
			lb1_sum_unassigned -= sizes[k];
			lb2_sum_unassigned -= lb2_values[k];
			lb3_sum_unassigned -= lb3_values[k];
		}
		lb1 = 1 + (int)ceil((double)lb1_sum_unassigned / (double)capacity);
		lb2 = 1 + (int)ceil(lb2_sum_unassigned);
		lb3 = 1 + (int)ceil(lb3_sum_unassigned);
		lb = max(lb1, lb2);
		lb = max(lb, lb3);
		// Ignore this load if it can be pruned by a simple lower bound.
		if (lb >= bin_data->ns_ub) {
			return;
		}
		// Ignore this load if it is dominated.
		dominated = test_domination(included, bin_data);
		if (dominated == 1) {
			return;
		}
		bin = bin_data->bin;
		n_loads[bin] += 1;
		if (n_loads[bin] > MAX_N_LOADS) { fprintf(stderr, "Bin-lb Maximum number of loads exceeded\n"); bin_status = 1; return; }
		loads[bin][n_loads[bin]][0] = n_included;
		for (i = 1; i <= n_included; i++) loads[bin][n_loads[bin]][i] = included[i];
		return;
	}
	assert((state_index >= n_remaining_items) || (sizes[remaining_items[state_index]] >= sizes[remaining_items[state_index + 1]]));
	// Prune if the sum of the sizes of the remaining items is less than lower_sum.
	if (sum_remaining_items[state_index] < lower_sum) {
		return;
	}
	// Prune if the remaining space in the bin equals the size of an excluded item.
	if ((upper_sum <= excluded_sizes[0]) && (excluded_sizes[upper_sum] > 0)) {
		return;
	}
	j = remaining_items[state_index];
	size_j = sizes[j];
	// If at most one item will fit, add the largest such item.
	if ((state_index < n_remaining_items) && (sum_remaining_items[n_remaining_items - 1] > upper_sum)) {
		while (sizes[remaining_items[state_index]] > upper_sum) {
			state_index += 1;
		}
		j = remaining_items[state_index];
		size_j = sizes[j];
		if (excluded_sizes[size_j] == 0) {
			included[++n_included] = j;
			feasible(state_index + 1, 0, 0, bin_data);
			included[n_included--] = 0;
		}
		return;
	}
	// Main recursion.
	if (size_j > upper_sum) {
		excluded_sizes[size_j] += 1;
		feasible(state_index + 1, lower_sum, upper_sum, bin_data);
		excluded_sizes[size_j] -= 1;
	}
	else if (size_j == upper_sum) {
		if (excluded_sizes[size_j] == 0) {
			included[++n_included] = j;
			feasible(state_index + 1, max(0, lower_sum - size_j), upper_sum - size_j, bin_data);
			included[n_included--] = 0;
		}
	}
	else {
		if (excluded_sizes[size_j] == 0) {
			included[++n_included] = j;
			feasible(state_index + 1, max(0, lower_sum - size_j), upper_sum - size_j, bin_data);
			included[n_included--] = 0;
		}
		excluded_sizes[size_j] += 1;
		feasible(state_index + 1, max(lower_sum, size_j + 1), upper_sum, bin_data);
		excluded_sizes[size_j] -= 1;
	}
}
/*
1. This function tests if a load is dominated.
2. Based on Korf's algorithm_result in An Improved Recorder for Optimal Bin Packing.
a. Korf assumed that the largest item in the load is the fixed item. I am not assuming this.
The fixed item is the first item in the load.
3. Description of the test.
a. I = set of items included in the load.
b. w = size of the fixed item in the load. This item should be common to all the loads tested during a single
call of bin_gen_nondominated_loads.
c. I' = I\{w}.
d. r = capacity - w.
e. E = set of items excluded from the bin.
f. s(Y) = sum of the sizes of the items in Y.
g. I is dominated <==> there exists a subset of I'' of I' and x in E such that s(I'') <= x and x - s(I'') <= r - s(I').
(I.e. I' contains a subset sum that can be replaced by an excluded element w/o exceedingg the capacity.)
4. Input Variables
a. items = set of items in the load. Assume sizes[items[2]] >= sizes[items[3]] >= ...
Do not assume sizes[items[1]] >= sizes[items[2]].
The number of items in items should be stored in items[0].
*/
int PointerBinPackingBBR::test_domination(short* items, bin_datapnt bin_data) {
	int dominated, i, j, largest_size, n_items_in_load;
	int s, s2, s3, size_i, size_of_load, stop, * subset_sums, wasted_space;
	dominated = 0;
	size_of_load = sum_int(sizes, items);
	// The load is dominated if an excluded item can be added without exceeding the capacity.
	i = 1;
	while ((i <= excluded_sizes[0]) && (excluded_sizes[i] == 0)) i += 1;
	if (i > excluded_sizes[0]) { // There are no excluded items, so the load is not dominated.
		return (dominated);
	}
	else {
		if (size_of_load + i <= capacity) {
			dominated = 1;
			return (dominated);
		}
	}
	wasted_space = capacity - size_of_load;
	n_items_in_load = items[0];
	if (wasted_space > 0) {
		for (j = 2; j <= n_items_in_load; j++) {
			i = items[j];
			size_i = sizes[i];
			stop = min(size_i + wasted_space, excluded_sizes[0]);
			for (s = size_i + 1; s <= stop; s++) {
				if (excluded_sizes[s] > 0) {
					dominated = 1;
					return (dominated);
				}
			}
		}
	}
	largest_size = sizes[bin_data->eligible_tasks[1]];
	subset_sums = new int[largest_size + 1];
	for (i = 0; i <= largest_size; i++) subset_sums[i] = 0;
	subset_sums[sizes[items[n_items_in_load]]] = 1;
	for (j = n_items_in_load - 1; j >= 2; j--) {
		i = items[j];
		size_i = sizes[i];
		for (s = largest_size - size_i; s > 0; s--) {
			if (subset_sums[s] > 0) {
				s2 = s + size_i;
				if (subset_sums[s2] == 0) {
					// s2 is a subset sum that has not been encountered previously.
					// update_population subset_sums and check if there exists an excluded item that can replace the subset.
					subset_sums[s2] = 1;
					stop = min(s2 + wasted_space, excluded_sizes[0]);
					for (s3 = s2; s3 <= stop; s3++) {
						if (excluded_sizes[s3] > 0) {
							dominated = 1;
							delete subset_sums;
							return (dominated);
						}
					}
				}
			}
		}
		subset_sums[size_i] = 1;
	}
	delete subset_sums;
	return (dominated);
}
/*
1. This function uses the best fit decreasing (BFD) heuristic to assign the items to the bins
for the bin packing problem.
2. The largest item is put into the first bin. The remaining items are assigned in order to
the fullest bin in which it will fit. If an item does not fit into a bin, it is assigned
to a new bin.
3. This function uses an O(n^2) implementation, although the algorithm_result can be implemented to run_instances in O(n log(n)).
4. Input Variables
a. available_items = list of items to pack into the bins.
The number of items in available_items should be stored in available_items[0].
This function assumes sizes(available_items(1)) >= sizes(available_items(2) >= ...
b. bin = the number of the first bin to use. This function is designed to be called during a branch & bound
algorithm_result where some bins have already been filled.
5. Output Variables
a. n_bins_used = number of bins used in the solution constructed by the BFD heuristic.
b. solution[i] = the bin to which item i was assigned.
= 0 if item i was not one of the available items.
*/
int PointerBinPackingBBR::best_fit_decreasing(short* available_items, int* solution) {
	int i, j, state_index, k, n_available_items, n_bins_used, new_remaining_size, n_open_bins, size_j;
	open_bin* open_bins;
	n_available_items = available_items[0];
	n_bins_used = 0;
	for (i = 1; i <= n_items; i++) solution[i] = 0;
	if (n_available_items == 0) return (n_bins_used);
	open_bins = new open_bin[n_available_items + 1];
	n_open_bins = 0;
	// Main loop.
	state_index = 1;
	for (i = 1; i <= n_available_items; i++) {
		j = available_items[i];
		size_j = sizes[j];
		// If there are no open bins, then put j into a new bin.
		if (n_open_bins == 0) {
			n_bins_used += 1;
			n_open_bins = 1;
			solution[j] = n_bins_used;
			open_bins[1].remaining_size = capacity - size_j;
			open_bins[1].bin = solution[j];
			state_index = 1;
			continue;
		}
		// Find the fullest bin into which j fits.
		if (size_j < open_bins[state_index].remaining_size) {
			while ((state_index > 1) && (size_j <= open_bins[state_index - 1].remaining_size)) state_index -= 1;
		}
		else {
			while ((state_index <= n_open_bins) && (size_j > open_bins[state_index].remaining_size)) state_index += 1;
			if (state_index > n_open_bins) {
				// Item j did not fit into any of the open bins, so it must be put into a new bin.
				// The new bin should always have the largest remaining space, so it should be added to the end of the list of open bins.
				n_bins_used += 1;
				n_open_bins += 1;
				solution[j] = n_bins_used;
				open_bins[n_open_bins].remaining_size = capacity - size_j;
				open_bins[n_open_bins].bin = solution[j];
				continue;
			}
		}
		// Put item j into the open bin.
		assert((0 < state_index) && (state_index <= n_open_bins));
		assert(size_j <= open_bins[state_index].remaining_size);
		if ((state_index > 1) && (size_j < open_bins[state_index - 1].remaining_size)) { fprintf(stderr, "Incorrect state_index in best_fit_decreasing\n"); exit(1); }
		solution[j] = open_bins[state_index].bin;
		open_bins[state_index].remaining_size = open_bins[state_index].remaining_size - size_j;
		if (open_bins[state_index].remaining_size > 0) {
			// Move the bin so that the bins are sorted.
			k = state_index - 1;
			new_remaining_size = open_bins[state_index].remaining_size;
			while ((k > 0) && (open_bins[k].remaining_size > new_remaining_size)) {
				open_bins[k + 1] = open_bins[k];
				k -= 1;
			}
			open_bins[k + 1].remaining_size = new_remaining_size;
			open_bins[k + 1].bin = solution[j];
		}
		else {
			for (k = state_index + 1; k <= n_open_bins; k++) open_bins[k - 1] = open_bins[k];
			n_open_bins -= 1;
			if (state_index > n_open_bins) state_index = n_open_bins;
		}
	}
	delete open_bins;
	return (n_bins_used);
}
/*
1. This function performs some simple preprocessing for the bin packing problem.
2. Input Variables
a. eligible_tasks = list of items that must be assigned to bins.
The number of items in eligible_tasks should be stored in eligible_tasks[0].
This function assumes sizes[eligible_tasks[1]] >= sizes[eligible_tasks[2] >= ...
3. Output Variables
a. n_bins_used = the number of bins used by the items that were put into bins by preprocessing.
b. remaining_items contains the set of items that were not eliminated by preprocessing.
*/
int PointerBinPackingBBR::bin_preprocess(short* eligible_tasks, short* remaining_items) {
	int i, j, n_bins_used, n_eligible, n_small, n_remaining;
	int* small_items;
	assert(check_bin_preprocess_data(eligible_tasks) == 1);
	n_eligible = eligible_tasks[0];
	small_items = new int[n_eligible + 1];
	n_bins_used = 0;
	n_remaining = 0;
	n_small = 0;
	i = 1;
	j = n_eligible;
	while (i < j) {
		if (sizes[eligible_tasks[i]] + sizes[eligible_tasks[j]] > capacity) {
			remaining_items[++n_remaining] = eligible_tasks[i];
			i += 1;
		}
		else if (sizes[eligible_tasks[i]] + sizes[eligible_tasks[j]] == capacity) {
			n_bins_used += 1;
			i += 1;
			j -= 1;
		}
		else {
			small_items[++n_small] = eligible_tasks[j];
			j -= 1;
		}
	}
	if (i == j) {
		remaining_items[++n_remaining] = eligible_tasks[i];
	}
	assert(n_remaining + n_small + 2 * n_bins_used == n_eligible);
	for (i = n_small; i > 0; i--) {
		remaining_items[++n_remaining] = small_items[i];
	}
	remaining_items[0] = n_remaining;
	delete small_items;
	return (n_bins_used);
}
/*
1. This function performs some simple tests on the data input into the bin_preprocess function.
2. Input Variables
a. eligible_tasks = list of items that must be assigned to bins.
The number of items in eligible_tasks should be stored in eligible_tasks[0].
This function assumes sizes[eligible_tasks[1]] >= sizes[eligible_tasks[2] >= ...
3. Output Variables
a. 1 is returned if no errors are found, o.w. 0 is returned.
*/
int PointerBinPackingBBR::check_bin_preprocess_data(short* eligible_tasks) {
	int i, n_eligible, prev_size, status = 1;
	n_eligible = eligible_tasks[0];
	prev_size = Big_Int;
	for (i = 1; i <= n_eligible; i++) {
		if ((sizes[eligible_tasks[i]] < 1) || (sizes[eligible_tasks[i]] > capacity)) {
			printf("Illegal entry in bin_preprocessing");
			status = 0;
			return status;
		}
		if (prev_size < sizes[eligible_tasks[i]]) {
			printf("sizes are not sorted in bin_preprocess");
			status = 0;
			return status;
		}
		prev_size = sizes[eligible_tasks[i]];
	}
	return status;
}
/*
1. This routine initializes the bin hash table.
2. Bin_Hash_Size = the Task_Num of the hash table. It must be a prime number.
Currently using linear probing, but if quadratic probing is used, then
it must be a prime of the form 4j+3. 4000039=4 *1000009+3
3. This routine initializes the key of every entry in the hash table to NULL.
4. n_in_bin_hash_table = # of entries stored in the bin hash table.
*/
void PointerBinPackingBBR::initialize_bin_hash_table() {
	n_in_bin_hash_table = 0;
	for (int i = 0; i < Bin_Hash_Size; i++) {
		bin_hash_table[i].key = NULL;
	}
}
/*
1. This routine computes the key corresponding to a set of items.
2. The jth bit of key is set to one if item j is in items, o.w. it is set to zero.
3. Items are in positions 1,...,n.
The number of items in items should be stored in items[0].
*/
void PointerBinPackingBBR::compute_key(int* key, short* items) {
	int i, n, n_bytes;
	n_bytes = (n_items / 8) + ((n_items % 8) == 0 ? 0 : 1);
	for (i = 0; i < n_bytes; i++) key[i] = 0;
	n = items[0];
	for (i = 1; i <= n; i++) {
		assert((1 <= items[i]) && (items[i] <= n_items));
		SET1(key, items[i]);
	}
}
/*
1. This routine computes the hash value of a set of items.
2. It uses a simple modular hash function.
3. items are in positions 1,...,n.
The number of items in items should be stored in items[0].
4. bin_hash_values[s] = hash value assigned to size s for the bin packing problem..
5. The hash value is returned.
*/
int PointerBinPackingBBR::hash_items(short* items) {
	int i, state_index, n;
	state_index = 0;
	n = items[0];
	for (i = 1; i <= n; i++) {
		assert((1 <= items[i]) && (items[i] <= n_items));
		state_index = (state_index + bin_hash_values[sizes[items[i]]]) % Bin_Hash_Size;
	}
	return state_index;
}
/*
1. This routine computes the hash value of a key.
2. It uses a simple modular hash function.
3. bin_hash_values[s] = hash value assigned to size s for the bin packing problem..
4. The hash value is returned.
*/
int PointerBinPackingBBR::hash_key(int* key) {
	int state_index;
	state_index = 0;
	for (int i = 1; i <= n_items; i++) {
		if (IN_SET(key, i)) state_index = (state_index + bin_hash_values[sizes[i]]) % Bin_Hash_Size;
	}
	return state_index;
}
/*
1. This routine uses the linear probing method to insert_into_hash_table_and_store_state a
a set of items into the bin hash table.
2. state_index_copy = the state_index in the hash table to begin attempting to insert_into_hash_table_and_store_state the items.
If state_index_copy == 0, then it is computed from scratch using the items.
3. -1 is returned if the hash table is full,
-2 is returned if the key is already in the hash table,
o.w. the state_index where the key is stored in bin_hash_table is returned.
*/
int PointerBinPackingBBR::insert_in_bin_hash(short* items, int state_index_copy, int best_child, int opt_n_bins) {
	int state_index, n_bytes;
	if (n_in_bin_hash_table >= Bin_Hash_Size - 1) {
		fprintf(stderr, "Bin hash table is full\n");
		return -1;
	}
	assert((0 <= state_index_copy) && (state_index_copy < Bin_Hash_Size));
	if (state_index_copy == 0)
		state_index = hash_items(items);
	else
		state_index = state_index_copy;
	assert((0 <= state_index) && (state_index < Bin_Hash_Size));
	while (bin_hash_table[state_index].key != NULL) {
		if (compare_sizes(bin_hash_table[state_index].key, items) == 1) {
			fprintf(stderr, "Key is already in the bin hash table\n");
			return (-2);
		}
		else {
			state_index = (state_index + 1) % Bin_Hash_Size;
		}
	}
	n_bytes = (n_items / 8) + ((n_items % 8) == 0 ? 0 : 1);
	bin_hash_table[state_index].key = new int[n_bytes];
	compute_key(bin_hash_table[state_index].key, items);
	bin_hash_table[state_index].best_child = best_child;
	bin_hash_table[state_index].opt_n_bins = opt_n_bins;
	n_in_bin_hash_table += 1;
	return state_index;
}
/*
1. This routine searches the bin hash table for a key that represents the same set of item sizes
as those for items.
2. It uses linear probing.
3. If such a key is found, the state_index in the hash table is returned,
o.w., -1 is returned.
4. state_index_copy = the state_index in the hash table to begin searching for the key.
If state_index_copy == 0, then it is computed from scratch using items.
c:\sewell\research\schedule\rtardy\cprogram\memory.c.
*/
int PointerBinPackingBBR::find_in_bin_hash(short* items, int state_index_copy) {
	int state_index;
	assert((0 <= state_index_copy) && (state_index_copy < Bin_Hash_Size));
	if (state_index_copy == 0)
		state_index = hash_items(items);
	else
		state_index = state_index_copy;
	assert((0 <= state_index) && (state_index < Bin_Hash_Size));
	while (bin_hash_table[state_index].key != NULL) {
		if (compare_sizes(bin_hash_table[state_index].key, items) == 1) {
			return state_index;
		}
		else {
			state_index = (state_index + 1) % Bin_Hash_Size;
		}
	}
	return -1;
}
/*
1. This routine compares the set of items represented by key to determine if it represents
the same set of sizes as the items in items.
2. 1 is returned if the sets of sizes are the same, o.w. 0 is returned.
*/
int PointerBinPackingBBR::compare_sizes(int* key, short* items) {
	int i, n, n_key, status;
	int* items_in_key;
	status = 1;
	n_key = 0;
	items_in_key = new int[n_items + 1];
	for (i = 1; i <= n_items; i++) {
		if (IN_SET(key, i)) {
			sizes_in_key[sizes[i]] += 1;
			items_in_key[++n_key] = i;
		}
	}
	// Determine if items represents the same set of sizes.
	n = items[0];
	if (n == n_key) {
		for (i = 1; i <= n; i++) {
			if (sizes_in_key[sizes[items[i]]] > 0) {
				sizes_in_key[sizes[items[i]]] -= 1;
			}
			else {
				status = 0;
				break;
			}
		}
	}
	else {
		status = 0;
	}
	for (i = 1; i <= n_key; i++) sizes_in_key[sizes[items_in_key[i]]] = 0;
	delete items_in_key;
	return status;
}
