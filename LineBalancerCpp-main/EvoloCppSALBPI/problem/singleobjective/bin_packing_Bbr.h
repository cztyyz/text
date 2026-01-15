#define Big_Int 2147483647
#define IN_SET(set,j) ((set[(j-1)/8] << ((j-1) % 8)) & 128) // Return the value of bit j
#define SET1(set,j) (set[(j-1)/8] |= (128 >> ((j-1) % 8))) // element_set bit j to one
#define SET0(set,j) (set[(j-1)/8] &= ~(128 >> ((j-1) % 8))) // element_set bit j to zero
#define MAX_N_LOADS 50 
#define Bin_Hash_Size 400031


#ifndef __bin_hash_record__
#define __bin_hash_record__
typedef struct bin_hash_record {
	int* key; // Used as a bit vector. Bit i = 1 if item i has not yet been assigned to a bin.
	int opt_n_bins; // Optimal number of bins for this State.
	int best_child; // state_index in the bin_hash_table where the best child is stored. Used
	// for backtracking. -1 indicates all items packed or BFD heuristic is optimal.
} bin_hash_record;
#endif


#ifndef __bin_data__
#define __bin_data__
typedef struct bin_data {
	int bin; // The number of the bin that is being loaded.
	short* eligible_tasks; // Points to the list of items that are eligible_tasks to be assigned to this bin.
	int lb1_sum; // Sum of the sizes of the eligible_tasks items.
	double lb2_sum;
	double lb3_sum; // Sum of the lb3 values of the eligible_tasks items.
	int ns_ub; // Upper bound on the number of bins needed for all the eligible_tasks items.
} bin_data, * bin_datapnt;
#endif


#ifndef __open_bin__
#define __open_bin__
typedef struct open_bin {
	int remaining_size; // The amount of space left in the bin.
	int bin; // The number of this bin.
} open_bin, * open_binpnt;
#endif


#ifndef __PointerSALBPIBinPacking__
#define __PointerSALBPIBinPacking__
#include <assert.h>
#include "SALBPI_problems.h"
class PointerBinPackingBBR {
public:
	PointerALBPIBase* problem_;
	int n_tasks;
	int ct;
	int* t;
	double* lb2_values;
	double* lb3_values;
	int* descending_order;
	int* sorted_task_times;
	double seed;

	int bin_status; // used to stop the search process if the maximum number of loads is exceeded.
	int capacity; // size of the bins, which equals the ct time.
	int max_size; // maximum item size.
	int n_items; // number of items, which equals the number of assigned_tasks.
	int*** loads; // loads[d][.][.] contains the loads at level d.
	int* n_loads; // n_loads[d] = number of loads at level d.
	int* sizes; // sizes[j] = size of item j, which equals t[j].
	int* sizes_in_key; // sizes_in_key[s] = number of items of size s in the key (used by compare_bin_keys).
	clock_t start_computing_time;
	short* included; // list of items currently in the bin.
	int* excluded_sizes; // excluded_sizes(s) = number of items of size s that are currently excluded from the bin.
	int n_included; // number of items currently in the bin.
	int n_remaining_items; // number of items still available to put in the bin.
	short* remaining_items; // list of items still available to be put in the bin.
	int* sum_remaining_items; // sum_remaining_items[j] = sum_int(k = j, j+1, ..., n_remaining_items} sizes[remaining_items[k]].
	int n_in_bin_hash_table;
	bin_hash_record bin_hash_table[Bin_Hash_Size];
	int* bin_hash_values; // bin_hash_values(s) = hash value assigned to size s for the bin packing problem.

	PointerBinPackingBBR(PointerALBPIBase* problem);
	// 新增构造函数：支持人机协作数据
	PointerBinPackingBBR(PointerALBPIBase* problem,
		int* custom_t,
		int* custom_descending_order,
		int* custom_sorted_task_times);
	double ggubfs();
	int randomize(int n);
	int sum_int(int* x, short* indices);
	double sum_double(double* x, short* indices);
	void initialize_bin_packing();
	void free_bin_packing();
	int calculate_BPLB(short* degrees);
	int bin_dfs_bbr(short* list_of_items);
	int dfs_bbr(int depth, short* eligible_tasks, int bin_hash_value, int lb1_sum, double lb2_sum, double lb3_sum, int* state_index);
	int bin_backtrack(int state_index);
	void check_bin_solution(short* items, int* solution, int n_bins);
	int check_child(short* items, int best_child);
	void bin_gen_nondominated_loads(int depth, short* eligible_tasks, int fixed_item, int lb1_sum, double lb2_sum, double lb3_sum, int ns_ub);
	void feasible(int state_index, int lower_sum, int upper_sum, bin_datapnt bin_data);
	int test_domination(short* items, bin_datapnt bin_data);
	int best_fit_decreasing(short* available_items, int* solution);
	int bin_preprocess(short* eligible_tasks, short* remaining_items);
	int check_bin_preprocess_data(short* eligible_tasks);
	void initialize_bin_hash_table();
	void compute_key(int* key, short* items);
	int hash_items(short* items);
	int hash_key(int* key);
	int insert_in_bin_hash(short* items, int state_index_copy, int best_child, int opt_n_bins);
	int find_in_bin_hash(short* items, int state_index_copy);
	int compare_sizes(int* key1, short* items);
};
#endif