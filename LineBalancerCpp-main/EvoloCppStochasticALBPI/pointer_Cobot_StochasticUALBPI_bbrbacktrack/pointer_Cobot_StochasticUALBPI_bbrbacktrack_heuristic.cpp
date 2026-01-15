#define Big_Int 2147483647
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_heuristic.h"
#include <vector>
#include <algorithm>  // 确保包含 - 提供 std::min, std::max, std::sort, std::shuffle 等
#include <cstdlib>
#include <chrono>
#include <iostream>
#include <iomanip>    //  确保包含 - 提供 std::setprecision, std::fixed 等
#include <random>     //  确保包含 - 提供 std::random_device, std::mt19937, std::uniform_int_distribution 等
#include <cmath>      //  确保包含 - 提供 sqrt, max 等数学函数
#include <fstream>    //  确保包含 - 提供 std::ofstream 等文件操作
#include <string>     //   提供 std::string 类型
#include <cassert>    //   用于断言检查
#include <climits>    //   提供 INT_MAX, INT_MIN 等常量

// 为了兼容性，如果编译器不支持std::min，提供宏定义
#ifndef std_min_defined
#define std_min_defined
#ifndef min
#define min(a,b) std::min(a,b)
#endif
#ifndef max  
#define max(a,b) std::max(a,b)
#endif
#endif

PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic(CobotStochasticUALBPIBbrbacktrackBase* problem, int max_n_full_loads) {
	problem_ = problem;
	z_alpha = problem_->z_alpha;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	robot_type = problem_->robot_type;
	limit_of_robots = problem_->limit_of_robots;
	remaining_robots = limit_of_robots; // 初始化为总的协作工位数量
	//t = problem_->t;
	tp = problem_->tp;
	//variance = problem_->variance;
	vp = problem_->vp;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	//dominates = problem_->dominates;
	//rev_dominates = problem_->rev_dominates;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	// 协作权重需要在类内计算，不是从基类获取
	positional_weight_cobot = nullptr;      // 将在需要时计算
	rev_positional_weight_cobot = nullptr;  // 将在需要时计算
	hash_values = problem_->hash_values;
	lb1_values_ = problem_->lb1_values_;
	lb2_values_ = problem_->lb2_values_;
	lb3_values_ = problem_->lb3_values_;
	//descending_order = problem_->descending_order;
	//sorted_task_times = problem_->sorted_task_times;
	human_descending_order = problem_->human_descending_order;
	human_sorted_task_times = problem_->human_sorted_task_times;
	cobot_descending_order = problem_->cobot_descending_order;
	cobot_sorted_task_times = problem_->cobot_sorted_task_times;

	max_n_full_loads_ = max_n_full_loads;

	// 初始化启发式权重参数（在循环中会重新赋值）
	alpha_obj = 0.0;    // 位置权重系数初始化为0
	beta_obj = 0.0;     // 连接度权重系数初始化为0
	gamma_obj = 0.0;    // 基础偏置项初始化为0
	ns_ub_ = n_tasks + 1; // 工位数上界初始化

	list_of_items = new short[n_tasks + 1];
	degrees = new short[n_tasks + 1];
	rev_degrees = new short[n_tasks + 1];
	task_side = new char[n_tasks + 1];
	best_tasks_side = new char[n_tasks + 1];
	best_tasks = new short[n_tasks + 1];
	eligible_tasks = new short[(n_tasks + 1) * n_tasks];
	assigned_tasks = new short[n_tasks + 1];
	task_station = new short[n_tasks + 1];
	//lower_bounding_ = new PointerStochasticALBPILowerBounding(problem);

	// 初始化动态分配的下界数组指针
	lb2_values = nullptr;
	lb3_values = nullptr;

	initialize_assignment_structures();
}
PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::~PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic() {
	delete[] list_of_items;
	delete[] degrees;
	delete[] rev_degrees;
	delete[] task_side;
	delete[] best_tasks_side;
	delete[] best_tasks;
	delete[] eligible_tasks;
	delete[] assigned_tasks;
	delete[] task_station;

	// 删除协作权重数组（如果已分配）
	if (positional_weight_cobot != nullptr) delete[] positional_weight_cobot;
	if (rev_positional_weight_cobot != nullptr) delete[] rev_positional_weight_cobot;

	// lb1_values_, lb2_values_, lb3_values_是从problem_对象中获取的指针，不需要在这里删除
	// 删除在compute_lb2_values_initial和compute_lb3_values_initial中动态分配的数组
	if (lb2_values != nullptr) delete[] lb2_values;
	if (lb3_values != nullptr) delete[] lb3_values;
	//delete lower_bounding_;
}
Solution* PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::hoffman() {
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
		best_tasks_side[i] = -1;
	} //将任务的前向和后向度恢复到初始状态（即每轮重置图结构）
	 //初始化任务分配边为未分配状态（-1 表示未赋值）
	for (int i = 0; i <= n_tasks; i++) {
		best_tasks[i] = -1;
		eligible_tasks[i] = -1;
		assigned_tasks[i] = -1;
		task_station[i] = -1;
	} //清空与任务选择和分配工位有关的中间变量
	int n_assigned = 0;
	int n_stations = 0;
	station = 0;  //初始化：已分配任务数、当前工位数
	while (n_assigned < n_tasks) {   //开始每个工位的构建（直到所有任务都被分配）
		int n_eligible = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
				eligible_tasks[++n_eligible] = i;
			}
		}  //找出当前满足前置或后置关系的"可调度任务"放入 eligible_tasks[] 中。
		min_cost = Big_Int;
		best_tasks[0] = 0;
		n_full_loads = 0;    //初始化当前工位下的最佳任务组
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = calculate_lower_bound(list_of_items, 1) + station;   //1.list_of_items 存储当前还未被分配的任务集合;
		//2.用于调用下界估计函数，如果下界 + 当前工位 ≥ 当前最优解上界，则可以直接提前终止
		if (ns_lb >= ns_ub_) {
			int number_of_variables_ = n_tasks;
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
			for (int i = 1; i <= number_of_variables_; i++) {
				new_solution->set_value(i, task_station[i]);
			}
			return new_solution;
		}//剪枝退出（下界过大）
		n_stations += 1;
		station = n_stations;   //创建新工位并选择任务
		obtain_reduced_loads_without_bounds_with_number_limit(1, ct, 1, n_eligible, ct, 0.0);
		//此函数是核心调度子程序，试图基于启发式策略在当前节拍 ct 下，从 eligible_tasks 中挑出一组任务，构建一个合适的任务集合，赋给当前工位。
		//它会在 best_tasks[] 中输出最佳分配组。
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			task_side[best_tasks[ii]] = best_tasks_side[best_tasks[ii]];
			task_station[best_tasks[ii]] = n_stations;
		} //记录任务分配结果,将被选中的任务实际标记为已分配，更新任务在哪个工位、在哪一侧
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			n_assigned += 1;
			int i = best_tasks[ii];
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
				}
			}
		} //更新度信息（削减图结构),根据该任务选择的边（左侧 or 右侧），更新其子任务或父任务的度信息
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 3;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_ + 1, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_ + 1];
	for (int i = 0; i <= number_of_variables_; i++) {
		variables[i] = new Int(1, number_of_variables_);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations;  //构造最终可行解，设置目标函数为使用的工位数。
	for (int i = 1; i <= number_of_variables_; i++) {
		if (task_side[i] == 1) {
			new_solution->set_value(i, task_station[i]);
		}
		else {
			new_solution->set_value(i, 2 * n_stations + 1 - task_station[i]);
		}
	}//任务分配方案编码方式：左侧工位编号：1至n,右侧工位编号：2n + 1 - 当前编号
	//std::cout << new_solution->number_of_variables_ << std::endl;
	/*for (int i = 0; i < new_solution->number_of_variables_; i++) {
		std::cout << i << " " << new_solution->get_value(i) << std::endl;
	}*/

	/*
	for (int i = 1; i <= number_of_variables_; i++) {     	// 设置变量值
		new_solution->set_value(i, task_station[i]);  // 正常设置
	}

	// 测试 get_value 是否读回相同值,如果没有输出 mismatch，那说明 get_value(i) 返回值与 set_value(i, ...) 写入的一致
	for (int i = 1; i <= number_of_variables_; i++) {
		int set_station = task_station[i];
		int get_station = new_solution->get_value(i);

		if (set_station != get_station) {
			std::cout << "[Mismatch] Task " << i << ": set=" << set_station << ", get=" << get_station << std::endl;
		}
	}*/
	return new_solution;
}

Solution* PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::modified_hoffman() {
	ns_ub_ = n_tasks + 1;
	int n_stations;
	Solution* local_best = NULL;
	for (alpha_obj = 0.000; alpha_obj <= 0.02; alpha_obj += 0.005) {
		for (beta_obj = 0.000; beta_obj <= 0.02; beta_obj += 0.005) {
			for (gamma_obj = 0; gamma_obj <= 0.03; gamma_obj += 0.01) {
				if (ns_ub_ == problem_->root_ns_lb) {
					break;
				}
				Solution* new_solution = hoffman();
				n_stations = (int)new_solution->objectives_[0];
				if (n_stations < ns_ub_) {
					ns_ub_ = n_stations;
					if (local_best != NULL) {
						delete local_best;
					}
					local_best = new_solution->__copy__();
				}

				delete new_solution;
			}
		}
	}
	return local_best;
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		// tp数组使用0基索引，需要转换 tp[i-1][0]
		double time_needed = tp[i - 1][0] + z_alpha * sqrt(total_var + vp[i - 1][0]);
		if (time_needed <= remaining_time) {   // 工位内任务时间 = 平均时间 + Z_α × √(累积方差)
			if (degrees[i] == 0) {
				task_side[i] = 1;
			}
			else {
				task_side[i] = 2;
			}
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
					if ((degrees[j] == 0) && (rev_degrees[j] > 0)) {
						eligible_tasks[++sub_n_eligible] = j;
					}
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
					if ((degrees[j] > 0) && (rev_degrees[j] == 0)) {
						eligible_tasks[++sub_n_eligible] = j;
					}
				}
			}
			// tp和vp数组使用0基索引，需要转换 tp[i-1][0] 和 vp[i-1][0]
			int sub_remaining_time = remaining_time - tp[i - 1][0];
			double sub_var = total_var + vp[i - 1][0];  // 正确：累加方差
			double sub_cost;
			if (task_side[i] == 1) {
				sub_cost = cost - tp[i - 1][0] - alpha_obj * positional_weight[i] - beta_obj * successors[i][0] + gamma_obj;
			}
			else {
				sub_cost = cost - tp[i - 1][0] - alpha_obj * rev_positional_weight[i] - beta_obj * predecessors[i][0] + gamma_obj;
			}
			obtain_reduced_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			if (task_side[i] == 1) {
				degrees[i] += 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] += 1;
				}
			}
			else {
				rev_degrees[i] += 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] += 1;
				}
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		// tp和vp数组使用0基索引，需要转换 tp[i-1][0] 和 vp[i-1][0]
		double time_needed = tp[i - 1][0] + z_alpha * sqrt(total_var + vp[i - 1][0]);  // 正确：对方差和开方
		if (time_needed <= remaining_time) {
			if (degrees[i] == 0) {
				task_side[i] = 1;
			}
			else {
				task_side[i] = 2;
			}
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
				}
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0) && ((degrees[j] == 0) || (rev_degrees[j] == 0))) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			// tp和vp数组使用0基索引，需要转换 tp[i-1][0] 和 vp[i-1][0]
			int sub_remaining_time = remaining_time - tp[i - 1][0];
			double sub_var = total_var + vp[i - 1][0];  // 正确：累加方差
			double sub_cost;
			if (task_side[i] == 1) {
				sub_cost = cost - tp[i - 1][0] - alpha_obj * positional_weight[i] - beta_obj * successors[i][0] + gamma_obj;
			}
			else {
				sub_cost = cost - tp[i - 1][0] - alpha_obj * rev_positional_weight[i] - beta_obj * predecessors[i][0] + gamma_obj;
			}
			obtain_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			if (task_side[i] == 1) {
				degrees[i] += 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] += 1;
				}
			}
			else {
				rev_degrees[i] += 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] += 1;
				}
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}

Solution* PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::hoffman_with_deep(int* deep) {
	// 清空任务分配记录
	clear_assignment();

	// 初始化图结构与任务分配状态
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
		best_tasks_side[i] = -1;
	}
	for (int i = 0; i <= n_tasks; i++) {
		best_tasks[i] = -1;
		eligible_tasks[i] = -1;
		assigned_tasks[i] = -1;
		task_station[i] = -1;
	}

	int n_assigned = 0;
	int n_stations = 0;
	station = 0;

	while (n_assigned < n_tasks) {
		// 获取当前可调度任务
		int n_eligible = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
				eligible_tasks[++n_eligible] = i;
			}
		}

		// 初始化当前工位任务组
		min_cost = Big_Int;
		best_tasks[0] = 0;
		n_full_loads = 0;

		// 计算下界估计
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		// 更新剩余机器人数量并进行下界计算
		update_remaining_robots(deep, n_stations);
		ns_lb = calculate_lower_bound(list_of_items, 2) + station;

		// 剪枝：若当前下界 + 已用工位 ≥ 当前上界
		if (ns_lb >= ns_ub_) {
			int number_of_variables_ = n_tasks;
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
			for (int i = 1; i <= number_of_variables_; i++) {
				new_solution->set_value(i, task_station[i]);
			}
			return new_solution;
		}

		// 添加一个新工位
		n_stations += 1;
		station = n_stations;

		// 传入 deep[] 的工位操作模式，用于判断协作或人工操作
		// 该函数内部需使用以下模式判断（会在后续函数中加入）：
		// bool use_cobot = (deep[station - 1] == 1) && (tp[i][2] < 100000);
		// int t = use_cobot ? tp[i][2] : tp[i][0];
		// double v = use_cobot ? vp[i][2] : vp[i][0];
		obtain_reduced_loads_without_bounds_with_number_limit_with_deep(1, ct, 1, n_eligible, ct, 0.0, deep);

		// 设置当前工位任务组
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			task_side[best_tasks[ii]] = best_tasks_side[best_tasks[ii]];
			task_station[best_tasks[ii]] = n_stations;
		}

		// 记录任务状态与图结构更新
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			n_assigned += 1;
			int i = best_tasks[ii];

			// 记录全局分配关系
			record_assignment(i, n_stations);

			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
	}

	// 构建最终解对象
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 3;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_ + 1, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_ + 1];
	for (int i = 0; i <= number_of_variables_; i++) {
		variables[i] = new Int(1, number_of_variables_);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations;

	for (int i = 1; i <= number_of_variables_; i++) {
		if (task_side[i] == 1) {
			new_solution->set_value(i, task_station[i]);
		}
		else {
			new_solution->set_value(i, 2 * n_stations + 1 - task_station[i]);
		}
	}
	return new_solution;
}
Solution* PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::modified_hoffman_with_deep(int* deep) {
	ns_ub_ = n_tasks + 1;
	int n_stations;
	Solution* local_best = NULL;
	for (alpha_obj = 0.000; alpha_obj <= 0.02; alpha_obj += 0.005) {
		for (beta_obj = 0.000; beta_obj <= 0.02; beta_obj += 0.005) {
			for (gamma_obj = 0; gamma_obj <= 0.03; gamma_obj += 0.01) {
				if (ns_ub_ == problem_->root_ns_lb) {
					break;
				}
				Solution* new_solution = hoffman_with_deep(deep);
				n_stations = (int)new_solution->objectives_[0];
				if (n_stations < ns_ub_) {
					ns_ub_ = n_stations;
					if (local_best != NULL) {
						delete local_best;
					}
					local_best = new_solution->__copy__();
				}

				delete new_solution;
			}
		}
	}
	return local_best;
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_reduced_loads_without_bounds_with_number_limit_with_deep(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var, int* deep) {
	int full_load = 1;

	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];

		// 根据当前 station 判断协作模式
		bool use_cobot = (deep[station - 1] == 1) && (tp[i - 1][2] < 100000);
		int t = use_cobot ? tp[i - 1][2] : tp[i - 1][0];
		double v = use_cobot ? vp[i - 1][2] : vp[i - 1][0];

		// 判断是否可以放入当前工位（基于 t 和方差 v）
		double time_needed = t + z_alpha * (total_var + sqrt(v));
		if (time_needed <= remaining_time) {
			task_side[i] = (degrees[i] == 0) ? 1 : 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;

			// 更新图结构（degrees / rev_degrees）
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
					if ((degrees[j] == 0) && (rev_degrees[j] > 0)) {
						eligible_tasks[++sub_n_eligible] = j;
					}
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
					if ((degrees[j] > 0) && (rev_degrees[j] == 0)) {
						eligible_tasks[++sub_n_eligible] = j;
					}
				}
			}

			// 递归进入下一层
			int sub_remaining_time = remaining_time - t;
			double sub_var = total_var + sqrt(v);
			double sub_cost;

			if (task_side[i] == 1) {
				int dynamic_weight = compute_forward_weight_cobot(i, deep);
				sub_cost = cost - t - alpha_obj * dynamic_weight - beta_obj * successors[i][0] + gamma_obj;
			}
			else {
				int dynamic_weight = compute_backward_weight_cobot(i, deep);
				sub_cost = cost - t - alpha_obj * dynamic_weight - beta_obj * predecessors[i][0] + gamma_obj;
			}

			obtain_reduced_loads_without_bounds_with_number_limit_with_deep(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_cost, sub_var, deep);

			// 回溯
			assigned_tasks[depth] = -1;
			if (task_side[i] == 1) {
				degrees[i] += 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] += 1;
				}
			}
			else {
				rev_degrees[i] += 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] += 1;
				}
			}
			task_side[i] = -1;
		}

		if (n_full_loads >= max_n_full_loads_) return;
	}

	// 若为满负载，记录当前最佳解
	if (full_load == 1) {
		n_full_loads += 1;
		// 如果没有分配任何任务（depth == 1），直接返回
		if (depth == 1) return;

		// 记录当前最佳解（depth-1表示实际分配的任务数量）
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_loads_without_bounds_with_number_limit_with_deep(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var, int* deep) {
	int full_load = 1;

	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];

		// 判断当前工位是否启用协作模式，使用对应的时间与方差
		bool use_cobot = (deep[station - 1] == 1) && (tp[i - 1][2] < 100000);
		int t = use_cobot ? tp[i - 1][2] : tp[i - 1][0];
		double v = use_cobot ? vp[i - 1][2] : vp[i - 1][0];

		double time_needed = t + z_alpha * (total_var + sqrt(v));
		if (time_needed <= remaining_time) {
			task_side[i] = (degrees[i] == 0) ? 1 : 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;

			// 更新图结构
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
				}
			}

			// 重新判定新的可选任务（全局扫描）
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] >= 0) && (rev_degrees[j] >= 0) && ((degrees[j] == 0) || (rev_degrees[j] == 0))) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}

			// 递归
			int sub_remaining_time = remaining_time - t;
			double sub_var = total_var + sqrt(v);
			double sub_cost;

			if (task_side[i] == 1) {
				int dynamic_weight = compute_forward_weight_cobot(i, deep);
				sub_cost = cost - t - alpha_obj * dynamic_weight - beta_obj * successors[i][0] + gamma_obj;
			}
			else {
				int dynamic_weight = compute_backward_weight_cobot(i, deep);
				sub_cost = cost - t - alpha_obj * dynamic_weight - beta_obj * predecessors[i][0] + gamma_obj;
			}

			obtain_loads_without_bounds_with_number_limit_with_deep(
				depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_cost, sub_var, deep);

			// 回溯
			assigned_tasks[depth] = -1;
			if (task_side[i] == 1) {
				degrees[i] += 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] += 1;
				}
			}
			else {
				rev_degrees[i] += 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] += 1;
				}
			}
			task_side[i] = -1;
		}

		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}

	// 若是满负载，则判断是否为更优方案
	if (full_load == 1) {
		n_full_loads += 1;
		// 如果没有分配任何任务（depth == 1），直接返回
		if (depth == 1) return;

		// 记录当前最佳解（depth-1表示实际分配的任务数量）
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}




int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::cobot_modified_hoffman() {
	int max_iter, no_improve_limit;

	// 计算问题复杂度因子
	double task_factor = 1.0;
	double cycle_factor = 1.0;

	// 操作数量复杂度因子
	if (n_tasks <= 50) task_factor = 1.0;
	else if (n_tasks <= 90) task_factor = 1.5;
	else if (n_tasks <= 150) task_factor = 2.5;
	else task_factor = 4.0;

	// 节拍复杂度因子
	if (ct <= 90) cycle_factor = 1.0;
	else if (ct <= 200) cycle_factor = 1.8;
	else if (ct <= 300) cycle_factor = 2.5;
	else if (ct <= 400) cycle_factor = 3.2;
	else cycle_factor = 4.0;

	double complexity = task_factor * cycle_factor;

	// 基础参数设置（基于任务数量）
	int base_max_iter, base_no_improve;
	if (n_tasks <= 50) {
		base_max_iter = 200;
		base_no_improve = 50;
	}
	else if (n_tasks <= 90) {
		base_max_iter = 300;
		base_no_improve = 75;
	}
	else if (n_tasks <= 150) {
		base_max_iter = 250;  // 大规模问题适当减少
		base_no_improve = 60;
	}
	else {
		base_max_iter = 200;  // 超大规模问题进一步减少(目前没有该规模测试案例)
		base_no_improve = 50;
	}

	// 基于复杂度因子的极端动态调整
	if (complexity >= 8.0) {
		// 超高复杂度：极端减少迭代
		max_iter = static_cast<int>(base_max_iter * 0.15);
		no_improve_limit = static_cast<int>(base_no_improve * 0.25);
		//std::cout << "检测到超高复杂度 (" << std::fixed << std::setprecision(2) << complexity << ")，启用超级激进模式" << std::endl;
	}
	else if (complexity >= 5.0) {
		// 高复杂度：大幅减少迭代
		max_iter = static_cast<int>(base_max_iter * 0.25);
		no_improve_limit = static_cast<int>(base_no_improve * 0.35);
		//std::cout << "检测到高复杂度 (" << std::fixed << std::setprecision(2) << complexity << ")，启用激进优化模式" << std::endl;
	}
	else if (complexity >= 2.5) {
		// 中等复杂度：显著减少迭代
		max_iter = static_cast<int>(base_max_iter * 0.4);
		no_improve_limit = static_cast<int>(base_no_improve * 0.5);
		//std::cout << "检测到中等复杂度 (" << std::fixed << std::setprecision(2) << complexity << ")，启用快速模式" << std::endl;
	}
	else if (complexity >= 1.5) {
		// 低中复杂度：适度减少迭代
		max_iter = static_cast<int>(base_max_iter * 0.6);
		no_improve_limit = static_cast<int>(base_no_improve * 0.7);
		//std::cout << "检测到低中复杂度 (" << std::fixed << std::setprecision(2) << complexity << ")，启用平衡模式" << std::endl;
	}
	else {
		// 低复杂度：轻微减少迭代
		max_iter = static_cast<int>(base_max_iter * 0.8);
		no_improve_limit = static_cast<int>(base_no_improve * 0.9);
		//std::cout << "检测到低复杂度 (" << std::fixed << std::setprecision(2) << complexity << ")，使用标准模式" << std::endl;
	}

	// 最小迭代次数
	max_iter = max(max_iter, 30);
	no_improve_limit = max(no_improve_limit, 12);

	/*std::cout << "双重动态调整参数: 任务数=" << n_tasks << ", 节拍=" << ct
		<< ", 复杂度=" << std::fixed << std::setprecision(2) << complexity
		<< ", 最大迭代=" << max_iter << ", 无改进限制=" << no_improve_limit << std::endl;*/

		// 开始计时
	auto start_time = std::chrono::high_resolution_clock::now();
	int iter = 0;
	int no_improve = 0;
	Solution* best_solution = nullptr;

	// 步骤1：计算基础最小工位数（全部由员工操作）
	Solution* initial_solution = modified_hoffman();
	if (!initial_solution) {
		std::cerr << "错误：无法获取初始解" << std::endl;
		return -1;
	}

	int min_ns = (int)initial_solution->objectives_[0];
	int best_ns = min_ns;
	delete initial_solution;

	int max_stations = n_tasks; // 工位数最多等于任务数
	int* deep = new int[max_stations]();        // 初始化为0
	int* best_deep = new int[max_stations]();   // 初始化为0
	int current_stations = best_ns;
	int best_stations = best_ns;               // 记录最优解的工位数量

	// 步骤2：初始化协作工位配置
	update_deep(deep, current_stations, 0);

	//  初始化best_deep为当前配置，并强制验证协作工位数量
	int copy_size = min(current_stations, max_stations);
	for (int i = 0; i < copy_size; ++i) {
		best_deep[i] = deep[i];
	}

	// 强制验证和调整初始best_deep数组
	int initial_cobot_count = 0;
	for (int i = 0; i < copy_size; ++i) {
		if (best_deep[i] == 1) initial_cobot_count++;
	}
	int initial_target = min(limit_of_robots, current_stations);
	if (initial_cobot_count != initial_target) {
		/*std::cout << "初始调整：协作工位数量从 " << initial_cobot_count
			<< " 调整为 " << initial_target << std::endl;*/

		if (initial_cobot_count < initial_target) {
			// 需要增加协作工位
			int shortage = initial_target - initial_cobot_count;
			for (int i = 0; i < copy_size && shortage > 0; ++i) {
				if (best_deep[i] == 0) {
					best_deep[i] = 1;
					shortage--;
				}
			}
		}
		else {
			// 需要减少协作工位
			int excess = initial_cobot_count - initial_target;
			for (int i = copy_size - 1; i >= 0 && excess > 0; --i) {
				if (best_deep[i] == 1) {
					best_deep[i] = 0;
					excess--;
				}
			}
		}
	}

	// 步骤3：基于初始协作配置运行MHH
	Solution* first_sol = modified_hoffman_with_deep(deep);
	if (!first_sol) {
		std::cerr << "错误：无法获取首次解" << std::endl;
		delete[] deep;
		delete[] best_deep;
		return -1;
	}

	int new_ns = (int)first_sol->objectives_[0];
	// 提取任务-工位分配关系
	clear_assignment(); // 清空之前的分配记录
	update_assignment_from_solution(first_sol);    //获取当前解first_sol中任务 i 的分配结果，即其被分配到的工位编号

	if (new_ns < best_ns) {
		best_ns = new_ns;
		min_ns = new_ns;
		current_stations = min_ns;
		best_stations = new_ns;

		// 安全的解复制
		if (best_solution) delete best_solution;
		best_solution = first_sol->__copy__();
		if (!best_solution) {
			std::cerr << "警告：解复制失败" << std::endl;
		}

		copy_size = min(current_stations, max_stations);
		for (int i = 0; i < copy_size; ++i) {
			best_deep[i] = deep[i];
		}
		// 重新初始化deep数组
		update_deep(deep, current_stations, 0);
	}

	// 简化搜索机制：专注于增强扰动
	int total_configs_tried = 0;
	int consecutive_poor_iterations = 0;  // 连续无改进迭代计数

	// 步骤4：迭代搜索过程
	//std::cout << "开始迭代搜索..." << std::endl;
	//std::cout << "动态调整后参数: 最大迭代次数=" << max_iter << ", 无改进限制=" << no_improve_limit << std::endl;
	//std::cout << "增强扰动机制已启用" << std::endl;

	while (iter < max_iter && no_improve < no_improve_limit) {
		iter++;

		Solution* sol = modified_hoffman_with_deep(deep);
		if (!sol) {
			std::cerr << "警告：第" << iter << "次迭代获取解失败，跳过" << std::endl;
			no_improve++;
			continue;
		}

		new_ns = (int)sol->objectives_[0];
		// 实时记录当前分配方案
		clear_assignment();
		update_assignment_from_solution(sol);

		if (new_ns < best_ns) {
			best_ns = new_ns;
			min_ns = new_ns;
			current_stations = min_ns;
			best_stations = new_ns;
			no_improve = 0;
			consecutive_poor_iterations = 0;  // 重置连续无改进计数

			//std::cout << "*** 第" << iter << "次迭代找到更优解: " << new_ns << " 个工位 ***" << std::endl;

			// 安全的解复制，增加错误处理
			if (best_solution) delete best_solution;
			best_solution = sol->__copy__();
			if (!best_solution) {
				std::cerr << "警告：最优解复制失败，使用原解" << std::endl;
				best_solution = sol;  // 使用原解而不是nullptr
				sol = nullptr;        // 防止重复删除
			}

			// 安全的数组复制，并验证协作工位数量
			copy_size = min(current_stations, max_stations);
			if (copy_size > 0) {
				for (int i = 0; i < copy_size; ++i) {
					best_deep[i] = deep[i];
				}

				// 验证和强制调整协作工位数量
				int actual_cobot_count = 0;
				for (int i = 0; i < copy_size; ++i) {
					if (best_deep[i] == 1) actual_cobot_count++;
				}

				int expected_cobot_count = min(limit_of_robots, current_stations);
				if (actual_cobot_count != expected_cobot_count) {
					/*std::cout << "调整最优解：协作工位数量从 " << actual_cobot_count
						<< " 调整为 " << expected_cobot_count << std::endl;*/

						// 强制调整到目标数量
					if (actual_cobot_count < expected_cobot_count) {
						// 需要增加协作工位
						int shortage = expected_cobot_count - actual_cobot_count;
						for (int i = 0; i < copy_size && shortage > 0; ++i) {
							if (best_deep[i] == 0) {
								best_deep[i] = 1;
								shortage--;
							}
						}
					}
					else {
						// 需要减少协作工位
						int excess = actual_cobot_count - expected_cobot_count;
						for (int i = copy_size - 1; i >= 0 && excess > 0; --i) {
							if (best_deep[i] == 1) {
								best_deep[i] = 0;
								excess--;
							}
						}
					}
				}
			}

			// 重新初始化deep数组
			update_deep(deep, current_stations, 0);
		}
		else {
			no_improve++;
			consecutive_poor_iterations++;

			// 极端自适应早停机制：更激进的早停策略
			if (complexity >= 8.0 && consecutive_poor_iterations >= static_cast<int>(max_iter * 0.2)) {
				//std::cout << "超高复杂度问题连续" << consecutive_poor_iterations << "次无改进，启动超级早停" << std::endl;
				break;
			}
			else if (complexity >= 5.0 && consecutive_poor_iterations >= static_cast<int>(max_iter * 0.25)) {
				//std::cout << "高复杂度问题连续" << consecutive_poor_iterations << "次无改进，启动激进早停" << std::endl;
				break;
			}
			else if (complexity >= 2.5 && consecutive_poor_iterations >= static_cast<int>(max_iter * 0.35)) {
				//std::cout << "中等复杂度问题连续" << consecutive_poor_iterations << "次无改进，启动快速早停" << std::endl;
				break;
			}

			// 极端扰动机制调整：大幅减少扰动复杂度
			int max_perturbation_attempts;
			if (complexity >= 8.0) {
				max_perturbation_attempts = 2;  // 超高复杂度：极简扰动
			}
			else if (complexity >= 5.0) {
				max_perturbation_attempts = 3;  // 高复杂度：最少扰动
			}
			else if (complexity >= 2.5) {
				max_perturbation_attempts = 4;  // 中等复杂度：少量扰动
			}
			else {
				max_perturbation_attempts = 6;  // 低复杂度：适度扰动
			}
			int perturbation_attempts = 0;

			do {
				if (perturbation_attempts < 5) {
					// 前5次：标准扰动
					update_deep(deep, current_stations, 1);
				}
				else if (perturbation_attempts < 7) {
					// 第6-7次：双重扰动
					update_deep(deep, current_stations, 1);
					update_deep(deep, current_stations, 1);
					//std::cout << "应用双重扰动 (第" << perturbation_attempts + 1 << "次)" << std::endl;
				}
				else {
					// 第8次：终极重组扰动
					update_deep(deep, current_stations, 0);  // 完全重新初始化
					//std::cout << "应用终极重组扰动" << std::endl;
				}

				perturbation_attempts++;

				// 直接接受扰动结果
				break;
			} while (perturbation_attempts < max_perturbation_attempts);

			// 极端连续无改进处理：更早触发重新分配
			int redistribution_threshold = static_cast<int>(no_improve_limit * 0.6);
			if (no_improve > redistribution_threshold && no_improve % 10 == 0) {
				//std::cout << "连续" << no_improve << "次无改进，启动激进协作工位重新分配" << std::endl;
				// 根据复杂度调整重新分配强度
				int redistribute_times = complexity >= 8.0 ? 1 : complexity >= 5.0 ? 2 : 3;
				for (int redistribute = 0; redistribute < redistribute_times; redistribute++) {
					update_deep(deep, current_stations, 0);
				}
			}

			// 简单计数统计
			total_configs_tried++;
		}

		// 定期输出进度信息
		if (iter % 20 == 0 || iter <= 10) {
			/*std::cout << "第" << iter << "次迭代: 当前解=" << new_ns << " 工位, 最优解=" << best_ns
				<< " 工位, 无改进次数=" << no_improve << "/" << no_improve_limit << std::endl;*/
		}

		// 避免重复删除
		if (sol) delete sol;
	}

	//std::cout << "迭代搜索完成。总迭代次数: " << iter << std::endl;

	// 输出双重动态调整统计报告
	/*std::cout << "双重动态调整搜索统计分析:" << std::endl;
	std::cout << "问题规模: 任务数=" << n_tasks << ", 节拍=" << ct << ", 复杂度因子=" << std::fixed << std::setprecision(2) << complexity << std::endl;
	std::cout << "工位数量: " << best_stations << ", 机器人数量: " << limit_of_robots << std::endl;
	std::cout << "实际迭代: " << iter << "/" << max_iter << ", 总尝试配置数: " << total_configs_tried << std::endl;
	std::cout << "优化效果: " << (complexity >= 8.0 ? "超高复杂度超级激进模式" :
		complexity >= 5.0 ? "高复杂度激进模式" :
		complexity >= 2.5 ? "中等复杂度快速模式" :
		complexity >= 1.5 ? "低中复杂度平衡模式" : "低复杂度标准模式") << std::endl;
	std::cout << std::endl;*/

	if (best_solution) {
		// 暂时不使用文件导出功能，以后可能会用到
		//export_solution_to_txt(best_solution, "F:/cobot_best_solution.txt");
		delete best_solution;
	}

	// 输出最优解对应的deep配置
	//std::cout << "最优解工位数量: " << best_ns << std::endl;
	//std::cout << "最优解工位配置 (deep[]):" << std::endl;

	// 确保best_deep数组绝对符合协作工位数量要求
	int output_size = min(best_stations, max_stations);
	int target_cobot_stations = min(limit_of_robots, best_stations);

	// 预检查和强制调整best_deep数组
	int actual_cobot_count = 0;
	for (int i = 0; i < output_size; ++i) {
		if (best_deep[i] == 1) actual_cobot_count++;
	}

	if (actual_cobot_count != target_cobot_stations) {
		/*std::cout << "最终调整：协作工位数量从 " << actual_cobot_count
			<< " 强制调整为 " << target_cobot_stations << std::endl;*/

		if (actual_cobot_count < target_cobot_stations) {
			// 需要增加协作工位到目标数量
			int shortage = target_cobot_stations - actual_cobot_count;
			for (int i = 0; i < output_size && shortage > 0; ++i) {
				if (best_deep[i] == 0) {
					best_deep[i] = 1;
					shortage--;
				}
			}
		}
		else {
			// 需要减少协作工位到目标数量
			int excess = actual_cobot_count - target_cobot_stations;
			for (int i = output_size - 1; i >= 0 && excess > 0; --i) {
				if (best_deep[i] == 1) {
					best_deep[i] = 0;
					excess--;
				}
			}
		}
	}

	// 输出最终的工位配置
	/*for (int i = 0; i < output_size; ++i) {
		std::cout << "工位" << (i + 1) << ": " << (best_deep[i] == 1 ? "人机协作" : "纯员工")
			<< " (deep[" << i << "] = " << best_deep[i] << ")" << std::endl;
	}*/

	// 最终统计协作工位数量（应该不会再有问题）
	int final_cobot_count = 0;
	for (int i = 0; i < output_size; ++i) {
		if (best_deep[i] == 1) final_cobot_count++;
	}

	// 显示最终的协作工位总数
	//std::cout << "协作工位总数: " << final_cobot_count << "/" << target_cobot_stations << std::endl;

	// 理论上不应该再出现这个警告
	if (final_cobot_count < target_cobot_stations) {
		std::cout << "严重错误：最终调整后仍然缺少 " << (target_cobot_stations - final_cobot_count) << " 个协作工位！" << std::endl;
	}

	delete first_sol;
	delete[] deep;
	delete[] best_deep;

	// 计算运行时间并输出
	auto end_time = std::chrono::high_resolution_clock::now();
	auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
	double runtime_seconds = duration.count() / 1000.0;

	std::cout << "MHH运行时间: " << std::fixed << std::setprecision(2) << runtime_seconds << " 秒" << std::endl;

	// 使用problem中已经计算好的下界（取LB1、LB2、LB3的最大值）
	int lower_bound = problem_->lb1_values_;
	if (problem_->lb2_values_ > lower_bound) lower_bound = problem_->lb2_values_;
	if (problem_->lb3_values_ > lower_bound) lower_bound = problem_->lb3_values_;
	/*std::cout << "下界统计: LB1=" << problem_->lb1_values_ << ", LB2=" << problem_->lb2_values_
		<< ", LB3=" << problem_->lb3_values_ << ", 最大下界=" << lower_bound << std::endl;*/

		// 输出质量指标到文件
	std::string test_name = "Unknown";  // 默认名称，可以从问题文件名获取
	if (problem_ && !problem_->filename_.empty()) {
		test_name = problem_->filename_;
	}

	generate_quality_indicators(test_name, best_ns, lower_bound, runtime_seconds);

	return best_ns;
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::update_deep(int* deep, int initial_n_stations, int mode) {
	// 计算目标协作工位数量，确保充分利用所有可用机器人
	int target_cobot_stations = min(limit_of_robots, initial_n_stations);

	if (initial_n_stations <= limit_of_robots) {
		// 特殊情况：工位数不超过机器人限制时，所有工位设置为人机协作
		for (int i = 0; i < initial_n_stations; ++i) {
			deep[i] = 1;
		}
		//std::cout << "特殊情况：所有 " << initial_n_stations << " 个工位均设为协作工位" << std::endl;
		return;
	}

	if (mode == 0) {
		// 初始突变 - 先全部设为纯员工工位
		for (int i = 0; i < initial_n_stations; ++i) {
			deep[i] = 0;
		}

		// 基于协作效益选择工位而非简单的工位时间
		double* station_cobot_benefit = new double[initial_n_stations + 1]();  // 协作效益
		int* station_cobot_tasks = new int[initial_n_stations + 1]();         // 可协作任务数

		for (int idx = 0; idx < n_tasks; ++idx) {
			int task_id = human_descending_order[idx];

			// 增加边界检查，防止数组越界
			if (task_id < 1 || task_id > n_tasks) continue;
			if (static_cast<size_t>(task_id) >= task_station_list.size()) continue;

			int station_id = task_station_list[task_id];

			// 增加station_id的有效性检查
			if (station_id >= 1 && station_id <= initial_n_stations) {
				// 计算协作效益：人工时间 - 协作时间
				double human_time = tp[task_id - 1][0];
				double cobot_time = tp[task_id - 1][2];

				// 如果操作支持协作（cobot_time < 100000），协作时间一定小于人工时间
				if (cobot_time < 100000) {
					double time_saving = human_time - cobot_time;
					station_cobot_benefit[station_id] += time_saving;
					station_cobot_tasks[station_id]++;
				}
			}
		}

		// 创建所有工位的索引（包括有协作潜力和无协作潜力的）
		std::vector<int> station_indices_with_benefit;
		std::vector<int> station_indices_without_benefit;

		for (int i = 1; i <= initial_n_stations; ++i) {
			if (station_cobot_tasks[i] > 0) {
				station_indices_with_benefit.push_back(i);  // 有协作潜力的工位
			}
			else {
				station_indices_without_benefit.push_back(i);  // 无协作潜力的工位
			}
		}

		// 按协作效益排序有协作潜力的工位
		std::sort(station_indices_with_benefit.begin(), station_indices_with_benefit.end(), [&station_cobot_benefit, &station_cobot_tasks](int a, int b) {
			// 首先比较总协作效益
			if (station_cobot_benefit[a] != station_cobot_benefit[b]) {
				return station_cobot_benefit[a] > station_cobot_benefit[b];
			}
			// 效益相同时，比较可协作任务数量
			return station_cobot_tasks[a] > station_cobot_tasks[b];
			});

		// std::cout << "协作工位选择策略（目标：" << target_cobot_stations << "/" << limit_of_robots << "）：" << std::endl;

		int selected_count = 0;

		// 第一阶段：优先选择有协作潜力的工位
		for (size_t i = 0; i < station_indices_with_benefit.size() && selected_count < target_cobot_stations; ++i) {
			int sid = station_indices_with_benefit[i];
			deep[sid - 1] = 1;  // deep[] 从0计数
			selected_count++;
			/*std::cout << "工位" << sid << ": 协作效益=" << std::fixed << std::setprecision(2)
				<< station_cobot_benefit[sid] << ", 可协作任务数=" << station_cobot_tasks[sid] << std::endl;*/
		}

		// 如果还没达到目标数量，强制选择无协作潜力的工位
		if (selected_count < target_cobot_stations) {
			// 随机打乱无协作潜力的工位顺序
			static std::random_device rd;
			static std::mt19937 gen(rd());
			std::shuffle(station_indices_without_benefit.begin(), station_indices_without_benefit.end(), gen);

			int additional_needed = target_cobot_stations - selected_count;
			int available_stations = static_cast<int>(station_indices_without_benefit.size());
			int actual_additional = min(additional_needed, available_stations);

			for (int i = 0; i < actual_additional; ++i) {
				int sid = station_indices_without_benefit[i];
				deep[sid - 1] = 1;
				selected_count++;
				// std::cout << "工位" << sid << ": 强制选择 (无协作任务，确保达到机器人限制)" << std::endl;
			}
		}

		//std::cout << "初始化完成：实际选择了 " << selected_count << "/" << target_cobot_stations << " 个协作工位" << std::endl;

		delete[] station_cobot_benefit;
		delete[] station_cobot_tasks;
	}
	else {
		// 扰动模式：确保协作工位数量始终保持在目标数量
		std::vector<int> ones, zeros;
		for (int i = 0; i < initial_n_stations; ++i) {
			if (deep[i] == 1) ones.push_back(i);
			else zeros.push_back(i);
		}

		int current_cobot_count = static_cast<int>(ones.size());

		if (current_cobot_count > target_cobot_stations) {
			// 如果超过目标数量，随机移除多余的协作工位
			static std::random_device rd;
			static std::mt19937 gen(rd());
			std::shuffle(ones.begin(), ones.end(), gen);

			int excess = current_cobot_count - target_cobot_stations;
			for (int i = 0; i < excess && i < static_cast<int>(ones.size()); ++i) {
				if (ones[i] >= 0 && ones[i] < initial_n_stations) {  // 边界检查
					deep[ones[i]] = 0;
				}
			}
			//std::cout << "扰动：移除了 " << excess << " 个多余的协作工位" << std::endl;
		}
		else if (current_cobot_count < target_cobot_stations) {
			// 如果少于目标数量，随机添加协作工位
			static std::random_device rd;
			static std::mt19937 gen(rd());
			std::shuffle(zeros.begin(), zeros.end(), gen);

			int shortage = target_cobot_stations - current_cobot_count;
			int available_zeros = static_cast<int>(zeros.size());
			int actual_addition = min(shortage, available_zeros);

			for (int i = 0; i < actual_addition; ++i) {
				if (zeros[i] >= 0 && zeros[i] < initial_n_stations) {  // 边界检查
					deep[zeros[i]] = 1;
				}
			}
			//std::cout << "扰动：添加了 " << actual_addition << " 个协作工位以达到目标" << std::endl;
		}
		else if (current_cobot_count == target_cobot_stations && ones.size() > 0 && zeros.size() > 0) {
			// 数量正确时：进行1对1交换扰动，保持协作工位总数不变
			static std::random_device rd;
			static std::mt19937 gen(rd());

			std::uniform_int_distribution<int> dis_zeros(0, static_cast<int>(zeros.size()) - 1);
			std::uniform_int_distribution<int> dis_ones(0, static_cast<int>(ones.size()) - 1);

			int zi = zeros[dis_zeros(gen)];  // 选择一个纯员工工位
			int oi = ones[dis_ones(gen)];   // 选择一个协作工位

			// 边界检查后进行交换
			if (zi >= 0 && zi < initial_n_stations && oi >= 0 && oi < initial_n_stations) {
				std::swap(deep[zi], deep[oi]);  // 交换：协作工位 ↔ 纯员工工位
				// std::cout << "扰动：交换工位" << (oi+1) << "和工位" << (zi+1) << "的模式" << std::endl;
			}
		}

		// 验证最终协作工位数量
		int final_cobot_count = 0;
		for (int i = 0; i < initial_n_stations; ++i) {
			if (deep[i] == 1) final_cobot_count++;
		}
		// std::cout << "扰动后协作工位数量: " << final_cobot_count << "/" << target_cobot_stations << std::endl;
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::initialize_assignment_structures() {        // 初始化结构（必须在读取任务数后调用）
	task_station_list.assign(n_tasks + 1, 0);       // task_station_list[0] = n_tasks；0 表示未分配
	task_station_list[0] = n_tasks;
	station_task_list.clear();
	// 工位数最多等于任务数，初始化为n_tasks+1（索引0不使用）
	int initial_station_size = n_tasks + 1; // 工位编号1到n_tasks，索引0不使用
	station_task_list.resize(initial_station_size);
	//std::cout << "信息：station_task_list初始化为 " << initial_station_size << " 个工位" << std::endl;
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::record_assignment(int task_id, int station_id) {       // 任务 task_id 分配给工位 station_id
	//增强边界检查
	if (task_id < 1 || task_id > n_tasks) {
		std::cerr << "错误：无效的任务ID " << task_id << std::endl;
		return;
	}

	if (station_id < 1 || station_id > n_tasks) {
		std::cerr << "错误：工位ID " << station_id << " 超出合理范围[1," << n_tasks << "]" << std::endl;
		return;
	}

	if (static_cast<size_t>(task_id) >= task_station_list.size()) {
		std::cerr << "错误：task_station_list数组越界访问 " << task_id << std::endl;
		return;
	}

	// 理论上不会发生：工位ID超出预分配范围的防御性扩展
	if (static_cast<size_t>(station_id) >= station_task_list.size()) {
		std::cerr << "警告：工位ID " << station_id << " 超出预分配范围，进行防御性扩展" << std::endl;
		int new_size = station_id + 1; // 只扩展到需要的大小
		station_task_list.resize(new_size);
	}

	task_station_list[task_id] = station_id;
	station_task_list[station_id].push_back(task_id);
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::update_assignment_from_solution(Solution* sol) {
	// 从解中获取实际的工位数
	int n_stations = (int)sol->objectives_[0];

	for (int i = 1; i <= task_station_list[0]; ++i) {
		int encoded_station = sol->get_value(i);
		int actual_station;

		// 解码双向编码的工位编号
		if (encoded_station <= n_stations) {
			// 左侧任务：工位编号就是实际编号
			actual_station = encoded_station;
		}
		else {
			// 右侧任务：解码 2 * n_stations + 1 - actual_station = encoded_station
			actual_station = 2 * n_stations + 1 - encoded_station;
		}

		// 增加边界检查，确保工位编号在合理范围内
		if (actual_station >= 1 && actual_station <= n_stations) {
			record_assignment(i, actual_station);
		}
		else {
			std::cerr << "警告：任务" << i << "的工位编号" << actual_station
				<< "超出范围[1," << n_stations << "]，编码值=" << encoded_station << std::endl;
		}
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::clear_assignment() {
	// 清空任务-工位分配记录
	for (int i = 1; i <= task_station_list[0]; ++i) {
		task_station_list[i] = 0; // 0表示未分配
	}

	// 清空工位-任务列表（支持动态扩展的数组）
	for (auto& station_tasks : station_task_list) {
		station_tasks.clear();
	}
}

void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::update_remaining_robots(int* deep, int current_station) {
	// 统计从开始到当前工位之前所有已使用的协作工位数量
	int used_robots = 0;
	for (int i = 0; i < current_station; i++) {
		if (deep[i] == 1) {
			used_robots++;
		}
	}
	remaining_robots = limit_of_robots - used_robots;
}
bool PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::has_successor_in_same_station(int task_id) {     // 判断任务 i 是否存在直接后继任务也分配在同一个工位上
	// 增加边界检查
	if (task_id < 1 || task_id > n_tasks) {
		return false;
	}

	if (static_cast<size_t>(task_id) >= task_station_list.size()) {
		return false;
	}

	int station = task_station_list[task_id];
	if (station == 0) return false;  // 未分配

	for (int k = 1; k <= successors[task_id][0]; ++k) {
		int succ = successors[task_id][k];
		// 增强边界检查
		if (succ > 0 && succ <= n_tasks && static_cast<size_t>(succ) < task_station_list.size() && task_station_list[succ] == station) {
			return true;
		}
	}
	return false;
}
bool PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::has_predecessor_in_same_station(int task_id) {      // 判断任务 i 是否存在直接前驱任务也分配在同一个工位上
	// 增加边界检查
	if (task_id < 1 || task_id > n_tasks) {
		return false;
	}

	if (static_cast<size_t>(task_id) >= task_station_list.size()) {
		return false;
	}

	int station = task_station_list[task_id];
	if (station == 0) return false;  // 未分配

	for (int k = 1; k <= predecessors[task_id][0]; ++k) {
		int pred = predecessors[task_id][k];
		// 增强边界检查
		if (pred > 0 && pred <= n_tasks && static_cast<size_t>(pred) < task_station_list.size() && task_station_list[pred] == station) {
			return true;
		}
	}
	return false;
}

void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_positional_weights_cobot(int* deep) {
	if (positional_weight_cobot == nullptr) {
		positional_weight_cobot = new int[n_tasks + 1];
	}
	if (rev_positional_weight_cobot == nullptr) {
		rev_positional_weight_cobot = new int[n_tasks + 1];
	}

	// 计算每个任务的人机协作位置权重
	// 这里使用带deep参数的重载版本进行计算
	for (int i = 1; i <= n_tasks; i++) {
		positional_weight_cobot[i] = compute_forward_weight_cobot(i, deep);
		rev_positional_weight_cobot[i] = compute_backward_weight_cobot(i, deep);
	}
}

int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_forward_weight_cobot(int task_i) {
	// 边界检查：任务ID有效性
	if (task_i < 1 || task_i > n_tasks) {
		return 0;
	}

	// 当前任务时间（根据工位模式确定）
	int current_time = get_task_time_by_station_mode(task_i);

	// 计算已分配到当前工位的直接后继任务时间
	int assigned_successor_time = 0;
	vector<int> pending_successors;

	for (int j = 1; j <= n_tasks; j++) {
		if (imm_precedence_matrix[task_i][j] == 1) { // 是直接后继
			if (assigned_to_current_station(j)) {
				assigned_successor_time += get_task_time_by_station_mode(j);
			}
			else {
				pending_successors.push_back(j);
			}
		}
	}

	// 计算待处理后继任务的期望时间
	double pending_expected_time = compute_pending_expected_time(pending_successors);

	return current_time + assigned_successor_time + (int)pending_expected_time;
}

// 重载版本：接受deep参数的正向权重计算
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_forward_weight_cobot(int task_i, int* deep) {
	// 边界检查：任务ID有效性
	if (task_i < 1 || task_i > n_tasks) {
		return 0;
	}

	// 当前任务时间（根据工位模式确定）
	int current_time = get_task_time_by_station_mode(task_i, deep);

	// 计算已分配到当前工位的直接后继任务时间
	int assigned_successor_time = 0;
	vector<int> pending_successors;

	for (int j = 1; j <= n_tasks; j++) {
		if (imm_precedence_matrix[task_i][j] == 1) { // 是直接后继
			if (assigned_to_current_station(j)) {
				assigned_successor_time += get_task_time_by_station_mode(j, deep);
			}
			else {
				pending_successors.push_back(j);
			}
		}
	}

	// 计算待处理后继任务的期望时间
	double pending_expected_time = compute_pending_expected_time(pending_successors);

	return current_time + assigned_successor_time + (int)pending_expected_time;
}

int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_backward_weight_cobot(int task_i) {
	// 边界检查：任务ID有效性
	if (task_i < 1 || task_i > n_tasks) {
		return 0;
	}

	// 当前任务时间（根据工位模式确定）
	int current_time = get_task_time_by_station_mode(task_i);

	// 计算已分配到当前工位的直接前驱任务时间
	int assigned_predecessor_time = 0;
	vector<int> pending_predecessors;

	for (int j = 1; j <= n_tasks; j++) {
		if (imm_precedence_matrix[j][task_i] == 1) { // 是直接前驱
			if (assigned_to_current_station(j)) {
				assigned_predecessor_time += get_task_time_by_station_mode(j);
			}
			else {
				pending_predecessors.push_back(j);
			}
		}
	}

	// 计算待处理前驱任务的期望时间
	double pending_expected_time = compute_pending_expected_time(pending_predecessors);

	return current_time + assigned_predecessor_time + (int)pending_expected_time;
}

// 重载版本：接受deep参数的反向权重计算
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_backward_weight_cobot(int task_i, int* deep) {
	// 边界检查：任务ID有效性
	if (task_i < 1 || task_i > n_tasks) {
		return 0;
	}

	// 当前任务时间（根据工位模式确定）
	int current_time = get_task_time_by_station_mode(task_i, deep);

	// 计算已分配到当前工位的直接前驱任务时间
	int assigned_predecessor_time = 0;
	vector<int> pending_predecessors;

	for (int j = 1; j <= n_tasks; j++) {
		if (imm_precedence_matrix[j][task_i] == 1) { // 是直接前驱
			if (assigned_to_current_station(j)) {
				assigned_predecessor_time += get_task_time_by_station_mode(j, deep);
			}
			else {
				pending_predecessors.push_back(j);
			}
		}
	}

	// 计算待处理前驱任务的期望时间
	double pending_expected_time = compute_pending_expected_time(pending_predecessors);

	return current_time + assigned_predecessor_time + (int)pending_expected_time;
}

double PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::compute_pending_expected_time(const vector<int>& pending_tasks) {
	const double EPSILON = 1e-9;
	const double SCARCITY_FACTOR = 0.25;

	// 边界情况1：无待处理任务
	if (pending_tasks.empty()) {
		return 0.0;
	}

	// 边界情况2：剩余机器人数检查
	int delta = remaining_robots;
	if (delta < 0) {
		delta = 0; // 安全处理负值
	}

	// 统计B, C, D
	double B = 0.0; // 可协作任务的协作时间总和
	double C = 0.0; // 仅员工任务的时间总和
	double D = 0.0; // 所有任务的员工时间总和
	bool has_cobot_task = false;

	for (int h : pending_tasks) {
		// 边界检查：任务ID有效性
		if (h < 1 || h > n_tasks) {
			continue;
		}

		// 边界检查：时间数据有效性
		// tp数组使用0基索引，需要转换 tp[h-1][0]
		if (tp[h - 1][0] < 0) {
			continue; // 跳过无效时间数据
		}

		// tp数组使用0基索引，需要转换 tp[h-1][0]
		D += tp[h - 1][0]; // 员工时间

		// tp数组使用0基索引，需要转换 tp[h-1][2]
		if (tp[h - 1][2] < 100000 && tp[h - 1][2] >= 0) { // 可协作且时间有效
			B += tp[h - 1][2]; // 协作时间
			has_cobot_task = true;
		}
		else { // 仅员工可执行
			// tp数组使用0基索引，需要转换 tp[h-1][0]
			C += tp[h - 1][0];
		}
	}

	// 边界情况3：无协作任务或全部为仅员工任务
	if (!has_cobot_task || B < EPSILON) {
		return D; // 全部按员工执行，确定性结果
	}

	// 边界情况4：无剩余机器人资源
	if (delta == 0) {
		return D; // 无协作资源，全部按员工执行
	}

	// 边界情况5：总时间为零
	if (D < EPSILON) {
		return 0.0;
	}

	// 正常计算
	double A = delta * ct;

	if (B <= A + EPSILON) {
		// 资源充足情况
		return (B + D) / 2.0;
	}
	else {
		// 资源不足情况，应用稀缺性惩罚
		double excess = max(0.0, B - A);

		// 边界检查：防止除零
		if (SCARCITY_FACTOR < EPSILON) {
			// 如果稀缺性因子为0，直接返回员工模式
			return D;
		}

		double penalty = excess / SCARCITY_FACTOR;
		return (penalty + A + D) / 2.0;
	}
}

int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::get_task_time_by_station_mode(int task_id) {
	// 边界检查
	if (task_id < 1 || task_id > n_tasks) {
		return 0;
	}

	// 获取任务所在工位
	int task_station = task_station_list[task_id];
	if (task_station <= 0) {
		// 未分配工位，使用员工时间
		// tp数组使用0基索引，需要转换 tp[task_id-1][0]
		return tp[task_id - 1][0];
	}

	// 使用deep[station-1]==1来判断工位是否为人机协作模式
	// 注意：这里需要从外部传入deep参数或使用全局deep配置
	// 暂时使用员工时间，在实际调用中会有deep参数传入
	// tp数组使用0基索引，需要转换 tp[task_id-1][0]
	return tp[task_id - 1][0]; // 默认员工时间
}

// 重载版本：接受deep参数的时间获取函数
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::get_task_time_by_station_mode(int task_id, int* deep) {
	// 增强边界检查
	if (task_id < 1 || task_id > n_tasks) {
		return 0;
	}

	// 增加数组边界检查
	if (static_cast<size_t>(task_id) >= task_station_list.size()) {
		// tp数组使用0基索引，需要转换 tp[task_id-1][0]
		return tp[task_id - 1][0]; // 默认返回员工时间
	}

	// 获取任务所在工位
	int task_station = task_station_list[task_id];
	if (task_station <= 0) {
		// 未分配工位，使用员工时间
		// tp数组使用0基索引，需要转换 tp[task_id-1][0]
		return tp[task_id - 1][0];
	}

	// 增加deep数组边界检查
	if (!deep || task_station - 1 < 0) {
		// tp数组使用0基索引，需要转换 tp[task_id-1][0]
		return tp[task_id - 1][0];
	}

	// 使用deep[station-1]==1来判断工位是否为人机协作模式
	bool is_cobot_station = (deep[task_station - 1] == 1);

	// 根据工位模式和任务可协作性确定时间
	// tp数组使用0基索引，需要转换 tp[task_id-1][2] 和 tp[task_id-1][0]
	if (is_cobot_station && tp[task_id - 1][2] < 100000) {
		return tp[task_id - 1][2]; // 协作工位且任务可协作，使用协作时间
	}
	else {
		return tp[task_id - 1][0]; // 员工工位或任务不可协作，使用员工时间
	}
}

bool PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::assigned_to_current_station(int task_id) {
	// 边界检查
	if (task_id < 1 || task_id > n_tasks) {
		return false;
	}

	// 增加数组边界检查，防止越界访问
	if (static_cast<size_t>(task_id) >= task_station_list.size()) {
		return false;
	}

	// 优化1：检查是否已经被分配到当前正在构建的工位
	// 检查task_station数组（MHH内部分配记录）
	if (task_station[task_id] == station && task_station[task_id] > 0) {
		return true;
	}

	// 优化2：检查是否在当前工位的best_tasks中（正在构建的最佳任务组）
	for (int i = 1; i <= best_tasks[0]; i++) {
		if (best_tasks[i] == task_id) {
			return true;
		}
	}

	// 优化3：检查全局分配记录（如果有的话）
	if (station > 0 && static_cast<size_t>(station) < station_task_list.size()) {
		for (int assigned_task : station_task_list[station]) {
			if (assigned_task == task_id) {
				return true;
			}
		}
	}

	return false;
}

void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::test_of_ub() {

	std::cout << "test of ub" << std::endl;
	std::cout << "3个下界分别为" << std::endl;
	std::cout << "lb1= " << lb1_values_ << "lb2= " << lb2_values_ << "lb3= " << lb3_values_ << std::endl;
	std::cout << "员工操作时间降序排列：" << std::endl;
	for (int i = 0; i < n_tasks; i++) {
		std::cout << human_descending_order[i] << " " << human_sorted_task_times[i] << std::endl;
	}
	std::cout << "人机协作操作时间降序排列：" << std::endl;
	for (int i = 0; i < n_tasks; i++) {
		std::cout << cobot_descending_order[i] << " " << cobot_sorted_task_times[i] << std::endl;
	}

}

// 质量指标记录功能
void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::generate_quality_indicators(const std::string& test_name, int upper_bound, int lower_bound, double computing_time) {
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");

	if (err == 0 && fs != nullptr) {
		fprintf(fs, "%s\t%d\t%d\t%.4f\n", test_name.c_str(), upper_bound, lower_bound, computing_time);
		fclose(fs);
		std::cout << "测试名称: " << test_name << ", 上界: " << upper_bound << ", 下界: " << lower_bound << ", 时间: " << computing_time << "s" << std::endl;
	}
	else {
		std::cerr << "无法打开质量指标输出文件: " << output_path << std::endl;
	}
}

// 测试完毕后暂时不使用文件导出功能，以后可能会用到
/*void PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::export_solution_to_txt(Solution* sol, const std::string& file_path) {
	std::ofstream fout(file_path);
	if (!fout.is_open()) {
		std::cerr << "无法打开文件：" << file_path << std::endl;
		return;
	}

	fout << "任务编号\t工位编号\n";
	for (int i = 1; i <= task_station_list[0]; ++i) {
		int station = sol->get_value(i);
		fout << i << "\t" << station << "\n";
	}

	fout.close();
	std::cout << "方案已导出至：" << file_path << std::endl;
}*/


// 统一的下界计算函数实现 
// 获取任务时间（根据模式选择）
double PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::get_task_time_for_lb(int task_id, int mode) {
	if (mode == 1) {
		// 员工模式：使用tp[task_id-1][0]
		return tp[task_id - 1][0];
	}
	else { // mode == 2
		// 人机协作模式：优先选择协作时间，不可行则选择人工时间
		if (tp[task_id - 1][2] < 100000) {  // 协作可行
			return tp[task_id - 1][2];
		}
		else {  // 人工模式
			return tp[task_id - 1][0];
		}
	}
}

// 获取任务方差（根据模式选择）
double PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::get_task_variance_for_lb(int task_id, int mode) {
	if (mode == 1) {
		// 员工模式：使用vp[task_id-1][0]
		return vp[task_id - 1][0];
	}
	else { // mode == 2
		// 人机协作模式：优先选择协作方差，不可行则选择人工方差
		if (tp[task_id - 1][2] < 20000000) {  // 协作可行
			return vp[task_id - 1][2];
		}
		else {  // 人工模式
			return vp[task_id - 1][0];
		}
	}
}

// 计算LB1下界
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::calculate_lb1(short* list_of_items, int mode) {
	if (list_of_items[0] == 0) return 0;

	double t_sum = 0.0;
	double total_var = 0.0;  // 正确：累加方差

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		t_sum += get_task_time_for_lb(task_id, mode);
		total_var += get_task_variance_for_lb(task_id, mode);  // 正确：累加方差
	}

	return (int)ceil((t_sum + z_alpha * sqrt(total_var)) / (double)ct - pow(10, -8));  // 正确：对方差和开方
}

// 计算LB2下界
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::calculate_lb2(short* list_of_items, int mode) {
	if (list_of_items[0] == 0) return 0;

	double lb2_score = 0.0;

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		double t_val = get_task_time_for_lb(task_id, mode);
		double var_val = get_task_variance_for_lb(task_id, mode);

		// 基于ct/2阈值的判断
		if (t_val > ct / 2.0 || (t_val == ct / 2.0 && var_val > 0)) {
			lb2_score += 1.0;
		}
		else if (t_val == ct / 2.0 && var_val == 0) {
			lb2_score += 0.5;
		}
		// 如果 t_val < ct/2.0，贡献为0
	}

	return (int)ceil(lb2_score - pow(10, -8));
}

// 计算LB3下界
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::calculate_lb3(short* list_of_items, int mode) {
	if (list_of_items[0] == 0) return 0;

	double lb3_score = 0.0;

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		double t_val = get_task_time_for_lb(task_id, mode);
		double var_val = get_task_variance_for_lb(task_id, mode);

		// 基于ct/3和2ct/3阈值的判断
		if (t_val > 2.0 * ct / 3.0) {
			lb3_score += 1.0;
		}
		else if (t_val == 2.0 * ct / 3.0 && var_val > 0) {
			lb3_score += 1.0;
		}
		else if (t_val == 2.0 * ct / 3.0 && var_val == 0) {
			lb3_score += 2.0 / 3.0;
		}
		else if (ct / 3.0 < t_val && t_val < 2.0 * ct / 3.0) {
			lb3_score += 0.5;
		}
		else if (t_val == ct / 3.0 && var_val > 0) {
			lb3_score += 0.5;
		}
		else if (t_val == ct / 3.0 && var_val == 0) {
			lb3_score += 1.0 / 3.0;
		}
		// 如果 t_val < ct/3.0，贡献为0
	}

	return (int)ceil(lb3_score - pow(10, -8));
}

// 统一的下界计算函数
int PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic::calculate_lower_bound(short* list_of_items, int mode) {
	if (list_of_items[0] == 0) return 0;

	int lb1 = calculate_lb1(list_of_items, mode);
	int lb2 = calculate_lb2(list_of_items, mode);
	int lb3 = calculate_lb3(list_of_items, mode);

	return max(lb1, max(lb2, lb3));
}

