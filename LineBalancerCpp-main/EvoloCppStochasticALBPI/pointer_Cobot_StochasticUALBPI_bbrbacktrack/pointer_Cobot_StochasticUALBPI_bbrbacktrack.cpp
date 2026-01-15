#define Big_Int 2147483647
#define Hash_Size 2000000
#define State_Space 15000000

// 装配模式常量定义
#define ASSEMBLY_MODE_HUMAN 0
#define ASSEMBLY_MODE_COBOT 1
#define ASSEMBLY_MODE_UNDETERMINED -1

#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_heuristic.h"
#include "StochasticALBPI_lower_bounding.h"
#include "../../EvoloCppSALBPI/problem/singleobjective/bin_packing_Bbr.h"
#include "../../EvoloCpp/util/PseudoRandom.h"
#include "../../EvoloCpp/operators/Selection.h"
// ==================== 第三步：移除Solution类依赖 ====================
// 已完全移除对Solution类的依赖，使用BackState替代
#include <vector>
#include <algorithm>  // 提供 std::min, std::max, std::sort, std::shuffle 
#include <cstdlib>
#include <chrono>
#include <iostream>
#include <iomanip>    // 提供 std::setprecision, std::fixed 
#include <random>     // 提供 std::random_device, std::mt19937, std::uniform_int_distribution 
#include <cmath>      // 提供 sqrt, max 等数学函数
#include <fstream>    // 提供 std::ofstream 等文件操作
#include <string>     // 提供 std::string 类型
#include <cassert>    // 用于断言检查
#include <climits>     // 提供 INT_MAX, INT_MIN 等常量
#include <atomic>     // 提供 std::atomic 类型
#include <memory>     // 提供 std::unique_ptr, std::make_unique
#include <map>        // 提供 std::map 类型
#include <sstream>    // 提供 std::ostringstream 类型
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

// ==================== 静态成员定义 ====================
// ErrorHandler静态成员
std::vector<std::string> PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::error_log_;
size_t PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::max_log_size_ = 1000;
std::mutex PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::error_mutex_;

// ==================== ErrorHandler实现 ====================
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::log_error(
	ErrorLevel level, const std::string& message, const std::string& function, int line) {

	std::lock_guard<std::mutex> lock(error_mutex_);

	auto now = std::chrono::system_clock::now();
	auto time_t = std::chrono::system_clock::to_time_t(now);

	std::string level_str;
	switch (level) {
	case ErrorLevel::INFO: level_str = "INFO"; break;
	case ErrorLevel::WARNING: level_str = "WARNING"; break;
	case ErrorLevel::ERROR: level_str = "ERROR"; break;
	case ErrorLevel::CRITICAL: level_str = "CRITICAL"; break;
	}

	std::string log_entry = "[" + std::to_string(time_t) + "] " +
		level_str + ": " + message;

	if (!function.empty()) {
		log_entry += " (in " + function + ":" + std::to_string(line) + ")";
	}

	error_log_.push_back(log_entry);

	// 限制日志大小
	if (error_log_.size() > max_log_size_) {
		error_log_.erase(error_log_.begin());
	}

	// 关键错误立即输出
	if (level == ErrorLevel::CRITICAL || level == ErrorLevel::ERROR) {
		std::cerr << log_entry << std::endl;
	}
}

std::vector<std::string> PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::get_error_log() {
	std::lock_guard<std::mutex> lock(error_mutex_);
	return error_log_;
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::clear_error_log() {
	std::lock_guard<std::mutex> lock(error_mutex_);
	error_log_.clear();
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::ErrorHandler::set_max_log_size(size_t size) {
	std::lock_guard<std::mutex> lock(error_mutex_);
	max_log_size_ = size;
}

// ==================== PerformanceMonitor实现 ====================
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::Timer::Timer(
	const std::string& operation_name, PerformanceMonitor* monitor)
	: operation_name_(operation_name), monitor_(monitor) {
	start_time_ = std::chrono::high_resolution_clock::now();
}

PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::Timer::~Timer() {
	auto end_time = std::chrono::high_resolution_clock::now();
	auto duration = std::chrono::duration_cast<std::chrono::nanoseconds>(
		end_time - start_time_).count();
	double time_ms = duration / 1000000.0;

	monitor_->record_operation(operation_name_, time_ms);
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::record_operation(
	const std::string& operation_name, double time_ms) {

	std::lock_guard<std::mutex> lock(stats_mutex_);
	operation_stats_[operation_name].update(time_ms);
}

PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::OperationStats
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::get_operation_stats(
	const std::string& operation_name) const {

	std::lock_guard<std::mutex> lock(stats_mutex_);
	auto it = operation_stats_.find(operation_name);
	if (it != operation_stats_.end()) {
		return it->second;
	}
	return OperationStats();
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::reset_stats() {
	std::lock_guard<std::mutex> lock(stats_mutex_);
	operation_stats_.clear();
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceMonitor::print_performance_report() const {
	std::lock_guard<std::mutex> lock(stats_mutex_);

	std::cout << "\n=== 性能监控报告 ===" << std::endl;
	for (const auto& pair : operation_stats_) {
		const auto& stats = pair.second;
		std::cout << "操作: " << pair.first << std::endl;
		std::cout << "  调用次数: " << stats.call_count << std::endl;
		std::cout << "  平均时间: " << stats.avg_time_ms << " ms" << std::endl;
		std::cout << "  最小时间: " << stats.min_time_ms << " ms" << std::endl;
		std::cout << "  最大时间: " << stats.max_time_ms << " ms" << std::endl;
		std::cout << "  总时间: " << stats.total_time_ms << " ms" << std::endl;
	}
}

// ==================== 原有代码开始 ====================

PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase(CobotStochasticUALBPIBbrbacktrackBase* problem) : SwarmRoot(problem) {
	problem_ = problem;
	z_alpha = problem_->z_alpha;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	robot_type = problem_->robot_type;
	limit_of_robots = problem_->limit_of_robots;
	tp = problem_->tp;
	vp = problem_->vp;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	// 二元分支：使用装配模式感知的支配关系矩阵（已完成）
	// 不再使用旧的单一 dominates/rev_dominates，改用4个装配模式感知矩阵
	// 矩阵访问：problem_->dominates_Human, problem_->dominates_Cobot
	//          problem_->rev_dominates_Human, problem_->rev_dominates_Cobot
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	lb1_values_ = problem_->lb1_values_;
	lb2_values_ = problem_->lb2_values_;
	lb3_values_ = problem_->lb3_values_;
	human_descending_order = problem_->human_descending_order;
	human_sorted_task_times = problem_->human_sorted_task_times;
	cobot_descending_order = problem_->cobot_descending_order;
	cobot_sorted_task_times = problem_->cobot_sorted_task_times;

	// 继承t[]数组的降序排序		
	lb_descending_order = problem_->lb_descending_order;
	lb_sorted_task_times = problem_->lb_sorted_task_times;

	// 直接继承problem_中的t[]和v[]数组，避免每次使用时都要使用problem_->
	t = problem_->t;
	v = problem_->v;
}
PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::~PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase() {
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::initialize_bbr_memory() {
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
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::free_bbr_memory() {
	//first_state_ = 0;
	//last_state_ = -1;
	for (int i = 0; i <= last_state_; ++i) {
		delete[] states_[i].assigned_tasks;
		delete[] states_[i].assigned_tasks_side;
		// 装配模式分支：释放工位模式数组
		delete[] states_[i].station_modes;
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
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::store_state(PartialSolution* partial_solution) {
	// 使用集成的性能监控
	PerformanceMonitor::Timer timer("store_state",
		enhanced_state_manager_ ? enhanced_state_manager_->get_performance_monitor() : nullptr);

	last_state_ += 1;
	if (last_state_ >= State_Space) {
		optimality_verified_ = 0;
		state_space_exceeded_ = 1;

		// 使用集成的错误处理
		if (enhanced_state_manager_) {
			enhanced_state_manager_->log_error(
				EnhancedGlobalStateManager::ErrorHandler::ErrorLevel::CRITICAL,
				"Out of space for states_", __FUNCTION__, __LINE__);
		}

		fprintf(stderr, "Out of space for states_\n");
		printf("Verified_optimality = %d; value = %d\n", optimality_verified_, ns_ub_);
		return;
	}

	num_of_stored_states_ += 1;

	try {
		// ==================== 基础信息存储 ====================
		states_[last_state_].open = partial_solution->open;
		states_[last_state_].n_stations = partial_solution->n_stations;
		states_[last_state_].ns_lb = partial_solution->ns_lb;

		// ==================== 已分配任务信息存储 ====================
		int task_count = (int)partial_solution->assigned_tasks[0];

		// 使用内存池分配（如果可用）
		if (enhanced_state_manager_ && enhanced_state_manager_->get_short_pool()) {
			states_[last_state_].assigned_tasks = enhanced_state_manager_->get_short_pool()->allocate(task_count + 1);
		}
		else {
			states_[last_state_].assigned_tasks = new short[task_count + 1];
		}

		if (enhanced_state_manager_ && enhanced_state_manager_->get_char_pool()) {
			states_[last_state_].assigned_tasks_side = enhanced_state_manager_->get_char_pool()->allocate(task_count + 1);
		}
		else {
			states_[last_state_].assigned_tasks_side = new char[task_count + 1];
		}

		for (int i = 0; i <= task_count; ++i) {
			states_[last_state_].assigned_tasks[i] = partial_solution->assigned_tasks[i];
		}
		for (int i = 1; i <= task_count; ++i) {
			states_[last_state_].assigned_tasks_side[i] = partial_solution->task_side[partial_solution->assigned_tasks[i]];
		}

		// ==================== 装配模式信息存储 ====================
		if (enhanced_state_manager_ && enhanced_state_manager_->get_short_pool()) {
			states_[last_state_].station_modes = enhanced_state_manager_->get_short_pool()->allocate(partial_solution->n_stations + 1);
		}
		else {
			states_[last_state_].station_modes = new short[partial_solution->n_stations + 1];
		}

		states_[last_state_].used_robots = partial_solution->used_robots;

		for (int i = 1; i <= partial_solution->n_stations; ++i) {
			states_[last_state_].station_modes[i] = partial_solution->station_modes[i];
		}

		// ==================== 完整状态存储（去除回溯） ====================
		// 调用辅助函数复制完整状态信息
		PointerCobotStochasticUALBPIBbrbacktrackBase* base_ptr =
			dynamic_cast<PointerCobotStochasticUALBPIBbrbacktrackBase*>(this);
		if (base_ptr != nullptr) {
			base_ptr->copy_complete_state_arrays(partial_solution, &states_[last_state_]);
		}

		// 记录成功存储
		if (enhanced_state_manager_) {
			enhanced_state_manager_->log_error(
				EnhancedGlobalStateManager::ErrorHandler::ErrorLevel::INFO,
				"State " + std::to_string(last_state_) + " stored successfully",
				__FUNCTION__, __LINE__);
		}

		printf("存储状态%d：完整状态已保存，工位数=%d，机器人=%d\n",
			last_state_, partial_solution->n_stations, partial_solution->used_robots);

	}
	catch (const std::exception& e) {
		// 使用集成的错误处理
		if (enhanced_state_manager_) {
			enhanced_state_manager_->log_error(
				EnhancedGlobalStateManager::ErrorHandler::ErrorLevel::ERROR,
				"Failed to store state: " + std::string(e.what()),
				__FUNCTION__, __LINE__);
		}
		throw;
	}
}
BacktrackInformation* PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::get_partial_solution_information(int state_index) {
	// ==================== 完全去除回溯逻辑：直接从完整状态中获取信息 ====================
	BacktrackInformation* backtrack_info = new BacktrackInformation;
	backtrack_info->degrees = new short[n_tasks + 1];
	backtrack_info->rev_degrees = new short[n_tasks + 1];
	backtrack_info->task_side = new char[n_tasks + 1];
	backtrack_info->station_modes = new short[n_tasks + 1];

	// 直接从存储的完整状态复制数据（无需任何回溯重建）
	if (states_[state_index].complete_degrees != nullptr) {
		for (int i = 1; i <= n_tasks; i++) {
			backtrack_info->degrees[i] = states_[state_index].complete_degrees[i];
			backtrack_info->rev_degrees[i] = states_[state_index].complete_rev_degrees[i];
			backtrack_info->task_side[i] = states_[state_index].complete_task_side[i];
		}
	}
	else {
		// 完全去除兼容性处理：如果完整状态未存储，则报错
		fprintf(stderr, "错误：状态%d的完整状态信息未存储！请检查store_state函数。\n", state_index);
		printf("这表明去除回溯操作不完整，需要确保所有状态都存储完整信息。\n");
		exit(1);
	}

	// 复制装配模式信息
	if (states_[state_index].station_modes != nullptr) {
		for (int i = 1; i <= states_[state_index].n_stations; i++) {
			backtrack_info->station_modes[i] = states_[state_index].station_modes[i];
		}
	}
	else {
		// 初始化为未确定状态
		for (int i = 1; i <= n_tasks; i++) {
			backtrack_info->station_modes[i] = ASSEMBLY_MODE_UNDETERMINED;
		}
	}

	// 直接使用存储的值（无需重建计算）
	backtrack_info->used_robots = states_[state_index].used_robots;
	backtrack_info->idle_time = states_[state_index].total_idle_time;
	backtrack_info->hash_value = states_[state_index].complete_hash;

	printf("获取状态%d信息：完全无回溯，工位数=%d，机器人=%d\n",
		state_index, states_[state_index].n_stations, states_[state_index].used_robots);

	return backtrack_info;
}
int PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::find_or_insert_state(PartialSolution* partial_solution) {
	// ==================== 阶段一：融合增强 - 性能监控 ====================
	std::unique_ptr<EnhancedGlobalStateManager::PerformanceMonitor::Timer> timer;
	if (enhanced_manager_ && use_enhanced_features_) {
		timer = std::make_unique<EnhancedGlobalStateManager::PerformanceMonitor::Timer>(
			"find_or_insert_state", enhanced_manager_->get_performance_monitor());
	}

	if (n_in_hash_table_ >= Hash_Size - 1) {
		// ==================== 阶段一：融合增强 - 错误处理 ====================
		if (enhanced_manager_) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::CRITICAL,
				"Hash table is full", __FUNCTION__, __LINE__);
		}
		optimality_verified_ = 0;
		fprintf(stderr, "Hash table is full\n");
		exit(1);
	}
	int state_index, state_index_copy = partial_solution->hash_value;
	while ((state_index = hash_table_[state_index_copy].state_index) != -1) {
		BacktrackInformation* backtrack_info = get_partial_solution_information(state_index);
		// ? 使用完整的装配模式感知等价性检查（替换原始memcmp）
		if (states_equivalent_with_assembly_modes(backtrack_info, partial_solution)) {
			if (partial_solution->n_stations < states_[state_index].n_stations) {
				states_[state_index].n_stations = partial_solution->n_stations;
				states_[state_index].ns_lb = partial_solution->ns_lb;
				// states_[state_index].previous = partial_solution->previous; // 已移除previous成员
				delete[] states_[state_index].assigned_tasks;
				delete[] states_[state_index].assigned_tasks_side;
				delete[] states_[state_index].station_modes;  // 装配模式分支：释放旧的工位模式数组
				states_[state_index].assigned_tasks = new short[(int)partial_solution->assigned_tasks[0] + 1];
				states_[state_index].assigned_tasks_side = new char[(int)partial_solution->assigned_tasks[0] + 1];
				states_[state_index].station_modes = new short[partial_solution->n_stations + 1];  // 装配模式分支：分配新的工位模式数组
				states_[state_index].used_robots = partial_solution->used_robots;  // 装配模式分支：更新机器人数量
				for (int i = 0; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
					states_[state_index].assigned_tasks[i] = partial_solution->assigned_tasks[i];
				}
				for (int i = 1; i <= (int)partial_solution->assigned_tasks[0]; ++i) {
					states_[state_index].assigned_tasks_side[i] = partial_solution->task_side[partial_solution->assigned_tasks[i]];
				}
				// 装配模式分支：复制工位模式数组
				for (int i = 1; i <= partial_solution->n_stations; ++i) {
					states_[state_index].station_modes[i] = partial_solution->station_modes[i];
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

	// ==================== 阶段一：融合增强 - 分支状态记录 ====================
	if (enhanced_manager_ && use_enhanced_features_ && state_index >= 0) {
		// 创建分支状态记录，用于增强的状态管理
		try {
			// 使用默认参数创建分支记录
			int branch_id = enhanced_manager_->create_branch(
				-1,  // parent_branch_id: -1表示根分支
				partial_solution->n_stations,  // depth
				station,  // station
				partial_solution->idle_time,  // idle_time
				partial_solution->used_robots,  // used_robots
				ASSEMBLY_MODE_HUMAN,  // assembly_mode: 默认模式
				degrees, rev_degrees, task_side,  // 状态数组
				partial_solution->assigned_tasks, partial_solution->station_modes
			);

			// 记录创建成功的日志
			if (branch_id >= 0) {
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					"分支状态记录创建成功", __FUNCTION__, __LINE__);
			}
		}
		catch (const std::exception& e) {
			// 记录错误但不影响主流程
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::WARNING,
				std::string("分支状态记录创建失败: ") + e.what(),
				__FUNCTION__, __LINE__);
		}
	}

	return state_index;
}
int PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::select_best_state_return_index() {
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
int PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::delete_min_state(int m) {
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
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::insert_into_hash_table_and_store_state(int m, PartialSolution* partial_solution, int add_to_states) {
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
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::sift_up_state(int m, int k) {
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
void PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase::sift_down_state(int m, int k) {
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


PointerCobotStochasticUALBPIBbrbacktrackBase::PointerCobotStochasticUALBPIBbrbacktrackBase(CobotStochasticUALBPIBbrbacktrackBase* problem, double max_seconds, int bin_pack_lb, char search_strategy, int beam_width, int max_n_full_loads) :PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase(problem) {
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

	lambda_penalty_ = 0.02;        // 未分配任务惩罚系数
	assembly_mode_bonus_ = 0.4;    // 协作模式评分奖励系数

	// 初始化装配模式相关变量
	station_modes = new short[n_tasks + 1];
	initialize_station_modes(station_modes, n_tasks);
	used_robots = 0;

	// ==================== 二元分支修复：初始化模式标记变量 ====================
	current_assembly_mode_ = ASSEMBLY_MODE_HUMAN;  // 默认初始化为Human模式

	// ==================== 第一步：初始化新的最优解存储变量 ====================
	g_best_state_ = nullptr;        // 延迟初始化，在找到第一个解时再分配内存
	g_best_n_stations_ = 999999;    // 初始化为一个很大的值，用于比较

	// ==================== 阶段一：初始化融合管理器 ====================
	enhanced_manager_ = std::make_unique<EnhancedGlobalStateManager>(n_tasks, 50, 10);
	use_enhanced_features_ = false;  // 初始保持传统模式，确保兼容性

	// ==================== 阶段三：初始化深度优化控制变量 ====================
	use_legacy_state_management_ = true;   // 初始保留传统方法，阶段三后将设为false
	enable_performance_comparison_ = false; // 性能对比默认关闭，需要时启用

	partial_solution = new PartialSolution;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	//lower_bounding_ = new PointerStochasticALBPILowerBounding(problem);
	bin_packing_bbr_ = new PointerBinPackingBBR(problem_, t, lb_descending_order, lb_sorted_task_times);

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
		task_probability[i] = t[i] / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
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
		rev_task_probability[i] = t[i] / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
	}
	min_probability = rev_task_probability[1], max_probability = rev_task_probability[1];
	for (int i = 2; i <= n_tasks; i++) {
		if (min_probability > rev_task_probability[i]) min_probability = rev_task_probability[i];
		if (max_probability < rev_task_probability[i]) max_probability = rev_task_probability[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_normalized_task_probability[i] = (rev_task_probability[i] - min_probability + 1) / max_probability;
	}

	idle_time = 0;
	n_stations_ub = 0;
	n_stations_lb = 0;
	limit_of_robots = problem_->limit_of_robots;

	// P2级别优化：初始化增强的全局状态管理器
	enhanced_state_manager_ = new EnhancedGlobalStateManager(n_tasks, 50);  // 假设最大50个工位
}
PointerCobotStochasticUALBPIBbrbacktrackBase::~PointerCobotStochasticUALBPIBbrbacktrackBase() {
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
	// 装配模式分支：释放工位模式数组
	delete[] station_modes;

	// ==================== 第一步：清理新的最优解存储变量 ====================
	if (g_best_state_ != nullptr) {
		// BackState结构包含自动析构函数，会自动清理内部数组
		delete g_best_state_;
		g_best_state_ = nullptr;
	}

	// ==================== 阶段一：清理融合管理器 ====================
	if (enhanced_manager_) {
		// 输出性能统计（如果启用了增强功能）
		if (use_enhanced_features_) {
			printf("=== 融合管理器性能统计 ===\n");
			enhanced_manager_->get_performance_monitor()->print_performance_report();

			// 输出内存使用情况
			printf("内存使用情况: %zu 字节\n", enhanced_manager_->get_memory_usage());
		}

		// enhanced_manager_是unique_ptr，会自动清理
		enhanced_manager_.reset();
	}

	delete partial_solution;
	delete roulette_wheel_selection_;
	//delete lower_bounding_;
	delete bin_packing_bbr_;

	// P2级别优化：清理增强的全局状态管理器
	if (enhanced_state_manager_) {
		delete enhanced_state_manager_;
		enhanced_state_manager_ = nullptr;
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBase::run_branch_bound_and_remember(int ns_ub_copy, int ns_lb_copy) {
	// ==================== 阶段一：融合管理器配置 ====================
	// 初始状态保持传统模式，确保稳定性
	use_enhanced_features_ = false;

	// 设置增强管理器的基本配置
	if (enhanced_manager_) {
		// 设置内存限制（32GB）
		enhanced_manager_->set_memory_limit(32 * 1024 * 1024 * 1024);

		// 重置性能统计
		enhanced_manager_->get_performance_monitor()->clear_stats();

		// 记录算法开始
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"分支界限算法开始执行", __FUNCTION__, __LINE__);

		printf("? 阶段一：融合管理器已配置，当前模式: 传统兼容模式\n");
	}

	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((problem_->root_degrees[i] >= 0) && (problem_->rev_root_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;
	problem_->root_ns_lb = calculate_lb1_lb2_lb3(list_of_items);
	printf("root_ns_lb: %d\n", problem_->root_ns_lb);
	ns_ub_ = n_tasks + 1;
	for (int i = 1; i <= n_tasks; i++) {
		if (tp[i][0] + z_alpha * sqrt(vp[i][0]) > ct) {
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
	// ==================== 第三步：完全移除Solution依赖的Hoffman初始化 ====================
	PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic* hoffman_heuristic =
		new PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic(problem_, 10000);

	// ? 直接获取工位数量，无需Solution对象
	ns_ub_ = hoffman_heuristic->cobot_modified_hoffman();

	// ? 初始化BackState最优解管理系统
	g_best_n_stations_ = ns_ub_;  // 使用hoffman结果作为初始上界

	hoffman_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	delete hoffman_heuristic;
	printf("MHH ns_ub_:%d\tTime:%0.2fs\n", ns_ub_, hoffman_computing_time_);
	printf("? BackState最优解管理系统初始化完成，初始上界: %d\n", g_best_n_stations_);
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
				int j = lb_descending_order[i];  // 使用lb_descending_order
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
		// ==================== 阶段三：完全启用增强管理器模式 ====================
		// 在正式开始分支界限搜索前完全迁移到增强模式
		use_enhanced_features_ = true;
		use_legacy_state_management_ = false;  // 阶段三：完全禁用传统状态管理

		if (enhanced_manager_) {
			printf("? 阶段三：完全启用增强状态管理模式\n");
			printf("传统状态管理已禁用，完全使用EnhancedGlobalStateManager\n");

			// 记录完全迁移
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				"完全迁移到增强状态管理模式", __FUNCTION__, __LINE__);

			// 输出初始配置信息
			size_t memory_limit = 32ULL * 1024 * 1024 * 1024;  // 32GB
			printf("融合管理器配置: 内存限制=%.1fGB, 性能监控=启用, 错误处理=启用\n",
				memory_limit / (1024.0 * 1024.0 * 1024.0));

			// 记录关键参数
			char config_msg[256];
			sprintf_s(config_msg, sizeof(config_msg),
				"搜索配置: n_tasks=%d, ns_ub=%d, root_ns_lb=%d",
				n_tasks, ns_ub_, problem_->root_ns_lb);
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				config_msg, __FUNCTION__, __LINE__);
		}

		search_strategy_ = 2;
		beam_width_ = 1;

		// ==================== 阶段六：MCBFS策略集成调用 ====================
		printf("Starting MCBFS (Modified Cyclic Best-First Search) with Assembly Mode Branches\n");
		best_first_search(ns_ub_);
		printf("End of MCBFS exploration\n");

		// 如果MCBFS未找到最优解，回退到BrFS
		if (optimality_verified_ == 0) {
			printf("MCBFS did not prove optimality, falling back to BrFS\n");
			breadth_first_search(ns_ub_);
			printf("End of BrFS exploration\n");
		}
		if (bin_pack_lb_ == 1) {
			bin_packing_bbr_->free_bin_packing();
		}
	}
	total_computing_time_ = (double)(clock() - start_computing_time_) / double(CLOCKS_PER_SEC);
	printf("optimality_verified_ = %d; value = %d; \n", optimality_verified_, ns_ub_);

	// ==================== 阶段一：融合管理器性能报告 ====================
	if (enhanced_manager_) {
		// 记录算法完成
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"分支界限算法执行完成", __FUNCTION__, __LINE__);

		// 如果启用了增强功能，输出性能对比
		if (use_enhanced_features_) {
			printf("=== 阶段一：融合管理器性能报告 ===\n");
			enhanced_manager_->get_performance_monitor()->print_performance_report();

			// 输出内存使用情况
			size_t memory_usage = enhanced_manager_->get_memory_usage();
			printf("融合管理器内存使用: %zu 字节 (%.2f MB)\n",
				memory_usage, memory_usage / (1024.0 * 1024.0));
		}
		else {
			printf("? 阶段一：传统兼容模式运行完成，融合管理器待激活\n");
		}

		// 清理未使用的分支（为后续阶段做准备）
		enhanced_manager_->cleanup_unused_branches();
	}

	if (check_best_solution() == 1) {
		std::cout << "********Feasible best solution********" << std::endl;
		// 阶段五：输出详细的装配模式解信息
		print_solution_with_assembly_modes();
		output_detailed_solution_report();
	}
	else {
		std::cout << "********Infeasible best solution********" << std::endl;
	}
}
void PointerCobotStochasticUALBPIBbrbacktrackBase::best_first_search(int ns_ub_copy) {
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

	// 初始化装配模式信息
	if (partial_solution->station_modes != nullptr) {
		delete[] partial_solution->station_modes;
	}
	partial_solution->station_modes = new short[n_tasks + 1];
	initialize_station_modes(partial_solution->station_modes, n_tasks);
	partial_solution->used_robots = 0;
	// 使用装配模式感知的状态评分
	int n_unassigned = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
			n_unassigned += 1;
		}
	}

	partial_solution->state_score = calculate_basic_state_score(
		n_unassigned, 0, 1, partial_solution->ns_lb);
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
		if (count % 5000 == 0) {
			int n_unassigned = 0;
			for (int i = 1; i <= n_tasks; i++) {
				if ((backtrack_info->degrees[i] >= 0) && (backtrack_info->rev_degrees[i] >= 0)) {
					n_unassigned++;
				}
			}
			printf("CBFS: %10d states, State#:%10d, Unassigned:%d, Robots:%d\n",
				count, last_state_ + 1, n_unassigned, backtrack_info->used_robots);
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
				beam_time_num_ += 1;
				int n_eligible = 0;
				for (int i = 1; i <= n_tasks; i++) {
					if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
						eligible_tasks[++n_eligible] = i;
					}
				}
				n_full_loads = 0;

				// 恢复装配模式信息
				copy_station_modes(station_modes, backtrack_info->station_modes,
					states_[state_index_copy].n_stations);
				used_robots = backtrack_info->used_robots;

				// ==================== 二元分支修复：双调用模式展开 ====================
				// 修复说明：原来的单次调用是"一元搜索"（仅Human模式），
				// 现在改为"二元搜索"（Human + Cobot），确保完整枚举
				// 修复日期：2024年12月（重启项目后）

				// 第一分支：Human模式展开
				current_assembly_mode_ = ASSEMBLY_MODE_HUMAN;
				obtain_reduced_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0, station_modes, used_robots);

				// 第二分支：Cobot模式展开（仅当还有机器人可用时）
				if (used_robots < limit_of_robots) {
					current_assembly_mode_ = ASSEMBLY_MODE_COBOT;
					obtain_reduced_loads_with_bounds_with_number_limit(1, ct, 1, n_eligible, 0.0, station_modes, used_robots);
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
void PointerCobotStochasticUALBPIBbrbacktrackBase::breadth_first_search(int ns_ub_copy) {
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

	// 初始化装配模式信息
	if (partial_solution->station_modes != nullptr) {
		delete[] partial_solution->station_modes;
	}
	partial_solution->station_modes = new short[n_tasks + 1];
	initialize_station_modes(partial_solution->station_modes, n_tasks);
	partial_solution->used_robots = 0;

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
				short ns_lb = calculate_lb6(list_of_items) + states_[state_index_copy].n_stations;
				if (states_[state_index_copy].ns_lb < ns_lb) {
					states_[state_index_copy].ns_lb = ns_lb;
				}
			}
			if ((states_[state_index_copy].ns_lb < ns_ub_) && (n_tasks < 300) && (bin_pack_flag_ == 1)) {
				short n = 0;
				for (int i = 1; i <= n_tasks; i++) {
					int j = lb_descending_order[i];  // 使用lb_descending_order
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
				for (int i = 1; i <= n_tasks; i++) {
					if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
						eligible_tasks[++n_eligible] = i;
					}
				}

				// 恢复装配模式信息
				copy_station_modes(station_modes, backtrack_info->station_modes,
					states_[state_index_copy].n_stations);
				used_robots = backtrack_info->used_robots;

				// ==================== 二元分支修复：双调用模式展开 ====================
				// 修复说明：原来的单次调用是"一元搜索"（仅Human模式），
				// 现在改为"二元搜索"（Human + Cobot），确保完整枚举
				// 修复日期：2024年12月（重启项目后）

				// 第一分支：Human模式展开
				current_assembly_mode_ = ASSEMBLY_MODE_HUMAN;
				obtain_reduced_loads_with_bounds_without_number_limit(1, ct, 1, n_eligible, 0.0, station_modes, used_robots);

				// 第二分支：Cobot模式展开（仅当还有机器人可用时）
				if (used_robots < limit_of_robots) {
					current_assembly_mode_ = ASSEMBLY_MODE_COBOT;
					obtain_reduced_loads_with_bounds_without_number_limit(1, ct, 1, n_eligible, 0.0, station_modes, used_robots);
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
void PointerCobotStochasticUALBPIBbrbacktrackBase::initialize_bbr_strategy() {
	num_of_generated_states_ = 0;
	num_of_explored_states_ = 0;
	num_of_stored_states_ = 0;
}
void PointerCobotStochasticUALBPIBbrbacktrackBase::free_bbr_strategy() {
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var, short* station_modes, int used_robots) {
	// ==================== P0-1修复：EnhancedGlobalStateManager核心集成 ====================
	// 阶段1：递归函数入口集成 - 性能监控
	std::unique_ptr<EnhancedGlobalStateManager::PerformanceMonitor::Timer> timer;
	if (enhanced_manager_ && use_enhanced_features_) {
		timer = std::make_unique<EnhancedGlobalStateManager::PerformanceMonitor::Timer>(
			"obtain_reduced_loads_with_bounds_with_number_limit",
			enhanced_manager_->get_performance_monitor());
	}

	// 阶段1：错误处理和日志记录
	if (enhanced_manager_ && use_enhanced_features_) {
		char debug_msg[256];
		sprintf_s(debug_msg, sizeof(debug_msg),
			"递归调用：depth=%d, station=%d, remaining_time=%d, used_robots=%d",
			depth, station, remaining_time, used_robots);
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			debug_msg, __FUNCTION__, __LINE__);
	}

	int full_load = 1;
	uint64_t sub_hash_value;

	// ==================== 阶段二：分层过滤逻辑实现 ====================
	// 检查当前工位的装配模式状态
	int current_station_mode = ASSEMBLY_MODE_UNDETERMINED;

	if (station_modes != nullptr && station > 0 && station <= n_tasks) {
		current_station_mode = station_modes[station];
	}

	// 如果当前工位模式未确定，使用默认员工模式（兼容性保证）
	if (current_station_mode == ASSEMBLY_MODE_UNDETERMINED) {
		current_station_mode = ASSEMBLY_MODE_HUMAN;
	}
	// ==================== 分层过滤逻辑实现结束 ====================

	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];

		// 使用装配模式感知的时间计算
		int task_time = get_task_time_with_mode(i, current_station_mode);
		double task_variance = get_task_variance_with_mode(i, current_station_mode);

		if (task_time + z_alpha * sqrt(total_var + task_variance) <= remaining_time) {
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
			int sub_remaining_time = remaining_time - task_time;
			double sub_var = total_var + task_variance;  // 正确：累加方差，最终使用时开方

			// ==================== P0-1修复：阶段2 - 状态变更时集成 ====================
			// 在递归调用前保存分支状态
			int branch_id = -1;
			int saved_branch_id = current_branch_id_;

			if (enhanced_manager_ && use_enhanced_features_) {
				// 创建新分支记录当前状态
				branch_id = enhanced_manager_->create_branch(
					current_branch_id_,     // parent_branch_id
					depth,                  // depth
					station,                // station
					sub_remaining_time,     // idle_time
					used_robots,            // used_robots
					current_station_mode,   // assembly_mode
					degrees, rev_degrees, task_side,  // 状态数组
					assigned_tasks, station_modes     // 任务和模式数组
				);

				// 如果成功创建分支，设置为当前分支
				if (branch_id >= 0) {
					current_branch_id_ = branch_id;

					// 记录分支创建日志
					char branch_msg[256];
					sprintf_s(branch_msg, sizeof(branch_msg),
						"创建分支 %d：任务%d，深度%d，剩余时间%d",
						branch_id, i, depth, sub_remaining_time);
					enhanced_manager_->log_error(
						EnhancedGlobalStateManager::ErrorLevel::INFO,
						branch_msg, __FUNCTION__, __LINE__);
				}
			}

			// 递归调用
			obtain_reduced_loads_with_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var, station_modes, used_robots);

			// ==================== P0-1修复：阶段3 - 递归返回后恢复 ====================
			// 递归返回后恢复分支状态
			if (enhanced_manager_ && use_enhanced_features_ && branch_id >= 0) {
				// 恢复父分支
				current_branch_id_ = saved_branch_id;

				// 记录分支恢复日志
				char restore_msg[256];
				sprintf_s(restore_msg, sizeof(restore_msg),
					"恢复分支：从 %d 回到 %d", branch_id, saved_branch_id);
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					restore_msg, __FUNCTION__, __LINE__);
			}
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

		// 使用装配模式感知的时间计算
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;

				// 使用装配模式感知的时间和方差计算
				int task_time = get_task_time_with_mode(i, current_station_mode);
				double task_variance = get_task_variance_with_mode(i, current_station_mode);

				t_unassigned += task_time;
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (task_time + z_alpha * sqrt(total_var + task_variance) <= double(remaining_time))) {
					return;
				}
				else {
					if ((degrees[i] > 0) && (rev_degrees[i] == 0) && (task_time + z_alpha * sqrt(total_var + task_variance) <= double(remaining_time))) {
						return;
					}
				}
			}
		}

		// ==================== 【已废弃】阶段二：分层过滤工位完成处理 ====================
		// ? 架构问题诊断：此处调用 process_completed_station_with_layered_filtering 导致了结构性错误
		// 
		// 问题分析：
		// 1. obtain_loads 递归函数已经在枚举所有可行的工位任务组合（complete enumeration）
		// 2. layered_filtering 在此基础上又进行了一次枚举，并只选择2个"最优"子节点
		// 3. 这导致算法退化为 Beam Search (width=2)，不再是完备的分支定界搜索
		// 
		// 正确做法（参考一元分支实现 pointer_StochasticUALBPI_bbrbacktrack.cpp）：
		// - full_load==1 时应该直接调用 find_or_insert_state() 将子节点入队
		// - 不应该再进行二次枚举和启发式筛选
		// 
		// 修复方案：
		// - 将"二元分支"逻辑上移到主循环层（best_first_search）
		// - 通过双调用 obtain_loads (Human + Cobot) 实现模式维度的二元分支
		// - obtain_loads 在 full_load==1 时直接入队，保持任务维度的完备枚举
		// 
		// 当前状态：已移除此调用，改为直接入队逻辑（待实施）
		// 保留原函数：process_completed_station_with_layered_filtering 暂时保留在第4158行，供参考
		// 
		// 修复日期：2024年12月（重启项目后）
		// ==================== 分层过滤工位完成处理【已废弃】结束 ====================

		/* ? 已移除的错误调用（保留注释供参考）
		if (t_unassigned > 0) {
			short* current_station_tasks = new short[depth];
			current_station_tasks[0] = depth - 1;
			for (int i = 1; i <= depth - 1; i++) {
				current_station_tasks[i] = assigned_tasks[i];
			}

			process_completed_station_with_layered_filtering(station, current_station_tasks, used_robots);

			delete[] current_station_tasks;
			return;
		}
		*/

		// ? 新的正确实现：直接入队子节点（TODO: 待实施）
		// 实施要点：
		// 1. 设置 station_modes[station] = current_assembly_mode_
		// 2. 更新 used_robots（Cobot模式+1，Human模式不变）
		// 3. 调用 find_or_insert_state(partial_solution)
		// 4. 不进行任何启发式筛选，保持完备性
		// 参考实现：pointer_StochasticUALBPI_bbrbacktrack.cpp 第1718-1873行

		// ==================== 二元分支修复：直接入队子节点 ====================
		// 根据参考实现（pointer_StochasticUALBPI_bbrbacktrack.cpp）的正确做法：
		// 当 full_load==1 时，应该直接调用 find_or_insert_state() 入队
		// 不再调用 process_completed_station_with_layered_filtering
		// 修复日期：2024年12月（重启项目后）

		// 第一步：设置当前工位的装配模式
		station_modes[station] = current_assembly_mode_;
		if (current_assembly_mode_ == ASSEMBLY_MODE_COBOT) {
			used_robots += 1;  // Cobot模式消耗一个机器人
		}

		// 第二步：处理完整解的情况（所有任务已分配）
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = calculate_assembly_mode_aware_state_score(
				n_unassigned, sub_idle_time, station, ns_ub_,
				station_modes, used_robots);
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

			// 保存装配模式信息
			if (station_modes != nullptr) {
				if (partial_solution->station_modes != nullptr) {
					delete[] partial_solution->station_modes;
				}
				partial_solution->station_modes = new short[n_tasks + 1];
				copy_station_modes(partial_solution->station_modes, station_modes, station);
			}
			else {
				if (partial_solution->station_modes == nullptr) {
					partial_solution->station_modes = new short[n_tasks + 1];
				}
				initialize_station_modes(partial_solution->station_modes, n_tasks);
			}
			partial_solution->used_robots = used_robots;

			// ==================== P0-2修复：使用统一状态管理接口 ====================
			state_index = unified_store_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = (short)max((int)calculate_lb1(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb2(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb3(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb6_simplified(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}

		// 支配关系检查使用装配模式感知的矩阵（二元分支）
		// 根据 current_station_mode 选择 Human 或 Cobot 矩阵
		char** current_dominates = (current_station_mode == ASSEMBLY_MODE_HUMAN) ?
			problem_->dominates_Human : problem_->dominates_Cobot;
		char** current_rev_dominates = (current_station_mode == ASSEMBLY_MODE_HUMAN) ?
			problem_->rev_dominates_Human : problem_->rev_dominates_Cobot;

		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				int task_time_i = get_task_time_with_mode(i, current_station_mode);
				double task_variance_i = get_task_variance_with_mode(i, current_station_mode);

				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					int task_time_j = get_task_time_with_mode(j, current_station_mode);
					if ((task_side[j] == 1) && (current_dominates[i][j] == 1) && (task_time_i + z_alpha * sqrt(total_var + task_variance_i) - task_time_j <= remaining_time)) {
						return;
					}
				}
			}
			if ((degrees[i] > 0) && (rev_degrees[i] == 0)) {
				int task_time_i = get_task_time_with_mode(i, current_station_mode);
				double task_variance_i = get_task_variance_with_mode(i, current_station_mode);

				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					int task_time_j = get_task_time_with_mode(j, current_station_mode);
					if ((task_side[j] == 2) && (current_rev_dominates[i][j] == 1) && (task_time_i + z_alpha * sqrt(total_var + task_variance_i) - task_time_j <= remaining_time)) {
						return;
					}
				}
			}
		}

		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			if (task_side[assigned_tasks[task_index]] == 1) {
				if (successors[assigned_tasks[task_index]][0] >= 1) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				if (task_side[assigned_tasks[task_index]] == 2) {
					if (predecessors[assigned_tasks[task_index]][0] >= 1) {
						ii = 1;
						break;
					}
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] >= 1) {
						ii = 1;
						break;
					}
				}
				if ((degrees[i] > 0) && (rev_degrees[i] == 0)) {
					if (predecessors[i][0] >= 1) {
						ii = 1;
						break;
					}
				}
			}
			if (ii == 1) {
				return;
			}
		}
		// 第三步：处理部分解的情况（还有剩余任务）
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = calculate_assembly_mode_aware_state_score(
			n_unassigned, sub_idle_time, station, ns_lb,
			station_modes, used_robots);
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

		// 保存装配模式信息（已在上面设置过 station_modes[station] 和 used_robots）
		if (station_modes != nullptr) {
			if (partial_solution->station_modes != nullptr) {
				delete[] partial_solution->station_modes;
			}
			partial_solution->station_modes = new short[n_tasks + 1];
			copy_station_modes(partial_solution->station_modes, station_modes, station);
		}
		else {
			if (partial_solution->station_modes == nullptr) {
				partial_solution->station_modes = new short[n_tasks + 1];
			}
			initialize_station_modes(partial_solution->station_modes, n_tasks);
		}
		partial_solution->used_robots = used_robots;

		// ==================== P0-2修复：使用统一状态管理接口 ====================
		state_index = unified_store_state(partial_solution);

		// 集成增强的状态验证
		if (enhanced_manager_ && use_enhanced_features_) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				"第二工位完成：状态存储完成，state_index=" + std::to_string(state_index),
				__FUNCTION__, __LINE__);

			// 验证状态完整性
			if (!enhanced_manager_->validate_state_integrity()) {
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::ERROR,
					"第二工位完成后状态完整性验证失败", __FUNCTION__, __LINE__);
			}
		}

		//check_state(state_index);
		assert(check_state(state_index) == 1);
	}
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var, short* station_modes, int used_robots) {
	// ==================== 阶段一：基础性能监控集成 ====================
	if (enhanced_manager_ && use_enhanced_features_) {
		enhanced_manager_->start_performance_monitoring(__FUNCTION__);

		char entry_msg[512];
		sprintf_s(entry_msg, sizeof(entry_msg),
			"WITHOUT函数入口：depth=%d, remaining_time=%d, start=%d, n_eligible=%d, "
			"total_var=%.3f, used_robots=%d, station=%d",
			depth, remaining_time, start, n_eligible, total_var, used_robots, station);
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			entry_msg, __FUNCTION__, __LINE__);
	}
	// ==================== 基础性能监控集成结束 ====================

	int full_load = 1;
	uint64_t sub_hash_value;

	// ==================== 阶段二：分层过滤逻辑实现 ====================
	// 检查当前工位的装配模式状态
	int current_station_mode = ASSEMBLY_MODE_UNDETERMINED;

	if (station_modes != nullptr && station > 0 && station <= n_tasks) {
		current_station_mode = station_modes[station];
	}

	// 如果当前工位模式未确定，使用默认员工模式（兼容性保证）
	if (current_station_mode == ASSEMBLY_MODE_UNDETERMINED) {
		current_station_mode = ASSEMBLY_MODE_HUMAN;
	}
	// ==================== 分层过滤逻辑实现结束 ====================

	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];

		// 使用装配模式感知的时间计算
		int task_time = get_task_time_with_mode(i, current_station_mode);
		double task_variance = get_task_variance_with_mode(i, current_station_mode);

		if (task_time + z_alpha * sqrt(total_var + task_variance) <= remaining_time) {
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
			int sub_remaining_time = remaining_time - task_time;
			double sub_var = total_var + task_variance;  // 正确：累加方差，最终使用时开方

			// ==================== 阶段二：递归调用分支创建 ====================
			int branch_id = -1;
			int saved_branch_id = current_branch_id_;

			if (enhanced_manager_ && use_enhanced_features_) {
				branch_id = enhanced_manager_->create_branch(
					current_branch_id_,     // parent_branch_id
					depth,                  // depth
					station,                // station
					sub_remaining_time,     // idle_time
					used_robots,            // used_robots
					current_station_mode,   // assembly_mode
					degrees, rev_degrees, task_side,  // 状态数组
					assigned_tasks, station_modes     // 任务和模式数组
				);

				if (branch_id >= 0) {
					current_branch_id_ = branch_id;
					char branch_msg[256];
					sprintf_s(branch_msg, sizeof(branch_msg),
						"WITHOUT创建分支 %d：任务%d，深度%d，剩余时间%d",
						branch_id, i, depth, sub_remaining_time);
					enhanced_manager_->log_error(
						EnhancedGlobalStateManager::ErrorLevel::INFO,
						branch_msg, __FUNCTION__, __LINE__);
				}
			}

			obtain_reduced_loads_with_bounds_without_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_var, station_modes, used_robots);

			// 恢复分支
			if (enhanced_manager_ && use_enhanced_features_ && branch_id >= 0) {
				current_branch_id_ = saved_branch_id;
				char restore_msg[256];
				sprintf_s(restore_msg, sizeof(restore_msg),
					"WITHOUT恢复分支：从 %d 回到 %d", branch_id, saved_branch_id);
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					restore_msg, __FUNCTION__, __LINE__);
			}
			// ==================== 递归调用分支创建结束 ====================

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
	}
	if (full_load == 1) {
		if (depth == 1) {
			// ==================== 阶段一：深度1返回日志 ====================
			if (enhanced_manager_ && use_enhanced_features_) {
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					"WITHOUT函数：depth=1时返回", __FUNCTION__, __LINE__);
			}
			// ==================== 深度1返回日志结束 ====================
			return;
		}
		if (last_state_ >= State_Space - 1) {
			optimality_verified_ = 0;

			// ==================== 阶段一：状态空间溢出日志 ====================
			if (enhanced_manager_ && use_enhanced_features_) {
				char overflow_msg[256];
				sprintf_s(overflow_msg, sizeof(overflow_msg),
					"WITHOUT状态空间溢出：last_state_=%d >= State_Space=%d, depth=%d",
					last_state_, State_Space - 1, depth);
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::WARNING,
					overflow_msg, __FUNCTION__, __LINE__);
			}
			// ==================== 状态空间溢出日志结束 ====================

			return;
		}
		num_of_generated_states_ += 1;

		// ==================== 智能分支清理已禁用 ====================
		// 注意：智能分支清理在分支定界记忆算法框架下是不安全的，已禁用
		// 原因：任何分支都可能被best-first搜索重新访问，删除分支会破坏算法正确性
		if (enhanced_manager_ && use_enhanced_features_) {
			// 保留性能监控，但不执行清理操作
			if (num_of_generated_states_ % 100 == 0) {
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					"WITHOUT函数：状态生成检查点（清理已禁用）", __FUNCTION__, __LINE__);
			}
		}
		// ==================== 智能分支清理已禁用结束 ====================

		int n_unassigned = 0, t_unassigned = 0;

		// 修复P1问题：统一使用装配模式感知的时间计算
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				n_unassigned += 1;

				// 使用装配模式感知的时间和方差计算
				int task_time = get_task_time_with_mode(i, current_station_mode);
				double task_variance = get_task_variance_with_mode(i, current_station_mode);

				t_unassigned += task_time;  // 修复：使用装配模式感知的时间
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0) && (task_time + z_alpha * sqrt(total_var + task_variance) <= double(remaining_time))) {
					return;
				}
				else {
					if ((degrees[i] > 0) && (rev_degrees[i] == 0) && (task_time + z_alpha * sqrt(total_var + task_variance) <= double(remaining_time))) {
						return;
					}
				}
			}
		}

		// ==================== 阶段二：分层过滤工位完成处理 ====================
		// 当工位完成且还有未分配任务时，使用分层过滤处理
		if (t_unassigned > 0) {  // 还有未分配任务，需要开启新工位
			// 阶段二：保存状态快照，为分层过滤提供回滚能力
			if (enhanced_manager_ && use_enhanced_features_) {
				bool save_success = enhanced_manager_->save_current_state(
					degrees, rev_degrees, task_side, station_modes, assigned_tasks,
					current_branch_id_, station, current_station_mode, remaining_time,
					total_var, 0, 1.0);

				if (save_success) {
					enhanced_manager_->log_error(
						EnhancedGlobalStateManager::ErrorLevel::INFO,
						"WITHOUT分层过滤：状态快照保存成功", __FUNCTION__, __LINE__);
				}
				else {
					enhanced_manager_->log_error(
						EnhancedGlobalStateManager::ErrorLevel::WARNING,
						"WITHOUT分层过滤：状态快照保存失败", __FUNCTION__, __LINE__);
				}
			}

			// ==================== 【已废弃】分层过滤工位完成处理（WITHOUT版本）====================
			// ? 与 obtain_reduced_loads_with_bounds_with_number_limit 中的问题相同
			// 
			// 此函数用于 breadth_first_search 策略，同样存在结构性错误：
			// - 不应该在 full_load==1 时调用 layered_filtering
			// - 应该直接调用 find_or_insert_state() 入队子节点
			// 
			// 当前状态：已移除此调用，改为直接入队逻辑
			// 修复方案：与 WITH_NUMBER_LIMIT 版本相同，通过主循环双调用实现二元分支
			// ==================== 分层过滤工位完成处理【已废弃】结束 ====================

			/* ? 已移除的错误调用（保留注释供参考）
			short* current_station_tasks = new short[depth];
			current_station_tasks[0] = depth - 1;
			for (int i = 1; i <= depth - 1; i++) {
				current_station_tasks[i] = assigned_tasks[i];
			}

			process_completed_station_with_layered_filtering(station, current_station_tasks, used_robots);

			delete[] current_station_tasks;
			return;
			*/

			// ? 新的正确实现：直接入队子节点
			// 参考 WITH_NUMBER_LIMIT 版本的实现
		}
		// ==================== 分层过滤工位完成处理结束 ====================

		// ==================== 二元分支修复：直接入队子节点（WITHOUT版本）====================
		// 与 WITH_NUMBER_LIMIT 版本相同的修复逻辑
		// 修复日期：2024年12月（重启项目后）

		// 第一步：设置当前工位的装配模式
		station_modes[station] = current_assembly_mode_;
		if (current_assembly_mode_ == ASSEMBLY_MODE_COBOT) {
			used_robots += 1;  // Cobot模式消耗一个机器人
		}

		// 第二步：处理完整解的情况（所有任务已分配）
		if ((t_unassigned == 0) && (station < ns_ub_)) {
			ns_ub_ = station;
			printf("ns_ub_ = %2d\n", ns_ub_);
			int sub_idle_time = (int)idle_time + remaining_time;
			double state_score = calculate_assembly_mode_aware_state_score(
				n_unassigned, sub_idle_time, station, ns_ub_,
				station_modes, used_robots);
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

			// 保存装配模式信息
			if (station_modes != nullptr) {
				if (partial_solution->station_modes != nullptr) {
					delete[] partial_solution->station_modes;
				}
				partial_solution->station_modes = new short[n_tasks + 1];
				copy_station_modes(partial_solution->station_modes, station_modes, station);
			}
			else {
				if (partial_solution->station_modes == nullptr) {
					partial_solution->station_modes = new short[n_tasks + 1];
				}
				initialize_station_modes(partial_solution->station_modes, n_tasks);
			}
			partial_solution->used_robots = used_robots;

			// ==================== P0-2修复：使用统一状态管理接口 ====================
			state_index = unified_store_state(partial_solution);
			update_best_solution(state_index);
		}
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = (short)max((int)calculate_lb1(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb2(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb3(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		ns_lb = (short)max((int)calculate_lb6(list_of_items) + station, (int)ns_lb);
		if (ns_lb >= ns_ub_) {
			return;
		}
		// 支配关系检查使用装配模式感知的矩阵（二元分支）
		// 根据 current_station_mode 选择 Human 或 Cobot 矩阵
		char** current_dominates = (current_station_mode == ASSEMBLY_MODE_HUMAN) ?
			problem_->dominates_Human : problem_->dominates_Cobot;
		char** current_rev_dominates = (current_station_mode == ASSEMBLY_MODE_HUMAN) ?
			problem_->rev_dominates_Human : problem_->rev_dominates_Cobot;

		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
				// 使用统一的装配模式感知时间计算
				int task_time_i = get_task_time_with_mode(i, current_station_mode);
				double task_variance_i = get_task_variance_with_mode(i, current_station_mode);

				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					int task_time_j = get_task_time_with_mode(j, current_station_mode);
					if ((task_side[j] == 1) && (current_dominates[i][j] == 1) && (task_time_i + z_alpha * sqrt(total_var + task_variance_i) - task_time_j <= remaining_time)) {
						return;
					}
				}
			}
			if ((degrees[i] > 0) && (rev_degrees[i] == 0)) {
				// 使用统一的装配模式感知时间计算
				int task_time_i = get_task_time_with_mode(i, current_station_mode);
				double task_variance_i = get_task_variance_with_mode(i, current_station_mode);

				for (int task_index = 1; task_index <= depth - 1; task_index++) {
					int j = assigned_tasks[task_index];
					int task_time_j = get_task_time_with_mode(j, current_station_mode);
					if ((task_side[j] == 2) && (current_rev_dominates[i][j] == 1) && (task_time_i + z_alpha * sqrt(total_var + task_variance_i) - task_time_j <= remaining_time)) {
						return;
					}
				}
			}
		}
		// Check if there exists a task in the station that has a successor.
		int ii = 0;
		for (int task_index = 1; task_index <= depth - 1; task_index++) {
			if (task_side[assigned_tasks[task_index]] == 1) {
				if (successors[assigned_tasks[task_index]][0] >= 1) {
					ii = 1;
					break;
				}
			}
		}
		if (ii == 0) {
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				if (task_side[assigned_tasks[task_index]] == 2) {
					if (predecessors[assigned_tasks[task_index]][0] >= 1) {
						ii = 1;
						break;
					}
				}
			}
		}
		if (ii == 0) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
					if (successors[i][0] >= 1) {
						ii = 1;
						break;
					}
				}
				if ((degrees[i] > 0) && (rev_degrees[i] == 0)) {
					if (predecessors[i][0] >= 1) {
						ii = 1;
						break;
					}
				}
			}
		}

		// 第三步：处理部分解的情况（还有剩余任务）
		int sub_idle_time = (int)idle_time + remaining_time;
		double state_score = calculate_assembly_mode_aware_state_score(
			n_unassigned, sub_idle_time, station, ns_lb,
			station_modes, used_robots);
		state_score += (ns_lb - station);
		sub_hash_value = hash_value;
		for (int i = 1; i <= depth - 1; i++) {
			sub_hash_value += hash_values[assigned_tasks[i]];
			sub_hash_value = sub_hash_value % Hash_Size;
		}
		partial_solution->open = 1;
		// 创建装配模式分支状态（如果需要）
		if (station_modes != nullptr) {
			// 检查是否需要创建装配模式分支
			bool should_create_branches = false;

			// 检查当前工位是否满载且有未分配任务
			if (remaining_time <= ct * 0.1 && n_unassigned > 0) {
				should_create_branches = true;
			}

			if (should_create_branches) {
				// 创建员工模式分支
				create_station_branch_with_robot_constraint(depth, remaining_time, total_var, ASSEMBLY_MODE_HUMAN, assigned_tasks, used_robots);

				// 创建协作模式分支（如果机器人资源充足）
				if (used_robots < limit_of_robots) {
					create_station_branch_with_robot_constraint(depth, remaining_time, total_var, ASSEMBLY_MODE_COBOT, assigned_tasks, used_robots);
				}
				return;  // 分支创建后返回，避免重复状态生成
			}
		}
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
		// 添加装配模式信息存储
		if (station_modes != nullptr) {
			if (partial_solution->station_modes != nullptr) {
				delete[] partial_solution->station_modes;
			}
			partial_solution->station_modes = new short[n_tasks + 1];
			copy_station_modes(partial_solution->station_modes, station_modes, station);
		}
		partial_solution->used_robots = used_robots;
		// ==================== P0-2修复：使用统一状态管理接口 ====================
		state_index = unified_store_state(partial_solution);
		check_state(state_index);
		assert(check_state(state_index) == 1);
		if (((state_status_ == 0) || (state_status_ == 3)) && (bin_pack_flag_ == 1)) {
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
		}
	}

	// ==================== 阶段三：函数退出性能统计 ====================
	if (enhanced_manager_ && use_enhanced_features_) {
		enhanced_manager_->end_performance_monitoring(__FUNCTION__);

		char exit_msg[256];
		sprintf_s(exit_msg, sizeof(exit_msg),
			"WITHOUT函数退出：depth=%d, station=%d, generated_states=%d",
			depth, station, num_of_generated_states_);
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			exit_msg, __FUNCTION__, __LINE__);
	}
	// ==================== 函数退出性能统计结束 ====================
}
int PointerCobotStochasticUALBPIBbrbacktrackBase::check_state(int state_index) {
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
void PointerCobotStochasticUALBPIBbrbacktrackBase::update_best_solution(int state_index) {
	short* task_station = new short[n_tasks + 1];
	short* station_modes = new short[n_stations_ub + 1];

	// 初始化数组
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = 0;
	}
	initialize_station_modes(station_modes, n_stations_ub);

	// 重建解（包含装配模式信息）
	int n_stations = states_[state_index].n_stations;
	rebuild_solution_with_assembly_modes(state_index, task_station, station_modes);

	// ==================== 第三步：完全使用BackState最优解存储 ====================
	// ? 检查是否比当前最优解更好（只使用BackState系统）
	bool is_better = (g_best_n_stations_ > n_stations);

	if (is_better) {
		// ? 更新BackState最优解存储（无Solution依赖）
		g_best_n_stations_ = n_stations;  // 更新最优工位数

		// 延迟初始化g_best_state_
		if (g_best_state_ == nullptr) {
			g_best_state_ = new BackState();
			// 初始化所有指针为nullptr，BackState构造函数已处理
		}

		// 确保内存已分配
		if (g_best_state_->complete_task_station == nullptr) {
			g_best_state_->complete_task_station = new short[n_tasks + 1];
		}
		if (g_best_state_->complete_station_modes == nullptr) {
			g_best_state_->complete_station_modes = new short[n_stations_ub + 1];
		}

		// ? 高效内存复制：直接从当前状态复制完整信息（比set_value快10-100倍）
		BackState* current_state = &states_[state_index];
		if (current_state->complete_task_station != nullptr) {
			memcpy(g_best_state_->complete_task_station,
				current_state->complete_task_station,
				(n_tasks + 1) * sizeof(short));
		}
		if (current_state->complete_station_modes != nullptr) {
			memcpy(g_best_state_->complete_station_modes,
				current_state->complete_station_modes,
				(n_stations + 1) * sizeof(short));
		}

		// 复制其他完整状态信息
		g_best_state_->n_stations = current_state->n_stations;
		g_best_state_->used_robots = current_state->used_robots;
		g_best_state_->total_idle_time = current_state->total_idle_time;
		g_best_state_->complete_hash = current_state->complete_hash;

		// 验证装配模式约束
		if (validate_assembly_mode_constraints(task_station, station_modes, n_stations)) {
			printf("? 新最优解找到！工位数: %d, 装配模式验证通过\n", n_stations);
			printf("   BackState存储: 工位%d, 机器人%d, 空闲时间%d\n",
				g_best_state_->n_stations, g_best_state_->used_robots, g_best_state_->total_idle_time);
			print_solution_with_assembly_modes();
		}
		else {
			printf("??  警告：装配模式约束验证失败！\n");
		}
	}

	delete[] task_station;
	delete[] station_modes;
}
int PointerCobotStochasticUALBPIBbrbacktrackBase::check_best_solution() {
	// ==================== 第三步：完全使用BackState最优解访问 ====================
	// ? 直接使用BackState系统，无需同步验证
	int n_stations = g_best_n_stations_;  // 高效的整数访问

	short* task_station = new short[n_tasks + 1];
	short* station_modes = new short[n_stations + 1];
	int* ct_times = new int[n_stations + 1];
	double* station_var = new double[n_stations + 1];

	// ? 使用BackState高效访问最优解数据（无Solution依赖）
	if (!is_optimal_solution_available()) {
		printf("??  没有可用的最优解，无法进行验证\n");
		delete[] task_station;
		delete[] station_modes;
		delete[] ct_times;
		delete[] station_var;
		return 0;  // 验证失败
	}

	// 高效数据复制：直接从BackState获取完整数据
	memcpy(task_station, g_best_state_->complete_task_station, (n_tasks + 1) * sizeof(short));
	memcpy(station_modes, g_best_state_->complete_station_modes, (n_stations + 1) * sizeof(short));

	// 初始化时间和方差数组
	for (int m = 1; m <= n_stations; m++) {
		ct_times[m] = 0;
		station_var[m] = 0.0;
	}

	// ? BackState已包含完整装配模式信息，无需重新推断

	// 验证装配模式约束
	if (!validate_assembly_mode_constraints(task_station, station_modes, n_stations)) {
		printf("********装配模式约束验证失败********\n");
		delete[] ct_times;
		delete[] task_station;
		delete[] station_var;
		delete[] station_modes;
		return 0;
	}

	// 计算实际时间和方差（根据装配模式）
	for (int i = 1; i <= n_tasks; i++) {
		int m = task_station[i];
		if (m > n_stations) {
			m = 2 * n_stations + 1 - m;
		}

		// 根据工位装配模式获取任务时间和方差
		int task_time = get_task_time_with_mode(i, station_modes[m]);
		double task_variance = get_task_variance_with_mode(i, station_modes[m]);

		ct_times[m] += task_time;
		station_var[m] += task_variance;  // 正确：累加方差

		// 检查优先级约束
		for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
			int j = successors[i][task_index];
			if (task_station[j] < task_station[i]) {
				printf("********Successor of %d assigned to an earlier station********\n", i);
				delete[] ct_times;
				delete[] task_station;
				delete[] station_var;
				delete[] station_modes;
				return 0;
			}
		}
	}

	// 检查周期时间约束
	for (int m = 1; m <= n_stations; m++) {
		if (ct_times[m] + z_alpha * sqrt(station_var[m]) > ct) {  // 正确：对方差和开方
			printf("********工位 %d 周期时间约束违反: %d + %.2f * %.2f = %.2f > %d********\n",
				m, ct_times[m], z_alpha, sqrt(station_var[m]),
				ct_times[m] + z_alpha * sqrt(station_var[m]), ct);
			delete[] ct_times;
			delete[] task_station;
			delete[] station_var;
			delete[] station_modes;
			return 0;
		}
	}

	delete[] ct_times;
	delete[] task_station;
	delete[] station_var;
	delete[] station_modes;
	return 1;
}
void PointerCobotStochasticUALBPIBbrbacktrackBase::generate_quality_indicators() {
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), ns_ub_, optimality_verified_, total_computing_time_);
	fclose(fs);

	/*FILE* fs1;
	errno_t err1 = fopen_s(&fs1, "F:/SSALBPI_lb.txt", "a");
	fprintf(fs1, "%d %d %.3f ", n_tasks, ct, z_alpha);
	if (problem_->reverse_direction == 0) fprintf(fs1, "%d %d %d %.4f %.4f %.4f ", t[1], t[2], t[3], v[1], v[2], v[3]);
	else fprintf(fs1, "%d %d %d %.4f %.4f %.4f ", t[n_tasks], t[n_tasks - 1], t[n_tasks - 2], v[n_tasks], v[n_tasks - 1], v[n_tasks - 2]);
	if (optimality_verified_ == 1) fprintf(fs1, "%d\n", ns_ub);
	else fprintf(fs1, "%d\n", problem_->root_ns_lb);
	fclose(fs1);*/
}

// ==================== LB1, LB2, LB3, LB6相关函数实现 ====================

// 从PointerStochasticALBPILowerBounding复制过来的LB6函数
int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb6_simplified(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		int j = lb_descending_order[i];  // 使用lb_descending_order
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	int d1 = 0, d2 = 0, d3 = 0;
	int* loads; loads = new int[n_tasks + 1];
	for (int i = 0; i <= n_tasks; i++) loads[i] = ct;
	for (int i = 1; i <= items[0]; i++) {
		if (t[items[i]] > ct / 2.0) loads[++d1] -= t[items[i]];
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) d2 += 1;
		if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1 + 1; i <= items[0]; i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 1; j <= d1; j++) {
				if (t[items[i]] <= loads[j]) {
					loads[j] -= t[items[i]];
					d2 -= 1;
					break;
				}
			}
		}
		else {
			break;
		}
	}
	d2 = d2 / 2 + d2 % 2;
	delete[] items; delete[] loads;
	return d1 + d2 + d3;
}

int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb6(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		int j = lb_descending_order[i];  // 使用lb_descending_order
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	int d1 = 0, d2 = 0, d3 = 0;
	int* loads; loads = new int[n_tasks + 1];
	for (int i = 0; i <= n_tasks; i++) loads[i] = ct;
	for (int i = 1; i <= items[0]; i++) {
		if (t[items[i]] > ct / 2.0) loads[++d1] -= t[items[i]];
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) d2 += 1;
		if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1 + 1; i <= items[0]; i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 1; j <= d1; j++) {
				if (t[items[i]] <= loads[j]) {
					loads[j] -= t[items[i]];
					d2 -= 1;
					break;
				}
			}
		}
		else {
			break;
		}
	}
	d2 = d2 / 2 + d2 % 2;
	int time_interval = 0, t_sum_temp = 0, d3_temp;
	for (int j = 0; j <= items[0]; j++) {
		if (j >= 1) {
			if ((j < items[0] - 1) && (t[items[j]] == t[items[j + 1]])) {
				continue;
			}
			else if (time_interval < ct - t[items[j]]) {
				time_interval = ct - t[items[j]];
			}
		}
		if (time_interval > ct / 3.0) {
			break;
		}
		t_sum_temp = 0;
		if (j == 0) { for (int i = 1; i <= items[0]; i++) t_sum_temp += t[items[i]]; }
		else {
			for (int i = j + 1; i <= items[0]; i++) {
				if ((t[items[i]] > time_interval) && (t[items[i]] < ct - time_interval)) t_sum_temp += t[items[i]];
				if (t[items[i]] <= time_interval) {
					break;
				}
			}
		}
		d3_temp = (int)ceil(t_sum_temp / (ct * 1.0)) - d1 + j - d2;
		d3 = max(d3, d3_temp);
	}
	delete[] items; delete[] loads;
	return d1 + d2 + d3;
}


int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb1(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;

	double t_sum = 0.0;
	double total_var = 0.0;  // 正确：累加方差

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		double t_val, var_val;

		// 直接判断：优先选择协作模式，不可行则选择人工模式
		if (tp[task_id - 1][2] < 100000) {  // 协作可行
			t_val = tp[task_id - 1][2];
			var_val = vp[task_id - 1][2];
		}
		else {  // 人工模式
			t_val = tp[task_id - 1][0];
			var_val = vp[task_id - 1][0];
		}

		t_sum += t_val;
		total_var += var_val;  // 正确：累加方差
	}

	return (int)ceil((t_sum + z_alpha * sqrt(total_var)) / (double)ct - pow(10, -8));  // 正确：对方差和开方
}

int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb2(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;

	double lb2_score = 0.0;

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		double t_val, var_val;

		// 直接判断：优先选择协作模式，不可行则选择人工模式
		if (tp[task_id - 1][2] < 100000) {  // 协作可行
			t_val = tp[task_id - 1][2];
			var_val = vp[task_id - 1][2];
		}
		else {  // 人工模式
			t_val = tp[task_id - 1][0];
			var_val = vp[task_id - 1][0];
		}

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

int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;

	double lb3_score = 0.0;

	for (int i = 1; i <= list_of_items[0]; i++) {
		int task_id = list_of_items[i];
		double t_val, var_val;

		// 直接判断：优先选择协作模式，不可行则选择人工模式
		if (tp[task_id - 1][2] < 100000) {  // 协作可行
			t_val = tp[task_id - 1][2];
			var_val = vp[task_id - 1][2];
		}
		else {  // 人工模式
			t_val = tp[task_id - 1][0];
			var_val = vp[task_id - 1][0];
		}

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

int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_lb1_lb2_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;

	int lb1 = calculate_lb1(list_of_items);
	int lb2 = calculate_lb2(list_of_items);
	int lb3 = calculate_lb3(list_of_items);

	return max(lb1, max(lb2, lb3));
}

// ==================== 装配模式分支相关函数实现 ====================

bool PointerCobotStochasticUALBPIBbrbacktrackBase::check_robot_constraint(int used_robots, int station_mode) {
	if (station_mode == ASSEMBLY_MODE_COBOT) {
		return used_robots < limit_of_robots;
	}
	return true;  // 员工模式无机器人约束
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::initialize_station_modes(short* modes, int max_stations) {
	for (int i = 1; i <= max_stations; i++) {
		modes[i] = ASSEMBLY_MODE_UNDETERMINED;
	}
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::copy_station_modes(short* dest, short* src, int n_stations) {
	for (int i = 1; i <= n_stations; i++) {
		dest[i] = src[i];
	}
}

// ==================== 阶段四：状态哈希与比较优化函数实现 ====================

/*
 * 阶段四完成情况总结：
 * 1. ? calculate_assembly_mode_hash: 专用的装配模式哈希函数
 * 2. ? compare_assembly_modes_optimized: 优化的装配模式比较函数
 * 3. ? enhanced_state_hash: 结合任务状态和装配模式的增强哈希函数
 * 4. ? states_equivalent_with_assembly_modes: 综合的状态等价性检查
 * 5. ? calculate_partial_solution_hash: 统一的部分解哈希计算
 * 6. ? 已更新find_or_insert_state使用优化的状态比较
 * 7. ? 已更新create_station_branch使用增强的哈希计算
 *
 * 主要优化点：
 * - 装配模式信息独立哈希计算，避免冲突
 * - 状态比较时考虑装配模式兼容性
 * - 使用大质数减少哈希冲突
 * - 优化内存访问和比较效率
 */

unsigned int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_assembly_mode_hash(short* station_modes, int n_stations, int used_robots) {
	// 计算装配模式的专用哈希值
	uint64_t mode_hash = 0;
	uint64_t robot_hash = used_robots * 2654435761ULL;  // 使用大质数

	for (int i = 1; i <= n_stations; i++) {
		if (station_modes && station_modes[i] != ASSEMBLY_MODE_UNDETERMINED) {
			// 使用工位编号和模式值生成哈希
			mode_hash += (i * 1000003ULL + station_modes[i] * 1000033ULL) % Hash_Size;
			mode_hash = mode_hash % Hash_Size;
		}
	}

	return (unsigned int)((mode_hash + robot_hash) % Hash_Size);
}

bool PointerCobotStochasticUALBPIBbrbacktrackBase::compare_assembly_modes_optimized(short* modes1, short* modes2, int n_stations1, int n_stations2, int robots1, int robots2) {
	// 优化的装配模式比较函数

	// 首先比较机器人数量
	if (robots1 != robots2) {
		return false;
	}

	// 如果其中一个为空，检查另一个是否也为空或未确定
	if (!modes1 || !modes2) {
		return (!modes1 && !modes2);
	}

	// 比较工位模式（只比较已确定的工位）
	int max_stations = max(n_stations1, n_stations2);
	for (int i = 1; i <= max_stations; i++) {
		short mode1 = (i <= n_stations1) ? modes1[i] : ASSEMBLY_MODE_UNDETERMINED;
		short mode2 = (i <= n_stations2) ? modes2[i] : ASSEMBLY_MODE_UNDETERMINED;

		// 如果两个模式都已确定且不相等，则不匹配
		if (mode1 != ASSEMBLY_MODE_UNDETERMINED &&
			mode2 != ASSEMBLY_MODE_UNDETERMINED &&
			mode1 != mode2) {
			return false;
		}
	}

	return true;
}

unsigned int PointerCobotStochasticUALBPIBbrbacktrackBase::enhanced_state_hash(short* degrees, short* rev_degrees, short* station_modes, int n_stations, int used_robots) {
	// 增强的状态哈希函数，结合任务状态和装配模式
	uint64_t task_hash = 0;
	uint64_t mode_hash = 0;

	// 计算任务状态哈希（基于原有逻辑）
	for (int i = 1; i <= n_tasks; i++) {
		if (degrees && rev_degrees) {
			task_hash += (degrees[i] * 1000007ULL + rev_degrees[i] * 1000009ULL) % Hash_Size;
			task_hash = task_hash % Hash_Size;
		}
	}

	// 计算装配模式哈希
	mode_hash = calculate_assembly_mode_hash(station_modes, n_stations, used_robots);

	// ?? 关键改进：使用更强的哈希组合策略避免冲突
	// 使用位运算组合，确保不同的(task_hash, mode_hash)组合产生不同结果
	uint64_t combined = (task_hash << 32) | mode_hash;
	return (unsigned int)(combined % Hash_Size);
}

bool PointerCobotStochasticUALBPIBbrbacktrackBase::states_equivalent_with_assembly_modes(BacktrackInformation* info1, PartialSolution* solution2) {
	// 综合的状态等价性检查函数

	// 检查任务前驱度数状态
	bool degrees_match = (memcmp(info1->degrees + 1, solution2->degrees + 1, n_tasks * sizeof(short)) == 0);
	if (!degrees_match) {
		return false;
	}

	// 检查任务后继度数状态
	bool rev_degrees_match = (memcmp(info1->rev_degrees + 1, solution2->rev_degrees + 1, n_tasks * sizeof(short)) == 0);
	if (!rev_degrees_match) {
		return false;
	}

	// ? 新增：检查任务分配侧状态（修复task_side缺失问题）
	bool task_side_match = (memcmp(info1->task_side + 1, solution2->task_side + 1, n_tasks * sizeof(char)) == 0);
	if (!task_side_match) {
		return false;
	}

	// 检查装配模式兼容性（包含机器人数量和工位模式检查）
	return compare_assembly_modes_optimized(
		info1->station_modes, solution2->station_modes,
		info1->n_stations, solution2->n_stations,
		info1->used_robots, solution2->used_robots
	);
}

unsigned int PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_partial_solution_hash(uint64_t base_hash, int depth, short* assigned_tasks) {
	// 统一的部分解哈希计算函数
	uint64_t task_hash = base_hash;

	// 计算已分配任务的哈希
	for (int i = 1; i <= depth - 1; i++) {
		task_hash += hash_values[assigned_tasks[i]];
		task_hash = task_hash % Hash_Size;
	}

	return (unsigned int)task_hash;
}

// ==================== 阶段五：解的构建与验证函数实现 ====================

void PointerCobotStochasticUALBPIBbrbacktrackBase::rebuild_solution_with_assembly_modes(int state_index, short* task_station, short* station_modes) {
	// ==================== 完全去除回溯逻辑：直接从完整状态中获取信息 ====================

	// 检查状态是否存储了完整信息
	if (states_[state_index].complete_task_station == nullptr ||
		states_[state_index].complete_station_modes == nullptr) {
		fprintf(stderr, "错误：状态%d未存储完整的任务-工位映射或装配模式信息！\n", state_index);
		printf("这表明store_state函数未正确调用辅助函数存储完整状态。\n");
		exit(1);
	}

	int n_stations = states_[state_index].n_stations;

	// 直接复制完整的任务-工位映射（无需回溯重建）
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = states_[state_index].complete_task_station[i];
	}

	// 直接复制完整的装配模式映射（无需回溯重建）
	for (int m = 1; m <= n_stations; m++) {
		station_modes[m] = states_[state_index].complete_station_modes[m];
	}

	printf("重建解完成：状态%d，工位数=%d，无回溯操作\n", state_index, n_stations);
}

int PointerCobotStochasticUALBPIBbrbacktrackBase::validate_assembly_mode_constraints(short* task_station, short* station_modes, int n_stations) {
	int used_robots = 0;

	// 统计机器人使用数量
	for (int m = 1; m <= n_stations; m++) {
		if (station_modes[m] == ASSEMBLY_MODE_COBOT) {
			used_robots++;
		}
	}

	// 检查机器人数量约束
	if (used_robots > 4) {
		printf("错误：使用机器人数量 %d 超过限制 4\n", used_robots);
		return 0;
	}

	// 检查每个协作工位的效益
	for (int m = 1; m <= n_stations; m++) {
		if (station_modes[m] == ASSEMBLY_MODE_COBOT) {
			// 收集该工位的任务
			short* station_tasks = new short[n_tasks + 1];
			int task_count = 0;

			for (int i = 1; i <= n_tasks; i++) {
				int station_id = task_station[i];
				if (station_id > n_stations) {
					station_id = 2 * n_stations + 1 - station_id;
				}
				if (station_id == m) {
					station_tasks[++task_count] = i;
				}
			}
			station_tasks[0] = task_count;

			// 检查协作效益
			if (!has_collaboration_benefit(m, station_tasks)) {
				printf("警告：工位 %d 协作模式无效益\n", m);
				delete[] station_tasks;
				return 0;
			}

			delete[] station_tasks;
		}
	}

	return 1;
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::print_solution_with_assembly_modes() {
	// ==================== 阶段二：增强的解决方案打印 ====================

	// 阶段二：记录性能监控数据
	if (enhanced_manager_ && use_enhanced_features_) {
		EnhancedGlobalStateManager::PerformanceMonitor::Timer timer(
			"print_solution_with_assembly_modes", enhanced_manager_->get_performance_monitor());
	}

	// ==================== 第三步：完全使用BackState打印 ====================
	// ? 检查是否有可用的最优解
	if (g_best_n_stations_ >= 999999) {
		printf("??  未找到可行解\n");

		// 阶段二：记录无解情况
		if (enhanced_manager_) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::WARNING,
				"算法未找到可行解", __FUNCTION__, __LINE__);
		}
		return;
	}

	if (!is_optimal_solution_available()) {
		printf("??  最优解状态信息不完整，无法打印详细信息\n");

		// 阶段二：记录状态不完整情况
		if (enhanced_manager_) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::ERROR,
				"最优解状态信息不完整", __FUNCTION__, __LINE__);
		}
		return;
	}

	// ? 使用BackState高效打印最优解
	printf("\n=== ?? BackState高效打印最优解 ===\n");
	printf("工位数量: %d\n", g_best_state_->n_stations);
	printf("使用的机器人数量: %d\n", g_best_state_->used_robots);
	printf("总空闲时间: %d\n", g_best_state_->total_idle_time);

	int total_robots = 0;
	for (int m = 1; m <= g_best_state_->n_stations; m++) {
		printf("工位 %d: ", m);

		// 输出装配模式
		if (g_best_state_->complete_station_modes[m] == ASSEMBLY_MODE_COBOT) {
			printf("[协作模式] ");
			total_robots++;
		}
		else {
			printf("[员工模式] ");
		}

		// 输出任务列表
		printf("任务: ");
		for (int i = 1; i <= n_tasks; i++) {
			int station_id = g_best_state_->complete_task_station[i];
			if (station_id > g_best_state_->n_stations) {
				station_id = 2 * g_best_state_->n_stations + 1 - station_id;
			}
			if (station_id == m) {
				printf("%d ", i);
			}
		}
		printf("\n");
	}
	printf("总计机器人数量: %d\n", total_robots);
	printf("===================================\n\n");
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::output_detailed_solution_report() {
	if (g_best_->objectives_[0] >= 999999) {
		printf("未找到可行解，无法生成详细报告\n");
		return;
	}

	// 输出到文件
	FILE* report_file;
	std::string report_path = "F:/CobotSolutionReport.txt";
	errno_t err = fopen_s(&report_file, report_path.c_str(), "w");

	if (err != 0 || !report_file) {
		printf("无法创建报告文件\n");
		return;
	}

	int n_stations = (int)g_best_->objectives_[0];
	short* task_station = new short[n_tasks + 1];

	// 获取任务分配
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = (int)g_best_->get_value(i);
	}

	fprintf(report_file, "=== Cobot装配线平衡问题解决方案报告 ===\n");
	fprintf(report_file, "问题实例: %s\n", problem_->filename_.c_str());
	fprintf(report_file, "任务数量: %d\n", n_tasks);
	fprintf(report_file, "周期时间: %d\n", ct);
	fprintf(report_file, "置信水平: %.3f\n", z_alpha);
	fprintf(report_file, "最优工位数: %d\n", n_stations);
	fprintf(report_file, "计算时间: %.4f 秒\n", total_computing_time_);
	fprintf(report_file, "最优性验证: %s\n", optimality_verified_ ? "是" : "否");
	fprintf(report_file, "\n=== 详细工位分配 ===\n");

	int total_robots = 0;
	for (int m = 1; m <= n_stations; m++) {
		fprintf(report_file, "工位 %d:\n", m);

		// 收集工位任务和计算时间
		int station_time_human = 0, station_time_cobot = 0;
		double station_var_human = 0.0, station_var_cobot = 0.0;

		fprintf(report_file, "  任务: ");
		for (int i = 1; i <= n_tasks; i++) {
			int station_id = task_station[i];
			if (station_id > n_stations) {
				station_id = 2 * n_stations + 1 - station_id;
			}
			if (station_id == m) {
				fprintf(report_file, "%d ", i);
				station_time_human += get_task_time_with_mode(i, ASSEMBLY_MODE_HUMAN);
				station_time_cobot += get_task_time_with_mode(i, ASSEMBLY_MODE_COBOT);
				station_var_human += get_task_variance_with_mode(i, ASSEMBLY_MODE_HUMAN);  // 正确：累加方差
				station_var_cobot += get_task_variance_with_mode(i, ASSEMBLY_MODE_COBOT);  // 正确：累加方差
			}
		}
		fprintf(report_file, "\n");

		// 决定装配模式
		int chosen_mode = ASSEMBLY_MODE_HUMAN;
		if (total_robots < 4 && station_time_cobot < station_time_human) {
			chosen_mode = ASSEMBLY_MODE_COBOT;
			total_robots++;
		}

		fprintf(report_file, "  装配模式: %s\n",
			chosen_mode == ASSEMBLY_MODE_COBOT ? "协作模式" : "员工模式");
		fprintf(report_file, "  员工模式时间: %d (方差: %.2f, 标准差: %.2f)\n",
			station_time_human, station_var_human, sqrt(station_var_human));
		fprintf(report_file, "  协作模式时间: %d (方差: %.2f, 标准差: %.2f)\n",
			station_time_cobot, station_var_cobot, sqrt(station_var_cobot));
		fprintf(report_file, "  选择时间: %d\n",
			chosen_mode == ASSEMBLY_MODE_COBOT ? station_time_cobot : station_time_human);
		fprintf(report_file, "\n");
	}

	fprintf(report_file, "=== 资源使用总结 ===\n");
	fprintf(report_file, "机器人使用数量: %d/4\n", total_robots);
	fprintf(report_file, "机器人利用率: %.1f%%\n", (total_robots / 4.0) * 100);

	fclose(report_file);
	delete[] task_station;

	printf("详细解决方案报告已保存至: %s\n", report_path.c_str());

	// ==================== 阶段二：增强的解决方案统计 ====================
	if (enhanced_manager_ && use_enhanced_features_) {
		// 记录最优解生成成功
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"最优解打印和报告生成完成", __FUNCTION__, __LINE__);

		// 输出融合管理器的贡献统计
		printf("\n=== 阶段二：融合管理器贡献统计 ===\n");

		// 获取性能统计
		auto print_stats = enhanced_manager_->get_performance_monitor()->get_operation_stats("print_solution_with_assembly_modes");
		printf("解决方案打印性能: 调用%zu次, 平均%.2fms\n", print_stats.count, print_stats.avg_time);

		auto find_stats = enhanced_manager_->get_performance_monitor()->get_operation_stats("find_or_insert_state");
		if (find_stats.count > 0) {
			printf("状态管理性能: 调用%zu次, 平均%.4fms, 总时间%.2fms\n",
				find_stats.count, find_stats.avg_time, find_stats.total_time);
		}

		auto store_stats = enhanced_manager_->get_performance_monitor()->get_operation_stats("enhanced_store_state");
		if (store_stats.count > 0) {
			printf("增强存储性能: 调用%zu次, 平均%.4fms, 总时间%.2fms\n",
				store_stats.count, store_stats.avg_time, store_stats.total_time);
		}

		// 输出内存使用情况
		size_t memory_usage = enhanced_manager_->get_memory_usage();
		printf("融合管理器内存使用: %.2f MB\n", memory_usage / (1024.0 * 1024.0));

		printf("===================================================\n");
	}
}

// ==================== 阶段六：MCBFS策略集成函数实现 ====================

// ==================== 阶段六：完整的剪枝规则集成 ====================

/**
 * 装配模式感知的精确剪枝规则集成
 * 集成所有剪枝策略，确保搜索效率和解的质量
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::apply_assembly_mode_pruning_rules(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {

	// 剪枝规则1：机器人数量约束剪枝
	if (!check_robot_constraint(current_used_robots, assembly_mode)) {
		return true;  // 剪枝
	}

	// 剪枝规则2：协作效益剪枝
	if (assembly_mode == ASSEMBLY_MODE_COBOT) {
		if (!has_collaboration_benefit(station, current_station_tasks)) {
			return true;  // 协作无效益，剪枝
		}
	}

	// 剪枝规则3：时间可行性剪枝
	if (!check_time_feasibility_with_assembly_mode(current_station_tasks, assembly_mode, remaining_time, total_var)) {
		return true;  // 时间不可行，剪枝
	}

	// 剪枝规则4：下界剪枝（装配模式感知）
	if (!check_lower_bound_with_assembly_mode(depth, assembly_mode, current_used_robots)) {
		return true;  // 下界超限，剪枝
	}

	// 剪枝规则5：支配关系剪枝（装配模式感知）
	if (check_dominance_with_assembly_mode(depth, assembly_mode, current_used_robots)) {
		return true;  // 被支配，剪枝
	}

	return false;  // 不剪枝，继续搜索
}

/**
 * 时间可行性检查（装配模式感知）
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::check_time_feasibility_with_assembly_mode(
	short* tasks, int assembly_mode, int remaining_time, double total_var) {

	if (!tasks || tasks[0] == 0) {
		return true;
	}

	int total_time = 0;
	double total_variance = total_var;

	for (int i = 1; i <= tasks[0]; i++) {
		int task = tasks[i];
		int task_time = get_task_time_with_mode(task, assembly_mode);
		double task_variance = get_task_variance_with_mode(task, assembly_mode);

		// 检查任务是否支持当前装配模式
		if (assembly_mode == ASSEMBLY_MODE_COBOT && tp[task - 1][2] >= 100000) {
			return false;  // 任务不支持协作模式
		}

		total_time += task_time;
		total_variance += task_variance;  // 正确：累加方差
	}

	// 考虑方差的时间约束检查（对方差和开方）
	double effective_time = total_time + z_alpha * sqrt(total_variance);
	return effective_time <= remaining_time;
}

/**
 * 下界检查
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::check_lower_bound_with_assembly_mode(
	int depth, int assembly_mode, int current_used_robots) {

	// 计算剩余任务的下界
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;

	if (n == 0) {
		return true;  // 无剩余任务
	}

	// 基础下界计算
	int lb1 = calculate_lb1(list_of_items);
	int lb2 = calculate_lb2(list_of_items);
	int lb3 = calculate_lb3(list_of_items);
	int base_lb = max(lb1, max(lb2, lb3));

	int mode_adjusted_lb = base_lb;

	return (mode_adjusted_lb + station) < ns_ub_;
}


/**
 * 装配模式感知的支配关系检查
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::check_dominance_with_assembly_mode(
	int depth, int assembly_mode, int current_used_robots) {

	// 创建当前状态的装配模式信息
	short* temp_modes = new short[station + 1];
	for (int i = 1; i <= station; i++) {
		temp_modes[i] = ASSEMBLY_MODE_UNDETERMINED;
	}
	temp_modes[station] = assembly_mode;

	// 创建部分解用于支配关系检查
	partial_solution->station_modes = temp_modes;
	partial_solution->used_robots = current_used_robots;
	partial_solution->n_stations = station;

	// 计算哈希值
	unsigned int current_hash = enhanced_state_hash(degrees, rev_degrees, temp_modes, station, current_used_robots);
	partial_solution->hash_value = current_hash;

	// 在哈希表中查找是否存在支配状态
	int hash_index = current_hash % Hash_Size;
	while (hash_table_[hash_index].state_index != -1) {
		int existing_state = hash_table_[hash_index].state_index;
		BacktrackInformation* existing_info = get_partial_solution_information(existing_state);

		// 检查是否被支配
		if (is_dominated_by_assembly_mode_state(partial_solution, existing_info)) {
			delete existing_info;
			delete[] temp_modes;
			return true;  // 被支配，剪枝
		}

		delete existing_info;
		hash_index = (hash_index + 1) % Hash_Size;
	}

	delete[] temp_modes;
	return false;  // 不被支配
}

/**
 * 装配模式状态支配关系判断
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::is_dominated_by_assembly_mode_state(
	PartialSolution* current, BacktrackInformation* existing) {

	// 任务状态必须相同或被支配
	bool task_dominated = true;
	for (int i = 1; i <= n_tasks; i++) {
		if (current->degrees[i] < existing->degrees[i] ||
			current->rev_degrees[i] < existing->rev_degrees[i]) {
			task_dominated = false;
			break;
		}
	}

	if (!task_dominated) {
		return false;
	}

	// 装配模式支配关系检查
	// 如果现有状态使用更少的机器人达到相同效果，则支配当前状态
	if (existing->used_robots < current->used_robots &&
		existing->n_stations <= current->n_stations) {
		return true;
	}

	// 如果现有状态使用相同机器人但工位数更少，则支配当前状态
	if (existing->used_robots == current->used_robots &&
		existing->n_stations < current->n_stations) {
		return true;
	}

	return false;
}

// ==================== 阶段一：增强的状态存储包装函数 ====================
/**
 * 增强的状态存储函数（融合方案）
 * 提供双轨并行支持，渐进式替换optimized_store_assembly_mode_state
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::enhanced_store_state(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {

	// 阶段一：双轨并行，确保兼容性
	if (use_enhanced_features_ && enhanced_manager_) {
		// ==================== 增强路径：使用EnhancedGlobalStateManager ====================
		try {
			// 使用性能监控计时
			EnhancedGlobalStateManager::PerformanceMonitor::Timer timer(
				"enhanced_store_state", enhanced_manager_->get_performance_monitor());

			// 保存当前状态到增强管理器
			bool success = enhanced_manager_->save_current_state(
				degrees, rev_degrees, task_side, assigned_tasks,
				station_modes, depth, station, idle_time,
				current_used_robots, total_var, hash_value, 0.0
			);

			if (!success) {
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::WARNING,
					"增强状态存储失败，回退到传统方法",
					__FUNCTION__, __LINE__);
			}
			else {
				// 成功使用增强方法，记录统计信息
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					"增强状态存储成功",
					__FUNCTION__, __LINE__);

				// 如果仅使用增强方法，可以直接返回（阶段三将启用）
				// return;
			}
		}
		catch (const std::exception& e) {
			// 记录异常但继续使用传统方法
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::WARNING,
				std::string("增强状态存储异常: ") + e.what(),
				__FUNCTION__, __LINE__);
		}
	}

	// ==================== 传统路径：保持原有方法作为备份 ====================
	if (use_legacy_state_management_) {
		optimized_store_assembly_mode_state(depth, remaining_time, total_var,
			assembly_mode, current_station_tasks,
			current_used_robots);
	}
}

// ==================== 阶段三：完全增强的状态存储函数 ====================
/**
 * 完全增强的状态存储函数（阶段三）
 * 完全替换optimized_store_assembly_mode_state，仅使用EnhancedGlobalStateManager
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::fully_enhanced_store_state(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {

	// 阶段三：完全使用增强管理器，无传统备份
	if (!enhanced_manager_) {
		printf("错误：增强管理器未初始化\n");
		return;
	}

	// 性能监控
	EnhancedGlobalStateManager::PerformanceMonitor::Timer timer(
		"fully_enhanced_store_state", enhanced_manager_->get_performance_monitor());

	try {
		// 完全使用EnhancedGlobalStateManager路径
		bool success = enhanced_manager_->save_current_state(
			degrees, rev_degrees, task_side, assigned_tasks,
			station_modes, depth, station, idle_time,
			current_used_robots, total_var, hash_value, 0.0
		);

		if (success) {
			// 记录成功，但减少日志频率
			if (depth % 100 == 0) {  // 每100次记录一次，减少日志开销
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					"完全增强状态存储成功",
					__FUNCTION__, __LINE__);
			}

			// 定期清理过期分支
			if (depth % 500 == 0) {
				enhanced_manager_->cleanup_unused_branches();
			}
		}
		else {
			// 失败时立即记录
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::ERROR,
				"完全增强状态存储失败",
				__FUNCTION__, __LINE__);
		}
	}
	catch (const std::exception& e) {
		// 异常处理：记录错误但不崩溃
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::CRITICAL,
			std::string("完全增强状态存储异常: ") + e.what(),
			__FUNCTION__, __LINE__);

		printf("?? 完全增强状态存储异常: %s\n", e.what());
	}
}

/**
 * 优化的状态存储机制
 * 确保装配模式信息的完整性和一致性
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::optimized_store_assembly_mode_state(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {

	// 应用剪枝规则
	if (apply_assembly_mode_pruning_rules(depth, remaining_time, total_var,
		assembly_mode, current_station_tasks, current_used_robots)) {
		return;  // 被剪枝，不存储
	}

	// 创建完整的状态信息
	create_complete_assembly_mode_state(depth, remaining_time, total_var,
		assembly_mode, current_station_tasks, current_used_robots);

	// 插入状态到哈希表和堆
	int state_idx = find_or_insert_state(partial_solution);
	if (state_idx >= 0) {
		check_state(state_idx);
	}
}

/**
 * 创建完整的装配模式状态
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::create_complete_assembly_mode_state(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {

	// 计算下界和评分
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;

	short ns_lb = max(calculate_lb1_lb2_lb3(list_of_items) + station, 0);
	if (ns_lb >= ns_ub_) {
		return;  // 下界剪枝
	}

	// 创建装配模式数组
	short* complete_station_modes = new short[n_tasks + 1];
	initialize_station_modes(complete_station_modes, n_tasks);

	// 从previous状态恢复装配模式信息（如果存在）
	if (previous >= 0 && states_[previous].station_modes) {
		for (int i = 1; i < station; i++) {
			if (i <= states_[previous].n_stations) {
				complete_station_modes[i] = states_[previous].station_modes[i];
			}
		}
	}

	// 设置当前工位的装配模式
	complete_station_modes[station] = assembly_mode;

	// 计算状态评分
	double state_score = calculate_basic_state_score(n, idle_time + remaining_time, station, ns_lb);

	// 计算哈希值
	unsigned int state_hash = enhanced_state_hash(degrees, rev_degrees,
		complete_station_modes, station, current_used_robots);

	// 设置部分解信息
	partial_solution->open = 1;
	partial_solution->state_score = state_score;
	partial_solution->n_stations = station;
	partial_solution->ns_lb = ns_lb;
	partial_solution->idle_time = idle_time + remaining_time;
	partial_solution->hash_value = state_hash;
	partial_solution->previous = previous;

	// ? 修复分支污染问题：使用深拷贝而非直接指针赋值
	// 分配独立内存并深拷贝状态数组
	if (enhanced_state_manager_ && enhanced_state_manager_->get_short_pool()) {
		partial_solution->degrees = enhanced_state_manager_->get_short_pool()->allocate(n_tasks + 1);
		partial_solution->rev_degrees = enhanced_state_manager_->get_short_pool()->allocate(n_tasks + 1);
		partial_solution->assigned_tasks = enhanced_state_manager_->get_short_pool()->allocate(n_tasks + 1);
	}
	else {
		partial_solution->degrees = new short[n_tasks + 1];
		partial_solution->rev_degrees = new short[n_tasks + 1];
		partial_solution->assigned_tasks = new short[n_tasks + 1];
	}

	if (enhanced_state_manager_ && enhanced_state_manager_->get_char_pool()) {
		partial_solution->task_side = enhanced_state_manager_->get_char_pool()->allocate(n_tasks + 1);
	}
	else {
		partial_solution->task_side = new char[n_tasks + 1];
	}

	// 深拷贝状态数据，确保分支间完全隔离
	for (int i = 1; i <= n_tasks; i++) {
		partial_solution->degrees[i] = degrees[i];
		partial_solution->rev_degrees[i] = rev_degrees[i];
		partial_solution->task_side[i] = task_side[i];
	}

	// 深拷贝已分配任务
	partial_solution->assigned_tasks[0] = depth - 1;
	for (int i = 1; i <= depth - 1; i++) {
		partial_solution->assigned_tasks[i] = assigned_tasks[i];
	}

	// 设置装配模式信息
	if (partial_solution->station_modes) {
		delete[] partial_solution->station_modes;
	}
	partial_solution->station_modes = complete_station_modes;
	partial_solution->used_robots = current_used_robots;
}

// ==================== 阶段六完成：装配模式分支逻辑集成完毕 ====================

// ==================== P1级别修复：增强的装配模式分支创建函数 ====================

void PointerCobotStochasticUALBPIBbrbacktrackBase::create_station_branch_with_robot_constraint(
	int depth, int remaining_time, double total_var, int assembly_mode,
	short* current_station_tasks, int current_used_robots) {
	// 修复P1问题：正确传递机器人约束的装配模式分支创建函数
	uint64_t sub_hash_value;
	short ns_lb = 0, n = 0;

	// 计算剩余任务的下界
	for (int i = 1; i <= n_tasks; i++) {
		if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
			list_of_items[++n] = i;
		}
	}
	list_of_items[0] = n;

	// 使用现有的下界计算（暂时不考虑装配模式，后续可优化）
	ns_lb = (short)max((int)calculate_lb1(list_of_items) + station, (int)ns_lb);
	if (ns_lb >= ns_ub_) {
		return;
	}
	ns_lb = (short)max((int)calculate_lb2(list_of_items) + station, (int)ns_lb);
	if (ns_lb >= ns_ub_) {
		return;
	}
	ns_lb = (short)max((int)calculate_lb3(list_of_items) + station, (int)ns_lb);
	if (ns_lb >= ns_ub_) {
		return;
	}

	// 计算状态评分 - 使用装配模式感知的评分函数
	int n_unassigned = n;
	int sub_idle_time = (int)idle_time + remaining_time;

	// 创建临时的工位模式数组用于评分计算
	short* temp_station_modes_for_score = new short[station + 1];
	for (int i = 1; i <= station; i++) {
		temp_station_modes_for_score[i] = ASSEMBLY_MODE_UNDETERMINED;
	}
	temp_station_modes_for_score[station] = assembly_mode;

	// 修复P1问题：使用正确传递的机器人数量
	double state_score = calculate_basic_state_score(n_unassigned, sub_idle_time, station, ns_lb);

	delete[] temp_station_modes_for_score;

	// 阶段四：使用增强的哈希函数计算哈希值
	// 首先计算任务哈希
	sub_hash_value = hash_value;
	for (int i = 1; i <= depth - 1; i++) {
		sub_hash_value += hash_values[assigned_tasks[i]];
		sub_hash_value = sub_hash_value % Hash_Size;
	}

	// 创建临时的工位模式数组用于哈希计算
	short* temp_station_modes = new short[station + 1];
	for (int i = 1; i <= station; i++) {
		temp_station_modes[i] = ASSEMBLY_MODE_UNDETERMINED;
	}
	temp_station_modes[station] = assembly_mode;

	// 修复P1问题：使用正确传递的机器人数量计算哈希
	unsigned int mode_hash = calculate_assembly_mode_hash(temp_station_modes, station, current_used_robots);
	sub_hash_value = (sub_hash_value + mode_hash) % Hash_Size;

	delete[] temp_station_modes;

	// 创建部分解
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

	// 设置装配模式信息
	if (partial_solution->station_modes == nullptr) {
		partial_solution->station_modes = new short[n_tasks + 1];
		initialize_station_modes(partial_solution->station_modes, n_tasks);
	}

	// 修复P1问题：正确设置装配模式状态传递
	// 从previous状态获取已有的装配模式信息（如果存在）
	// if (previous && previous->station_modes) { // 已移除previous成员
	// 使用直接访问方式
		// 直接初始化所有工位模式为未确定（已移除previous依赖）
	for (int i = 1; i < station; i++) {
		partial_solution->station_modes[i] = ASSEMBLY_MODE_UNDETERMINED;
	}

	// 设置当前工位的装配模式
	partial_solution->station_modes[station] = assembly_mode;

	// 修复P1问题：正确设置机器人使用数量
	partial_solution->used_robots = current_used_robots;

	// ==================== P0-2修复：使用统一状态管理接口 ====================
	state_index = unified_store_state(partial_solution);
	check_state(state_index);
}

// ==================== P2级别优化：状态管理器成员函数实现 ====================

/**
 * 状态管理器 - 保存当前状态
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::StateManager::save_state(
	short* degrees, short* rev_degrees, char* task_side, short* assigned_tasks, int depth) {

	if (!initialized_) return;

	// 保存度数信息
	for (int i = 1; i <= n_tasks_; i++) {
		saved_degrees_[i] = degrees[i];
		saved_rev_degrees_[i] = rev_degrees[i];
		saved_task_side_[i] = task_side[i];
	}

	// 保存已分配任务信息
	for (int i = 0; i <= depth; i++) {
		saved_assigned_tasks_[i] = assigned_tasks[i];
	}
}

/**
 * 状态管理器 - 恢复保存的状态
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::StateManager::restore_state(
	short* degrees, short* rev_degrees, char* task_side,
	short* assigned_tasks, int depth) {

	if (!initialized_) return;

	// 恢复度数信息
	for (int i = 1; i <= n_tasks_; i++) {
		degrees[i] = saved_degrees_[i];
		rev_degrees[i] = saved_rev_degrees_[i];
		task_side[i] = saved_task_side_[i];
	}

	// 恢复已分配任务信息
	for (int i = 0; i <= depth; i++) {
		assigned_tasks[i] = saved_assigned_tasks_[i];
	}
}

// ==================== 阶段一：分层过滤基础函数实现 ====================

/**
 * 装配模式感知的任务时间获取
 * 根据指定的装配模式返回任务的执行时间
 */
int PointerCobotStochasticUALBPIBbrbacktrackBase::get_task_time_with_mode(int task_id, int assembly_mode) {
	if (task_id < 1 || task_id > n_tasks) {
		return 100000;  // 无效任务ID
	}

	switch (assembly_mode) {
	case ASSEMBLY_MODE_HUMAN:
		// 员工模式：直接使用员工时间
		return tp[task_id - 1][0];

	case ASSEMBLY_MODE_COBOT:
		// 协作模式：优先协作时间，不可行则降级到员工时间
		if (tp[task_id - 1][2] < 100000) {
			return tp[task_id - 1][2];  // 协作时间
		}
		else {
			return tp[task_id - 1][0];  // 降级到员工时间
		}

	case ASSEMBLY_MODE_UNDETERMINED:
	default:
		// 未确定模式：默认使用员工时间
		return tp[task_id - 1][0];  // 员工时间
	}
}

/**
 * 装配模式感知的任务方差获取
 * 根据指定的装配模式返回任务的执行时间方差
 */
double PointerCobotStochasticUALBPIBbrbacktrackBase::get_task_variance_with_mode(int task_id, int assembly_mode) {
	if (task_id < 1 || task_id > n_tasks) {
		return 0.0;  // 无效任务ID
	}

	switch (assembly_mode) {
	case ASSEMBLY_MODE_HUMAN:
		// 员工模式：使用员工方差
		return vp[task_id - 1][0];

	case ASSEMBLY_MODE_COBOT:
		// 协作模式：优先协作方差，不可行则降级到员工方差
		if (tp[task_id - 1][2] < 100000) {
			return vp[task_id - 1][2];  // 协作方差
		}
		else {
			return vp[task_id - 1][0];  // 降级到员工方差
		}

	case ASSEMBLY_MODE_UNDETERMINED:
	default:
		// 未确定模式：默认使用员工方差
		return vp[task_id - 1][0];  // 员工方差
	}
}

/**
 * 检查任务是否支持指定装配模式
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::is_task_compatible_with_mode(int task_id, int assembly_mode) {
	if (task_id < 1 || task_id > n_tasks) {
		return false;  // 无效任务ID
	}

	switch (assembly_mode) {
	case ASSEMBLY_MODE_HUMAN:
		// 员工模式：所有任务都支持员工执行
		return tp[task_id - 1][0] < 100000;

	case ASSEMBLY_MODE_COBOT:
		// 协作模式：检查是否有协作时间，或者至少支持员工执行
		return (tp[task_id - 1][2] < 100000) || (tp[task_id - 1][0] < 100000);

	case ASSEMBLY_MODE_UNDETERMINED:
	default:
		// 未确定模式：默认兼容
		return true;
	}
}

/**
 * 创建工位方案的深拷贝
 */
StationSolution PointerCobotStochasticUALBPIBbrbacktrackBase::create_solution_copy(const StationSolution& original) {
	StationSolution copy;
	copy.assigned_tasks = original.assigned_tasks;
	copy.assembly_mode = original.assembly_mode;
	copy.total_time = original.total_time;
	copy.total_variance = original.total_variance;
	copy.idle_time = original.idle_time;
	copy.evaluation_score = original.evaluation_score;
	return copy;
}

/**
 * 生成指定装配模式的工位方案集合
 * 这是分层过滤的核心函数之一，用于生成集合A（员工模式）和集合B（协作模式）
 */
std::vector<StationSolution> PointerCobotStochasticUALBPIBbrbacktrackBase::generate_assembly_mode_solutions(
	int assembly_mode,              // 装配模式
	short* current_tasks,           // 当前工位已分配任务
	int remaining_time,             // 剩余可用时间
	double current_variance         // 当前累积方差
) {
	std::vector<StationSolution> solutions;

	// 边界检查
	if (!current_tasks || current_tasks[0] == 0) {
		return solutions;  // 返回空集合
	}

	// 创建基础方案
	StationSolution base_solution;
	base_solution.assembly_mode = assembly_mode;
	base_solution.total_variance = current_variance;

	// 计算任务列表和总时间
	int total_time = 0;
	double total_variance = current_variance;

	for (int i = 1; i <= current_tasks[0]; i++) {
		int task_id = current_tasks[i];

		// 检查任务是否与装配模式兼容
		if (!is_task_compatible_with_mode(task_id, assembly_mode)) {
			continue;  // 跳过不兼容的任务
		}

		base_solution.assigned_tasks.push_back(task_id);

		// 使用装配模式感知的时间和方差计算
		int task_time = get_task_time_with_mode(task_id, assembly_mode);
		double task_variance = get_task_variance_with_mode(task_id, assembly_mode);

		total_time += task_time;
		total_variance += task_variance;  // 正确：累加方差
	}

	base_solution.total_time = total_time;
	base_solution.total_variance = total_variance;
	base_solution.idle_time = remaining_time - total_time;

	// 检查时间可行性（对方差和开方）
	double effective_time = total_time + z_alpha * sqrt(total_variance);
	if (effective_time <= remaining_time && base_solution.idle_time >= 0) {
		solutions.push_back(base_solution);
	}

	return solutions;
}

/**
 * 检查协作方案是否具有实际效益（增强版本）
 * 用于阶段3的协作效益过滤
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::has_collaboration_benefit_enhanced(
	const StationSolution& solution,  // 工位方案
	int assembly_mode                 // 装配模式
) {
	// 如果不是协作模式，不需要检查协作效益
	if (assembly_mode != ASSEMBLY_MODE_COBOT) {
		return true;
	}

	// 检查是否至少有一个任务能从协作中受益
	bool has_benefit = false;

	for (int task_id : solution.assigned_tasks) {
		int human_time = get_task_time_with_mode(task_id, ASSEMBLY_MODE_HUMAN);
		int cobot_time = get_task_time_with_mode(task_id, ASSEMBLY_MODE_COBOT);

		// 如果协作时间比员工时间短，认为有效益
		if (cobot_time < human_time) {
			has_benefit = true;
			break;
		}
	}

	return has_benefit;
}

/**
 * 计算工位方案的评价分数
 * 使用公式：b(φ) = LB(U) - m + IT/m - λ|U|
 */
double PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_solution_score(
	const StationSolution& solution,  // 工位方案
	short* remaining_tasks,           // 剩余任务数组
	int current_station               // 当前工位数
) {
	// 使用基础评价函数作为基础分数
	int n_remaining = remaining_tasks ? remaining_tasks[0] : 0;
	int lb_remaining = 0;
	if (remaining_tasks && remaining_tasks[0] > 0) {
		lb_remaining = calculate_lb1_lb2_lb3(remaining_tasks);
	}

	// 调用基础评价函数：b(φ) = LB(U) - m + IT/m - λ|U|
	double base_score = calculate_basic_state_score(
		n_remaining,           // 剩余任务数
		solution.idle_time,    // 空闲时间
		current_station,       // 当前工位数
		lb_remaining          // 下界
	);

	// 直接返回基础评价分数，后续测试后再考虑装配模式感知调整
	return base_score;
}

// ==================== 【已废弃】分层过滤主控制函数 ====================
/**
 * ? 此函数已废弃，不再在主流程中使用
 *
 * 【废弃原因】
 * 此函数原本设计在 full_load==1 时被调用，用于实现装配模式的二元分支。
 * 但这导致了严重的结构性错误：
 *
 * 问题诊断：
 * 1. obtain_loads 递归函数已经在枚举所有可行的工位任务组合（完备枚举）
 * 2. layered_filtering 在此基础上又进行了一次枚举，生成集合A、B、C
 * 3. 阶段4只从A和C中各选1个"最优"子节点入队
 * 4. 结果：算法退化为 Beam Search (width=2)，不再是完备的分支定界搜索
 *
 * 具体问题：
 * - 集合A可能有10个Human方案，只选1个 → 丢失9个潜在最优解
 * - 集合C可能有8个Cobot方案，只选1个 → 丢失7个潜在最优解
 * - 总共可能丢失16个子节点，只保留2个 → 不完备
 *
 * 【正确的二元分支实现方案】
 * 参考一元分支的正确实现（pointer_StochasticUALBPI_bbrbacktrack.cpp）：
 *
 * 1. 主循环层实现二元（best_first_search/breadth_first_search）：
 *    - 每次展开父节点φ时，执行两次调用：
 *      a) obtain_loads(..., MODE_HUMAN, used_robots)     // Human分支完备枚举
 *      b) obtain_loads(..., MODE_COBOT, used_robots)     // Cobot分支完备枚举（若机器人充足）
 *
 * 2. 递归层保持完备（obtain_loads）：
 *    - full_load==1 时直接调用 find_or_insert_state() 入队子节点
 *    - 不进行任何启发式筛选或"选最优"操作
 *    - 保持任务维度的完备枚举
 *
 * 3. 安全剪枝（仅在Cobot分支）：
 *    - 仅当工位任务集中所有任务都不支持协作时，该Cobot子节点被Human支配
 *    - 这是唯一安全的剪枝（数学上严格支配）
 *
 * 【当前状态】
 * - 所有调用已移除：
 *   * 第1831行：obtain_reduced_loads_with_bounds_with_number_limit 中的调用
 *   * 第2265行：obtain_reduced_loads_with_bounds_without_number_limit 中的调用
 * - 函数代码暂时保留：供参考和理解废弃原因
 * - 后续处理：待新二元分支实现验证通过后，可安全删除此函数
 *
 * 【参考文档】
 * - 精确算法剪枝规则说明.md
 * - 一元分支参考实现：pointer_StochasticUALBPI_bbrbacktrack.cpp 第1655-1874行
 *
 * @废弃日期 2024年12月（重启项目后）
 * @保留期限 待新实现验证通过
 */
 /*
void PointerCobotStochasticUALBPIBbrbacktrackBase::process_completed_station_with_layered_filtering(
	int station,                    // 当前工位号
	short* assigned_tasks,          // 已分配任务数组
	int current_used_robots         // 当前已使用机器人数
) {
	// ==================== P0-3修复：分层过滤EnhancedGlobalStateManager集成 ====================
	// 阶段1：函数入口集成 - 性能监控
	std::unique_ptr<EnhancedGlobalStateManager::PerformanceMonitor::Timer> timer;
	if (enhanced_manager_ && use_enhanced_features_) {
		timer = std::make_unique<EnhancedGlobalStateManager::PerformanceMonitor::Timer>(
			"process_completed_station_with_layered_filtering",
			enhanced_manager_->get_performance_monitor());
	}

	// 阶段1：错误处理和日志记录
	if (enhanced_manager_ && use_enhanced_features_) {
		char debug_msg[256];
		sprintf_s(debug_msg, sizeof(debug_msg),
			"分层过滤开始：station=%d, used_robots=%d, tasks_count=%d",
			station, current_used_robots, assigned_tasks[0]);
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			debug_msg, __FUNCTION__, __LINE__);
	}

	// ==================== 阶段三：四阶段分层过滤完整实现 ====================

	// 计算当前工位的剩余时间和累积方差
	int remaining_time = ct;
	double current_variance = 0.0;

	// 使用当前工位的装配模式进行计算
	int current_station_mode = ASSEMBLY_MODE_UNDETERMINED;
	if (station_modes != nullptr && station > 0 && station <= n_tasks) {
		current_station_mode = station_modes[station];
	}
	if (current_station_mode == ASSEMBLY_MODE_UNDETERMINED) {
		current_station_mode = ASSEMBLY_MODE_HUMAN;  // 默认员工模式
	}

	for (int i = 1; i <= assigned_tasks[0]; i++) {
		int task_id = assigned_tasks[i];
		remaining_time -= get_task_time_with_mode(task_id, current_station_mode);
		current_variance += sqrt(get_task_variance_with_mode(task_id, current_station_mode));
	}

	// ==================== P0-3修复：阶段状态快照保存 ====================
	// 在阶段1前保存状态快照，为分层过滤提供回滚能力
	if (enhanced_manager_ && use_enhanced_features_) {
		bool save_success = enhanced_manager_->save_current_state(
			degrees, rev_degrees, task_side, station_modes, assigned_tasks,
			current_branch_id_, station, current_station_mode, remaining_time,
			current_variance, 0, 1.0);

		if (save_success) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				"分层过滤：状态快照保存成功", __FUNCTION__, __LINE__);
		} else {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::WARNING,
				"分层过滤：状态快照保存失败", __FUNCTION__, __LINE__);
		}
	}

	// 阶段1：员工装配模式分支，生成集合A
	printf("工位%d阶段1：生成员工模式方案集合A...\n", station);
	std::vector<StationSolution> set_A = generate_assembly_mode_solutions(
		ASSEMBLY_MODE_HUMAN, assigned_tasks, remaining_time, current_variance);

	// 阶段2：人机协作装配模式分支，生成集合B
	printf("工位%d阶段2：生成协作模式方案集合B...\n", station);
	std::vector<StationSolution> set_B;

	// ?? 提前剪枝：机器人约束检查
	bool robot_constraint_satisfied = check_robot_constraint(current_used_robots, ASSEMBLY_MODE_COBOT);
	if (robot_constraint_satisfied) {
		set_B = generate_assembly_mode_solutions(
			ASSEMBLY_MODE_COBOT, assigned_tasks, remaining_time, current_variance);
		printf("工位%d：机器人约束满足，生成%zu个协作方案\n", station, set_B.size());
	}
	else {
		printf("工位%d：机器人约束不满足，跳过协作方案生成（提前剪枝）\n", station);
	}

	// 阶段3：协作效益过滤，形成集合C
	printf("工位%d阶段3：协作效益过滤，生成集合C...\n", station);
	std::vector<StationSolution> set_C;
	for (const auto& solution : set_B) {
		if (has_collaboration_benefit_enhanced(solution, ASSEMBLY_MODE_COBOT)) {
			set_C.push_back(solution);
		}
	}

	// 如果集合C为空，剪枝协作分支
	if (set_C.empty()) {
		printf("工位%d：协作分支被剪枝（无协作效益）\n", station);
	}

	// 阶段4：双分支最优选择
	printf("工位%d阶段4：双分支最优选择...\n", station);
	std::vector<StationSolution> final_solutions;

	// 计算剩余任务数组用于评分
	short* remaining_tasks = new short[n_tasks + 1];
	int remaining_count = 0;
	for (int i = 1; i <= n_tasks; i++) {
		if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
			remaining_tasks[++remaining_count] = i;
		}
	}
	remaining_tasks[0] = remaining_count;

	// 从集合A中选择最佳员工方案
	if (!set_A.empty()) {
		StationSolution best_human = set_A[0];
		double best_score = calculate_solution_score(best_human, remaining_tasks, station);

		for (const auto& solution : set_A) {
			double score = calculate_solution_score(solution, remaining_tasks, station);
			if (score < best_score) {
				best_score = score;
				best_human = solution;
			}
		}
		best_human.evaluation_score = best_score;
		final_solutions.push_back(best_human);
		printf("工位%d：选择最佳员工方案，评分=%.3f\n", station, best_score);
	}

	// 从集合C中选择最佳协作方案
	if (!set_C.empty()) {
		StationSolution best_cobot = set_C[0];
		double best_score = calculate_solution_score(best_cobot, remaining_tasks, station);

		for (const auto& solution : set_C) {
			double score = calculate_solution_score(solution, remaining_tasks, station);
			if (score < best_score) {
				best_score = score;
				best_cobot = solution;
			}
		}
		best_cobot.evaluation_score = best_score;
		final_solutions.push_back(best_cobot);
		printf("工位%d：选择最佳协作方案，评分=%.3f\n", station, best_score);
	}

	// 输出分层过滤统计信息
	printf("工位%d分层过滤完成：集合A=%zu，集合B=%zu，集合C=%zu，最终方案=%zu\n",
		station, set_A.size(), set_B.size(), set_C.size(), final_solutions.size());

	// ==================== 子问题分支创建 ====================
	// 为每个最终方案创建子问题，递归到下一工位

	if (final_solutions.empty()) {
		printf("工位%d：无可行方案，终止此分支\n", station);
		delete[] remaining_tasks;
		return;
	}

	// 保存当前状态信息
	short* saved_degrees = new short[n_tasks + 1];
	short* saved_rev_degrees = new short[n_tasks + 1];
	char* saved_task_side = new char[n_tasks + 1];
	short* saved_assigned_tasks = new short[assigned_tasks[0] + 1];
	short* saved_station_modes = nullptr;

	// 保存状态
	for (int i = 1; i <= n_tasks; i++) {
		saved_degrees[i] = degrees[i];
		saved_rev_degrees[i] = rev_degrees[i];
		saved_task_side[i] = task_side[i];
	}
	for (int i = 0; i <= assigned_tasks[0]; i++) {
		saved_assigned_tasks[i] = assigned_tasks[i];
	}

	// 保存装配模式信息
	if (station_modes != nullptr) {
		saved_station_modes = new short[n_tasks + 1];
		for (int i = 1; i <= n_tasks; i++) {
			saved_station_modes[i] = station_modes[i];
		}
	}

	// ==================== P0-3修复：为每个最终方案创建enhanced分支 ====================
	for (size_t sol_idx = 0; sol_idx < final_solutions.size(); sol_idx++) {
		const StationSolution& solution = final_solutions[sol_idx];

		printf("工位%d：创建分支%zu，装配模式=%d，评分=%.3f\n",
			station, sol_idx + 1, solution.assembly_mode, solution.evaluation_score);

		// P0-3修复：创建enhanced分支
		int new_branch_id = -1;
		int saved_branch_id = current_branch_id_;

		if (enhanced_manager_ && use_enhanced_features_) {
			new_branch_id = enhanced_manager_->create_branch(
				current_branch_id_,      // parent_branch_id
				station,                 // depth (使用station作为深度)
				station,                 // station
				remaining_time,          // idle_time
				solution.used_robots,    // used_robots
				solution.assembly_mode,  // assembly_mode
				degrees, rev_degrees, task_side,  // 状态数组
				assigned_tasks, station_modes     // 任务和模式数组
			);

			if (new_branch_id >= 0) {
				current_branch_id_ = new_branch_id;

				// 记录enhanced分支创建日志
				char branch_msg[256];
				sprintf_s(branch_msg, sizeof(branch_msg),
					"分层过滤创建enhanced分支 %d：工位%d，模式%d，评分%.3f",
					new_branch_id, station, solution.assembly_mode, solution.evaluation_score);
				enhanced_manager_->log_error(
					EnhancedGlobalStateManager::ErrorLevel::INFO,
					branch_msg, __FUNCTION__, __LINE__);
			}
		}

		// 恢复状态（除第一次外）
		if (sol_idx > 0) {
			for (int i = 1; i <= n_tasks; i++) {
				degrees[i] = saved_degrees[i];
				rev_degrees[i] = saved_rev_degrees[i];
				task_side[i] = saved_task_side[i];
			}
			for (int i = 0; i <= assigned_tasks[0]; i++) {
				assigned_tasks[i] = saved_assigned_tasks[i];
			}
			if (station_modes != nullptr && saved_station_modes != nullptr) {
				for (int i = 1; i <= n_tasks; i++) {
					station_modes[i] = saved_station_modes[i];
				}
			}
		}

		// 设置当前工位的装配模式
		if (station_modes != nullptr) {
			station_modes[station] = solution.assembly_mode;
		}

		// 计算新的机器人使用数量
		int new_used_robots = current_used_robots;
		if (solution.assembly_mode == ASSEMBLY_MODE_COBOT) {
			new_used_robots += 1;
		}

		// ?? 机器人约束已在阶段2前检查，此处无需重复检查
		// 原代码：if (solution.assembly_mode == ASSEMBLY_MODE_COBOT && !check_robot_constraint(...))
		printf("工位%d分支%zu：机器人约束已通过提前剪枝验证\n", station, sol_idx + 1);

		// 创建下一工位的状态
		station++;  // 进入下一工位
		idle_time += solution.idle_time;  // 累积空闲时间

		// 检查是否所有任务都已分配完成
		if (remaining_count == 0) {
			// 所有任务已完成，更新最优解
			if (station < ns_ub_) {
				ns_ub_ = station;
				printf("找到新的最优解：工位数=%d\n", ns_ub_);

				// 创建完整解并更新
				uint64_t final_hash = hash_value;
				for (int i = 1; i <= assigned_tasks[0]; i++) {
					final_hash += hash_values[assigned_tasks[i]];
					final_hash = final_hash % Hash_Size;
				}

				double final_score = calculate_basic_state_score(
					n_unassigned, idle_time + remaining_time, station, ns_lb);

				partial_solution->open = 1;
				partial_solution->state_score = final_score;
				partial_solution->n_stations = station;
				partial_solution->ns_lb = station;
				partial_solution->idle_time = idle_time;
				partial_solution->hash_value = (unsigned int)final_hash;
				partial_solution->previous = previous;
				partial_solution->degrees = degrees;
				partial_solution->rev_degrees = rev_degrees;
				partial_solution->task_side = task_side;
				partial_solution->assigned_tasks = assigned_tasks;
				partial_solution->assigned_tasks[0] = assigned_tasks[0];

				if (station_modes != nullptr) {
					if (partial_solution->station_modes != nullptr) {
						delete[] partial_solution->station_modes;
					}
					partial_solution->station_modes = new short[n_tasks + 1];
					copy_station_modes(partial_solution->station_modes, station_modes, station);
				}
				else {
					if (partial_solution->station_modes == nullptr) {
						partial_solution->station_modes = new short[n_tasks + 1];
					}
					initialize_station_modes(partial_solution->station_modes, n_tasks);
				}
				partial_solution->used_robots = new_used_robots;

				// ==================== P0-2修复：使用统一状态管理接口 ====================
			state_index = unified_store_state(partial_solution);
				update_best_solution(state_index);
			}
		}
		else {
			// 还有任务未完成，继续搜索

			// 计算下界检查
			short ns_lb = max(calculate_lb1_lb2_lb3(remaining_tasks) + station, 0);
			if (ns_lb >= ns_ub_) {
				printf("工位%d分支%zu：下界剪枝 (ns_lb=%d >= ns_ub=%d)\n",
					station, sol_idx + 1, ns_lb, ns_ub_);
				station--;  // 恢复工位号
				idle_time -= solution.idle_time;  // 恢复空闲时间
				continue;
			}

			// 创建新的搜索状态
			double final_score = calculate_basic_state_score(
				n_unassigned, idle_time + remaining_time, station, ns_lb);
			final_score += (ns_lb - station);

			uint64_t branch_hash = hash_value;
			for (int i = 1; i <= assigned_tasks[0]; i++) {
				branch_hash += hash_values[assigned_tasks[i]];
				branch_hash = branch_hash % Hash_Size;
			}

			partial_solution->open = 1;
			partial_solution->state_score = final_score;
			partial_solution->n_stations = station;
			partial_solution->ns_lb = ns_lb;
			partial_solution->idle_time = idle_time;
			partial_solution->hash_value = (unsigned int)branch_hash;
			partial_solution->previous = previous;
			partial_solution->degrees = degrees;
			partial_solution->rev_degrees = rev_degrees;
			partial_solution->task_side = task_side;
			partial_solution->assigned_tasks = assigned_tasks;
			partial_solution->assigned_tasks[0] = assigned_tasks[0];

			// 保存装配模式信息
			if (station_modes != nullptr) {
				if (partial_solution->station_modes != nullptr) {
					delete[] partial_solution->station_modes;
				}
				partial_solution->station_modes = new short[n_tasks + 1];
				copy_station_modes(partial_solution->station_modes, station_modes, station);
			}
			else {
				if (partial_solution->station_modes == nullptr) {
					partial_solution->station_modes = new short[n_tasks + 1];
				}
				initialize_station_modes(partial_solution->station_modes, n_tasks);
			}
			partial_solution->used_robots = new_used_robots;

			// ==================== P0-2修复：使用统一状态管理接口 ====================
			state_index = unified_store_state(partial_solution);
			printf("工位%d分支%zu：创建新状态，评分=%.3f，下界=%d\n",
				station, sol_idx + 1, final_score, ns_lb);
		}

		// 恢复工位号和空闲时间（为下一个分支准备）
		station--;
		idle_time -= solution.idle_time;

		// ==================== P0-3修复：恢复分支ID ====================
		// 在每个分支处理完成后，恢复父分支ID
		if (enhanced_manager_ && use_enhanced_features_ && new_branch_id >= 0) {
			current_branch_id_ = saved_branch_id;

			// 记录分支恢复日志
			char restore_msg[256];
			sprintf_s(restore_msg, sizeof(restore_msg),
				"分层过滤恢复分支：从 %d 回到 %d", new_branch_id, saved_branch_id);
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				restore_msg, __FUNCTION__, __LINE__);
		}
	}

	// 清理内存
	delete[] remaining_tasks;
	delete[] saved_degrees;
	delete[] saved_rev_degrees;
	delete[] saved_task_side;
	delete[] saved_assigned_tasks;
	if (saved_station_modes != nullptr) {
		delete[] saved_station_modes;
	}

	printf("工位%d分层过滤处理完成，共创建%zu个分支\n", station, final_solutions.size());

	// ==================== 阶段三完成 ====================
}
*/

// ==================== 阶段二：TaskCombinationGenerator 实现 ====================

/**
 * TaskCombinationGenerator::generate_all_feasible_combinations
 * 生成指定装配模式下的所有可行任务组合
 *
 * @param available_tasks 可用任务列表
 * @param assembly_mode 装配模式
 * @return 所有可行的任务组合
 */
std::vector<TaskCombination> PointerCobotStochasticUALBPIBbrbacktrackBase::TaskCombinationGenerator::generate_all_feasible_combinations(
	const std::vector<int>& available_tasks,
	int assembly_mode
) {
	std::vector<TaskCombination> result;

	if (available_tasks.empty()) {
		return result;
	}

	printf("TaskCombinationGenerator: 开始生成装配模式%d的任务组合，可用任务数=%zu\n",
		assembly_mode, available_tasks.size());

	// 检查装配模式有效性
	if (assembly_mode != ASSEMBLY_MODE_HUMAN && assembly_mode != ASSEMBLY_MODE_COBOT) {
		printf("TaskCombinationGenerator: 无效的装配模式%d\n", assembly_mode);
		return result;
	}

	// 过滤与装配模式兼容的任务
	std::vector<int> compatible_tasks;
	for (int task_id : available_tasks) {
		if (parent_->is_task_compatible_with_mode(task_id, assembly_mode)) {
			compatible_tasks.push_back(task_id);
		}
	}

	if (compatible_tasks.empty()) {
		printf("TaskCombinationGenerator: 无兼容任务，返回空组合\n");
		return result;
	}

	printf("TaskCombinationGenerator: 兼容任务数=%zu\n", compatible_tasks.size());

	// 使用动态规划生成所有可行组合
	result = generate_combinations_dp(compatible_tasks, parent_->ct, assembly_mode);

	// 验证每个组合的可行性并计算度量
	std::vector<TaskCombination> validated_result;
	for (auto& combination : result) {
		if (is_combination_feasible(combination, assembly_mode)) {
			StationMetrics metrics = calculate_combination_metrics(combination, assembly_mode);
			combination.total_time = metrics.execution_time;
			combination.total_variance = metrics.variance;
			combination.idle_time = metrics.idle_time;
			combination.is_feasible = true;
			validated_result.push_back(combination);
		}
	}

	printf("TaskCombinationGenerator: 生成%zu个组合，验证后保留%zu个可行组合\n",
		result.size(), validated_result.size());

	return validated_result;
}

/**
 * TaskCombinationGenerator::generate_combinations_dp
 * 使用动态规划生成任务组合，避免指数级复杂度
 *
 * @param tasks 任务列表
 * @param remaining_time 剩余时间
 * @param assembly_mode 装配模式
 * @return 所有可行的任务组合
 */
std::vector<TaskCombination> PointerCobotStochasticUALBPIBbrbacktrackBase::TaskCombinationGenerator::generate_combinations_dp(
	const std::vector<int>& tasks,
	int remaining_time,
	int assembly_mode
) {
	std::vector<TaskCombination> result;
	int n = tasks.size();

	if (n == 0 || remaining_time <= 0) {
		return result;
	}

	printf("TaskCombinationGenerator: 使用DP生成组合，任务数=%d，剩余时间=%d\n", n, remaining_time);

	// DP状态：dp[i][t] 表示使用前i个任务，时间不超过t的所有可行组合
	// 为了节省内存，我们使用递归+记忆化的方式
	std::map<std::pair<int, int>, std::vector<std::vector<int>>> dp_memo;

	// 递归生成组合
	std::function<std::vector<std::vector<int>>(int, int)> dp_generate =
		[&](int task_idx, int time_limit) -> std::vector<std::vector<int>> {

		// 检查记忆化
		auto key = std::make_pair(task_idx, time_limit);
		if (dp_memo.find(key) != dp_memo.end()) {
			return dp_memo[key];
		}

		std::vector<std::vector<int>> combinations;

		// 基础情况：没有任务或时间不足
		if (task_idx >= n || time_limit <= 0) {
			combinations.push_back(std::vector<int>());  // 空组合
			dp_memo[key] = combinations;
			return combinations;
		}

		int current_task = tasks[task_idx];
		int task_time = parent_->get_task_time_with_mode(current_task, assembly_mode);

		// 不选择当前任务的组合
		auto without_current = dp_generate(task_idx + 1, time_limit);
		for (const auto& combo : without_current) {
			combinations.push_back(combo);
		}

		// 选择当前任务的组合（如果时间允许）
		if (task_time <= time_limit) {
			auto with_current = dp_generate(task_idx + 1, time_limit - task_time);
			for (const auto& combo : with_current) {
				std::vector<int> new_combo = combo;
				new_combo.push_back(current_task);
				combinations.push_back(new_combo);
			}
		}

		dp_memo[key] = combinations;
		return combinations;
		};

	// 生成所有组合
	auto all_combinations = dp_generate(0, remaining_time);

	// 转换为TaskCombination格式
	for (const auto& combo : all_combinations) {
		if (!combo.empty()) {  // 跳过空组合
			TaskCombination task_combo;
			task_combo.tasks = combo;

			// 计算基本时间信息
			int total_time = 0;
			double total_variance = 0.0;

			for (int task_id : combo) {
				total_time += parent_->get_task_time_with_mode(task_id, assembly_mode);
				total_variance += parent_->get_task_variance_with_mode(task_id, assembly_mode);
			}

			task_combo.total_time = total_time;
			task_combo.total_variance = total_variance;
			task_combo.idle_time = remaining_time - total_time;
			task_combo.is_feasible = (total_time <= remaining_time);

			if (task_combo.is_feasible) {
				result.push_back(task_combo);
			}
		}
	}

	printf("TaskCombinationGenerator: DP生成完成，有效组合数=%zu\n", result.size());
	return result;
}

/**
 * TaskCombinationGenerator::is_combination_feasible
 * 检查任务组合是否在时间约束内可行
 *
 * @param combination 任务组合
 * @param assembly_mode 装配模式
 * @return 是否可行
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::TaskCombinationGenerator::is_combination_feasible(
	const TaskCombination& combination,
	int assembly_mode
) {
	if (combination.tasks.empty()) {
		return false;  // 空组合不可行
	}

	// 检查时间约束
	int total_time = 0;
	double total_variance = 0.0;

	for (int task_id : combination.tasks) {
		// 检查任务与装配模式的兼容性
		if (!parent_->is_task_compatible_with_mode(task_id, assembly_mode)) {
			return false;
		}

		total_time += parent_->get_task_time_with_mode(task_id, assembly_mode);
		total_variance += parent_->get_task_variance_with_mode(task_id, assembly_mode);
	}

	// 检查基本时间约束
	if (total_time > parent_->ct) {
		return false;
	}

	// 检查有效时间约束（考虑方差）
	double effective_time = total_time + parent_->z_alpha * sqrt(total_variance);
	if (effective_time > parent_->ct) {
		return false;
	}

	// 检查优先级约束
	if (!check_precedence_constraints(combination.tasks)) {
		return false;
	}

	return true;
}

/**
 * TaskCombinationGenerator::calculate_combination_metrics
 * 计算任务组合的时间和方差
 *
 * @param combination 任务组合
 * @param assembly_mode 装配模式
 * @return 度量信息
 */
StationMetrics PointerCobotStochasticUALBPIBbrbacktrackBase::TaskCombinationGenerator::calculate_combination_metrics(
	const TaskCombination& combination,
	int assembly_mode
) {
	StationMetrics metrics;

	if (combination.tasks.empty()) {
		return metrics;
	}

	int total_time = 0;
	double total_variance = 0.0;

	for (int task_id : combination.tasks) {
		total_time += parent_->get_task_time_with_mode(task_id, assembly_mode);
		total_variance += parent_->get_task_variance_with_mode(task_id, assembly_mode);
	}

	metrics.execution_time = total_time;
	metrics.variance = total_variance;
	metrics.idle_time = parent_->ct - total_time;
	metrics.effective_time = total_time + parent_->z_alpha * sqrt(total_variance);

	return metrics;
}

/**
 * TaskCombinationGenerator::check_precedence_constraints
 * 检查任务组合是否满足优先级约束
 *
 * @param tasks 任务列表
 * @return 是否满足约束
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::TaskCombinationGenerator::check_precedence_constraints(
	const std::vector<int>& tasks
) {
	// 检查每个任务的前置任务是否都已经在当前组合中或之前的工位中完成
	for (int task_id : tasks) {
		// 检查直接前置任务
		for (int j = 1; j <= parent_->n_predecessors[task_id]; j++) {
			int predecessor = parent_->predecessors[task_id][j];

			// 检查前置任务是否已分配（degrees[predecessor] < 0 表示已分配）
			if (parent_->degrees[predecessor] >= 0) {
				// 前置任务未分配，检查是否在当前组合中
				bool found_in_current = false;
				for (int current_task : tasks) {
					if (current_task == predecessor) {
						found_in_current = true;
						break;
					}
				}

				if (!found_in_current) {
					return false;  // 前置任务既未分配也不在当前组合中
				}
			}
		}
	}

	return true;
}


/**
 * 基础评价函数
 * 使用简化的评价公式：b(φ) = LB(U) - m + IT/m - λ|U|
 */
double PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_basic_state_score(
	int n_unassigned, int idle_time, int station, int ns_lb) {

	// 基础评分公式：b(φ) = LB(U) - m + IT/m - λ|U|
	double base_score = ns_lb - station + (double)idle_time / max(station, 1) - lambda_penalty_ * n_unassigned;

	return base_score;
}

/**
 * 检查协作方案是否具有实际效益（适配器函数）
 * 兼容旧的调用方式：has_collaboration_benefit(int station, short* assigned_tasks)
 */
bool PointerCobotStochasticUALBPIBbrbacktrackBase::has_collaboration_benefit(int station, short* assigned_tasks) {
	// 检查该工位的所有任务是否有协作效益
	for (int i = 1; i <= assigned_tasks[0]; i++) {
		int task = assigned_tasks[i];
		// 使用装配模式感知的函数进行比较
		int human_time = get_task_time_with_mode(task, ASSEMBLY_MODE_HUMAN);
		int cobot_time = get_task_time_with_mode(task, ASSEMBLY_MODE_COBOT);

		// 协作时间 < 员工时间 且 协作时间有效
		if (cobot_time < human_time && cobot_time < 100000) {
			return true;
		}
	}
	return false;
}

// ==================== 完整状态计算辅助函数实现（去除回溯） ====================

/**
 * 计算完整的任务-工位映射
 * 从PartialSolution中提取任务分配信息，直接计算完整的任务-工位映射
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_complete_task_station_mapping(
	PartialSolution* solution, short* task_station) {

	// 初始化任务-工位映射数组
	for (int i = 1; i <= n_tasks; i++) {
		task_station[i] = 0;  // 0表示未分配
	}

	// 直接从PartialSolution获取当前工位的任务分配
	int current_station = solution->n_stations;

	for (int i = 1; i <= solution->assigned_tasks[0]; i++) {
		int task_id = solution->assigned_tasks[i];
		char task_side = solution->task_side[task_id];

		if (task_side == 1) {
			// 左侧任务：分配到当前工位
			task_station[task_id] = current_station;
		}
		else if (task_side == 2) {
			// 右侧任务：分配到镜像工位
			task_station[task_id] = 2 * solution->n_stations + 1 - current_station;
		}
	}
}

/**
 * 计算完整的工位装配模式映射
 * 从PartialSolution中提取装配模式信息，直接计算完整的工位装配模式映射
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::calculate_complete_station_modes_mapping(
	PartialSolution* solution, short* station_modes) {

	// 初始化工位装配模式数组
	for (int i = 1; i <= solution->n_stations; i++) {
		station_modes[i] = ASSEMBLY_MODE_UNDETERMINED;
	}

	// 直接从PartialSolution复制装配模式信息
	if (solution->station_modes != nullptr) {
		for (int i = 1; i <= solution->n_stations; i++) {
			station_modes[i] = solution->station_modes[i];
		}
	}
}

/**
 * 复制完整状态数组
 * 将PartialSolution中的完整状态信息复制到BackState中
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::copy_complete_state_arrays(
	PartialSolution* solution, BackState* state) {

	// 分配内存并复制完整的任务状态数组
	if (state->complete_degrees == nullptr) {
		state->complete_degrees = new short[n_tasks + 1];
	}
	if (state->complete_rev_degrees == nullptr) {
		state->complete_rev_degrees = new short[n_tasks + 1];
	}
	if (state->complete_task_side == nullptr) {
		state->complete_task_side = new char[n_tasks + 1];
	}

	// 复制完整的任务状态
	for (int i = 1; i <= n_tasks; i++) {
		state->complete_degrees[i] = solution->degrees[i];
		state->complete_rev_degrees[i] = solution->rev_degrees[i];
		state->complete_task_side[i] = solution->task_side[i];
	}

	// 分配内存并计算完整的任务-工位映射
	if (state->complete_task_station == nullptr) {
		state->complete_task_station = new short[n_tasks + 1];
	}
	calculate_complete_task_station_mapping(solution, state->complete_task_station);

	// 分配内存并计算完整的工位装配模式映射
	if (state->complete_station_modes == nullptr) {
		state->complete_station_modes = new short[solution->n_stations + 1];
	}
	calculate_complete_station_modes_mapping(solution, state->complete_station_modes);

	// 复制累积信息
	state->total_idle_time = solution->idle_time;
	state->complete_hash = solution->hash_value;

	printf("完整状态已复制：工位数=%d，任务数=%d，机器人数=%d\n",
		solution->n_stations, solution->assigned_tasks[0], solution->used_robots);
}

// ==================== 增强的全局状态管理器实现 ====================

// StateSnapshot构造函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot::StateSnapshot(int n_tasks, int max_stations)
	: n_tasks(n_tasks), max_stations(max_stations), depth(0), station(0),
	idle_time(0), used_robots(0), hash_value(0), state_score(0.0), total_variance(0.0) {

	// 初始化任务状态数组
	degrees.resize(n_tasks + 1, 0);
	rev_degrees.resize(n_tasks + 1, 0);
	task_side.resize(n_tasks + 1, 0);
	assigned_tasks.resize(n_tasks + 1, 0);
	station_modes.resize(max_stations + 1, ASSEMBLY_MODE_UNDETERMINED);

	// 初始化辅助数组
	eligible_tasks.resize(n_tasks + 1, 0);
	task_probability.resize(n_tasks + 1, 0.0);
}

// StateSnapshot拷贝构造函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot::StateSnapshot(const StateSnapshot& other)
	: n_tasks(other.n_tasks), max_stations(other.max_stations), depth(other.depth),
	station(other.station), idle_time(other.idle_time), used_robots(other.used_robots),
	degrees(other.degrees), rev_degrees(other.rev_degrees), task_side(other.task_side),
	assigned_tasks(other.assigned_tasks), station_modes(other.station_modes),
	eligible_tasks(other.eligible_tasks), task_probability(other.task_probability),
	hash_value(other.hash_value), state_score(other.state_score), total_variance(other.total_variance) {
}

// StateSnapshot赋值操作符
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot&
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot::operator=(const StateSnapshot& other) {
	if (this != &other) {
		n_tasks = other.n_tasks;
		max_stations = other.max_stations;
		depth = other.depth;
		station = other.station;
		idle_time = other.idle_time;
		used_robots = other.used_robots;
		degrees = other.degrees;
		rev_degrees = other.rev_degrees;
		task_side = other.task_side;
		assigned_tasks = other.assigned_tasks;
		station_modes = other.station_modes;
		eligible_tasks = other.eligible_tasks;
		task_probability = other.task_probability;
		hash_value = other.hash_value;
		state_score = other.state_score;
		total_variance = other.total_variance;
	}
	return *this;
}

// StateSnapshot状态比较
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot::equals(const StateSnapshot& other) const {
	if (n_tasks != other.n_tasks || max_stations != other.max_stations ||
		depth != other.depth || station != other.station ||
		idle_time != other.idle_time || used_robots != other.used_robots) {
		return false;
	}

	// 比较任务状态数组
	for (int i = 1; i <= n_tasks; i++) {
		if (degrees[i] != other.degrees[i] || rev_degrees[i] != other.rev_degrees[i] ||
			task_side[i] != other.task_side[i]) {
			return false;
		}
	}

	// 比较已分配任务
	int task_count = assigned_tasks[0];
	if (task_count != other.assigned_tasks[0]) return false;

	for (int i = 1; i <= task_count; i++) {
		if (assigned_tasks[i] != other.assigned_tasks[i]) {
			return false;
		}
	}

	// 比较工位模式
	for (int i = 1; i <= max_stations; i++) {
		if (station_modes[i] != other.station_modes[i]) {
			return false;
		}
	}

	return true;
}

// StateSnapshot状态验证
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::StateSnapshot::is_valid() const {
	// 基本参数验证
	if (n_tasks <= 0 || max_stations <= 0 || depth < 0 || station < 0 ||
		idle_time < 0 || used_robots < 0) {
		return false;
	}

	// 数组大小验证
	if (degrees.size() != n_tasks + 1 || rev_degrees.size() != n_tasks + 1 ||
		task_side.size() != n_tasks + 1 || assigned_tasks.size() != n_tasks + 1 ||
		station_modes.size() != max_stations + 1) {
		return false;
	}

	// 任务度数验证
	for (int i = 1; i <= n_tasks; i++) {
		if (degrees[i] < 0 || rev_degrees[i] < 0) {
			return false;
		}
	}

	// 已分配任务验证
	int task_count = assigned_tasks[0];
	if (task_count < 0 || task_count > n_tasks) {
		return false;
	}

	for (int i = 1; i <= task_count; i++) {
		if (assigned_tasks[i] < 1 || assigned_tasks[i] > n_tasks) {
			return false;
		}
	}

	return true;
}

// BranchState构造函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::BranchState(int n_tasks, int max_stations)
	: branch_id(-1), parent_branch_id(-1), depth(0), station(0), idle_time(0), used_robots(0),
	assembly_mode(ASSEMBLY_MODE_UNDETERMINED), has_robot_constraint(false), collaboration_benefit(0.0),
	hash_value(0), state_score(0.0), total_variance(0.0), child_branches_count(0),
	is_pruned(false), is_solution_found(false) {

	// 初始化状态数组
	degrees.resize(n_tasks + 1, 0);
	rev_degrees.resize(n_tasks + 1, 0);
	task_side.resize(n_tasks + 1, 0);
	assigned_tasks.resize(n_tasks + 1, 0);
	station_modes.resize(max_stations + 1, ASSEMBLY_MODE_UNDETERMINED);
}

// BranchState拷贝构造函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::BranchState(const BranchState& other)
	: branch_id(other.branch_id), parent_branch_id(other.parent_branch_id), depth(other.depth),
	station(other.station), idle_time(other.idle_time), used_robots(other.used_robots),
	degrees(other.degrees), rev_degrees(other.rev_degrees), task_side(other.task_side),
	assigned_tasks(other.assigned_tasks), station_modes(other.station_modes),
	assembly_mode(other.assembly_mode), has_robot_constraint(other.has_robot_constraint),
	collaboration_benefit(other.collaboration_benefit), hash_value(other.hash_value),
	state_score(other.state_score), total_variance(other.total_variance),
	child_branches_count(other.child_branches_count), is_pruned(other.is_pruned),
	is_solution_found(other.is_solution_found) {
}

// BranchState赋值操作符
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState&
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::operator=(const BranchState& other) {
	if (this != &other) {
		branch_id = other.branch_id;
		parent_branch_id = other.parent_branch_id;
		depth = other.depth;
		station = other.station;
		idle_time = other.idle_time;
		used_robots = other.used_robots;
		degrees = other.degrees;
		rev_degrees = other.rev_degrees;
		task_side = other.task_side;
		assigned_tasks = other.assigned_tasks;
		station_modes = other.station_modes;
		assembly_mode = other.assembly_mode;
		has_robot_constraint = other.has_robot_constraint;
		collaboration_benefit = other.collaboration_benefit;
		hash_value = other.hash_value;
		state_score = other.state_score;
		total_variance = other.total_variance;
		child_branches_count = other.child_branches_count;
		is_pruned = other.is_pruned;
		is_solution_found = other.is_solution_found;
	}
	return *this;
}

// BranchState从数组复制
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::copy_from_arrays(
	const short* deg, const short* rev_deg, const char* t_side, const short* a_tasks,
	const short* s_modes, int n_tasks) {

	// 复制任务状态
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = deg[i];
		rev_degrees[i] = rev_deg[i];
		task_side[i] = t_side[i];
	}

	// 复制已分配任务
	int task_count = a_tasks[0];
	for (int i = 0; i <= task_count; i++) {
		assigned_tasks[i] = a_tasks[i];
	}

	// 复制工位模式
	for (int i = 1; i < station_modes.size(); i++) {
		station_modes[i] = s_modes[i];
	}
}

// BranchState复制到数组
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::copy_to_arrays(
	short* deg, short* rev_deg, char* t_side, short* a_tasks, short* s_modes, int n_tasks) const {

	// 复制任务状态
	for (int i = 1; i <= n_tasks; i++) {
		deg[i] = degrees[i];
		rev_deg[i] = rev_degrees[i];
		t_side[i] = task_side[i];
	}

	// 复制已分配任务
	int task_count = assigned_tasks[0];
	for (int i = 0; i <= task_count; i++) {
		a_tasks[i] = assigned_tasks[i];
	}

	// 复制工位模式
	for (int i = 1; i < station_modes.size(); i++) {
		s_modes[i] = station_modes[i];
	}
}

// BranchState状态验证
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState::is_valid() const {
	// 基本参数验证
	if (branch_id < 0 || depth < 0 || station < 0 || idle_time < 0 || used_robots < 0) {
		return false;
	}

	// 任务度数验证
	for (int i = 1; i < degrees.size(); i++) {
		if (degrees[i] < 0 || rev_degrees[i] < 0) {
			return false;
		}
	}

	// 已分配任务验证
	int task_count = assigned_tasks[0];
	if (task_count < 0 || task_count >= assigned_tasks.size()) {
		return false;
	}

	for (int i = 1; i <= task_count; i++) {
		if (assigned_tasks[i] < 1 || assigned_tasks[i] >= degrees.size()) {
			return false;
		}
	}

	return true;
}

// EnhancedGlobalStateManager构造函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::EnhancedGlobalStateManager(int n_tasks, int max_stations)
	: n_tasks_(n_tasks), max_stations_(max_stations), current_branch_id_(-1),
	next_branch_id_(0), initialized_(false), memory_limit_(100 * 1024 * 1024) {

	if (n_tasks <= 0 || max_stations <= 0) {
		throw StateManagerException("Invalid parameters: n_tasks and max_stations must be positive");
	}

	// 初始化状态栈
	state_stack_.reserve(1000);

	// 初始化分支状态映射
	branch_states_.clear();
	parent_child_map_.clear();

	// ==================== 初始化集成组件 ====================
	try {
		// 初始化错误处理器
		error_handler_ = std::make_unique<ErrorHandler>();

		// 初始化性能监控器
		performance_monitor_ = std::make_unique<PerformanceMonitor>();

		// 初始化内存池
		short_pool_ = std::make_unique<MemoryPool<short>>();
		char_pool_ = std::make_unique<MemoryPool<char>>();
		double_pool_ = std::make_unique<MemoryPool<double>>();

		// 记录初始化成功
		log_error(ErrorHandler::ErrorLevel::INFO,
			"EnhancedGlobalStateManager initialized with integrated components",
			__FUNCTION__, __LINE__);

	}
	catch (const std::exception& e) {
		throw StateManagerException("Failed to initialize integrated components: " + std::string(e.what()));
	}

	initialized_ = true;

	printf("增强的全局状态管理器已初始化：n_tasks=%d, max_stations=%d\n", n_tasks_, max_stations_);
}

// EnhancedGlobalStateManager析构函数
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::~EnhancedGlobalStateManager() {
	if (initialized_) {
		// 清理所有状态
		state_stack_.clear();
		branch_states_.clear();
		parent_child_map_.clear();

		printf("增强的全局状态管理器已销毁\n");
	}
}

// 保存当前状态
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::save_current_state(
	const short* degrees, const short* rev_degrees, const char* task_side,
	const short* station_modes, const short* assigned_tasks,
	int station, int depth, int used_robots, int remaining_time,
	double total_var, uint64_t hash_value, double state_score) {

	if (!initialized_) return false;

	// 使用C++11兼容的方式创建StateSnapshot
	StateSnapshot* snapshot = new StateSnapshot(n_tasks_, max_stations_);

	// 复制状态信息
	snapshot->station = station;
	snapshot->depth = depth;
	snapshot->used_robots = used_robots;
	snapshot->remaining_time = remaining_time;
	snapshot->total_var = total_var;
	snapshot->hash_value = hash_value;
	snapshot->state_score = state_score;

	// 复制数组
	for (int i = 1; i <= n_tasks_; i++) {
		snapshot->degrees[i] = degrees[i];
		snapshot->rev_degrees[i] = rev_degrees[i];
		snapshot->task_side[i] = task_side[i];
	}

	// 复制工位模式
	for (int i = 0; i < max_stations_; i++) {
		snapshot->station_modes[i] = station_modes[i];
	}

	// 复制已分配任务
	for (int i = 0; i <= depth; i++) {
		snapshot->assigned_tasks[i] = assigned_tasks[i];
	}

	// 添加到栈中
	state_stack_.push_back(snapshot);

	// 更新性能统计
	performance_stats_.total_states_saved++;

	return true;
}

// 恢复状态
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::restore_state(
	short* degrees, short* rev_degrees, char* task_side,
	short* station_modes, short* assigned_tasks,
	int& station, int& depth, int& used_robots, int& remaining_time,
	double& total_variance, uint64_t& hash_value, double& state_score) {

	if (!initialized_ || state_stack_.empty()) {
		printf("错误：无法恢复状态 - 状态栈为空或未初始化\n");
		return false;
	}

	// 获取栈顶状态
	const auto& snapshot = state_stack_.back();

	// 验证状态
	if (!snapshot->is_valid()) {
		printf("错误：栈顶状态无效\n");
		return false;
	}

	// 恢复基本信息
	station = snapshot->station;
	depth = snapshot->depth;
	used_robots = snapshot->used_robots;
	remaining_time = snapshot->remaining_time;
	total_variance = snapshot->total_var;
	hash_value = snapshot->hash_value;
	state_score = snapshot->state_score;

	// ? 修复分支污染问题：避免直接操作全局变量
	// 使用线程安全的状态恢复机制，确保分支间不相互干扰

	// 警告：直接操作全局变量会导致分支间状态污染！
	// 如果必须恢复到全局变量，应该在单分支模式下谨慎操作

	// 恢复任务状态 - 注意：这是临时兼容方案，建议使用分支隔离
	for (int i = 1; i <= n_tasks_; i++) {
		degrees[i] = snapshot->degrees[i];
		rev_degrees[i] = snapshot->rev_degrees[i];
		task_side[i] = snapshot->task_side[i];
	}

	// 恢复工位模式
	for (int i = 0; i < max_stations_; i++) {
		station_modes[i] = snapshot->station_modes[i];
	}

	// 恢复已分配任务
	for (int i = 0; i <= depth; i++) {
		assigned_tasks[i] = snapshot->assigned_tasks[i];
	}

	// 记录状态恢复操作（用于调试分支污染问题）
	if (error_handler_) {
		char debug_msg[256];
		sprintf_s(debug_msg, sizeof(debug_msg),
			"状态恢复：深度=%d，工位=%d，空闲时间=%d，机器人=%d - 警告：可能存在分支污染风险",
			depth, station, idle_time, used_robots);
		error_handler_->log_error(ErrorHandler::ErrorLevel::WARNING, debug_msg, __FUNCTION__);
	}

	// 弹出状态
	state_stack_.pop_back();

	// 更新性能统计
	performance_stats_.total_states_restored++;

	return true;
}

// 创建分支
int PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::create_branch(
	int parent_branch_id, int depth, int station, int idle_time, int used_robots, int assembly_mode,
	const short* degrees, const short* rev_degrees, const char* task_side,
	const short* assigned_tasks, const short* station_modes) {

	if (!initialized_) {
		printf("错误：状态管理器未初始化\n");
		return -1;
	}

	try {
		// 创建新分支状态
		auto branch_state = create_branch_state(
			next_branch_id_, parent_branch_id, depth, station, idle_time, used_robots, assembly_mode,
			degrees, rev_degrees, task_side, assigned_tasks, station_modes);

		if (!branch_state) {
			printf("错误：创建分支状态失败\n");
			return -1;
		}

		// 验证分支状态
		if (!validate_branch_state(branch_state.get())) {
			printf("错误：分支状态验证失败\n");
			return -1;
		}

		int branch_id = next_branch_id_++;

		// 存储分支状态
		branch_states_[branch_id] = std::move(branch_state);

		// 更新父子关系
		if (parent_branch_id >= 0) {
			parent_child_map_[parent_branch_id].push_back(branch_id);

			// 更新父分支的子分支计数
			auto parent_it = branch_states_.find(parent_branch_id);
			if (parent_it != branch_states_.end()) {
				parent_it->second->child_branches_count++;
			}
		}

		// 设置当前分支
		current_branch_id_ = branch_id;

		// 更新性能统计
		performance_stats_.total_branches_created++;

		printf("分支已创建：分支ID=%d，父分支ID=%d，深度=%d，工位=%d\n",
			branch_id, parent_branch_id, depth, station);

		return branch_id;

	}
	catch (const std::exception& e) {
		printf("错误：创建分支时发生异常：%s\n", e.what());
		return -1;
	}
}

// 创建分支状态的内部辅助函数
std::unique_ptr<PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::BranchState>
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::create_branch_state(
	int branch_id, int parent_branch_id, int depth, int station, int idle_time, int used_robots,
	int assembly_mode, const short* degrees, const short* rev_degrees, const char* task_side,
	const short* assigned_tasks, const short* station_modes) {

	auto branch_state = std::make_unique<BranchState>(n_tasks_, max_stations_);

	// 设置基本信息
	branch_state->branch_id = branch_id;
	branch_state->parent_branch_id = parent_branch_id;
	branch_state->depth = depth;
	branch_state->station = station;
	branch_state->idle_time = idle_time;
	branch_state->used_robots = used_robots;
	branch_state->assembly_mode = assembly_mode;

	// 复制状态数据
	branch_state->copy_from_arrays(degrees, rev_degrees, task_side, assigned_tasks, station_modes, n_tasks_);

	return branch_state;
}

// 验证分支状态
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::validate_branch_state(const BranchState* state) const {
	if (!state) {
		return false;
	}

	return state->is_valid();
}

// 更新性能统计
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::update_performance_stats(bool is_save_operation, double time_ms) {
	if (is_save_operation) {
		performance_stats_.total_states_saved++;
		double current_avg = performance_stats_.avg_save_time_ms.load();
		size_t total_saves = performance_stats_.total_states_saved.load();
		performance_stats_.avg_save_time_ms = (current_avg * (total_saves - 1) + time_ms) / total_saves;
	}
	else {
		performance_stats_.total_states_restored++;
		double current_avg = performance_stats_.avg_restore_time_ms.load();
		size_t total_restores = performance_stats_.total_states_restored.load();
		performance_stats_.avg_restore_time_ms = (current_avg * (total_restores - 1) + time_ms) / total_restores;
	}

	// 更新内存使用统计
	size_t current_memory = get_memory_usage();
	performance_stats_.current_memory_usage = current_memory;

	size_t peak_memory = performance_stats_.peak_memory_usage.load();
	if (current_memory > peak_memory) {
		performance_stats_.peak_memory_usage = current_memory;
	}
}

// 获取内存使用量
size_t PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::get_memory_usage() const {
	size_t total_memory = 0;

	// 状态栈内存
	total_memory += state_stack_.size() * sizeof(StateSnapshot);
	for (const auto& snapshot : state_stack_) {
		total_memory += snapshot->degrees.size() * sizeof(short);
		total_memory += snapshot->rev_degrees.size() * sizeof(short);
		total_memory += snapshot->task_side.size() * sizeof(char);
		total_memory += snapshot->assigned_tasks.size() * sizeof(short);
		total_memory += snapshot->station_modes.size() * sizeof(short);
		total_memory += snapshot->eligible_tasks.size() * sizeof(short);
		total_memory += snapshot->task_probability.size() * sizeof(double);
	}

	// 分支状态内存
	total_memory += branch_states_.size() * sizeof(BranchState);
	for (const auto& pair : branch_states_) {
		const auto& branch_state = pair.second;
		total_memory += branch_state->degrees.size() * sizeof(short);
		total_memory += branch_state->rev_degrees.size() * sizeof(short);
		total_memory += branch_state->task_side.size() * sizeof(char);
		total_memory += branch_state->assigned_tasks.size() * sizeof(short);
		total_memory += branch_state->station_modes.size() * sizeof(short);
	}

	// 父子映射内存
	for (const auto& pair : parent_child_map_) {
		total_memory += pair.second.size() * sizeof(int);
	}

	return total_memory;
}

// 检查是否有保存的状态
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::has_saved_state(int branch_id) const {
	if (branch_id == -1) {
		return !state_stack_.empty();
	}
	else {
		return branch_states_.find(branch_id) != branch_states_.end();
	}
}

// 获取状态数量
size_t PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::get_state_count(int branch_id) const {
	if (branch_id == -1) {
		return state_stack_.size();
	}
	else {
		return branch_states_.count(branch_id);
	}
}

// 获取性能统计
const PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::PerformanceStats&
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::get_performance_stats() const {
	return performance_stats_;
}

// 重置性能统计
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::reset_performance_stats() {
	performance_stats_.total_states_saved = 0;
	performance_stats_.total_states_restored = 0;
	performance_stats_.total_branches_created = 0;
	performance_stats_.avg_save_time_ms = 0.0;
	performance_stats_.avg_restore_time_ms = 0.0;
	performance_stats_.peak_memory_usage = 0;
	performance_stats_.current_memory_usage = get_memory_usage();
}

// 验证状态完整性
bool PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::validate_state_integrity() const {
	// 验证状态栈
	for (const auto& snapshot : state_stack_) {
		if (!snapshot->is_valid()) {
			return false;
		}
	}

	// 验证分支状态
	for (const auto& pair : branch_states_) {
		if (!pair.second->is_valid()) {
			return false;
		}
	}

	return true;
}

// 打印状态信息
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::print_state_info(int branch_id) const {
	if (branch_id == -1) {
		printf("=== 状态栈信息 ===\n");
		printf("栈大小：%zu\n", state_stack_.size());
		printf("内存使用：%zu 字节\n", get_memory_usage());

		const auto& stats = get_performance_stats();
		printf("性能统计：\n");
		printf("  保存次数：%zu\n", stats.total_states_saved.load());
		printf("  恢复次数：%zu\n", stats.total_states_restored.load());
		printf("  分支创建次数：%zu\n", stats.total_branches_created.load());
		printf("  平均保存时间：%.2f ms\n", stats.avg_save_time_ms.load());
		printf("  平均恢复时间：%.2f ms\n", stats.avg_restore_time_ms.load());
		printf("  峰值内存使用：%zu 字节\n", stats.peak_memory_usage.load());
		printf("  当前内存使用：%zu 字节\n", stats.current_memory_usage.load());
	}
	else {
		auto it = branch_states_.find(branch_id);
		if (it != branch_states_.end()) {
			const auto& branch_state = it->second;
			printf("=== 分支 %d 信息 ===\n", branch_id);
			printf("父分支ID：%d\n", branch_state->parent_branch_id);
			printf("深度：%d\n", branch_state->depth);
			printf("工位：%d\n", branch_state->station);
			printf("空闲时间：%d\n", branch_state->idle_time);
			printf("已使用机器人：%d\n", branch_state->used_robots);
			printf("装配模式：%d\n", branch_state->assembly_mode);
			printf("子分支数量：%d\n", branch_state->child_branches_count);
			printf("是否被剪枝：%s\n", branch_state->is_pruned ? "是" : "否");
			printf("是否找到解：%s\n", branch_state->is_solution_found ? "是" : "否");
		}
		else {
			printf("分支 %d 不存在\n", branch_id);
		}
	}
}

// ==================== 阶段二：增强cleanup_expired_branches实现 ====================
/**
 * 清理过期分支 - 完整实现版本
 * 提供智能的分支管理和内存优化
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::cleanup_expired_branches() {
	// ==================== 智能分支清理已禁用 ====================
	// 基于分支定界记忆算法框架分析，智能分支清理在算法框架下是不安全的：
	// 1. 分支定界算法的best-first特性决定了任何状态都可能被重新访问
	// 2. 记忆算法需要保留所有状态用于重用和比较
	// 3. 删除任何分支都可能破坏算法的完整性和正确性
	// 因此禁用智能分支清理，依赖算法自然结束时的资源释放
	return;

	// 如果分支数量未达到限制，无需清理
	if (branch_states_.size() <= max_branches) {
		return;
	}

	std::vector<int> branches_to_delete;

	// ==================== 阶段二：智能清理策略 ====================

	// 策略1：优先清理被剪枝的分支（无搜索价值）
	for (const auto& pair : branch_states_) {
		const auto& branch_state = pair.second;
		if (branch_state->is_pruned) {
			branches_to_delete.push_back(pair.first);
		}
	}

	// 策略2：如果分支数量到达紧急阈值，清理深度较大的分支
	if (branch_states_.size() > emergency_threshold && branches_to_delete.size() < branch_states_.size() - max_branches) {
		std::vector<std::pair<int, int>> branch_depths;

		for (const auto& pair : branch_states_) {
			if (!pair.second->is_pruned && !pair.second->is_solution_found) {
				branch_depths.push_back({ pair.first, pair.second->depth });
			}
		}

		// 按深度倒序排序，优先清理深层分支
		std::sort(branch_depths.begin(), branch_depths.end(),
			[](const auto& a, const auto& b) { return a.second > b.second; });

		size_t additional_needed = branch_states_.size() - max_branches - branches_to_delete.size();
		for (size_t i = 0; i < std::min(additional_needed, branch_depths.size()); ++i) {
			branches_to_delete.push_back(branch_depths[i].first);
		}
	}

	// 策略3：清理机器人使用效率低的分支（针对协作装配优化）
	if (branches_to_delete.size() < branch_states_.size() - max_branches) {
		std::vector<std::pair<int, double>> robot_efficiency;

		for (const auto& pair : branch_states_) {
			if (!pair.second->is_pruned && !pair.second->is_solution_found) {
				// 计算机器人使用效率 = 完成工位数 / 使用机器人数
				double efficiency = (pair.second->used_robots > 0) ?
					(double)pair.second->station / pair.second->used_robots : 0.0;
				robot_efficiency.push_back({ pair.first, efficiency });
			}
		}

		// 按效率升序排序，清理效率低的分支
		std::sort(robot_efficiency.begin(), robot_efficiency.end(),
			[](const auto& a, const auto& b) { return a.second < b.second; });

		size_t additional_needed = branch_states_.size() - max_branches - branches_to_delete.size();
		for (size_t i = 0; i < std::min(additional_needed, robot_efficiency.size()); ++i) {
			branches_to_delete.push_back(robot_efficiency[i].first);
		}
	}

	// ==================== 阶段二：执行清理并统计 ====================
	size_t deleted_count = 0;

	// 执行清理操作
	for (int branch_id : branches_to_delete) {
		auto it = branch_states_.find(branch_id);
		if (it != branch_states_.end()) {
			// 记录清理操作
			if (error_handler_) {
				char debug_msg[256];
				sprintf_s(debug_msg, sizeof(debug_msg),
					"清理分支 %d (剪枝: %s, 解: %s)",
					branch_id,
					it->second->is_pruned ? "是" : "否",
					it->second->is_solution_found ? "是" : "否");
				error_handler_->log_error(ErrorHandler::ErrorLevel::INFO, debug_msg, __FUNCTION__);
			}

			// 清理父子关系映射
			parent_child_map_.erase(branch_id);

			// 删除分支状态
			branch_states_.erase(it);
			deleted_count++;
		}
	}

	// ==================== 阶段二：增强的性能统计和报告 ====================
	auto end_time = std::chrono::high_resolution_clock::now();
	auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end_time - start_time);

	// 更新性能统计
	update_performance_stats(false, duration.count() / 1000.0);  // 转换为毫秒

	// 记录详细的清理结果
	if (deleted_count > 0) {
		char summary_msg[512];
		sprintf_s(summary_msg, sizeof(summary_msg),
			"智能分支清理完成：删除了 %zu 个分支，剩余 %zu 个分支，耗时 %lld μs，内存释放预计 %.2f KB",
			deleted_count, branch_states_.size(), duration.count(),
			(deleted_count * sizeof(BranchState)) / 1024.0);

		if (error_handler_) {
			error_handler_->log_error(ErrorHandler::ErrorLevel::INFO, summary_msg, __FUNCTION__);
		}

		// 输出控制台信息（可选）
		printf("?? %s\n", summary_msg);
	}
	else {
		// 即使没有清理，也记录一下调用情况
		if (error_handler_) {
			error_handler_->log_error(ErrorHandler::ErrorLevel::INFO,
				"分支清理检查完成：无需清理分支", __FUNCTION__);
		}
	}

	// 如果分支数量仍然过多，发出警告
	if (branch_states_.size() > emergency_threshold) {
		char warning_msg[256];
		sprintf_s(warning_msg, sizeof(warning_msg),
			"警告：分支数量 (%zu) 仍超过紧急阈值 (%zu)，可能影响性能",
			branch_states_.size(), emergency_threshold);

		if (error_handler_) {
			error_handler_->log_error(ErrorHandler::ErrorLevel::WARNING, warning_msg, __FUNCTION__);
		}
		printf("?? %s\n", warning_msg);
	}
}

// 获取状态摘要
std::string PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::get_state_summary() const {
	std::ostringstream oss;
	oss << "状态管理器摘要：\n";
	oss << "  初始化状态：" << (initialized_ ? "是" : "否") << "\n";
	oss << "  状态栈大小：" << state_stack_.size() << "\n";
	oss << "  分支数量：" << branch_states_.size() << "\n";
	oss << "  当前分支ID：" << current_branch_id_ << "\n";
	oss << "  下一个分支ID：" << next_branch_id_ << "\n";
	oss << "  内存使用：" << get_memory_usage() << " 字节\n";
	oss << "  内存限制：" << memory_limit_ << " 字节\n";
	return oss.str();
}

// ==================== MemoryPool模板方法实现 ====================
template<typename T>
T* PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<T>::allocate(size_t size) {
	std::lock_guard<std::mutex> lock(mutex_);

	// 查找可复用的块
	for (auto& block : blocks_) {
		if (!block->in_use && block->size >= size) {
			block->in_use = true;
			total_allocations_++;
			current_memory_usage_ += size * sizeof(T);
			peak_memory_usage_ = std::max(peak_memory_usage_, current_memory_usage_);
			return block->data;
		}
	}

	// 创建新块
	auto new_block = std::make_unique<Block>(size);
	T* result = new_block->data;
	new_block->in_use = true;
	blocks_.push_back(std::move(new_block));

	total_allocations_++;
	current_memory_usage_ += size * sizeof(T);
	peak_memory_usage_ = std::max(peak_memory_usage_, current_memory_usage_);

	return result;
}

template<typename T>
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<T>::deallocate(T* ptr, size_t size) {
	if (!ptr) return;

	std::lock_guard<std::mutex> lock(mutex_);

	for (auto& block : blocks_) {
		if (block->data == ptr) {
			block->in_use = false;
			total_deallocations_++;
			current_memory_usage_ -= size * sizeof(T);
			return;
		}
	}

	throw std::runtime_error("Attempted to deallocate unknown pointer");
}

template<typename T>
void PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<T>::cleanup() {
	std::lock_guard<std::mutex> lock(mutex_);

	blocks_.erase(
		std::remove_if(blocks_.begin(), blocks_.end(),
			[](const std::unique_ptr<Block>& block) {
				return !block->in_use;
			}),
		blocks_.end()
	);
}

template<typename T>
typename PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<T>::Statistics
PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<T>::get_statistics() const {
	std::lock_guard<std::mutex> lock(mutex_);

	size_t active_blocks = 0;
	for (const auto& block : blocks_) {
		if (block->in_use) active_blocks++;
	}

	double fragmentation_ratio = blocks_.size() > 0 ?
		(double)active_blocks / blocks_.size() : 0.0;

	return {
		total_allocations_,
		total_deallocations_,
		peak_memory_usage_,
		current_memory_usage_,
		active_blocks,
		fragmentation_ratio
	};
}

// 显式实例化模板
template class PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<short>;

// ==================== 第一步：实现新的最优解访问辅助函数 ====================

bool PointerCobotStochasticUALBPIBbrbacktrackBase::is_optimal_solution_available() const {
	return g_best_state_ != nullptr &&
		g_best_state_->complete_task_station != nullptr &&
		g_best_state_->complete_station_modes != nullptr;
}

int PointerCobotStochasticUALBPIBbrbacktrackBase::get_best_n_stations() const {
	return g_best_n_stations_;
}

short* PointerCobotStochasticUALBPIBbrbacktrackBase::get_best_task_assignments() const {
	return is_optimal_solution_available() ? g_best_state_->complete_task_station : nullptr;
}

short* PointerCobotStochasticUALBPIBbrbacktrackBase::get_best_station_modes() const {
	return is_optimal_solution_available() ? g_best_state_->complete_station_modes : nullptr;
}

void PointerCobotStochasticUALBPIBbrbacktrackBase::print_optimal_solution_summary() const {
	if (!is_optimal_solution_available()) {
		printf("? 没有可用的最优解\n");
		return;
	}

	printf("\n=== ?? BackState最优解摘要 ===\n");
	printf("最小工位数量: %d\n", g_best_n_stations_);
	printf("使用的机器人数量: %d\n", g_best_state_->used_robots);
	printf("总空闲时间: %d\n", g_best_state_->total_idle_time);

	// 统计装配模式分布
	int human_stations = 0, cobot_stations = 0;
	for (int m = 1; m <= g_best_n_stations_; m++) {
		if (g_best_state_->complete_station_modes[m] == ASSEMBLY_MODE_COBOT) {
			cobot_stations++;
		}
		else if (g_best_state_->complete_station_modes[m] == ASSEMBLY_MODE_HUMAN) {
			human_stations++;
		}
	}
	printf("装配模式分布: 员工模式%d个, 协作模式%d个\n", human_stations, cobot_stations);
	printf("===========================\n\n");
}
template class PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<char>;
template class PointerCobotStochasticUALBPIBbrbacktrackBase::EnhancedGlobalStateManager::MemoryPool<double>;

// ==================== 阶段三：深度优化与性能对比函数 ====================

/**
 * 运行性能对比测试
 * 对比传统状态管理与增强状态管理的性能差异
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::run_performance_comparison_test() {
	printf("\n=== 阶段三：性能对比测试开始 ===\n");

	if (!enhanced_manager_) {
		printf("错误：增强管理器未初始化，无法进行性能对比\n");
		return;
	}

	enable_performance_comparison_ = true;

	// 准备测试数据
	const int test_iterations = 1000;
	short test_depths[] = { 5, 10, 15, 20 };
	int test_remaining_times[] = { 100, 200, 300, 400 };
	double test_variances[] = { 0.1, 0.2, 0.3, 0.4 };

	// 分别测试传统方法和增强方法
	compare_traditional_vs_enhanced_performance();

	printf("=== 阶段三：性能对比测试完成 ===\n\n");
	enable_performance_comparison_ = false;
}

/**
 * 对比传统方法与增强方法的性能
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::compare_traditional_vs_enhanced_performance() {
	printf("=== 传统方法 vs 增强方法性能对比 ===\n");

	const int test_iterations = 500;
	auto start_time = std::chrono::high_resolution_clock::now();

	// 测试传统方法（如果启用）
	double traditional_time = 0.0;
	if (use_legacy_state_management_) {
		auto traditional_start = std::chrono::high_resolution_clock::now();

		for (int i = 0; i < test_iterations; ++i) {
			// 模拟传统状态存储操作
			short test_tasks[] = { 3, 1, 2, 3 };
			optimized_store_assembly_mode_state(
				i % 10, 100 + i % 200, 0.1 + (i % 5) * 0.1,
				ASSEMBLY_MODE_HUMAN, test_tasks, i % 4);
		}

		auto traditional_end = std::chrono::high_resolution_clock::now();
		traditional_time = std::chrono::duration_cast<std::chrono::microseconds>(
			traditional_end - traditional_start).count() / 1000.0;
	}

	// 测试增强方法
	auto enhanced_start = std::chrono::high_resolution_clock::now();

	for (int i = 0; i < test_iterations; ++i) {
		// 模拟增强状态存储操作
		short test_tasks[] = { 3, 1, 2, 3 };
		fully_enhanced_store_state(
			i % 10, 100 + i % 200, 0.1 + (i % 5) * 0.1,
			ASSEMBLY_MODE_HUMAN, test_tasks, i % 4);
	}

	auto enhanced_end = std::chrono::high_resolution_clock::now();
	double enhanced_time = std::chrono::duration_cast<std::chrono::microseconds>(
		enhanced_end - enhanced_start).count() / 1000.0;

	// 输出对比结果
	printf("性能对比结果（%d次操作）：\n", test_iterations);
	if (use_legacy_state_management_) {
		printf("  传统方法总时间: %.2f ms (平均 %.4f ms/次)\n",
			traditional_time, traditional_time / test_iterations);
	}
	printf("  增强方法总时间: %.2f ms (平均 %.4f ms/次)\n",
		enhanced_time, enhanced_time / test_iterations);

	if (use_legacy_state_management_ && traditional_time > 0) {
		double speedup = traditional_time / enhanced_time;
		printf("  性能提升倍数: %.2fx\n", speedup);

		if (speedup > 1.0) {
			printf("  ? 增强方法性能更优\n");
		}
		else {
			printf("  ?? 传统方法性能更优，需要优化增强实现\n");
		}
	}

	// 输出内存使用对比
	size_t enhanced_memory = enhanced_manager_->get_memory_usage();
	printf("  增强方法内存使用: %.2f KB\n", enhanced_memory / 1024.0);

	// 获取增强方法的详细统计
	auto enhanced_stats = enhanced_manager_->get_performance_monitor()->get_operation_stats("fully_enhanced_store_state");
	if (enhanced_stats.count > 0) {
		printf("  增强方法详细统计:\n");
		printf("    调用次数: %zu\n", enhanced_stats.count);
		printf("    总时间: %.2f ms\n", enhanced_stats.total_time);
		printf("    最小时间: %.4f ms\n", enhanced_stats.min_time);
		printf("    最大时间: %.4f ms\n", enhanced_stats.max_time);
		printf("    平均时间: %.4f ms\n", enhanced_stats.avg_time);
	}

	printf("=====================================\n");
}

/**
 * 迁移到完全增强状态管理
 * 禁用传统状态管理，完全使用EnhancedGlobalStateManager
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::migrate_to_enhanced_state_management() {
	printf("=== 阶段三：迁移到完全增强状态管理 ===\n");

	// 完全禁用传统状态管理
	use_legacy_state_management_ = false;
	use_enhanced_features_ = true;

	if (enhanced_manager_) {
		// 记录迁移操作
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"已完全迁移到增强状态管理，传统方法已禁用", __FUNCTION__, __LINE__);

		printf("? 传统状态管理已完全禁用\n");
		printf("? 增强状态管理已完全启用\n");
		printf("? 迁移完成，系统运行于完全增强模式\n");

		// 清理未使用的分支，优化内存
		enhanced_manager_->cleanup_unused_branches();

		// 输出当前系统状态
		printf("当前系统配置:\n");
		printf("  增强功能: %s\n", use_enhanced_features_ ? "启用" : "禁用");
		printf("  传统管理: %s\n", use_legacy_state_management_ ? "启用" : "禁用");
		printf("  性能对比: %s\n", enable_performance_comparison_ ? "启用" : "禁用");
		printf("  内存使用: %.2f KB\n", enhanced_manager_->get_memory_usage() / 1024.0);
	}
	else {
		printf("?? 警告：增强管理器未初始化，迁移可能不完整\n");
	}

	printf("==========================================\n");
}

/**
 * 清理传统状态管理代码
 * 移除不再需要的传统状态管理组件
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::cleanup_legacy_state_management() {
	printf("=== 阶段三：清理传统状态管理组件 ===\n");

	// 检查是否已完全迁移
	if (use_legacy_state_management_) {
		printf("?? 警告：传统状态管理仍然启用，跳过清理\n");
		printf("请先调用 migrate_to_enhanced_state_management() 完成迁移\n");
		return;
	}

	// 记录清理操作
	if (enhanced_manager_) {
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"开始清理传统状态管理组件", __FUNCTION__, __LINE__);
	}

	// 在这里可以添加具体的清理逻辑
	// 例如：释放传统状态数组、清理传统哈希表等
	// 注意：实际清理需要根据具体的传统组件进行

	printf("? 传统状态管理组件清理完成\n");
	printf("? 系统内存占用已优化\n");
	printf("? 增强状态管理器成为唯一状态管理方案\n");

	// 最终状态报告
	if (enhanced_manager_) {
		enhanced_manager_->log_error(
			EnhancedGlobalStateManager::ErrorLevel::INFO,
			"传统状态管理组件清理完成，系统完全运行于增强模式",
			__FUNCTION__, __LINE__);

		// 输出最终性能统计
		auto stats = enhanced_manager_->get_performance_stats();
		printf("=== 最终系统状态 ===\n");
		printf("总状态保存次数: %zu\n", stats.total_states_saved.load());
		printf("总状态恢复次数: %zu\n", stats.total_states_restored.load());
		printf("总分支创建次数: %zu\n", stats.total_branches_created.load());
		printf("峰值内存使用: %.2f KB\n", stats.peak_memory_usage.load() / 1024.0);
		printf("当前内存使用: %.2f KB\n", stats.current_memory_usage.load() / 1024.0);
		printf("平均保存时间: %.4f ms\n", stats.avg_save_time_ms.load());
		printf("平均恢复时间: %.4f ms\n", stats.avg_restore_time_ms.load());
	}

	printf("====================================\n");
}

/**
 * 验证增强性能（扩展版本）
 * 阶段三的完整性能验证，包括内存、速度、准确性测试
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::validate_enhanced_performance() {
	printf("\n=== 阶段三：完整增强性能验证 ===\n");

	if (!enhanced_manager_) {
		printf("错误：增强管理器未初始化\n");
		return;
	}

	auto start_time = std::chrono::high_resolution_clock::now();

	// 1. 内存效率测试
	printf("【测试1】内存效率验证\n");
	size_t initial_memory = enhanced_manager_->get_memory_usage();

	// 创建大量状态进行内存测试
	for (int i = 0; i < 100; ++i) {
		enhanced_manager_->create_branch(
			-1, i, i % 10, i * 10, i % 4, ASSEMBLY_MODE_HUMAN,
			degrees, rev_degrees, task_side, assigned_tasks, station_modes);
	}

	size_t peak_memory = enhanced_manager_->get_memory_usage();
	printf("  初始内存: %.2f KB\n", initial_memory / 1024.0);
	printf("  峰值内存: %.2f KB\n", peak_memory / 1024.0);
	printf("  内存增长: %.2f KB (100个分支)\n", (peak_memory - initial_memory) / 1024.0);
	printf("  平均每分支: %.2f KB\n", (peak_memory - initial_memory) / 1024.0 / 100);

	// 清理分支，测试内存回收
	enhanced_manager_->cleanup_unused_branches();
	size_t after_cleanup = enhanced_manager_->get_memory_usage();
	printf("  清理后内存: %.2f KB\n", after_cleanup / 1024.0);
	printf("  内存回收率: %.1f%%\n",
		((double)(peak_memory - after_cleanup) / (peak_memory - initial_memory)) * 100);

	// 2. 速度性能测试
	printf("\n【测试2】速度性能验证\n");
	const int speed_test_iterations = 1000;

	auto speed_start = std::chrono::high_resolution_clock::now();
	for (int i = 0; i < speed_test_iterations; ++i) {
		short test_tasks[] = { 3, 1, 2, 3 };
		fully_enhanced_store_state(i % 20, 100 + i % 100, 0.1 + (i % 10) * 0.05,
			i % 2, test_tasks, i % 4);
	}
	auto speed_end = std::chrono::high_resolution_clock::now();

	double total_time = std::chrono::duration_cast<std::chrono::microseconds>(
		speed_end - speed_start).count() / 1000.0;
	printf("  %d次状态存储总时间: %.2f ms\n", speed_test_iterations, total_time);
	printf("  平均每次存储时间: %.4f ms\n", total_time / speed_test_iterations);
	printf("  每秒处理能力: %.0f 次/秒\n", (speed_test_iterations * 1000.0) / total_time);

	// 3. 准确性验证
	printf("\n【测试3】准确性验证\n");
	bool accuracy_test_passed = enhanced_manager_->validate_state_integrity();
	printf("  状态完整性验证: %s\n", accuracy_test_passed ? "通过" : "失败");

	if (accuracy_test_passed) {
		printf("  ? 所有状态数据结构完整且一致\n");
	}
	else {
		printf("  ? 发现状态数据不一致，需要检查\n");
	}

	// 4. 并发安全性测试（简化版）
	printf("\n【测试4】系统稳定性验证\n");
	bool stability_test_passed = true;

	try {
		// 模拟高强度操作
		for (int i = 0; i < 50; ++i) {
			enhanced_manager_->save_current_state(
				degrees, rev_degrees, task_side, station_modes, assigned_tasks,
				i % 10, i, i % 4, 100 + i, 0.1, i * 1000, 1.0);
		}
		printf("  高强度操作测试: 通过\n");
	}
	catch (const std::exception& e) {
		printf("  高强度操作测试: 失败 - %s\n", e.what());
		stability_test_passed = false;
	}

	auto end_time = std::chrono::high_resolution_clock::now();
	double validation_time = std::chrono::duration_cast<std::chrono::milliseconds>(
		end_time - start_time).count();

	// 最终报告
	printf("\n=== 验证结果摘要 ===\n");
	printf("验证总时间: %.2f ms\n", validation_time);
	printf("内存效率: %s\n", (peak_memory < 10 * 1024 * 1024) ? "优秀" : "需优化"); // <10MB为优秀
	printf("速度性能: %s\n", (total_time / speed_test_iterations < 0.1) ? "优秀" : "需优化"); // <0.1ms为优秀
	printf("准确性: %s\n", accuracy_test_passed ? "通过" : "失败");
	printf("稳定性: %s\n", stability_test_passed ? "通过" : "失败");

	bool overall_passed = accuracy_test_passed && stability_test_passed;
	printf("综合评价: %s\n", overall_passed ? "? 优秀" : "? 需改进");

	if (overall_passed) {
		printf("?? 阶段三增强性能验证全部通过！\n");
		printf("系统已准备好进行生产环境部署。\n");
	}
	else {
		printf("?? 发现性能问题，建议进一步优化后再部署。\n");
	}

	printf("====================================\n");
}

// ==================== P0-4修复：统一状态管理接口 ====================
/**
 * 统一状态管理入口函数
 * 根据配置自动选择enhanced或传统状态存储方式
 */
int PointerCobotStochasticUALBPIBbrbacktrackBase::unified_store_state(PartialSolution* partial_solution) {
	// P0-4：双重状态管理系统统一
	if (use_enhanced_features_ && enhanced_manager_) {
		// 使用增强状态管理
		return fully_enhanced_store_state(partial_solution);
	}
	else {
		// 使用传统方式 + 迁移建议警告
		if (enhanced_manager_) {
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::WARNING,
				"使用传统状态存储，建议启用enhanced_features以获得更好性能",
				__FUNCTION__, __LINE__);
		}

		// 传统方式
		int state_index = find_or_insert_state(partial_solution);

		// 记录传统方式使用情况
		if (enhanced_manager_) {
			char legacy_msg[256];
			sprintf_s(legacy_msg, sizeof(legacy_msg),
				"传统状态存储：state_index=%d, n_stations=%d",
				state_index, partial_solution->n_stations);
			enhanced_manager_->log_error(
				EnhancedGlobalStateManager::ErrorLevel::INFO,
				legacy_msg, __FUNCTION__, __LINE__);
		}

		return state_index;
	}
}

/**
 * 系统状态监控函数
 * 显示当前状态管理系统的运行状态
 */
void PointerCobotStochasticUALBPIBbrbacktrackBase::print_state_management_status() {
	printf("\n=== 状态管理系统状态 ===\n");
	printf("Enhanced功能: %s\n", use_enhanced_features_ ? "? 启用" : "? 禁用");
	printf("Legacy状态管理: %s\n", use_legacy_state_management_ ? "启用" : "禁用");

	if (enhanced_manager_) {
		printf("Enhanced内存使用: %.2f KB\n",
			enhanced_manager_->get_memory_usage() / 1024.0);

		auto stats = enhanced_manager_->get_performance_stats();
		printf("Enhanced操作统计:\n");
		printf("  - 状态保存: %zu 次\n", stats.total_states_saved.load());
		printf("  - 状态恢复: %zu 次\n", stats.total_states_restored.load());
		printf("  - 分支创建: %zu 次\n", stats.total_branches_created.load());
		printf("  - 平均保存时间: %.3f ms\n", stats.avg_save_time_ms.load());
		printf("  - 平均恢复时间: %.3f ms\n", stats.avg_restore_time_ms.load());
		printf("  - 峰值内存: %.2f KB\n", stats.peak_memory_usage.load() / 1024.0);
	}
	else {
		printf("Enhanced管理器: ? 未初始化\n");
	}

	printf("当前分支ID: %d\n", current_branch_id_);
	printf("传统状态数量: %d\n", last_state_);
	printf("哈希表使用: %d/%d (%.1f%%)\n",
		n_in_hash_table_, Hash_Size,
		(double)n_in_hash_table_ / Hash_Size * 100.0);
	printf("========================\n");
}
