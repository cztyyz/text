#include <stdio.h>
#include <stdlib.h> 
#include <time.h>
#include <assert.h>
#include <memory.h>
#include <math.h>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <queue>
#include <map>
#include <functional>
#include <windows.h>
#include <random>
#include <limits>
#include <mutex>
#include <unordered_map>
#include <chrono>
#include <memory>
#include <algorithm>

#define State_Space 15000000 

// 装配模式常量定义
#define ASSEMBLY_MODE_UNDETERMINED -1  // 工位模式未确定
#define ASSEMBLY_MODE_HUMAN        0   // 员工模式
#define ASSEMBLY_MODE_COBOT        1   // 协作模式

// ==================== 阶段一：分层过滤基础数据结构 ====================

// 工位解决方案结构体
struct StationSolution {
	std::vector<int> assigned_tasks;      // 分配的任务列表
	int assembly_mode;                    // 装配模式
	int total_time;                       // 总执行时间
	double total_variance;                // 总方差
	int idle_time;                        // 空闲时间
	double evaluation_score;              // 评价分数

	// 构造函数
	StationSolution() : assembly_mode(ASSEMBLY_MODE_UNDETERMINED),
		total_time(0), total_variance(0.0),
		idle_time(0), evaluation_score(0.0) {
	}

	// 拷贝构造函数
	StationSolution(const StationSolution& other)
		: assigned_tasks(other.assigned_tasks),
		assembly_mode(other.assembly_mode),
		total_time(other.total_time),
		total_variance(other.total_variance),
		idle_time(other.idle_time),
		evaluation_score(other.evaluation_score) {
	}
};

// 搜索状态结构体（用于MCBFS）
struct LayeredSearchState {
	int station;                          // 当前工位号
	std::vector<int> task_assignment;     // 任务到工位的分配映射
	std::vector<int> station_modes;       // 各工位的装配模式
	int used_robots;                      // 已使用的机器人数量
	double lower_bound;                   // 下界估计
	std::vector<int> remaining_tasks;     // 剩余未分配任务

	// 构造函数
	LayeredSearchState() : station(1), used_robots(0), lower_bound(0.0) {}

	// 拷贝构造函数
	LayeredSearchState(const LayeredSearchState& other)
		: station(other.station),
		task_assignment(other.task_assignment),
		station_modes(other.station_modes),
		used_robots(other.used_robots),
		lower_bound(other.lower_bound),
		remaining_tasks(other.remaining_tasks) {
	}
};

// ==================== 理论完整实现：核心数据结构 ====================

/**
 * 任务组合结构
 * 用于表示一个工位内的任务组合及其相关信息
 */
struct TaskCombination {
	std::vector<int> tasks;           // 任务列表
	int total_time;                   // 总执行时间
	double total_variance;            // 总方差
	int idle_time;                    // 空闲时间
	bool is_feasible;                 // 是否可行

	// 构造函数
	TaskCombination() : total_time(0), total_variance(0.0), idle_time(0), is_feasible(false) {}

	// 拷贝构造函数
	TaskCombination(const TaskCombination& other)
		: tasks(other.tasks),
		total_time(other.total_time),
		total_variance(other.total_variance),
		idle_time(other.idle_time),
		is_feasible(other.is_feasible) {
	}
};

/**
 * 工位度量信息结构
 * 用于计算任务组合的各种度量指标
 */
struct StationMetrics {
	int execution_time;               // 执行时间
	double variance;                  // 方差
	int idle_time;                    // 空闲时间
	double effective_time;            // 有效时间 = execution_time + z_alpha * sqrt(variance)

	// 构造函数
	StationMetrics() : execution_time(0), variance(0.0), idle_time(0), effective_time(0.0) {}

	// 拷贝构造函数
	StationMetrics(const StationMetrics& other)
		: execution_time(other.execution_time),
		variance(other.variance),
		idle_time(other.idle_time),
		effective_time(other.effective_time) {
	}
};

/**
 * 工位分配结构
 * 表示一个完整工位的任务分配和相关信息
 */
struct StationAssignment {
	std::vector<int> assigned_tasks;  // 分配的任务列表
	int assembly_mode;                // 装配模式
	int station_time;                 // 工位时间
	double station_variance;          // 工位方差
	int idle_time;                    // 工位空闲时间

	// 构造函数
	StationAssignment() : assembly_mode(0), station_time(0), station_variance(0.0), idle_time(0) {}

	// 拷贝构造函数
	StationAssignment(const StationAssignment& other)
		: assigned_tasks(other.assigned_tasks),
		assembly_mode(other.assembly_mode),
		station_time(other.station_time),
		station_variance(other.station_variance),
		idle_time(other.idle_time) {
	}
};

// ==================== 理论完整实现：前置声明 ====================

class TaskCombinationGenerator;

#ifndef __BackState__
#define __BackState__
typedef struct BackState {
public:
	int n_stations;
	short ns_lb;
	char open;
	short* assigned_tasks;
	char* assigned_tasks_side;
	// 装配模式分支扩展字段
	short* station_modes;      // 工位装配模式：-1=未确定, 0=员工模式, 1=协作模式
	int used_robots;           // 已使用的机器人数量

	// ==================== 完整状态直接存储（去除回溯） ====================
	// 完整的任务状态数组（每个状态都存储完整信息，不依赖回溯）
	short* complete_degrees;      // 完整的任务度数状态[1..n_tasks]
	short* complete_rev_degrees;  // 完整的反向度数状态[1..n_tasks]
	char* complete_task_side;     // 完整的任务分配状态[1..n_tasks]

	// 完整的解信息（直接存储，无需重建）
	short* complete_task_station; // 完整的任务-工位分配[1..n_tasks]
	short* complete_station_modes; // 完整的工位装配模式[1..max_stations]

	// 累积信息（直接存储，无需计算）
	int total_idle_time;          // 累积空闲时间
	unsigned int complete_hash;   // 完整状态哈希值

	// 构造函数：初始化指针为nullptr
	BackState() {
		complete_degrees = nullptr;
		complete_rev_degrees = nullptr;
		complete_task_side = nullptr;
		complete_task_station = nullptr;
		complete_station_modes = nullptr;
		assigned_tasks = nullptr;
		assigned_tasks_side = nullptr;
		station_modes = nullptr;
	}

	// 析构函数：释放内存
	~BackState() {
		delete[] complete_degrees;
		delete[] complete_rev_degrees;
		delete[] complete_task_side;
		delete[] complete_task_station;
		delete[] complete_station_modes;
		delete[] assigned_tasks;
		delete[] assigned_tasks_side;
		delete[] station_modes;
	}
}BackState;
#endif


#ifndef __BacktrackInformation__
#define __BacktrackInformation__
typedef struct BacktrackInformation {
	~BacktrackInformation() {
		delete[] degrees;
		delete[] rev_degrees;
		delete[] task_side;
		delete[] station_modes;  // 新增：释放工位模式数组
	}
	int idle_time;
	unsigned int hash_value;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	// 装配模式分支扩展字段
	short* station_modes;      // 工位装配模式数组
	int used_robots;           // 已使用的机器人数量
	int n_stations;            // 工位数量（修复编译错误）
} BacktrackInformation;
#endif


#ifndef __PartialSolution__
#define __PartialSolution__
typedef struct PartialSolution {
public:
	PartialSolution() {
		// 装配模式分支：初始化工位模式数组为nullptr
		station_modes = nullptr;
		used_robots = 0;
	}
	~PartialSolution() {
		// 装配模式分支：释放工位模式数组
		delete[] station_modes;
	}
	double state_score;
	int n_stations;
	short ns_lb;
	int idle_time;
	int previous;
	char open;
	unsigned int hash_value;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	short* assigned_tasks;
	// 装配模式分支扩展字段
	short* station_modes;      // 工位装配模式：-1=未确定, 0=员工模式, 1=协作模式
	int used_robots;           // 已使用的机器人数量
}PartialSolution;
#endif


#ifndef __hash_record__
#define __hash_record__
typedef struct hash_record {
	int state_index;
} hash_record;
#endif


#ifndef __heap_record__
#define __heap_record__
typedef struct heap_record {
	double state_score;
	int state_index;
} heap_record;
#endif


#ifndef __PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase__
#define __PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase__
#include "../../EvoloCpp/core/Algorithm.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
#include "../../EvoloCpp/core/Solution.h"  
class PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase : public SwarmRoot {
public:
	CobotStochasticUALBPIBbrbacktrackBase* problem_;
	double z_alpha;
	int n_tasks;
	int ct;
	int robot_type;
	int limit_of_robots;
	std::vector<std::vector<int>>tp;      //操作时间平均值
	std::vector<std::vector<double>> vp;  //操作时间方差
	char** imm_precedence_matrix;
	char** all_precedence_matrix;
	short* n_successors;
	short* n_predecessors;
	short** predecessors;
	short** successors;
	// 二元分支：装配模式感知的支配关系矩阵在 problem 类中定义
	// 通过 problem_->dominates_Human, problem_->dominates_Cobot 等访问
	int* positional_weight;
	int* rev_positional_weight;
	int* hash_values;
	int lb1_values_;
	int lb2_values_;
	int lb3_values_;
	int* human_descending_order;
	int* human_sorted_task_times;
	int* cobot_descending_order;
	int* cobot_sorted_task_times;

	// 为t[]数组创建的降序排列（用于下界计算）
	int* lb_descending_order;      // 下标从1开始，与descending_order[i]的使用方式一致
	int* lb_sorted_task_times;     // 下标从1开始

	// 直接继承problem_中的t[]和v[]数组，避免每次使用时都要使用problem_->
	int* t;      // 松弛后的平均操作时间
	double* v;   // 松弛后的操作时间方差

	BackState* states_;
	heap_record** cbfs_heaps_;
	heap_record* bfs_heap_;
	hash_record* hash_table_;
	int* heap_sizes_;
	int first_state_;
	int last_state_;
	int state_status_;
	char state_space_exceeded_;
	char search_strategy_;
	int beam_time_num_;
	int beam_width_;
	int n_in_hash_table_;
	int selected_station_;

	int ns_ub_;
	char optimality_verified_;
	int num_of_generated_states_;
	int num_of_explored_states_;
	int num_of_stored_states_;
	double hoffman_computing_time_;
	double best_first_computing_time_;
	double breadth_first_computing_time_;
	double beam_search_computing_time_;
	PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase(CobotStochasticUALBPIBbrbacktrackBase* problem);
	~PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase();
	void initialize_bbr_memory();
	void free_bbr_memory();
	void store_state(PartialSolution* partial_solution);
	BacktrackInformation* get_partial_solution_information(int state_index);
	int find_or_insert_state(PartialSolution* partial_solution);
	int select_best_state_return_index();
	int delete_min_state(int m);
	void insert_into_hash_table_and_store_state(int m, PartialSolution* partial_solution, int add_to_states);
	void sift_up_state(int m, int k);
	void sift_down_state(int m, int k);
};
#endif


#ifndef __PointerCobotStochasticUALBPIBbrbacktrackBase__
#define __PointerCobotStochasticUALBPIBbrbacktrackBase__
#include "../../EvoloCpp/util/PseudoRandom.h"  
#include "../../EvoloCpp/core/Solution.h"  
#include "../../EvoloCpp/operators/Selection.h"  
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
#include "StochasticALBPI_lower_bounding.h"
#include "../../EvoloCppSALBPI/problem/singleobjective/bin_packing_Bbr.h"
#include <atomic>
#include <memory>
#include <chrono>

// 前置声明 - 移除重复定义，使用标准库中的定义

class PointerCobotStochasticUALBPIBbrbacktrackBase :public PointerCobotStochasticUALBPIBbrbacktrackBaseMemoryBase {
public:
	double max_seconds_;
	int bin_pack_flag_;
	int bin_pack_lb_;
	int max_n_full_loads_;
	PartialSolution* partial_solution;
	RouletteWheelSelection* roulette_wheel_selection_;
	PointerStochasticALBPILowerBounding* lower_bounding_;
	PointerBinPackingBBR* bin_packing_bbr_;

	short* list_of_items;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	short* eligible_tasks;
	short* assigned_tasks;
	int state_index;
	short station;
	int idle_time;
	int previous;
	int n_full_loads;
	unsigned int hash_value;
	double* task_probability;
	double* rev_task_probability;
	double* normalized_task_probability;
	double* rev_normalized_task_probability;

	// 装配模式分支相关变量
	short* station_modes;      // 当前状态的工位模式数组
	int used_robots;           // 当前已使用的机器人数量	

	// ==================== 二元分支修复：模式标记变量 ====================
	// 用于标记当前展开的装配模式（Human或Cobot）
	// 在主循环双调用obtain_loads时设置，递归过程中自动继承
	// 修复日期：2024年12月（重启项目后）
	int current_assembly_mode_;  // 当前展开的装配模式：ASSEMBLY_MODE_HUMAN(0) 或 ASSEMBLY_MODE_COBOT(1)

	// ==================== 缺失变量修复 ====================
	int n_stations_ub;         // 工位数上界
	int n_stations_lb;         // 工位数下界
	int* descending_order;     // 降序排列数组
	int n_unassigned;          // 未分配任务数量
	short ns_lb;               // 下界值

	// ==================== 阶段六：MCBFS策略集成相关变量 ====================
	double lambda_penalty_;    // 状态评分中的未分配任务惩罚系数（默认0.02）
	double assembly_mode_bonus_; // 协作模式的评分奖励系数

	// ==================== 第三步：完全移除Solution依赖 - BackState最优解管理 ====================
	// ? 已完全替换原有g_best_系统，使用高效的原生数据结构

	BackState* g_best_state_;        // 使用BackState存储完整的最优解信息
	int g_best_n_stations_;          // 最优工位数量（用于快速比较和剪枝）

	// ==================== 阶段一：融合管理器成员变量 ====================
	std::unique_ptr<EnhancedGlobalStateManager> enhanced_manager_;  // 增强的状态管理器
	bool use_enhanced_features_;                                     // 渐进式功能开关

	// ==================== 阶段三：传统代码清理控制 ====================
	bool use_legacy_state_management_;                              // 传统状态管理开关（阶段三设为false）
	bool enable_performance_comparison_;                            // 性能对比验证开关

	// 最优解访问辅助函数
	bool is_optimal_solution_available() const;
	int get_best_n_stations() const;
	short* get_best_task_assignments() const;
	short* get_best_station_modes() const;
	void print_optimal_solution_summary() const;

	PointerCobotStochasticUALBPIBbrbacktrackBase(CobotStochasticUALBPIBbrbacktrackBase* problem, double max_seconds = 180, int bin_pack_lb = 1, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~PointerCobotStochasticUALBPIBbrbacktrackBase();
	void run_branch_bound_and_remember(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void best_first_search(int ns_ub_copy);
	void breadth_first_search(int ns_ub_copy);

	// ==================== 基础评价函数 ====================
	double calculate_basic_state_score(int n_unassigned, int idle_time, int station, int ns_lb);

	// ==================== 完整状态计算辅助函数（去除回溯） ====================
	void calculate_complete_task_station_mapping(PartialSolution* solution, short* task_station);
	void calculate_complete_station_modes_mapping(PartialSolution* solution, short* station_modes);
	void copy_complete_state_arrays(PartialSolution* solution, BackState* state);

	void initialize_bbr_strategy();
	void free_bbr_strategy();
	//void obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var, short* station_modes, int used_robots);
	void obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var, short* station_modes, int used_robots);
	//void obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var, short* station_modes, int used_robots);
	//void obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);	
	int check_state(int state_index);
	void update_best_solution(int state_index);
	int check_best_solution();
	void generate_quality_indicators();

	// ==================== 阶段五：解的构建与验证函数 ====================
	void rebuild_solution_with_assembly_modes(int state_index, short* task_station, short* station_modes);
	int validate_assembly_mode_constraints(short* task_station, short* station_modes, int n_stations);
	void print_solution_with_assembly_modes();
	void output_detailed_solution_report();

	// LB6相关函数
	int calculate_lb6_simplified(short* list_of_items);
	int calculate_lb6(short* list_of_items);

	// 人机协作模式下的下界计算函数
	int calculate_lb1(short* list_of_items);
	int calculate_lb2(short* list_of_items);
	int calculate_lb3(short* list_of_items);
	int calculate_lb1_lb2_lb3(short* list_of_items);

	// 装配模式分支相关函数
	bool check_robot_constraint(int used_robots, int station_mode);
	void initialize_station_modes(short* modes, int max_stations);
	void copy_station_modes(short* dest, short* src, int n_stations);

	// P1级别修复：增强的装配模式分支创建函数
	void create_station_branch_with_robot_constraint(int depth, int remaining_time, double total_var,
		int assembly_mode, short* current_station_tasks, int current_used_robots);

	// 阶段四：状态哈希与比较优化函数
	unsigned int calculate_assembly_mode_hash(short* station_modes, int n_stations, int used_robots);
	bool compare_assembly_modes_optimized(short* modes1, short* modes2, int n_stations1, int n_stations2, int robots1, int robots2);
	unsigned int enhanced_state_hash(short* degrees, short* rev_degrees, short* station_modes, int n_stations, int used_robots);
	bool states_equivalent_with_assembly_modes(BacktrackInformation* info1, PartialSolution* solution2);
	unsigned int calculate_partial_solution_hash(uint64_t base_hash, int depth, short* assigned_tasks);

	// 阶段六：完整的剪枝规则集成函数
	bool apply_assembly_mode_pruning_rules(int depth, int remaining_time, double total_var, int assembly_mode, short* current_station_tasks, int current_used_robots);
	bool check_time_feasibility_with_assembly_mode(short* tasks, int assembly_mode, int remaining_time, double total_var);
	bool check_lower_bound_with_assembly_mode(int depth, int assembly_mode, int current_used_robots);
	bool check_dominance_with_assembly_mode(int depth, int assembly_mode, int current_used_robots);
	bool is_dominated_by_assembly_mode_state(PartialSolution* current, BacktrackInformation* existing);
	void optimized_store_assembly_mode_state(int depth, int remaining_time, double total_var, int assembly_mode, short* current_station_tasks, int current_used_robots);
	void create_complete_assembly_mode_state(int depth, int remaining_time, double total_var, int assembly_mode, short* current_station_tasks, int current_used_robots);

	// ==================== P2级别优化：状态管理器类 ====================
	/**
	 * 增强的全局状态管理器 - 集成GlobalStateManager核心功能
	 * 解决全局变量共享问题，支持多分支状态管理
	 */
	class EnhancedGlobalStateManager {
	public:
		/**
		 * 增强的错误处理器
		 * 提供分级错误日志和异常安全机制
		 */
		class ErrorHandler {
		public:
			enum class ErrorLevel {
				INFO,
				WARNING,
				ERROR,
				CRITICAL
			};

		private:
			static std::vector<std::string> error_log_;
			static size_t max_log_size_;
			static std::mutex error_mutex_;

		public:
			static void log_error(ErrorLevel level, const std::string& message,
				const std::string& function = "", int line = 0);
			static std::vector<std::string> get_error_log();
			static void clear_error_log();
			static void set_max_log_size(size_t size);
		};

		/**
		 * 性能监控器
		 * 提供详细的性能统计和分析
		 */
		class PerformanceMonitor {
		private:
			struct OperationStats {
				size_t call_count;
				double total_time_ms;
				double min_time_ms;
				double max_time_ms;
				double avg_time_ms;

				OperationStats() : call_count(0), total_time_ms(0.0),
					min_time_ms(std::numeric_limits<double>::max()),
					max_time_ms(0.0), avg_time_ms(0.0) {
				}

				void update(double time_ms) {
					call_count++;
					total_time_ms += time_ms;
					min_time_ms = std::min(min_time_ms, time_ms);
					max_time_ms = std::max(max_time_ms, time_ms);
					avg_time_ms = total_time_ms / call_count;
				}
			};

			std::unordered_map<std::string, OperationStats> operation_stats_;
			std::mutex stats_mutex_;

		public:
			class Timer {
			private:
				std::chrono::high_resolution_clock::time_point start_time_;
				std::string operation_name_;
				PerformanceMonitor* monitor_;

			public:
				Timer(const std::string& operation_name, PerformanceMonitor* monitor);
				~Timer();
			};

			void record_operation(const std::string& operation_name, double time_ms);
			OperationStats get_operation_stats(const std::string& operation_name) const;
			void reset_stats();
			void print_performance_report() const;
		};

		/**
		 * 内存池管理器
		 * 提供高效的内存分配和回收
		 */
		template<typename T>
		class MemoryPool {
		private:
			struct Block {
				T* data;
				size_t size;
				bool in_use;

				Block(size_t s) : size(s), in_use(false) {
					data = new T[s];
				}

				~Block() {
					delete[] data;
				}
			};

			std::vector<std::unique_ptr<Block>> blocks_;
			std::mutex mutex_;
			size_t total_allocations_;
			size_t total_deallocations_;
			size_t peak_memory_usage_;
			size_t current_memory_usage_;

		public:
			MemoryPool() : total_allocations_(0), total_deallocations_(0),
				peak_memory_usage_(0), current_memory_usage_(0) {
			}

			T* allocate(size_t size);
			void deallocate(T* ptr, size_t size);
			void cleanup();

			struct Statistics {
				size_t total_allocations;
				size_t total_deallocations;
				size_t peak_memory_usage;
				size_t current_memory_usage;
				size_t active_blocks;
				double fragmentation_ratio;
			};

			Statistics get_statistics() const;
		};

		/**
		 * 状态快照结构体 - 存储完整的算法状态信息
		 */
		struct StateSnapshot {
			// 基本状态信息
			int n_tasks;
			int max_stations;
			int depth;
			int station;
			int idle_time;
			int used_robots;

			// 任务状态数组
			std::vector<short> degrees;          // 任务前驱度数
			std::vector<short> rev_degrees;      // 任务后继度数
			std::vector<char> task_side;         // 任务分配侧
			std::vector<short> assigned_tasks;   // 已分配任务列表
			std::vector<short> station_modes;    // 工位装配模式

			// 辅助状态信息
			std::vector<short> eligible_tasks;   // 可行任务列表
			std::vector<double> task_probability; // 任务选择概率

			// 状态元数据
			uint64_t hash_value;                // 状态哈希值
			double state_score;                 // 状态评分
			double total_variance;              // 累积方差

			// 构造函数
			StateSnapshot(int n_tasks, int max_stations);

			// 拷贝构造函数
			StateSnapshot(const StateSnapshot& other);

			// 赋值操作符
			StateSnapshot& operator=(const StateSnapshot& other);

			// 析构函数
			~StateSnapshot() = default;

			// 状态比较
			bool equals(const StateSnapshot& other) const;

			// 状态验证
			bool is_valid() const;
		};

		/**
		 * 分支状态信息 - 支持多分支管理
		 */
		struct BranchState {
			int branch_id;
			int parent_branch_id;
			int depth;
			int station;
			int idle_time;
			int used_robots;

			// 状态数据
			std::vector<short> degrees;
			std::vector<short> rev_degrees;
			std::vector<char> task_side;
			std::vector<short> assigned_tasks;
			std::vector<short> station_modes;

			// 装配模式特定信息
			int assembly_mode;
			bool has_robot_constraint;
			double collaboration_benefit;

			// 状态元数据
			uint64_t hash_value;
			double state_score;
			double total_variance;

			// 分支统计
			int child_branches_count;
			bool is_pruned;
			bool is_solution_found;

			BranchState(int n_tasks, int max_stations);
			BranchState(const BranchState& other);
			BranchState& operator=(const BranchState& other);

			void copy_from_arrays(const short* deg, const short* rev_deg,
				const char* t_side, const short* a_tasks,
				const short* s_modes, int n_tasks);

			void copy_to_arrays(short* deg, short* rev_deg, char* t_side,
				short* a_tasks, short* s_modes, int n_tasks) const;

			bool is_valid() const;
		};

		/**
		 * 性能统计信息
		 */
		struct PerformanceStats {
			size_t total_states_saved;
			size_t total_states_restored;
			size_t total_branches_created;
			double avg_save_time_ms;
			double avg_restore_time_ms;
			size_t peak_memory_usage;
			size_t current_memory_usage;

			PerformanceStats() : total_states_saved(0), total_states_restored(0),
				total_branches_created(0), avg_save_time_ms(0.0),
				avg_restore_time_ms(0.0), peak_memory_usage(0),
				current_memory_usage(0) {
			}
		};

		// 内部数据结构
		std::vector<StateSnapshot*> state_stack_;
		int max_stack_size_;

		// 分支状态管理
		std::map<int, BranchState*> branch_states_;

		// 性能统计
		PerformanceStats performance_stats_;

		// 私有辅助函数
		BranchState* create_branch_state(
			int branch_id, int parent_id, int station, int task_count,
			int depth, int used_robots, int remaining_time,
			const short* degrees, const short* rev_degrees,
			const char* task_side, const short* station_modes,
			const short* assigned_tasks
		);

	private:
		// 核心参数
		int n_tasks_;
		int max_stations_;

		// 状态栈管理
		std::vector<std::unique_ptr<StateSnapshot>> state_stack_;
		int current_branch_id_;

		// 分支状态映射表
		std::map<int, std::unique_ptr<BranchState>> branch_states_;
		std::map<int, std::vector<int>> parent_child_map_;  // 父子分支映射
		int next_branch_id_;

		// 性能监控
		PerformanceStats performance_stats_;

		// 内存管理
		bool initialized_;
		size_t memory_limit_;

		// ==================== 集成的组件实例 ====================
		// 错误处理器实例
		std::unique_ptr<ErrorHandler> error_handler_;

		// 性能监控器实例
		std::unique_ptr<PerformanceMonitor> performance_monitor_;

		// 内存池实例
		std::unique_ptr<MemoryPool<short>> short_pool_;
		std::unique_ptr<MemoryPool<char>> char_pool_;
		std::unique_ptr<MemoryPool<double>> double_pool_;

		// 内部辅助函数
		std::unique_ptr<BranchState> create_branch_state(
			int branch_id, int parent_branch_id, int depth, int station,
			int idle_time, int used_robots, int assembly_mode,
			const short* degrees, const short* rev_degrees,
			const char* task_side, const short* assigned_tasks,
			const short* station_modes);

		bool validate_branch_state(const BranchState* state) const;
		void update_performance_stats(bool is_save_operation, double time_ms);
		void cleanup_expired_branches();

	public:
		// 构造函数和析构函数
		EnhancedGlobalStateManager(int n_tasks, int max_stations);
		~EnhancedGlobalStateManager();

		// 禁用拷贝构造和赋值
		EnhancedGlobalStateManager(const EnhancedGlobalStateManager&) = delete;
		EnhancedGlobalStateManager& operator=(const EnhancedGlobalStateManager&) = delete;

		// 基本状态管理
		bool save_current_state(
			const short* degrees, const short* rev_degrees, const char* task_side,
			const short* assigned_tasks, const short* station_modes,
			int depth, int station, int idle_time, int used_robots,
			double total_variance = 0.0, uint64_t hash_value = 0, double state_score = 0.0);

		bool restore_state(
			short* degrees, short* rev_degrees, char* task_side,
			short* assigned_tasks, short* station_modes,
			int& depth, int& station, int& idle_time, int& used_robots,
			double& total_variance, uint64_t& hash_value, double& state_score);

		bool restore_to_depth(int target_depth,
			short* degrees, short* rev_degrees, char* task_side,
			short* assigned_tasks, short* station_modes,
			int& depth, int& station, int& idle_time, int& used_robots);

		// 分支管理
		int create_branch(int parent_branch_id, int depth, int station,
			int idle_time, int used_robots, int assembly_mode,
			const short* degrees, const short* rev_degrees,
			const char* task_side, const short* assigned_tasks,
			const short* station_modes);

		bool delete_branch(int branch_id);
		bool switch_to_branch(int branch_id);

		// 状态恢复
		bool restore_branch_state(int branch_id,
			short* degrees, short* rev_degrees, char* task_side,
			short* assigned_tasks, short* station_modes);

		bool restore_parent_state(int child_branch_id,
			short* degrees, short* rev_degrees, char* task_side,
			short* assigned_tasks, short* station_modes);

		// 状态查询
		bool has_saved_state(int branch_id = -1) const;
		size_t get_state_count(int branch_id = -1) const;
		const StateSnapshot* peek_current_state(int branch_id = -1) const;
		bool branch_exists(int branch_id) const;
		const BranchState* get_branch_state(int branch_id) const;
		std::vector<int> get_child_branches(int parent_branch_id) const;
		std::vector<int> get_all_branches() const;
		int get_current_branch_id() const { return current_branch_id_; }

		// 分支树操作
		std::vector<int> get_branch_path(int branch_id) const;
		int find_common_ancestor(int branch_id1, int branch_id2) const;
		bool is_ancestor(int ancestor_id, int descendant_id) const;

		// 状态验证
		bool validate_state_integrity() const;
		bool validate_branch_consistency(int branch_id) const;
		bool validate_all_branches() const;
		bool validate_branch_tree_integrity() const;

		// 性能监控
		const PerformanceStats& get_performance_stats() const;
		void reset_performance_stats();

		// 内存管理
		void optimize_memory_usage();
		size_t get_memory_usage() const;
		void set_memory_limit(size_t limit_bytes);
		void cleanup_unused_branches();

		// 调试和诊断
		void print_state_info(int branch_id = -1) const;
		void print_all_branches_info() const;
		void print_branch_tree() const;
		void print_branch_info(int branch_id) const;
		std::string get_state_summary() const;
		std::string get_branch_summary(int branch_id) const;

		// 检查是否已初始化
		bool is_initialized() const { return initialized_; }

		// ==================== 集成组件访问器 ====================
		// 获取错误处理器
		ErrorHandler* get_error_handler() { return error_handler_.get(); }

		// 获取性能监控器
		PerformanceMonitor* get_performance_monitor() { return performance_monitor_.get(); }

		// 获取内存池
		MemoryPool<short>* get_short_pool() { return short_pool_.get(); }
		MemoryPool<char>* get_char_pool() { return char_pool_.get(); }
		MemoryPool<double>* get_double_pool() { return double_pool_.get(); }

		// 集成的错误处理方法
		void log_error(ErrorHandler::ErrorLevel level, const std::string& message,
			const std::string& function = "", int line = 0) {
			if (error_handler_) {
				error_handler_->log_error(level, message, function, line);
			}
		}

		// 集成的性能监控方法
		void record_operation(const std::string& operation_name, double time_ms) {
			if (performance_monitor_) {
				performance_monitor_->record_operation(operation_name, time_ms);
			}
		}

		// 异常处理
		class StateManagerException : public std::exception {
		private:
			std::string message_;
		public:
			explicit StateManagerException(const std::string& message) : message_(message) {}
			const char* what() const noexcept override { return message_.c_str(); }
		};
	};

	// 增强的全局状态管理器实例
	EnhancedGlobalStateManager* enhanced_state_manager_;

	// ==================== 阶段一：分层过滤核心函数声明 ====================

	// 分层过滤主控制函数
	/*
	void process_completed_station_with_layered_filtering(
		int station,                    // 当前工位号
		short* assigned_tasks,          // 已分配任务数组
		int current_used_robots         // 当前已使用机器人数
	);
	*/
	// 生成指定装配模式的工位方案集合
	std::vector<StationSolution> generate_assembly_mode_solutions(
		int assembly_mode,              // 装配模式
		short* current_tasks,           // 当前工位已分配任务
		int remaining_time,             // 剩余可用时间
		double current_variance         // 当前累积方差
	);

	// 检查协作方案是否具有实际效益（重新声明，增强版本）
	bool has_collaboration_benefit_enhanced(
		const StationSolution& solution,  // 工位方案
		int assembly_mode                 // 装配模式
	);

	// 检查协作方案是否具有实际效益（适配器函数，兼容旧调用方式）
	bool has_collaboration_benefit(int station, short* assigned_tasks);

	// 计算工位方案的评价分数
	double calculate_solution_score(
		const StationSolution& solution,  // 工位方案
		short* remaining_tasks,           // 剩余任务数组
		int current_station               // 当前工位数
	);

	// 装配模式感知的任务时间获取
	int get_task_time_with_mode(int task_id, int assembly_mode);

	// 装配模式感知的任务方差获取
	double get_task_variance_with_mode(int task_id, int assembly_mode);

	// 检查任务是否支持指定装配模式
	bool is_task_compatible_with_mode(int task_id, int assembly_mode);

	// 创建工位方案的深拷贝
	StationSolution create_solution_copy(const StationSolution& original);

	// ==================== 阶段一函数声明结束 ====================

	// ==================== 理论完整实现：核心函数声明 ====================

	/**
	 * 任务组合生成器类
	 * 用于生成指定装配模式下的所有可行任务组合
	 */
	class TaskCombinationGenerator {
	private:
		PointerCobotStochasticUALBPIBbrbacktrackBase* parent_;

	public:
		TaskCombinationGenerator(PointerCobotStochasticUALBPIBbrbacktrackBase* parent) : parent_(parent) {}

		/**
		 * 生成指定装配模式下的所有可行任务组合
		 */
		std::vector<TaskCombination> generate_all_feasible_combinations(
			const std::vector<int>& available_tasks,
			int assembly_mode
		);

		/**
		 * 检查任务组合是否在时间约束内可行
		 */
		bool is_combination_feasible(
			const TaskCombination& combination,
			int assembly_mode
		);

		/**
		 * 计算任务组合的时间和方差
		 */
		StationMetrics calculate_combination_metrics(
			const TaskCombination& combination,
			int assembly_mode
		);

		/**
		 * 使用动态规划生成任务组合，避免指数级复杂度
		 */
		std::vector<TaskCombination> generate_combinations_dp(
			const std::vector<int>& tasks,
			int remaining_time,
			int assembly_mode
		);

		/**
		 * 检查任务组合是否满足优先级约束
		 */
		bool check_precedence_constraints(
			const std::vector<int>& tasks
		);
	};

	// ==================== 阶段十一：内存优化模块 ====================

	/**
	 * 增强的全局状态管理器
	 * 提供内存优化、错误处理和性能监控功能
	 */
	class EnhancedGlobalStateManager {
	public:
		// 错误处理级别枚举
		enum class ErrorLevel {
			INFO,
			WARNING,
			ERROR,
			CRITICAL
		};

		// 错误处理器类
		class ErrorHandler {
		public:
			static void log_error(ErrorLevel level, const std::string& message,
				const std::string& function = "", int line = 0);
			static std::vector<std::string> get_error_log();
			static void clear_error_log();
			static void set_max_log_size(size_t size);

		private:
			static std::vector<std::string> error_log_;
			static size_t max_log_size_;
			static std::mutex error_mutex_;
		};

		// 性能监控器类
		class PerformanceMonitor {
		public:
			struct OperationStats {
				double total_time;
				double min_time;
				double max_time;
				double avg_time;
				size_t count;

				OperationStats() : total_time(0.0), min_time(std::numeric_limits<double>::max()),
					max_time(0.0), avg_time(0.0), count(0) {
				}
			};

			// RAII计时器
			class Timer {
			public:
				Timer(const std::string& operation_name, PerformanceMonitor* monitor);
				~Timer();

			private:
				std::string operation_name_;
				PerformanceMonitor* monitor_;
				std::chrono::high_resolution_clock::time_point start_time_;
			};

			void record_operation(const std::string& operation_name, double time_ms);
			OperationStats get_operation_stats(const std::string& operation_name) const;
			void print_performance_report() const;
			void clear_stats();

		private:
			std::unordered_map<std::string, OperationStats> operation_stats_;
			mutable std::mutex stats_mutex_;
		};

		// 内存池管理器
		template<typename T>
		class MemoryPool {
		public:
			MemoryPool(size_t pool_size = 1000) : pool_size_(pool_size), allocated_count_(0) {
				pool_.reserve(pool_size_);
			}

			~MemoryPool() {
				clear();
			}

			T* allocate() {
				if (!available_objects_.empty()) {
					T* obj = available_objects_.back();
					available_objects_.pop_back();
					return obj;
				}

				if (allocated_count_ < pool_size_) {
					T* obj = new T();
					pool_.push_back(obj);
					allocated_count_++;
					return obj;
				}

				// 池已满，创建新对象（不加入池中）
				return new T();
			}

			void deallocate(T* obj) {
				if (obj == nullptr) return;

				// 检查是否属于池中的对象
				auto it = std::find(pool_.begin(), pool_.end(), obj);
				if (it != pool_.end()) {
					// 重置对象状态
					obj->~T();
					new(obj) T();
					available_objects_.push_back(obj);
				}
				else {
					// 非池对象，直接删除
					delete obj;
				}
			}

			void clear() {
				for (T* obj : pool_) {
					delete obj;
				}
				pool_.clear();
				available_objects_.clear();
				allocated_count_ = 0;
			}

			size_t get_allocated_count() const { return allocated_count_; }
			size_t get_available_count() const { return available_objects_.size(); }

		private:
			std::vector<T*> pool_;
			std::vector<T*> available_objects_;
			size_t pool_size_;
			size_t allocated_count_;
		};

		// 智能数组封装
		template<typename T>
		class SmartArray {
		public:
			SmartArray(size_t size = 0) : size_(size), data_(nullptr) {
				if (size_ > 0) {
					data_ = new T[size_];
					std::fill(data_, data_ + size_, T());
				}
			}

			~SmartArray() {
				delete[] data_;
			}

			// 拷贝构造函数
			SmartArray(const SmartArray& other) : size_(other.size_), data_(nullptr) {
				if (size_ > 0) {
					data_ = new T[size_];
					std::copy(other.data_, other.data_ + size_, data_);
				}
			}

			// 拷贝赋值运算符
			SmartArray& operator=(const SmartArray& other) {
				if (this != &other) {
					delete[] data_;
					size_ = other.size_;
					if (size_ > 0) {
						data_ = new T[size_];
						std::copy(other.data_, other.data_ + size_, data_);
					}
					else {
						data_ = nullptr;
					}
				}
				return *this;
			}

			// 移动构造函数
			SmartArray(SmartArray&& other) noexcept : size_(other.size_), data_(other.data_) {
				other.size_ = 0;
				other.data_ = nullptr;
			}

			// 移动赋值运算符
			SmartArray& operator=(SmartArray&& other) noexcept {
				if (this != &other) {
					delete[] data_;
					size_ = other.size_;
					data_ = other.data_;
					other.size_ = 0;
					other.data_ = nullptr;
				}
				return *this;
			}

			T& operator[](size_t index) {
				if (index >= size_) {
					throw std::out_of_range("SmartArray index out of range");
				}
				return data_[index];
			}

			const T& operator[](size_t index) const {
				if (index >= size_) {
					throw std::out_of_range("SmartArray index out of range");
				}
				return data_[index];
			}

			void resize(size_t new_size) {
				if (new_size == size_) return;

				T* new_data = nullptr;
				if (new_size > 0) {
					new_data = new T[new_size];
					std::fill(new_data, new_data + new_size, T());

					if (data_ != nullptr) {
						size_t copy_size = std::min(size_, new_size);
						std::copy(data_, data_ + copy_size, new_data);
					}
				}

				delete[] data_;
				data_ = new_data;
				size_ = new_size;
			}

			size_t size() const { return size_; }
			T* data() { return data_; }
			const T* data() const { return data_; }

		private:
			size_t size_;
			T* data_;
		};

		// 状态快照结构
		struct StateSnapshot {
			SmartArray<int> degrees;
			SmartArray<int> rev_degrees;
			SmartArray<int> task_side;
			SmartArray<int> task_assignment;
			SmartArray<int> station_modes;
			std::vector<int> remaining_tasks;
			int current_station;
			int used_robots;
			double current_lower_bound;

			StateSnapshot() : current_station(0), used_robots(0), current_lower_bound(0.0) {}
		};

		// 构造函数
		EnhancedGlobalStateManager(int num_tasks, int num_stations, int max_robots);

		// 析构函数
		~EnhancedGlobalStateManager();

		// 状态管理
		void save_state(const std::string& checkpoint_name);
		bool restore_state(const std::string& checkpoint_name);
		void clear_checkpoint(const std::string& checkpoint_name);
		void clear_all_checkpoints();

		// 内存管理
		void* allocate_memory(size_t size);
		void deallocate_memory(void* ptr);
		void clear_memory_pool();

		// 性能监控
		PerformanceMonitor* get_performance_monitor() { return &performance_monitor_; }

		// 错误处理
		void log_error(ErrorLevel level, const std::string& message,
			const std::string& function = "", int line = 0);

		// 状态访问
		SmartArray<int>& get_degrees() { return degrees_; }
		SmartArray<int>& get_rev_degrees() { return rev_degrees_; }
		SmartArray<int>& get_task_side() { return task_side_; }
		SmartArray<int>& get_task_assignment() { return task_assignment_; }
		SmartArray<int>& get_station_modes() { return station_modes_; }

		// 统计信息
		size_t get_memory_usage() const;
		size_t get_checkpoint_count() const;
		void print_memory_report() const;

	private:
		// 基础状态数组
		SmartArray<int> degrees_;
		SmartArray<int> rev_degrees_;
		SmartArray<int> task_side_;
		SmartArray<int> task_assignment_;
		SmartArray<int> station_modes_;

		// 状态快照存储
		std::unordered_map<std::string, std::unique_ptr<StateSnapshot>> checkpoints_;

		// 内存池
		MemoryPool<StateSnapshot> snapshot_pool_;

		// 性能监控
		PerformanceMonitor performance_monitor_;

		// 互斥锁
		mutable std::mutex state_mutex_;

		// 配置参数
		int num_tasks_;
		int num_stations_;
		int max_robots_;

		// 内存使用统计
		size_t total_memory_allocated_;
		size_t total_memory_deallocated_;
	};

	// ==================== 阶段一：融合管理器函数声明 ====================
	// 增强的状态存储函数（替换optimized_store_assembly_mode_state）
	void enhanced_store_state(int depth, int remaining_time, double total_var,
		int assembly_mode, short* current_station_tasks,
		int current_used_robots);

	// 融合管理器初始化和清理函数
	void initialize_enhanced_manager();
	void cleanup_enhanced_manager();

	// 性能验证函数
	void validate_enhanced_performance();

	// ==================== 阶段三：深度优化函数声明 ====================
	// 完全替换optimized_store_assembly_mode_state的增强函数
	void fully_enhanced_store_state(int depth, int remaining_time, double total_var,
		int assembly_mode, short* current_station_tasks,
		int current_used_robots);

	// 性能对比验证函数
	void run_performance_comparison_test();
	void compare_traditional_vs_enhanced_performance();

	// 传统代码迁移函数
	void migrate_to_enhanced_state_management();
	void cleanup_legacy_state_management();

	// 内存优化管理器实例（兼容性保持）
	EnhancedGlobalStateManager* enhanced_state_manager_;

	// 内存优化相关函数（兼容性保持）
	void initialize_enhanced_state_manager();
	void cleanup_enhanced_state_manager();

};
#endif