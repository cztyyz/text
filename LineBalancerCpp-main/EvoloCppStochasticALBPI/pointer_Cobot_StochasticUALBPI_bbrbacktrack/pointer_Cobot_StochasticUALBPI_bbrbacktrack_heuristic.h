#ifndef __PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic__
#define __PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic__
#include <vector>
#include "../../EvoloCpp/core/Solution.h"
#include "pointer_StochasticUALBPI_bbrbacktrack_problems.h"
//#include "StochasticALBPI_lower_bounding.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"

using std::vector;

//class PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic :public CobotStochasticUALBPIBbrbacktrackBase {
class PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic {
public:
	CobotStochasticUALBPIBbrbacktrackBase* problem_;
	double z_alpha;
	int n_tasks;
	int robot_type;
	int limit_of_robots;
	int remaining_robots;  // 剩余可用的协作工位数量
	int ct;
	std::vector<std::vector<int>>tp;      //操作时间平均值
	std::vector<std::vector<double>> vp;  //操作时间方差
	std::vector<int>task_station_list;    //存储每个操作的工位号
	std::vector<std::vector<int>>station_task_list;   //存储每个工位上的操作序号

	int* t;    //后续需要改成tp
	double* variance; //后续需要改成vp
	char** imm_precedence_matrix;
	char** all_precedence_matrix;
	short* n_successors;
	short* n_predecessors;
	short** predecessors;
	short** successors;
	//char** dominates;
	//char** rev_dominates;
	int* positional_weight;         //后续需要正向位置权重
	int* rev_positional_weight;     //后续需要反向位置权重
	int* positional_weight_cobot;         //后续需要正向位置权重
	int* rev_positional_weight_cobot;     //后续需要反向位置权重
	int* hash_values;
	double* lb2_values;
	double* lb3_values;            //原来的下界计算，全为员工
	int lb1_values_;
	int lb2_values_;
	int lb3_values_;
	int lb1_values_partial;
	int lb2_values_partial;
	int lb3_values_partial;          //未分配任务集合的下界，还没完善
	int* human_descending_order;
	int* human_sorted_task_times;
	int* cobot_descending_order;
	int* cobot_sorted_task_times;
	std::vector<int >mhh_deep;
	short* list_of_items;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	char* best_tasks_side;
	short* best_tasks;
	short* eligible_tasks;
	short* assigned_tasks;
	short* task_station;
	short station;
	double min_cost;
	int n_full_loads;
	int max_n_full_loads_;
	char selected_direction;
	double alpha_obj, beta_obj, gamma_obj;
	int ns_ub_;

	//PointerStochasticALBPILowerBounding* lower_bounding_; 
	PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic(CobotStochasticUALBPIBbrbacktrackBase* problem, int max_n_full_loads = 10000);
	~PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic();
	Solution* hoffman();
	Solution* modified_hoffman();
	void obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);
	void obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);

	Solution* hoffman_with_deep(int* deep);
	Solution* modified_hoffman_with_deep(int* deep);
	void obtain_reduced_loads_without_bounds_with_number_limit_with_deep(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var, int* deep);
	void obtain_loads_without_bounds_with_number_limit_with_deep(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var, int* deep);


	int cobot_modified_hoffman(); // 自适应参数版本，内置三段式配置 
	void update_deep(int* deep, int initial_n_stations, int mode);
	void initialize_assignment_structures();
	void record_assignment(int task_id, int station_id);
	void update_assignment_from_solution(Solution* sol);
	void clear_assignment(); // 清空分配记录

	void update_remaining_robots(int* deep, int current_station); // 更新剩余可用协作工位数量
	bool has_successor_in_same_station(int task_id);
	bool has_predecessor_in_same_station(int task_id);

	// 统一的下界计算函数声明
	// 模式参数：1=员工模式，2=人机协作模式
	int calculate_lower_bound(short* list_of_items, int mode = 1);

	// 具体下界计算函数（内部使用）
	int calculate_lb1(short* list_of_items, int mode);
	int calculate_lb2(short* list_of_items, int mode);
	int calculate_lb3(short* list_of_items, int mode);

	// 辅助函数
	double get_task_time_for_lb(int task_id, int mode);
	double get_task_variance_for_lb(int task_id, int mode);

	// 人机协作位置权重计算函数
	void compute_positional_weights_cobot(int* deep);
	int compute_forward_weight_cobot(int task_i);
	int compute_backward_weight_cobot(int task_i);
	int compute_forward_weight_cobot(int task_i, int* deep);  // 重载版本，接受deep参数
	int compute_backward_weight_cobot(int task_i, int* deep); // 重载版本，接受deep参数


	double compute_pending_expected_time(const vector<int>& pending_tasks);
	int get_task_time_by_station_mode(int task_id);
	int get_task_time_by_station_mode(int task_id, int* deep); // 重载版本，接受deep参数
	bool assigned_to_current_station(int task_id);

	void test_of_ub();

	// 质量指标记录功能
	void generate_quality_indicators(const std::string& test_name, int upper_bound, int lower_bound, double computing_time);

	//void export_solution_to_txt(Solution* sol, const std::string& file_path);

};
#endif