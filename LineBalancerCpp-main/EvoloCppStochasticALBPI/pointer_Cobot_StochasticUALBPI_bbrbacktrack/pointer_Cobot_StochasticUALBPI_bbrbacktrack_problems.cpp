#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::PointerCobotStochasticUALBPIBbrbacktrackBaseProblem(std::string file_path, std::string filename, int variance_type, double z_alpha) : CobotStochasticUALBPIBbrbacktrackBase() {
	problem_name_ = "SimpleALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	reverse_direction = 0;
	seed = 3.1567;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;

	// 初始化位置权重相关指针为nullptr
	n_predecessors = nullptr;
	n_successors = nullptr;
	positional_weight = nullptr;
	rev_positional_weight = nullptr;

	// 初始化松弛后的操作时间和方差数组为nullptr
	t = nullptr;
	v = nullptr;

	__read_instance_from_file(file_path, filename, variance_type, z_alpha);
	//generate_benchmark_instances(file_path, filename);
}
PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::~PointerCobotStochasticUALBPIBbrbacktrackBaseProblem() {
	for (int j = 1; j <= n_tasks; j++) {
		delete[] imm_precedence_matrix[j];
		delete[] all_precedence_matrix[j];
		// 删除二元分支的4个装配模式感知支配关系矩阵
		delete[] dominates_Human[j];
		delete[] rev_dominates_Human[j];
		delete[] dominates_Cobot[j];
		delete[] rev_dominates_Cobot[j];
		delete[] successors[j];
		delete[] predecessors[j];
	}
	delete[] imm_precedence_matrix;
	delete[] all_precedence_matrix;
	// 删除二元分支的4个装配模式感知支配关系矩阵
	delete[] dominates_Human;
	delete[] rev_dominates_Human;
	delete[] dominates_Cobot;
	delete[] rev_dominates_Cobot;
	delete[] predecessors;
	delete[] successors;
	// 删除新增的位置权重相关数组（在compute_positional_weights中分配）
	if (n_successors != nullptr) {
		delete[] n_successors;
		n_successors = nullptr;
	}
	if (n_predecessors != nullptr) {
		delete[] n_predecessors;
		n_predecessors = nullptr;
	}
	if (positional_weight != nullptr) {
		delete[] positional_weight;
		positional_weight = nullptr;
	}
	if (rev_positional_weight != nullptr) {
		delete[] rev_positional_weight;
		rev_positional_weight = nullptr;
	}

	// 删除松弛后的操作时间和方差数组
	if (t != nullptr) {
		delete[] t;
		t = nullptr;
	}
	if (v != nullptr) {
		delete[] v;
		v = nullptr;
	}

	delete[] hash_values;
	delete[] lb2_values;
	delete[] lb3_values;
	//delete[] sorted_task_times;
	//delete[] descending_order;
	delete[] human_sorted_task_times;
	delete[] human_descending_order;
	delete[] cobot_sorted_task_times;
	delete[] cobot_descending_order;
	delete[] root_degrees;
	delete[] rev_root_degrees;

	// 删除t[]数组的降序排列
	delete[] lb_descending_order;
	delete[] lb_sorted_task_times;
}

//读取案例并进行预处理
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::__read_instance_from_file(std::string file_path, std::string filename, int variance_type, double z_alpha) {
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
		break;
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> ct;
		break;
	}
	//printf("task number=%d\n", n_tasks);
	//printf("cycle time=%d\n", ct);
	// <type of the robots> 
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		break;
	}
	// <limit_of_robots> 
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		break;
	}
	/*t = new int[n_tasks + 1];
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
	}*/  //原来随机UALBP的读取时间方式
	//现在人机协作随机UALBP的读取时间方式
	tp.resize(n_tasks, std::vector<int>(3));      // 三种模式的时间
	vp.resize(n_tasks, std::vector<double>(3)); // 三种模式的一组方差（根据类型选取）
	int i = 0;
	while (getline(input, line)) {
		if (line.empty() || line[0] == '<') continue;

		std::stringstream sline(line);
		int task_id;
		int human_time, robot_time, cobot_time;
		double hv1, hv2, rv1, rv2, cv1, cv2;

		// 读取处理时间
		sline >> task_id >> human_time >> robot_time >> cobot_time;

		// 读取 6 个方差
		sline >> hv1 >> hv2 >> rv1 >> rv2 >> cv1 >> cv2;

		// 存储处理时间
		tp[i][0] = human_time;
		tp[i][1] = robot_time;
		tp[i][2] = cobot_time;

		// 按 variance_type 存储方差
		if (variance_type == 1) {
			vp[i][0] = hv1;
			vp[i][1] = rv1;
			vp[i][2] = cv1;
		}
		else if (variance_type == 2) {
			vp[i][0] = hv2;
			vp[i][1] = rv2;
			vp[i][2] = cv2;
		}

		i++;
		if (i >= n_tasks) break;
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
	close_precedence();               //需要先释放每行delete[] all_precedence_matrix[i]，最后释放delete[] all_precedence_matrix。
	find_successors();                  //需要先对predecessors和successors逐行delete，再delete[]外层指针，最后释放delete[] root_degrees和delete[] rev_root_degrees
	compute_potentially_dominates();  //后继方向上，i是否支配j（i覆盖j的后继集合，且时间不小于j),前序方向同理。留待后续确定工位分配模式后再改写
	compute_positional_weights();  // 启用基础位置权重计算（员工模式）
	compute_lb1_values();
	compute_lb2_values();
	compute_lb3_values();
	compute_descending_order();

	// 初始化松弛后的操作时间和方差数组
	// 松弛策略：全部工位为人机协作工位
	t = new int[n_tasks + 1];
	v = new double[n_tasks + 1];
	t[0] = n_tasks;
	v[0] = n_tasks;

	for (int i = 1; i <= n_tasks; i++) {
		// 人机协作可行：tp[i-1][2] != 100000
		// 员工可行：tp[i-1][0] != 100000（这个条件总是成立）

		if (tp[i - 1][2] != 100000) {
			// 人机协作可行，使用人机协作操作时间和方差
			t[i] = tp[i - 1][2];  // 人机协作操作时间
			v[i] = vp[i - 1][2];  // 人机协作操作时间方差
		}
		else {
			// 人机协作不可行，使用员工操作时间和方差（员工操作模式一定可行）
			t[i] = tp[i - 1][0];  // 员工操作时间
			v[i] = vp[i - 1][0];  // 员工操作时间方差
		}
	}

}
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::input_true_low_bound(void) {
}

//生成案例
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::generate_benchmark_instances(std::string file_path, std::string filename) {
	if (file_path == "F:/Benchmarks/ALBPInstances/Stochastic_UALBPI/all-size instances/") {
		file_path_ = file_path;
		filename_ = filename;
		std::string file_path_and_name = file_path_ + filename_;
		std::ifstream input(file_path_and_name);
		if (!input) {
			printf("Unable to open for input\n");
			exit(1);
		}
		std::string line;
		while (getline(input, line)) {
			if (line.length() == 0 || line[0] == '<' || line == "") {
				continue;
			}
			std::stringstream(line) >> n_tasks;
			break;
		}
		while (getline(input, line)) {
			if (line.length() == 0 || line[0] == '<' || line == "") {
				continue;
			}
			std::stringstream(line) >> ct;
			break;
		}
		//std::vector<std::vector<int>>tp;
		tp.resize(n_tasks);
		for (int i = 0; i < n_tasks; ++i) {
			tp[i].resize(3);  // 人类、机器人、协作三种模式
		}

		int i = 0;
		while (getline(input, line)) {
			if (line.empty() || line[0] == '<') continue;
			std::stringstream sline(line);
			int task_id;
			sline >> task_id >> tp[i][0];  // 读取任务编号 + 人类时间
			//std::cout << "[debug] task " << task_id << " -> human time = " << tp[i][0] << std::endl;
			i++;
			if (i >= n_tasks) break;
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
		input.close();

		std::string output_path = "F:/Benchmarks/ALBPInstances/Cobot_Stochastic_UALBPI/all-size instances/" + filename;
		FILE* fs;
		errno_t err = fopen_s(&fs, output_path.c_str(), "w");
		fprintf(fs, "<number of tasks>\n");
		fprintf(fs, "%d\n", n_tasks);
		fprintf(fs, "<cycle time>\n");
		fprintf(fs, "%d\n", ct);
		fprintf(fs, "<type of the robots>\n");
		fprintf(fs, "%d\n", robot_type);
		fprintf(fs, "<limit_of_robots>\n");
		fprintf(fs, "%d\n", limit_of_robots);


		fprintf(fs, "<task times>\n");

		std::random_device rd;
		std::mt19937 gen(rd());

		for (int i = 0; i < n_tasks; i++) {
			// 生成机器人时间
			std::vector<int> robot_time;
			for (int r = 0; r < robot_type; r++) {
				if (PseudoRandom::rand_double(0, 1) < 0.8 - 0.02 * r) {
					robot_time.push_back(100000);
				}
				else {
					std::uniform_real_distribution<> dist1(1.3, 1.6);
					int t_robot = 100000;
					int attempts = 0, max_attempts = 100;

					do {
						double ratio = dist1(gen);
						t_robot = static_cast<int>(round(tp[i][0] * ratio));
						attempts++;
						if (attempts >= max_attempts) {
							break;
						}
					} while (t_robot > ct);
					robot_time.push_back(t_robot);
				}
			}

			// 生成协作时间
			std::vector<int> cobot_time;
			for (int r = 0; r < robot_type; r++) {
				if (PseudoRandom::rand_double(0, 1) <
					(0.6 - 0.05 * r) / (0.8 - 0.02 * r) &&
					robot_time[r] == 100000) {
					cobot_time.push_back(100000);
				}
				else {
					std::uniform_real_distribution<> dist2(0.6, 0.7);
					int t_cobot = static_cast<int>(round(tp[i][0] * dist2(gen)));
					cobot_time.push_back(t_cobot);
				}
			}

			// 取人工、机器人、人机协作时间（分别取 robot_time[0], cobot_time[0]）
			int t_human = tp[i][0];
			int t_robot = robot_time[0];
			int t_cobot = cobot_time[0];

			// 写入：任务编号、三类模式时间
			// 写入：任务编号、人工时间、机器人时间、协作时间
			fprintf(fs, "%d %d %d %d", i + 1, t_human, t_robot, t_cobot);

			// 人工模式方差（type 1 & 2）
			if (t_human == 100000) {
				fprintf(fs, " %d %d", 20000000, 20000000);
			}
			else {
				double bound1 = pow(t_human / 4.0, 2);
				double bound2 = pow(t_human / 2.0, 2);
				std::uniform_real_distribution<> distv1(0.0, bound1);
				std::uniform_real_distribution<> distv2(0.0, bound2);
				double var1, var2;
				int attempts = 0, max_attempts = 100;

				// 限制方差范围
				do {
					var1 = distv1(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_human + z_alpha * sqrt(var1) > ct);

				attempts = 0;
				do {
					var2 = distv2(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_human + z_alpha * sqrt(var2) > ct);

				fprintf(fs, " %.4f %.4f", var1, var2);
			}

			// 机器人模式方差（type 1 & 2）
			if (t_robot == 100000) {
				fprintf(fs, " %d %d", 20000000, 20000000);
			}
			else {
				double bound1 = pow(t_robot / 4.0, 2);
				double bound2 = pow(t_robot / 2.0, 2);
				std::uniform_real_distribution<> distv1(0.0, bound1);
				std::uniform_real_distribution<> distv2(0.0, bound2);
				double var1, var2;
				int attempts = 0, max_attempts = 100;

				// 限制方差范围
				do {
					var1 = distv1(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_robot + z_alpha * sqrt(var1) > ct);

				attempts = 0;
				do {
					var2 = distv2(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_robot + z_alpha * sqrt(var2) > ct);

				fprintf(fs, " %.4f %.4f", var1, var2);
			}

			// 协作模式方差（type 1 & 2）
			if (t_cobot == 100000) {
				fprintf(fs, " %d %d\n", 20000000, 20000000);
			}
			else {
				double bound1 = pow(t_cobot / 4.0, 2);
				double bound2 = pow(t_cobot / 2.0, 2);
				std::uniform_real_distribution<> distv1(0.0, bound1);
				std::uniform_real_distribution<> distv2(0.0, bound2);
				double var1, var2;
				int attempts = 0, max_attempts = 100;

				// 限制方差范围
				do {
					var1 = distv1(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_cobot + z_alpha * sqrt(var1) > ct);

				attempts = 0;
				do {
					var2 = distv2(gen);
					attempts++;
					if (attempts >= max_attempts) break;
				} while (t_cobot + z_alpha * sqrt(var2) > ct);
				fprintf(fs, " %.4f %.4f\n", var1, var2);
			}

		}
		fprintf(fs, "<precedence relations>\n");
		for (int i = 1; i <= n_tasks; i++) {
			for (int j = 1; j <= n_tasks; j++) {
				if (imm_precedence_matrix[i][j]) {
					fprintf(fs, "%d,%d\n", i, j);
				}
			}
		}
		fprintf(fs, "<end>");
		fclose(fs);
	}
}

//松弛下界：仅使用思路1（避免丢失最优解）
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_lb1_values() {
	double t_sum = 0.0;
	double var_sum = 0.0;

	for (int i = 0; i < n_tasks; ++i) {
		if (tp[i][2] != 100000) {  // 协作可行，优先使用协作时间
			t_sum += tp[i][2];
			var_sum += vp[i][2];
		}
		else if (tp[i][0] != 100000) {  // 仅人工可行
			t_sum += tp[i][0];
			var_sum += vp[i][0];
		}
	}

	// 正确：先累加方差，最后统一开方
	lb1_values_ = (int)std::ceil((t_sum + z_alpha * std::sqrt(var_sum)) / ct - pow(10, -8));
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_lb2_values() {
	lb2_values = new double[n_tasks + 1];
	lb2_values[0] = n_tasks;
	double total_lb2_sum = 0.0;
	for (int i = 1; i <= n_tasks; ++i) {
		lb2_values[i] = 0;
		if (tp[i - 1][2] != 100000) {  // 协作可行
			if (tp[i - 1][2] > ct / 2.0 || (tp[i - 1][2] == ct / 2.0 && vp[i - 1][2] > 0)) {
				lb2_values[i] = 1;
			}
			else if (tp[i - 1][2] == ct / 2.0 && vp[i - 1][2] == 0) {
				lb2_values[i] = 0.5;
			}
		}
		else {  // 人工可行
			if (tp[i - 1][0] > ct / 2.0 || (tp[i - 1][0] == ct / 2.0 && vp[i - 1][0] > 0)) {
				lb2_values[i] = 1;
			}
			else if (tp[i - 1][0] == ct / 2.0 && vp[i - 1][0] == 0) {
				lb2_values[i] = 0.5;
			}
		}
		total_lb2_sum += lb2_values[i];
	}

	lb2_values_ = (int)ceil(total_lb2_sum - pow(10, -8));
}
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_lb3_values() {
	lb3_values = new double[n_tasks + 1];
	lb3_values[0] = n_tasks;
	double total_lb3_sum = 0.0;
	for (int i = 1; i <= n_tasks; ++i) {
		lb3_values[i] = 0;
		int t_val = 0;
		double var_val = 0;

		if (tp[i - 1][2] != 100000) {
			t_val = tp[i - 1][2];
			var_val = vp[i - 1][2];
		}
		else if (tp[i - 1][0] != 100000) {
			t_val = tp[i - 1][0];
			var_val = vp[i - 1][0];
		}
		else {
			continue;
		}
		if (t_val > 2.0 * ct / 3.0 || (t_val == 2.0 * ct / 3.0 && var_val > 0)) {
			lb3_values[i] = 1;
		}
		else if (t_val == 2.0 * ct / 3.0 && var_val == 0) {
			lb3_values[i] = 2.0 / 3.0;
		}
		else if ((t_val > ct / 3.0 && t_val < 2.0 * ct / 3.0) || (t_val == ct / 3.0 && var_val > 0)) {
			lb3_values[i] = 0.5;
		}
		else if (t_val == ct / 3.0 && var_val == 0) {
			lb3_values[i] = 1.0 / 3.0;
		}
	}
	for (int i = 1; i <= n_tasks; ++i) {
		total_lb3_sum += lb3_values[i];
	}

	lb3_values_ = (int)ceil(total_lb3_sum - pow(10, -8));
}

//按照任务执行时间从大到小排列任务索引,员工为human_、人机协作为cobot_、descending_order中为任务编号、sorted_task_times中为操作时间；
//操作时间一样时，操作编号小在前;操作可行时，降序排列，操作不行时，放在后面.
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_descending_order() {
	human_descending_order = new int[n_tasks];
	human_sorted_task_times = new int[n_tasks];
	cobot_descending_order = new int[n_tasks];
	cobot_sorted_task_times = new int[n_tasks];

	// 为t[]数组创建降序排列（用于下界计算）
	lb_descending_order = new int[n_tasks + 1];  // 下标从1开始，与descending_order[i]的使用方式一致
	lb_sorted_task_times = new int[n_tasks + 1]; // 下标从1开始

	// 先初始化员工时间、人机协作时间和对应编号
	for (int i = 0; i <= n_tasks - 1; i++) {
		human_descending_order[i] = i + 1;
		human_sorted_task_times[i] = tp[i][0];   // 员工时间 
		cobot_descending_order[i] = i + 1;
		cobot_sorted_task_times[i] = tp[i][2];   // 人机协作时间
	}

	// 初始化t[]数组的降序排列
	for (int i = 1; i <= n_tasks; i++) {
		lb_descending_order[i] = i;  // 任务编号从1开始
		lb_sorted_task_times[i] = t[i];  // 使用松弛后的操作时间
	}

	//1.员工时间（正常降序+时间一样编号小的在前）
	for (int i = 0; i <= n_tasks - 2; i++) {
		int max_index = i;
		for (int j = i + 1; j <= n_tasks - 1; j++) {
			if (human_sorted_task_times[j] > human_sorted_task_times[max_index] ||
				(human_sorted_task_times[j] == human_sorted_task_times[max_index] && human_descending_order[j] < human_descending_order[max_index])) {
				max_index = j;
			}
		}
		// 交换human_sorted_task_times和human_descending_order
		std::swap(human_sorted_task_times[i], human_sorted_task_times[max_index]);
		std::swap(human_descending_order[i], human_descending_order[max_index]);
	}

	//2.人机协作时间（先可行在前，可行内部降序 + 编号小的优先，不可行排后
	for (int i = 0; i <= n_tasks - 2; i++) {
		int best_index = i;
		for (int j = i + 1; j <= n_tasks - 1; j++) {
			bool best_feasible = (cobot_sorted_task_times[best_index] < 100000);
			bool current_feasible = (cobot_sorted_task_times[j] < 100000);

			if (current_feasible && !best_feasible) {
				best_index = j; // 当前可行，best不可行，当前更好
			}
			else if (current_feasible == best_feasible) {
				// 都可行 或 都不可行时比较
				if (cobot_sorted_task_times[j] > cobot_sorted_task_times[best_index] ||
					(cobot_sorted_task_times[j] == cobot_sorted_task_times[best_index] && cobot_descending_order[j] < cobot_descending_order[best_index])) {
					best_index = j;
				}
			}
			// else 当前不可行，best可行，best更好，不换
		}
		// 交换cobot_sorted_task_times和cobot_descending_order
		std::swap(cobot_sorted_task_times[i], cobot_sorted_task_times[best_index]);
		std::swap(cobot_descending_order[i], cobot_descending_order[best_index]);
	}

	//3.t[]数组的降序排列（正常降序+时间一样编号小的在前）
	for (int i = 1; i <= n_tasks - 1; i++) {
		int max_index = i;
		for (int j = i + 1; j <= n_tasks; j++) {
			if (lb_sorted_task_times[j] > lb_sorted_task_times[max_index] ||
				(lb_sorted_task_times[j] == lb_sorted_task_times[max_index] && lb_descending_order[j] < lb_descending_order[max_index])) {
				max_index = j;
			}
		}
		// 交换lb_sorted_task_times和lb_descending_order
		std::swap(lb_sorted_task_times[i], lb_sorted_task_times[max_index]);
		std::swap(lb_descending_order[i], lb_descending_order[max_index]);
	}
}

void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_positional_weights() {
	if (n_predecessors == nullptr) {
		n_predecessors = new short[n_tasks + 1];
	}
	if (n_successors == nullptr) {
		n_successors = new short[n_tasks + 1];
	}
	if (positional_weight == nullptr) {
		positional_weight = new int[n_tasks + 1];
	}
	if (rev_positional_weight == nullptr) {
		rev_positional_weight = new int[n_tasks + 1];
	}

	// 确保tp数组已正确初始化
	if (tp.empty() || tp.size() < static_cast<size_t>(n_tasks)) {
		std::cerr << "错误：tp数组未正确初始化，大小=" << tp.size() << "，期望=" << n_tasks << std::endl;
		return;
	}

	for (int i = 1; i <= n_tasks; i++) {
		n_predecessors[i] = 0;
		n_successors[i] = 0;
		// tp数组使用0基索引，需要转换 tp[i-1][0]
		positional_weight[i] = tp[i - 1][0];
		rev_positional_weight[i] = tp[i - 1][0];
	}
	for (int i = 1; i <= n_tasks; i++) {
		int count = 0;
		int t_sum = 0;
		for (int j = 1; j <= n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				// tp数组使用0基索引，需要转换 tp[j-1][0]
				t_sum += tp[j - 1][0];
			}
		}
		n_successors[i] = count;
		positional_weight[i] += t_sum;
	}
	for (int j = n_tasks; j >= 1; j--) {
		int count = 0;
		int t_sum = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				// tp数组使用0基索引，需要转换 tp[i-1][0]
				t_sum += tp[i - 1][0];
			}
		}
		n_predecessors[j] = count;
		rev_positional_weight[j] += t_sum;
	}
}

// ==================== 二元分支：装配模式感知的支配关系计算 ====================
// 从一元分支升级为二元分支：分别计算Human模式和Cobot模式下的支配关系
// 关键约束：Cobot模式下，不可协作任务（tp[i-1][2]==100000）仍使用Human参数
void PointerCobotStochasticUALBPIBbrbacktrackBaseProblem::compute_potentially_dominates() {

	// ==================== 第一部分：Human模式支配关系（后继方向）====================
	dominates_Human = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		dominates_Human[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			dominates_Human[i][j] = 0;

			// 获取Human模式下的任务时间和方差
			int t_i = tp[i - 1][0];  // 任务i的人工时间
			int t_j = tp[j - 1][0];  // 任务j的人工时间
			double var_i = vp[i - 1][0];  // 任务i的人工方差
			double var_j = vp[j - 1][0];  // 任务j的人工方差

			// 支配关系判定条件（基于一元分支逻辑）
			if ((i != j) &&
				(t_i >= t_j) &&
				(t_i + z_alpha * sqrt(var_i) >= t_j + z_alpha * sqrt(var_j)) &&
				(all_precedence_matrix[i][j] == 0) &&
				(all_precedence_matrix[j][i] == 0)) {

				// 检查后继集合关系：i的后继集合是否包含j的后继集合
				int super_set = 1;
				for (int task_index = 1; task_index <= successors[j][0]; task_index++) {
					int k = successors[j][task_index];
					if (all_precedence_matrix[i][k] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (successors[i][0] == successors[j][0]) {
						super_set = 2;  // 后继集合完全相等
					}
				}

				// 最终判定：严格支配条件
				if (super_set >= 1) {
					if ((t_i + z_alpha * sqrt(var_i) > t_j + z_alpha * sqrt(var_j)) ||
						((t_i + z_alpha * sqrt(var_i) == t_j + z_alpha * sqrt(var_j)) &&
							((i < j) || (super_set == 1))))
						dominates_Human[i][j] = 1;
				}
			}
		}
	}

	// ==================== 第二部分：Human模式支配关系（前驱方向）====================
	rev_dominates_Human = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		rev_dominates_Human[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			rev_dominates_Human[i][j] = 0;

			// 获取Human模式下的任务时间和方差
			int t_i = tp[i - 1][0];
			int t_j = tp[j - 1][0];
			double var_i = vp[i - 1][0];
			double var_j = vp[j - 1][0];

			if ((i != j) &&
				(t_i >= t_j) &&
				(t_i + z_alpha * sqrt(var_i) >= t_j + z_alpha * sqrt(var_j)) &&
				(all_precedence_matrix[i][j] == 0) &&
				(all_precedence_matrix[j][i] == 0)) {

				// 检查前驱集合关系：i的前驱集合是否包含j的前驱集合
				int super_set = 1;
				for (int task_index = 1; task_index <= predecessors[j][0]; task_index++) {
					int k = predecessors[j][task_index];
					if (all_precedence_matrix[k][i] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (predecessors[i][0] == predecessors[j][0]) {
						super_set = 2;
					}
				}

				if (super_set >= 1) {
					if ((t_i + z_alpha * sqrt(var_i) > t_j + z_alpha * sqrt(var_j)) ||
						((t_i + z_alpha * sqrt(var_i) == t_j + z_alpha * sqrt(var_j)) &&
							((i < j) || (super_set == 1))))
						rev_dominates_Human[i][j] = 1;
				}
			}
		}
	}

	// ==================== 第三部分：Cobot模式支配关系（后继方向）====================
	// 关键：不可协作任务（tp[i-1][2]==100000）使用Human参数
	dominates_Cobot = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		dominates_Cobot[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			dominates_Cobot[i][j] = 0;

			// 获取Cobot模式下的任务时间和方差（考虑不可协作任务）
			int t_i, t_j;
			double var_i, var_j;

			// 任务i：可协作则用Cobot参数，否则用Human参数
			if (tp[i - 1][2] != 100000) {
				t_i = tp[i - 1][2];      // 协作时间
				var_i = vp[i - 1][2];    // 协作方差
			}
			else {
				t_i = tp[i - 1][0];      // 不可协作，使用人工时间
				var_i = vp[i - 1][0];    // 不可协作，使用人工方差
			}

			// 任务j：可协作则用Cobot参数，否则用Human参数
			if (tp[j - 1][2] != 100000) {
				t_j = tp[j - 1][2];
				var_j = vp[j - 1][2];
			}
			else {
				t_j = tp[j - 1][0];
				var_j = vp[j - 1][0];
			}

			// 支配关系判定（逻辑同Human模式）
			if ((i != j) &&
				(t_i >= t_j) &&
				(t_i + z_alpha * sqrt(var_i) >= t_j + z_alpha * sqrt(var_j)) &&
				(all_precedence_matrix[i][j] == 0) &&
				(all_precedence_matrix[j][i] == 0)) {

				int super_set = 1;
				for (int task_index = 1; task_index <= successors[j][0]; task_index++) {
					int k = successors[j][task_index];
					if (all_precedence_matrix[i][k] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (successors[i][0] == successors[j][0]) {
						super_set = 2;
					}
				}

				if (super_set >= 1) {
					if ((t_i + z_alpha * sqrt(var_i) > t_j + z_alpha * sqrt(var_j)) ||
						((t_i + z_alpha * sqrt(var_i) == t_j + z_alpha * sqrt(var_j)) &&
							((i < j) || (super_set == 1))))
						dominates_Cobot[i][j] = 1;
				}
			}
		}
	}

	// ==================== 第四部分：Cobot模式支配关系（前驱方向）====================
	rev_dominates_Cobot = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		rev_dominates_Cobot[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			rev_dominates_Cobot[i][j] = 0;

			// 获取Cobot模式下的任务时间和方差（考虑不可协作任务）
			int t_i, t_j;
			double var_i, var_j;

			if (tp[i - 1][2] != 100000) {
				t_i = tp[i - 1][2];
				var_i = vp[i - 1][2];
			}
			else {
				t_i = tp[i - 1][0];
				var_i = vp[i - 1][0];
			}

			if (tp[j - 1][2] != 100000) {
				t_j = tp[j - 1][2];
				var_j = vp[j - 1][2];
			}
			else {
				t_j = tp[j - 1][0];
				var_j = vp[j - 1][0];
			}

			if ((i != j) &&
				(t_i >= t_j) &&
				(t_i + z_alpha * sqrt(var_i) >= t_j + z_alpha * sqrt(var_j)) &&
				(all_precedence_matrix[i][j] == 0) &&
				(all_precedence_matrix[j][i] == 0)) {

				int super_set = 1;
				for (int task_index = 1; task_index <= predecessors[j][0]; task_index++) {
					int k = predecessors[j][task_index];
					if (all_precedence_matrix[k][i] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (predecessors[i][0] == predecessors[j][0]) {
						super_set = 2;
					}
				}

				if (super_set >= 1) {
					if ((t_i + z_alpha * sqrt(var_i) > t_j + z_alpha * sqrt(var_j)) ||
						((t_i + z_alpha * sqrt(var_i) == t_j + z_alpha * sqrt(var_j)) &&
							((i < j) || (super_set == 1))))
						rev_dominates_Cobot[i][j] = 1;
				}
			}
		}
	}
}


