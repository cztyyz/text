#ifndef __TerminationCriterion__
#define __TerminationCriterion__
#include <map>
#include <string>
#include <iostream>
class TerminationCriterion {
public:
	TerminationCriterion();
	virtual void update(std::map<std::string, void*>observable_data);
	virtual bool is_met();
	virtual std::string name();
};
#endif


#ifndef __StoppingByEvaluations__
#define __StoppingByEvaluations__
#include <map>
#include <string>
#include <iostream>
class StoppingByEvaluations :public TerminationCriterion {
public:
	int evaluations_;
	int max_evaluations_;
	StoppingByEvaluations(int max_evaluations);
	void update(std::map<std::string, void*>observable_data);
	bool is_met();
	std::string name();
};
#endif


#ifndef __StoppingByIterations__
#define __StoppingByIterations__
#include <map>
#include <string>
#include <iostream>
class StoppingByIterations :public TerminationCriterion {
public:
	int iterations_;
	int max_iterations_;
	StoppingByIterations(int max_iterations);
	void update(std::map<std::string, void*>observable_data);
	bool is_met();
	std::string name();
};
#endif


#ifndef __StoppingByTime__
#define __StoppingByTime__
#include <map>
#include <string>
#include <iostream>
class StoppingByTime :public TerminationCriterion {
public:
	double seconds_;
	double max_seconds_;
	StoppingByTime(double max_seconds);
	void update(std::map<std::string, void*>observable_data);
	bool is_met();
	std::string name();
};
#endif