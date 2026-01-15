#ifndef __Operator__
#define __Operator__
#include <map>
#include <string>
#include <iostream>
#include "Solution.h"
class Operator {
protected:
	std::map<std::string, void*>parameters_;
public:
	PseudoRandom* random_;
	Operator();
	Operator(std::map<std::string, void*>parameters);
	virtual ~Operator() = 0;
	virtual Solution* execute(Solution* solution);
	virtual std::vector<Solution*>execute(std::vector<Solution*>parents);
	virtual void set_parameter(std::string name, void* value);
	virtual void* get_parameter(std::string name);
	virtual std::string get_name();
};
#endif


#ifndef __Mutation__
#define __Mutation__
#include "Solution.h"
class Mutation : public Operator {
public:
	double probability_;
	Mutation();
	Mutation(double probability);
	virtual ~Mutation() = 0;
	virtual Solution* execute(Solution* solution);
	virtual std::string get_name();
};
#endif


#ifndef __Crossover__
#define __Crossover__
class Crossover : public Operator {
public:
	double probability_;
	Crossover();
	Crossover(double probability);
	virtual ~Crossover() = 0;
	virtual std::vector<Solution*>execute(std::vector<Solution*>parents);
	virtual Solution* execute(Solution* current, std::vector<Solution*>parents);
	virtual int get_number_of_parents();
	virtual int get_number_of_children();
	virtual std::string get_name();
};
#endif


#ifndef __Selection__
#define __Selection__
#include <vector>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
#include "Comparator.h"
class Selection : public Operator {
public:
	Comparator* comparator_;
	Selection();
	Selection(Comparator* comparator);
	virtual ~Selection() = 0;
	virtual std::vector<Solution*>execute(std::vector<Solution*>front);
	virtual std::vector<Solution*>execute(std::vector<Solution*>front, int index_to_exclude);
	virtual int return_index(std::vector<Solution*>front);
	virtual std::string get_name();
};
#endif