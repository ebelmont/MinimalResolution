//algNov.h
#pragma once
#include"BP.h"
#include"SS.h"
#include"BPcomplex.h"

//the type of the name of cycles
//((filtration, v0, v1, v2, \dots), gen_ind)
typedef std::pair<std::vector<int>,int> cycle_name; // gen_ind, v0, v1, ...

//the class of algebraic Novikov spectral sequences
class algNov_table : virtual public SS_table<cycle_name, Z3>{
public:
	//basic operations
	static Z3_Op *Z3Oper;
	static ModuleOp<matrix_index, Z3> *Modop;
	static BP_Op *BPoper;
	
	//set the operations
	static void set_op(BP_Op*);
	
	//the space for the tags
	primitive_data *Ptag;
	//the space for the cycles
	primitive_data *Pcyc;

	//the filtration by number of v's
	virtual int v_valuation(Z3, exponent);
	//same, given an already-computed Z3Oper->valuation(Z3) -- avoids
	//recomputing it when the caller already has it
	virtual int v_valuation_from(unsigned, exponent);
	
	//filtration of a cycle
	int filtration(cycle_name);
	
	//transform a term into a cycle name with given primitive data
	cycle_name naming(const Z3&, matrix_index, primitive_data&);
	
	//transform a term into a cycle name, using Pcyc
	cycle_name naming(const Z3&, matrix_index);
	
	//computing the leading term of a cycle vector
	unsigned leading_term(SS_entry<cycle_name, Z3>::value_type&);
	
	//constructors
	algNov_table();
	
	//output of cycle names
	string output(cycle_name,int);
	
	//output entries
	std::pair<std::pair<int,int>,string> output(SS_entry<cycle_name, Z3>&, int);
	
	//output the table
	virtual std::set<std::pair<std::pair<int,int>,string>> output_table(int, int);
	
	//IO of cycle names
 	void save(cycle_name, std::iostream&);
	cycle_name load(std::iostream&);
	
	//IO of entries
	void save(SS_entry<cycle_name, Z3>&, std::iostream&);
	void load(SS_entry<cycle_name, Z3>&, std::iostream&);
	
	//construct a vector using the primitive data
	static SS_entry<cycle_name, Z3>::value_type make_vec(cycle_name, primitive_data&, ModuleOp<matrix_index,Z3>*, Z3_Op*);
	//construct a full tag from the leading term
	SS_entry<cycle_name, Z3>::value_type get_tag(cycle_name);
	
	//construct the cycle pot. pot has additional leading number for sorting reasons...
	std::set<cycle_name> cycle_pot(int, const std::vector<unsigned>* rows=nullptr);

	//group Ptag's row indices by internal (t) degree (see SS.h::make_table)
	std::map<int,std::vector<unsigned>> bucket_rows();

	//a fresh, empty algNov_table sharing this table's Ptag/Pcyc (see SS.h::make_table)
	SS_table<cycle_name,Z3>* make_bucket_table();
	
	//check the entry is a tag or not
	bool tagged(const SS_entry<cycle_name,Z3>&);
	
	//check if a name is valid
	bool valid(const cycle_name&);
	
	//the invalid cycle name
	cycle_name invalid();
	
	//the degree of an entry
	int degree(cycle_name);
};
   
    
class algNov_tables{
public:
	//the pointer to tables
	std::vector<algNov_table*> tables;
	//set the data of tables
	void set_table(std::vector<algNov_table>*);
	//construct the table from a complex of primitives. If back_up_prefix is
	//non-empty, checkpoints per-table progress to back_up_prefix+"<i>" (see
	//algNov.cpp) so a crash while building table i doesn't lose tables
	//0..i-1, and automatically resumes from whatever checkpoint files are
	//already present on disk.
	void table_of_complex(BPComplex&,int pric, string back_up_prefix="");
	//output the table
	string output_tables(int pric);
	//IO operations
	void save(std::iostream&);
	void load(std::iostream&);
	void save(string);
	void load(string);
	//empty every table and free its memory (they can be reloaded from the saved file)
	void release();
};
    
  
