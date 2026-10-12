//Boc.h
#pragma once
#include"SS.h"
#include"algNov.h"
#include"multiplication.h"

//the class for the Bockstein table
class Boc_table : public algNov_table{
public:
	//constructor
	Boc_table();
	
	//re-define the valuation so that it is given by the number of v0's
	int v_valuation(Z3, exponent) override;
	//see algNov.h -- same, given a precomputed valuation
	int v_valuation_from(unsigned, exponent) override;
	
	//number of v's
	int num_v(cycle_name);
	
	//output entries
	std::pair<std::pair<int,int>,string> output(SS_entry<cycle_name, Z3>&, int);
	
	//output table
	std::set<std::pair<std::pair<int,int>,string>> output_table(int, int) override;

	//a fresh, empty Boc_table (not algNov_table -- must match *this's own
	//dynamic type so v_valuation/v_valuation_from keep dispatching to the
	//Bockstein override) sharing this table's Ptag/Pcyc. See SS.h::make_table.
	SS_table<cycle_name,Z3>* make_bucket_table();
	
	//transform Bockstein name into Algebraic Novikov name
	multiplication_table<cycle_name> Bname2Aname(algNov_table &Atable, int pric, bool simple=true);
};

class Boc_tables : public algNov_tables{
	//this is a warning to prevent misuse
	void set_table(std::vector<algNov_table>*);
	std::vector<Boc_table*> Btables;
public:
	//initialize the table
	void set_table(std::vector<Boc_table>*);
	
	//transform Bockstein names into Algebraic Novikov names
	std::vector<multiplication_table<cycle_name>> Bname2Anames(int resolution_length, algNov_tables&, int pric);
	//the same, reading the algebraic Novikov tables one homological degree
	//at a time from their saved file (algNov_tables::save) instead of
	//needing them all in memory. Comp supplies the primitives each table
	//refers to, as in algNov_tables::table_of_complex.
	std::vector<multiplication_table<cycle_name>> Bname2Anames(int resolution_length, string aan_filename, BPComplex &Comp, int pric);
};
