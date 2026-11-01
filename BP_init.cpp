//BP_init.cpp
#include"BP_init.h"
#include<limits>
#include<algorithm>
#include<memory>
#include"diag.h"

//initialize a generic comodule
BPComodInit::BPComodInit(string filename) : BPCoMod_generic(&coaction_matrix), coaction_matrix(filename){
}

//the constructor
//
//Note the base ring's arithmetic is chosen here, before anything else is
//built: at height 0 it is Z_(p) as always, above it F_p, because
//BP_*/I_n = F_p[v_n, v_{n+1}, ...] has characteristic p. Everything that
//consumes the base ring does so through a RingOp<Z3>*, so this one choice
//propagates through BP, BPBP, and every module and matrix over them.
BPInit::BPInit(int max_deg, int res_length, string etaL_data, string delta_data, string R2L_data, string dirname, int hgt) : Z3_oper_store(hgt > 0 ? (Z3_Op*)new Z3_mod_p_Op() : new Z3_Op()), Z3_oper(*Z3_oper_store), BP_oper(max_deg, &Z3_oper, &etaL_matrix, &delta_matrix, &R2L_matrix), F3Mod_opers(&Z3_oper.F3_opers), etaL_matrix(dirname + "etaL_matrix"), R2L_matrix(dirname + "R2L_matrix"), delta_matrix(dirname + "delta_matrix"), indj(dirname + "indj"), qut(dirname + "qut"), new_map(dirname + "new_map"), mm(dirname + "mm_matrix"), comod(dirname + "comodule_matrix"), multp(&BP_oper){
	max_degree = max_deg;
	resolution_length = res_length;
	director = dirname;
	height = hgt;
	
	//initialize matric operators
	matrix<BP>::moduleOper = &BP_oper.BPMod_opers;
	matrix<BPBP>::moduleOper = &BP_oper.BPBPMod_opers;
	matrix<Z3>::moduleOper = &BP_oper.Z3Mod_opers;

	//The height has to be set BEFORE the structure tables are read: they are
	//reduced mod I_n as they stream in (matrix_file's update_all is
	//unimplemented, so there is no reducing them after the fact).
	BP_oper.set_height(height);
	
	//initialize the structure data
	BP_oper.initialize(etaL_data, delta_data, R2L_data);
	
	//initialize the comod to a trivial one with one generator at degree 0.
	//At height n this is BP_*/I_n as a comodule over BP_*BP/I_n -- i.e.
	//already the right thing for S/p, S/(p,v_1), ... -- exactly as it is
	//BP_* itself (the sphere) at height 0.
	BP_oper.set_to_trivial(comod,0);
	
	//initialize the curtis tables
	curtis_table<F3>::ModOper = &F3Mod_opers;
	ResolutionTables.resize(resolution_length+2);
	
	//set the complex of primitives
	primitive_data::set_oper(&BP_oper);
	
	//set the algebraic Novikov table
	algNov_table::set_op(&BP_oper);
	AAN_table.resize(resolution_length+1);
	AANtables.set_table(&AAN_table);
	
	//set the Bockstein table
	B_table.resize(res_length+1);
	Btables.set_table(&B_table);
	
	//record what ring this run was done over, for whoever reads the tables
	save_run_info();
}

//Write a machine-readable record of this run beside its tables.
//
//The output tables do not say which ring they were computed over, and the
//answer changes what they mean: at height 0 the coefficients are Z/3^40 (so a
//class name stands for part of a cyclic group of order up to 3^40), while over
//BP_*/I_n every Ext group is an F_p-vector space.
//
//Format: one "key value" per line, '#' starts a comment.
void BPInit::save_run_info(){
	std::fstream info(director + "run_info.txt", std::ios::out);
	if(!info.is_open()){
		std::cerr << "warning: could not write " << director << "run_info.txt\n" << std::flush;
		return;
	}
	info << "# what this run computed. Written by BPInit.\n";
	info << "height " << height << "\n";
	//the coefficient ring: Z/3^40 for BP_* (see Z3.cpp), F_p for BP_*/I_n, n >= 1
	if(height > 0)
		info << "coefficients F_" << Z3_oper.F3_opers.prime << "\n";
	else
		info << "coefficients Z/" << Z3_oper.F3_opers.prime << "^" << Z3_Op::MAX_VALUATION+1 << "\n";
	info << "max_degree " << max_degree << "\n";
	info << "resolution_length " << resolution_length << "\n";
}

//do resolutions
void BPInit::resolve(){
	std::function<curtis_table<F3>*(int)> tables = [this](int i){
		return &ResolutionTables[i]; };
	
	std::function<vectors<matrix_index,BP>(const vectors<matrix_index,Fp>&)> tfm = [this] (const vectors<matrix_index,Fp>& v){
		return BP_oper.lift(v); };

	//resume from the highest-numbered back-up file already on disk (each
	//back<N> holds the resolved comodule's state *after* degree N was
	//completed), instead of always starting the resolution over at degree 0
	std::string back_prefix = director + "back";
	int res_start = -1;
	for(int i=0; i<=resolution_length; ++i){
		std::ifstream back_file(back_prefix + std::to_string(i), std::ios::in | std::ios::binary);
		if(!back_file.is_open()) break;
		res_start = i;
	}

	BP_oper.pre_resolution_modeled(comod, director + "maps", director + "gens", resolution_length, director+"tables", &ctable, gens, tfm, &inj, &qut, &indj, &new_map, back_prefix, res_start);

	//combining generator files
	DiagTimer _dt("gens_file_combiner");
	BP_oper.gens_file_combiner(director + "gens", resolution_length, comod);
}

//construct resolution
void BPInit::resolution(){
	//Complex.Maps must hold one allocated matrix<Z3> per resolution degree
	//before make_algNov()'s Complex.load_matrix() call, whether or not the
	//expensive rebuild below runs: load_matrix() only fills in already-
	//existing Maps[i] objects, it doesn't construct them. Cheap (no disk
	//I/O), so just always do it up front.
	mapses.resize(resolution_length + 2);
	std::function <matrix<Z3>*(int)> mst = [this](int i){
		return &mapses[i]; };
	Complex.Maps.resize(resolution_length + 1);
	for(int i=0; i<=resolution_length; ++i)
		Complex.Maps[i] = mst(i);

	//if a complex-of-primitives matrix is already on disk from a prior
	//completed run, don't rebuild it: this step's only other lasting
	//output is `cpx` (the `res`/`maps`/`gens` files it reads are not read
	//by anything downstream -- make_algNov()/make_Boc() each reload the
	//complex fresh from `cpx` themselves via their own
	//Complex.load_matrix() calls), so an existing `cpx` means this whole,
	//expensive step can be skipped entirely
	std::ifstream cpx_check(director + "cpx", std::ios::in | std::ios::binary);
	if(cpx_check.is_open() && cpx_check.peek() != std::ifstream::traits_type::eof())
		return;
	cpx_check.close();

	//construct the resolution
	std::fstream outfile("maps.txt", std::ios::out);
	{ DiagTimer _dt("compose_maps"); BP_oper.resolution(director + "maps", director + "gens", director + "res" , resolution_length, comod, &inj, &qut, &indj, NULL); }

	//construct the complex of primitives
	{ DiagTimer _dt("primitives"); Complex.load(resolution_length,director + "gens",director + "res",&inj,&indj,mst); }
	{ DiagTimer _dt("save_cpx"); Complex.save_matrix(director + "cpx"); }
}

//load the curtis table data
void BPInit::loadResolutionTables(string table_data){
	std::fstream tables(table_data, std::ios::in | std::ios::binary);
	std::cout << tables.is_open() << std::flush;
	for(unsigned i=0; i<ResolutionTables.size(); ++i){
		ResolutionTables[i].load(tables);
		std::cout << ResolutionTables[i].output();
	}
}

//load the data for generators
void BPInit::load_gens(string gens_data){
	std::fstream genfile(gens_data, std::ios::in | std::ios::binary);
	std::cout << genfile.is_open() << std::flush;
	int32_t sz;
	genfile.read((char*)&sz, 4);
	gens.resize(sz);
	for(int i=0; i<sz; ++i){
		int32_t ss;
		genfile.read((char*)&ss, 4);
		gens[i].resize(ss);
		for(int j=0; j<ss; ++j)
			genfile.read((char*)&gens[i][j], 4);
	}
}

//No cap on the algebraic Novikov filtration f (total power of v0,v1,v2,...
//in a class's leading monomial): every class with s < resolution_length and
//t <= max_degree is searched and printed. The cap used to be
//resolution_length - s, i.e. on s+f rather than on s, which silently dropped
//classes with t and s in range but large f (e.g. v1^40[1-0] at
//(stem,s)=(163,1) with resolution_length 40). t already bounds the
//v1,v2,... part and Z3's precision (Z3_Op::MAX_VALUATION) bounds the v0 part.
//The filtration-limit parameters themselves stay because the Bockstein
//product tables use them for real (limit 0, in mult_table/mult_theta).
static const int NO_FILTRATION_LIMIT = std::numeric_limits<int>::max();

//make algebraic Novikov table
void BPInit::make_algNov(){
	{ DiagTimer _dt("load_cpx"); Complex.load_matrix(resolution_length,director + "gens", director+"cpx"); }

	//pric bounds total algebraic-Novikov filtration search depth (v0- AND
	//v1,v2,...-power combined) -- unrelated to Z3's own v0-only precision
	//ceiling, so it must NOT be clamped to Z3_Op::MAX_VALUATION (that
	//wrongly truncated genuine high-v1-power towers with zero v0 content;
	//see NOTES.md "pric conflated total filtration with v0 precision").
	//The actual v0-precision guard lives in cancel_scalar (SS.h), which
	//checks the real v0 valuation directly and hard-aborts if it would
	//exceed Z3_Op::MAX_VALUATION.
	int pric = NO_FILTRATION_LIMIT;

	{ DiagTimer _dt("table_of_complex"); AANtables.table_of_complex(Complex,pric,director + "AANback"); }
	{ DiagTimer _dt("save_table"); AANtables.save(director + "AANSS_table_binary"); }
	{
		DiagTimer _dt("output_table");
		std::fstream atb(director + "AANSS_table.txt", std::ios::out);
		atb << AANtables.output_tables(pric);
	}

	//Multiplication by the bottom generator of the base ring's maximal
	//invariant ideal: p = v_0 over BP_*, v_n over BP_*/I_n (where p is 0, so
	//the v_0 table would be uniformly zero and tell you nothing).
	if(height > 0){
		DiagTimer _dt("vn_extension");
		auto et2 = multp.vn_extension(resolution_length,Complex,AANtables,height,pric);
		std::fstream anf(director + "AANSS_a" + std::to_string(height) + ".txt", std::ios::out);
		anf << multp.output_multiplication_table(et2,0,pric);
	}
	else{
		DiagTimer _dt("three_extension");
		auto et2 = multp.three_extension(resolution_length,Complex,AANtables,pric);
		std::fstream a0f(director + "AANSS_a0.txt", std::ios::out);
		a0f << multp.output_multiplication_table(et2,0,pric);
	}

	//the tables are saved in AANSS_table_binary; later steps reload them
	//when needed, so don't keep them in memory (about as large as all the
	//Bockstein tables to come)
	AANtables.release();
}

//make Bockstein table
void BPInit::make_Boc(){
	{ DiagTimer _dt("load_cpx"); Complex.load_matrix(resolution_length,director + "gens", director+"cpx"); }

	//see make_algNov's comment on pric vs resolution_length
	int pric = NO_FILTRATION_LIMIT;

	{ DiagTimer _dt("table_of_complex"); Btables.table_of_complex(Complex,pric); }
	{ DiagTimer _dt("save_table"); Btables.save(director + "BocSS_table_binary"); }
	{
		DiagTimer _dt("output_table");
		std::fstream btb(director + "BocSS_table.txt", std::ios::out);
		btb << Btables.output_tables(pric);
	}

	{
		DiagTimer _dt("Bname2Anames");
		//the algebraic Novikov tables are read back from their file one
		//homological degree at a time
		auto ba = Btables.Bname2Anames(resolution_length, director + "AANSS_table_binary", Complex, pric);
		std::fstream b2a(director + "B2A_table.txt", std::ios::out);
		b2a << multp.output_multiplication_table(ba,0,pric);
	}

	//as in make_algNov: p over BP_*, v_n over BP_*/I_n
	if(height > 0){
		DiagTimer _dt("vn_extension");
		auto et2 = multp.vn_extension(resolution_length,Complex,Btables,height,pric);
		std::fstream anf(director + "BocSS_a" + std::to_string(height) + ".txt", std::ios::out);
		anf << multp.output_multiplication_table1(et2,0,pric);
	}
	else{
		DiagTimer _dt("three_extension");
		auto et2 = multp.three_extension(resolution_length,Complex,Btables,pric);
		std::fstream a0f(director + "BocSS_a0.txt", std::ios::out);
		a0f << multp.output_multiplication_table1(et2,0,pric);
	}

	//saved in BocSS_table_binary; later steps reload them when needed
	Btables.release();
}

//make the algebraic Novikov multiplication table by a given element in BPBP
void BPInit::mult_table(BPBP const &mul, int deg, string filename){
	auto load_timer = std::unique_ptr<DiagTimer>(new DiagTimer("load"));
	//load the complex
	auto genst = BPComplex::get_generator(resolution_length, director + "gens");
	//load the complex of primitives
	Complex.load_matrix(resolution_length, director +"gens", director + "cpx");
	//load the algebraic Novikov table (the Bockstein tables are loaded
	//after this one is finished with, so that only one set is in memory)
	AANtables.load(director + "AANSS_table_binary");
	load_timer.reset();
	//make the multiplication table on BPBP
	{ DiagTimer _dt("eta_R_multiplier"); multp.make_eta_R_multiplier(mul, &inj, deg); }
	//compute the table for the multiplication on algebraic Novikov spectral sequence.
	//see make_algNov's comment on pric vs resolution_length -- not the
	//Z3 precision ceiling, which cancel_scalar guards independently.
	int pric = NO_FILTRATION_LIMIT;
	{
		DiagTimer _dt("AANSS");
		auto multable = multp.mult_extension(&inj, max_degree-deg, resolution_length, genst, director + "res", Complex, AANtables, &indj, &mm, pric);
		//output the table
		DiagTimer _ot("output");
		std::fstream file(director + "AANSS_" + filename, std::ios::out);
		file << multp.output_multiplication_table(multable, 1, pric);
	}
	AANtables.release();
	{ DiagTimer _dt("load_Boc"); Btables.load(director + "BocSS_table_binary"); }
	//compute the table for the multiplication on Bockstein spectral sequence.
	//Limit 0 (inclusive, like every pric): name products through v0-power 0
	//only, i.e. the action on the Bockstein E_1 = Ext(BP_*/3).
	DiagTimer _dt("BocSS");
	auto Bmultable = multp.mult_extension1(&inj, max_degree-deg, resolution_length, genst, director + "res", Complex, Btables, &indj, &mm, 0, true);
	//output the table
	DiagTimer _ot("output");
	std::fstream fileB(director + "BocSS_" + filename, std::ios::out);
	fileB << multp.output_multiplication_table(Bmultable, 1, NO_FILTRATION_LIMIT);
}

//make multiplication table for top theta on the Moore spectrum
void BPInit::mult_theta(int resolution_length){
	auto load_timer = std::unique_ptr<DiagTimer>(new DiagTimer("load"));
	//load the complex
	auto genst = BPComplex::get_generator(resolution_length, director + "gens");
	//load the complex of primitives
	Complex.load_matrix(resolution_length, director +"gens", director + "cpx");

	//load the Bockstein tables (the algebraic Novikov tables are not used here)
	Btables.load(director + "BocSS_table_binary");
	
	load_timer.reset();
	//compute the top thetas
	auto theta = [&]{ DiagTimer _dt("thetas"); return BP_oper.thetas(); }();
	
	//degree of theta
	int deg[maxVar+1] = {12,28,36,60,76,84};
	for(int i=2; i<=7; ++i){
		DiagTimer _tt("theta" + std::to_string(i));
		//make the multiplication table on BPBP
		{ DiagTimer _dt("eta_R_multiplier"); multp.make_eta_R_multiplier(theta[i], &inj, deg[i-2]); }
		//compute the table for the multiplication on Bockstein spectral sequence.
		//Limit 0 (inclusive): keep only the v0^0 terms of theta*x. beta*x =
		//delta(theta*x) depends only on those -- a v0^k term (k>=1) differs
		//from zero by 3*(chain), whose delta is a boundary -- so higher terms
		//would only add work downstream and then cancel.
		auto Bmultable = multp.mult_extension(&inj, max_degree-deg[i-2], resolution_length, genst, director + "res", Complex, Btables, &indj, &mm, 0, true);
		//output the table
		DiagTimer _ot("output");
		std::fstream fileB(director + "BocSS_theta" + std::to_string(i) + ".txt", std::ios::out);
		fileB << multp.output_multiplication_table(Bmultable, 1, NO_FILTRATION_LIMIT); // EB: the last argument here is 1 + the last homological degree where theta products are recorded in the output files ...theta2.txt, etc. [It is actually a filtration cutoff on the multiplied class; see NO_FILTRATION_LIMIT.]
	}
}

//make the algebraic Novikov multiplication table by a given element in BPBP
void BPInit::mult_table(){
	//make the h0 multiplication table
	BPBP h0 = BP_oper.h0();
	// h0 is defined as (eta_R(v1) - eta_L(v1))/p
	BPBP h02 = BP_oper.BPBP_opers.multiply(h0, h0);
	DiagTimer _dt("h0");
	mult_table(h0, 4, "h0.txt");
//	mult_table(h02, 8, "h0squared.txt");
}
