//Z3.h
#pragma once
#include"algebra.h"
#include"Fp.h"
#include <cstdint>
#include <vector>

//we use 64-bit unsigned integer to denote 3-adic numbers
typedef uint64_t Z3;

//the residue field
typedef Fp F3;

class Z3_Op : public virtual RingOp<Z3>{
public:
	//highest valuation Z/3^40 can distinguish from a genuine zero (MAX3 =
	//3^40, Z3.cpp): a value divisible by 3^40 is isZero()==true, so 39 is
	//the last valuation this ring can represent honestly. Deliberately NOT
	//raised by widening Z3 -- **the target of this computation is
	//Ext(BP_*/3^40)**, so Z/3^40 is the intended model, not a limitation to
	//engineer around (see NOTES.md "2026-09-10: correction"). NOTE: this
	//comment used to say "Ext(BP_*) agrees with Ext(BP_*/3^40) outside stem
	//0" -- that is FALSE and has misled at least one session into treating
	//correct output as a bug. The LES of 0 -> BP_* -3^40-> BP_* ->
	//BP_*/3^40 -> 0 gives Ext^s(BP_*/3^40) = Ext^s(BP_*)/3^40 (+)
	//Ext^{s+1}(BP_*), i.e. a whole extra copy of Ext^{s+1} at v0-valuation
	//40-k for a class of order 3^k. The resulting chart is roughly twice
	//the size of Ext(BP_*) and that is the correct answer. Callers that drive a
	//v0-power search/cancellation depth (pric, in BP_init.cpp) must clamp
	//to this constant instead of using resolution_length directly, or the
	//search speculates past what this ring can correctly cancel and
	//manufactures bogus surviving generators (NOTES.md "the v0>=40 bug").
	static constexpr unsigned MAX_VALUATION = 39;

	//the constructor
	Z3_Op();

	//the charateristic of the residue field
	int prime();
	
	//the operations on F3
	Fp_Op F3_opers;
	
	//the valuation
	unsigned valuation(Z3) override;

	//n-th power of p
	Z3 power_p(int n);

	//incremental cache for power_p: index n holds p^n once computed. get_tag/
	//naming's v0-power computation used to recompute power_p(j) from scratch
	//via naive recursion for every j, O(pric) redundant work per call --
	//power_p() below fills this incrementally (one multiply() per new
	//highest power ever requested) instead.
	std::vector<Z3> power_p_cache;

	// divide by p^n
	Z3 divide(const Z3&, int n) override;
	
	//lift from the residue field
	Z3 lift(F3);
    
	//addition
	Z3 add(const Z3&, const Z3&);
	Z3 add(Z3&&, Z3&&);
    
	//multiplication
	Z3 multiply(const Z3&, const Z3&);
    
	//the unit
	Z3 unit(int);
    
	//check if it is zero, or rather divisible by 2^64
	bool isZero(const Z3&);
	
	//the zero element
	Z3 zero();
	
	//negation
	Z3 minus(const Z3&);
    
	//IO operations
	string output(Z3);
	void save(const Z3&, std::iostream&);
	Z3 load(std::iostream&);
    
	//check if invertible
	virtual bool invertible(const Z3&);
	//inverse of an invertible element
	virtual Z3 inverse(const Z3&);
	
	//the canonical representative of an element. The identity here; the
	//mod-p subclass below reduces. Anything that has to decide whether a
	//coefficient read off a file or a table is really zero should push it
	//through this first -- see BP_Op's reduce_*_mod_I helpers.
	virtual Z3 normalize(const Z3&);
	
	//this class is used polymorphically (BPInit owns one through a
	//Z3_Op pointer), so it needs a virtual destructor
	virtual ~Z3_Op(){}
};

//Z3_Op with the arithmetic of F_p = Z_(p)/(p) instead of that of Z_(p).
//
//The BP_*/I_n pipeline needs a base ring of characteristic p, because
//BP_*/I_n = F_p[v_n, v_{n+1}, ...] for n >= 1. Rather than introduce a second
//coefficient TYPE, this keeps the Z3 representation and changes only the
//arithmetic, so that every element is normalised to {0,...,p-1}.
//
//Why not just use polynomial<Fp>: that type is already taken -- it is P, the
//dual-Steenrod-side algebra -- and matrix<P>::moduleOper is a static that
//both halves of mr_BP_comod share inside one process, so a second use of the
//type would clobber it.
//
//Substituting this for Z3_Op when BP_Op is constructed is enough to turn
//BP_* into BP_*/p everywhere: BP and BPBP arithmetic both run through
//ringOper, and so does every module and matrix operation above them. What it
//does NOT do is kill v_1,...,v_{n-1}; that is a statement about exponents,
//and lives in BP_Op::reduce_*_mod_I.
//
//The inherited non-virtual helpers still behave correctly on normalised
//values: valuation() is 0 on a nonzero residue and max_val on 0 (it is built
//from the virtual isZero/invertible), and power_p(n) is 0 for n > 0 (it is
//built from unit(p)). divide() is NOT meaningful here -- see BP_Op::h0(),
//which takes a different route in characteristic p.
class Z3_mod_p_Op : public Z3_Op{
public:
	//addition
	Z3 add(const Z3&, const Z3&);
	Z3 add(Z3&&, Z3&&);
	
	//multiplication
	Z3 multiply(const Z3&, const Z3&);
	
	//the unit map from the integers
	Z3 unit(int);
	
	//check if it is zero
	bool isZero(const Z3&);
	
	//negation
	Z3 minus(const Z3&);
	
	//invertibility: every nonzero residue is a unit
	bool invertible(const Z3&);
	Z3 inverse(const Z3&);
	
	//IO operations. load() reduces, so a structure table written by BPtab
	//with honest Z_(p) integers in it arrives already reduced mod p. Note
	//this can turn a stored coefficient into 0, leaving an explicit zero
	//term in the vector -- BP_Op's reduce_*_mod_I helpers are what drop
	//those, and they must be run over anything loaded from a BPtab file.
	string output(Z3);
	void save(const Z3&, std::iostream&);
	Z3 load(std::iostream&);
	
	//the canonical representative: the residue mod p
	Z3 normalize(const Z3&);
};
