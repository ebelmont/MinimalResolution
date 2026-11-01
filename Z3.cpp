//Z3.cpp
#include"Z3.h"
#include<sstream>

constexpr uint64_t MAX3 = 12157665459056928801U; // 3^40 (largest power of 3 < 2^64)
constexpr uint64_t SQRT_MAX3 = 3486784401U; // 3^20
constexpr uint64_t MAX_INT64 = 18446744073709551615U; // 2^64-1

//the constructor
Z3_Op::Z3_Op() : F3_opers(3) {}

//the residual characteristic
inline int Z3_Op::prime(){ return 3; }

//addition
inline Z3 Z3_Op::add(const Z3& a, const Z3& b){
	uint64_t x = a % MAX3;
	uint64_t y = b % MAX3;
	if (y <= MAX_INT64 - x) { // no integer overflow issues, just use %
		return (x+y) % MAX3;
	}
	else if (x + y == 0) { // x + y = 2^64 (in Z)
		return (MAX_INT64 - MAX3) + 1; // MAX_INT64 = 2^64-1
	}
	else { // x + y in C++ is x + y - 2^64 in Z. We want x + y - 3^40 (in Z).
		return (x + y) + ((MAX_INT64 - MAX3) + 1);
	}
}

//addition
inline Z3 Z3_Op::add(Z3&& a, Z3&& b){
	uint64_t x = a % MAX3;
	uint64_t y = b % MAX3;
	if (y <= MAX_INT64 - x) { // no integer overflow issues, just use %
		return (x+y) % MAX3;
	}
	else if (x + y == 0) { // x + y = 2^64 (in Z)
		return (MAX_INT64 - MAX3) + 1; // MAX_INT64 = 2^64-1
	}
	else { // x + y in C++ is x + y - 2^64 in Z. We want x + y - 3^40 (in Z).
		return (x + y) + ((MAX_INT64 - MAX3) + 1);
	}
}

//multiplication
inline Z3 Z3_Op::multiply(const Z3& x, const Z3& y){
	// Write x = x0 + 3^20 x1, y = y0 + 3^20 y1. Then
	// x y = x0 y0 + 3^20 x0 y1 + 3^20 x1 y0 (mod 3^40), and x0 y0 < 3^40 < 2^64.
	uint64_t x0 = x % SQRT_MAX3;
	uint64_t x1 = x/SQRT_MAX3;
	uint64_t y0 = y % SQRT_MAX3;
	uint64_t y1 = y/SQRT_MAX3;
	// To calculate 3^20 x0 y1 mod 3^40, just need to know x0, y1 mod 3^20.
	uint64_t x0y1 = x0 * (y1 % SQRT_MAX3); // the product is < 3^40, so no overflow
	uint64_t y0x1 = y0 * (x1 % SQRT_MAX3); // the product is < 3^40, so no overflow
	return add(add(x0*y0, SQRT_MAX3 * (x0y1 % SQRT_MAX3)), SQRT_MAX3 * (y0x1 % SQRT_MAX3));
}

//unit
//EB: Is the only point of this to convert from int to Z3?
inline Z3 Z3_Op::unit(int x){ return x % MAX3; }

//check if zero
inline bool Z3_Op::isZero(const Z3& x){ return (x % MAX3) ==(Z3)0; }

//the zero element
inline Z3 Z3_Op::zero(){ return 0; }

//negation
inline Z3 Z3_Op::minus(const Z3& x){ return MAX3 - (x % MAX3); }

//output using decimal form
string Z3_Op::output(Z3 x){
	std::stringstream res;
	res << x;
	return res.str();
}

//write to a 8-byte. This would depend on the cpu archetecture
inline void Z3_Op::save(const Z3& x, std::iostream& writer){ writer.write((char*)&x, 8); } 

//load from a 8-byte
inline Z3 Z3_Op::load(std::iostream& reader){ 
	Z3 result;
	reader.read((char*)&result,8);
	return result;
}

//if invertible
bool Z3_Op::invertible(const Z3& x){ return x % prime() != 0; }

//the inverse, using a recursion formula
//EB: This appears to be equivalent to the first 63 terms of the Taylor series
//for 1/(1+y) with y = x-1
//An invertible element in Zp is a unit mod p. If p = 2, that means it's 1 + 2a_1 +...
//and this Taylor series centered at 1 converges 2-adically.
Z3 Z3_Op::inverse(const Z3& x){
	if (x % 3 == 1) {
		Z3 u = 1;
		for(int i=0;i<6;++i)
			u=multiply(u, add(2, minus(multiply(x,u))));
		return u;
	}
	else if (x % 3 == 2) { // Use Taylor series for 1/(1+y) with y = -x-1; need to negate
		Z3 u = 1;
		for(int i=0;i<6;++i)
			u=multiply(u, add(2, multiply(x,u)));
		return minus(u);
	}
	else {
		std::cout << "tried to invert non-invertible element " << x << "\n" << std::flush;
		throw "";

	}
}

//the 3-adic valuation
//iterative rather than recursive: this is called ~10^8-10^9 times for
//degree-270 data, some with non-trivially large valuations, so the
//function-call/stack-frame overhead per unit of valuation was measurable.
unsigned Z3_Op::valuation(Z3 x){
	//convention for valuation of 0
	//TODO: do we need to change max_val? I have no idea what's special about this number.
	static constexpr int max_val = 35536;
	if(isZero(x)) return max_val;

	unsigned v = 0;
	while(!invertible(x)){
		x = x/prime();
		++v;
	}
	return v;
}

//p^n. Memoized: power_p_cache[n] holds p^n once computed, filled
//incrementally from wherever it left off up to n (one multiply() per new
//highest power ever requested), instead of recursing from scratch on every
//call -- get_tag/naming's v0-power computation calls this once per shift,
//and used to pay O(pric) redundant work per call before this cache existed.
//NOT safe to call concurrently from multiple threads while the cache still
//needs to grow (power_p_cache is a plain std::vector, grown by push_back,
//with no locking) -- callers that parallelize across candidates (SS.h's
//cross-bucket make_table) must pre-warm the cache with a single serial
//call covering the largest n they'll ever pass, so every concurrent call
//afterward hits the plain-read tail of this function. See
//algNov.cpp::table_of_complex.
Z3 Z3_Op::power_p(int n){
	if(n<0){
		//undefined if n<0
		std::cerr << "not integral!";
		return 0;
	}
	//p^n == 0 in Z/3^40 for every n > MAX_VALUATION: answer directly rather
	//than growing the cache, so the cache never needs more than
	//MAX_VALUATION+1 entries however large a caller's filtration limit is
	if(n > (int)MAX_VALUATION)
		return zero();
	if(power_p_cache.empty())
		power_p_cache.push_back(unit(1)); //index 0 = p^0
	//use multiply() (which reduces mod MAX3), not the raw uint64_t operator*
	//-- for n>=40, 3^n exceeds MAX3=3^40 and the raw product overflows/aliases
	//to a non-canonical garbage value instead of the mathematically-correct 0
	Z3 p = unit(prime());
	while((int)power_p_cache.size() <= n)
		power_p_cache.push_back(multiply(power_p_cache.back(), p));
	return power_p_cache[n];
}

//divide by p^n. Callers only ever call this on an x already known (via
//valuation()) to be exactly divisible by p^n, so x itself -- as the plain
//residue in [0, MAX3) -- is a genuine unsigned multiple of p^n, and unsigned
//integer division recovers the exact quotient residue mod 3^(40-n). (A
//previous version tried to "guess" a missing borrow term via a signed
//int64_t reinterpretation, treating residues above 2^63 as negative; that's
//wrong here because it wraps at 2^64, not at MAX3=3^40, so any residue
//representing a true negative value was off by the constant 2^64-3^40.)
Z3 Z3_Op::divide(const Z3& x, int n){
	return x/power_p(n);
}

//lift from residue field
Z3 Z3_Op::lift(F3 x){
    return x;
}

//the canonical representative of an element of Z_(p): nothing to do beyond
//the truncation the representation already implies
Z3 Z3_Op::normalize(const Z3& x){ return x % MAX3; }

//=====================================================================
//Z3_mod_p_Op -- the same 64-bit representation, the arithmetic of F_p
//
//Every method below both reduces its result and tolerates an unreduced
//argument, so that a value read straight out of a BPtab table (an honest
//Z_(p) integer) behaves correctly the first time it is touched.
//=====================================================================

//addition
Z3 Z3_mod_p_Op::add(const Z3& a, const Z3& b){
	return (a % prime() + b % prime()) % prime(); }

//addition
Z3 Z3_mod_p_Op::add(Z3&& a, Z3&& b){
	return (a % prime() + b % prime()) % prime(); }

//multiplication
Z3 Z3_mod_p_Op::multiply(const Z3& x, const Z3& y){
	return ((x % prime()) * (y % prime())) % prime(); }

//the unit map from the integers. Note unit(p) is 0 here, which is what makes
//the inherited power_p(n) vanish for n>0 and makes multiplication by p on
//the primitive complex the zero map -- both correct in characteristic p.
Z3 Z3_mod_p_Op::unit(int x){
	int r = x % prime();
	if(r < 0) r += prime();
	return (Z3)r;
}

//check if it is zero
bool Z3_mod_p_Op::isZero(const Z3& x){ return (x % prime()) == 0; }

//negation
Z3 Z3_mod_p_Op::minus(const Z3& x){ return (prime() - x % prime()) % prime(); }

//in a field every nonzero element is invertible
bool Z3_mod_p_Op::invertible(const Z3& x){ return (x % prime()) != 0; }

//the inverse in F_p, by brute force over the p-1 nonzero residues (p is 3
//here, so this is 1 is its own inverse and 2*2 = 4 = 1)
Z3 Z3_mod_p_Op::inverse(const Z3& x){
	Z3 r = x % prime();
	if(r != 0)
		for(Z3 i = 1; i < (Z3)prime(); ++i)
			if(multiply(r, i) == 1) return i;

	std::cout << "tried to invert non-invertible element " << x
	          << " in F_" << prime() << "\n" << std::flush;
	throw "";
}

//output using the residue
string Z3_mod_p_Op::output(Z3 x){ return Z3_Op::output(x % prime()); }

//write 8 bytes, reduced
void Z3_mod_p_Op::save(const Z3& x, std::iostream& writer){
	Z3 v = x % prime();
	writer.write((char*)&v, 8);
}

//read 8 bytes and reduce
Z3 Z3_mod_p_Op::load(std::iostream& reader){
	Z3 result;
	reader.read((char*)&result, 8);
	return result % prime();
}

//the canonical representative: the residue mod p
Z3 Z3_mod_p_Op::normalize(const Z3& x){ return x % prime(); }
