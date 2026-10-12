#pragma once
#include"diag.h"
#include<memory>
#include<cstdlib>
#include<algorithm>

//Number of rows to process at a time in the steps that would otherwise hold
//every row of a stage in memory at once. Taken from environment variable
//`name` (default 1000); 0, or anything above n, means one chunk of all n rows.
inline size_t row_chunk_size(const char *name, size_t n){
	size_t chunk = 1000;
	if(const char *ev = std::getenv(name)){
		long v = std::atol(ev);
		if(v >= 0) chunk = (size_t)v;
	}
	if(chunk == 0 || chunk > n) chunk = std::max(n, (size_t)1);
	return chunk;
}
#include"hopf_algebroid/1.h"
#include"hopf_algebroid/2.h"
#include"hopf_algebroid/3.h"
#include"hopf_algebroid/4.h"
#include"hopf_algebroid/5.h"
#include"hopf_algebroid/6.h"
#include"hopf_algebroid/8.h"
#include"hopf_algebroid/9.h"
#include"hopf_algebroid/7.h"
#include"hopf_algebroid/10.h"
#include"hopf_algebroid/11.h"
#include"hopf_algebroid/12.h"
#include"hopf_algebroid/13.h"
