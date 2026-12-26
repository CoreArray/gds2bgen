// This file is not part of the bgen library, it is added by gds2bgen.
//
// R compiles the packages with -DNDEBUG, i.e., assert() would be ignored and a
// corrupted bgen file could be accepted without an error. If NDEBUG is not
// defined, a failure would terminate the R session. Here, assert() throws an
// exception, so that it becomes an R error.

#ifndef GENFILE_ASSERT_HPP
#define GENFILE_ASSERT_HPP

#include <stdexcept>

#undef assert
#define assert(x)    \
	((x) ? (void)0 : throw std::runtime_error( \
		"Invalid or corrupted bgen data (" #x ")."))

#endif
