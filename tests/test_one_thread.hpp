/**
 * @file test_one_thread.hpp
 * @brief One OpenMP thread for the length of a scope.
 *
 * The energy sums are OpenMP reductions, and the partial sums of the threads
 * are added in the order the threads finish. Two evaluations of one state can
 * therefore differ in the last bits (GCC's libgomp on the CI runner does;
 * LLVM's libomp on a Mac mostly does not). A test that compares two
 * evaluations digit for digit, or that looks at an energy which is zero to
 * rounding, pins the thread count for as long as it runs.
 */
#pragma once

#ifdef _OPENMP
#include <omp.h>
#endif

namespace slimed_test
{

/// One thread while it lives, so that two evaluations sum in the same order.
struct OneThread
{
    OneThread()
    {
#ifdef _OPENMP
        before = omp_get_max_threads();
        omp_set_num_threads(1);
#endif
    }
    ~OneThread()
    {
#ifdef _OPENMP
        omp_set_num_threads(before);
#endif
    }
    OneThread(const OneThread &) = delete;
    OneThread &operator=(const OneThread &) = delete;
    int before = 1;
};

} // namespace slimed_test
