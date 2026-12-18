#pragma once

// Shared OpenMP worker-pool adapter for ducc0 transforms ("moist patch").
// Ensures ducc0's internal worker pool executes on the OpenMP team rather than
// spawning std::threads that inherit a single-core OMP_PROC_BIND affinity mask.

#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <exception>
#include <functional>
#include <mutex>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "ducc0/infra/threading.h"

namespace moist_fft {

#ifdef _OPENMP
//! Adapt ducc0 work submission to the existing OpenMP runtime. This avoids a
//! second pool inheriting the invoking thread's single-core affinity mask.
class OmpPool final : public ducc0::detail_threading::thread_pool
{
   std::size_t count_;
   std::mutex mutex_;
   std::condition_variable ready_;
   std::deque<std::function<void()>> queue_;
   bool stopped_ = false;
public:
   explicit OmpPool(std::size_t count) : count_(count) {}
   void set_count(std::size_t count) { count_ = count; }
   std::size_t nthreads() const override { return count_; }
   std::size_t adjust_nthreads(std::size_t requested) const override
   { return requested == 0 ? count_ : std::min(count_, requested); }
   void submit(std::function<void()> work) override
   {
      {
         std::lock_guard<std::mutex> lock(mutex_);
         queue_.push_back(std::move(work));
      }
      ready_.notify_one();
   }
   //! Workers must execute submissions immediately: ducc0 waits on its own
   //! condition variable, which is not an OpenMP task scheduling point.
   void work_loop()
   {
      for (;;) {
         std::function<void()> work;
         {
            std::unique_lock<std::mutex> lock(mutex_);
            ready_.wait(lock, [&] { return stopped_ || !queue_.empty(); });
            if (queue_.empty()) return;
            work = std::move(queue_.front());
            queue_.pop_front();
         }
         work();
      }
   }
   void stop()
   {
      {
         std::lock_guard<std::mutex> lock(mutex_);
         stopped_ = true;
      }
      ready_.notify_all();
   }
};
#endif

//! Execute `fn(nt)` with a bounded, affinity-aware OpenMP team backing ducc0.
//! Existing outer regions and builds without OpenMP execute serially (`nt = 1`).
template<class Fn> void with_omp_ducc0_pool(std::size_t nthreads, Fn &&fn)
{
#ifdef _OPENMP
   if (nthreads > 1 && !omp_in_parallel()) {
      std::exception_ptr failure;
      OmpPool pool(nthreads);
#pragma omp parallel num_threads(static_cast<int>(nthreads)) shared(failure, pool)
      {
#pragma omp single
         { pool.set_count(static_cast<std::size_t>(omp_get_num_threads())); }
         if (omp_get_thread_num() == 0) {
            try {
               // Installing the adapter can throw while initializing the default pool.
               ducc0::ScopedUseThreadPool guard(pool);
               fn(pool.nthreads());
            } catch (...) {
               failure = std::current_exception();
            }
            pool.stop();
         } else {
            pool.work_loop();
         }
      }
      if (failure) std::rethrow_exception(failure);
      return;
   }
#else
   (void)nthreads;
#endif
   fn(std::size_t{1});
}

} // namespace moist_fft
