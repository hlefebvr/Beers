/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/util/CondVarWait.h
 * @brief condition_variable::wait_for that ThreadSanitizer can follow
 */
#ifndef BEERS_UTIL_COND_VAR_WAIT_H_
#define BEERS_UTIL_COND_VAR_WAIT_H_

#include <chrono>
#include <condition_variable>
#include <mutex>
#include <utility>

#if defined(__SANITIZE_THREAD__)
#define BEERS_TSAN_BUILD 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define BEERS_TSAN_BUILD 1
#endif
#endif

namespace beers::util {

// std::condition_variable::wait_for with a predicate.  Production builds
// call wait_for itself.  A ThreadSanitizer build waits on system_clock
// instead: libstdc++ implements wait_for on steady_clock with
// pthread_cond_clockwait (glibc >= 2.30), which gcc 11's libtsan does not
// intercept, so TSan misses the unlock inside the wait and the relock
// after it and reports a "double lock" of the mutex and races on whatever
// the predicate reads.  On system_clock libstdc++ uses
// pthread_cond_timedwait, which TSan intercepts.  Only sanitizer builds
// take that path, so a release wait stays immune to wall-clock jumps.
template <class Rep, class Period, class Predicate>
bool condVarWaitFor(std::condition_variable& cv,
                    std::unique_lock<std::mutex>& lock,
                    const std::chrono::duration<Rep, Period>& rel_time,
                    Predicate pred) {
#ifdef BEERS_TSAN_BUILD
  return cv.wait_until(lock, std::chrono::system_clock::now() + rel_time,
                       std::move(pred));
#else
  return cv.wait_for(lock, rel_time, std::move(pred));
#endif
}

// The same without a predicate (one wait, spurious wake-ups included).
template <class Rep, class Period>
std::cv_status condVarWaitFor(
    std::condition_variable& cv, std::unique_lock<std::mutex>& lock,
    const std::chrono::duration<Rep, Period>& rel_time) {
#ifdef BEERS_TSAN_BUILD
  return cv.wait_until(lock, std::chrono::system_clock::now() + rel_time);
#else
  return cv.wait_for(lock, rel_time);
#endif
}

}  // namespace beers::util

#endif
