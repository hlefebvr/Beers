// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies of the heuristic engine state (see
///         heuristic_engine_state.h): the user services' thread and the
///         registry of user heuristics.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_engine_state.h>

#include <iostream>

namespace beers::core
{
ServiceThread::~ServiceThread()
      {
        {
          std::lock_guard<std::mutex> lk(mx_);
          stop_ = true;
        }
        cv_.notify_all();
        if (thread_.joinable()) thread_.join();
      }

void
ServiceThread::run(const std::function<void()>& job)
      {
        std::lock_guard<std::mutex> call(call_mx_);
        std::unique_lock<std::mutex> lk(mx_);
        if (!thread_.joinable()) thread_ = std::thread([this] { loop(); });
        job_ = &job;
        done_ = false;
        error_ = nullptr;
        cv_.notify_all();
        cv_.wait(lk, [this] { return done_; });
        if (error_) std::rethrow_exception(error_);
      }

void
ServiceThread::loop()
      {
        std::unique_lock<std::mutex> lk(mx_);
        for (;;)
          {
            cv_.wait(lk, [this] { return stop_ || job_ != nullptr; });
            if (job_ == nullptr) return;   // stop_ and nothing pending
            const std::function<void()>* job = job_;
            job_ = nullptr;
            lk.unlock();
            std::exception_ptr error;
            try { (*job)(); }
            catch (...) { error = std::current_exception(); }
            lk.lock();
            error_ = error;
            done_ = true;
            cv_.notify_all();
          }
      }

UserHeuristicState::UserHeuristic&
UserHeuristicState::add_user_heuristic(std::shared_ptr<BilevelHeuristic> h)
      {
        UserHeuristic u;
        u.h = std::move(h);
        u.name = u.h->name();
        if (u.name.empty())
          u.name = "user";
        // Names key the table's injection star and the attribution lines,
        // so two entries must never share one.
        {
          const std::string base = u.name;
          int k = 2;
          auto taken = [&](const std::string& n) {
            for (const UserHeuristic& o : heuristics)
              if (o.name == n) return true;
            return false;
          };
          while (taken(u.name))
            u.name = base + "#" + std::to_string(k++);
        }
        u.tag = "[" + u.name + "]";
        u.sched = u.h->schedule();
        u.letter = validate_source_letter(u.sched.source_letter, u.name);
        heuristics.push_back(std::move(u));
        return heuristics.back();
      }

bool
UserHeuristicState::has_user(unsigned call_point_bits) const
      {
        for (const UserHeuristic& u : heuristics)
          if (!u.disabled && (u.sched.call_points & call_point_bits) != 0)
            return true;
        return false;
      }

char
UserHeuristicState::validate_source_letter(char c, const std::string& name)
      {
        // Every letter a built-in MipSolutionSource prints (HighsMipSolverData::
        // solutionSourceToString), upstream's and the fork's, both cases --
        // 'U' included ("Unbounded").  A user letter must not be mistaken
        // for any of them, so the default is 'E' (external).
        static const std::string kBuiltin = "ABCDFGHIJLNOPRSTUWXZlpuz";
        const bool alnum = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')
                           || (c >= '0' && c <= '9');
        if (alnum && kBuiltin.find(c) == std::string::npos)
          return c;
        std::cerr << "[user-heur] " << name << ": source letter '"
                  << (c ? std::string(1, c) : std::string("\\0"))
                  << "' is not available (used by a built-in source, or not "
                     "alphanumeric); using 'E'\n";
        return 'E';
      }

} // namespace beers::core
